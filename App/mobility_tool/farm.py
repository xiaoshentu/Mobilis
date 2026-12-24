"""Pull scheduling on a trusted shared folder. One project per worker, no remote shell."""
from pathlib import Path
import os, socket, time, threading, shutil, uuid
from . import workbench as W

def area(folder):
    q=Path(folder).resolve()
    for key in ['Nodes','Jobs']:
        W.inside(q,key).mkdir(parents=True,exist_ok=True)
    return q

def submit(root,folder,cores=1,ram=0,expected=None):
    root=Path(root).resolve()
    if not str(folder).strip() or cores<1 or ram<0:
        raise ValueError('Check queue and resources')
    q=area(folder)
    if q==root or q.is_relative_to(root) or root.is_relative_to(q):
        raise ValueError('Keep project and queue separate / 队列与项目目录必须分开')
    job=W.uid()
    tmp=q/'Jobs'/('.'+job)
    dest=q/'Jobs'/job
    with W.lock(root):
        d=W.load(root)
        if expected and expected!=d['revision']:
            raise ValueError('Project changed / 请重新打开项目')
        report=W.check(root,d)
        if report['errors']:
            raise ValueError(str(report['errors']))
        tmp.mkdir()
        try:
            W.write(tmp/'work.json',d)
            (tmp/'History').mkdir()
            W.write(W.inside(tmp/'History',d['revision']+'.json'),d)
            for k,p in W.paths(root,d).items():
                target=W.inside(tmp,d['inputs'][k]['file'])
                target.parent.mkdir(exist_ok=True,parents=True)
                if p.is_dir():
                    shutil.copytree(p,target)
                else:
                    shutil.copy2(p,target)
            W.paths(tmp,d)
            W.write(tmp/'queue.json',dict(job=job,version=W.__version__,status='waiting',cores=cores,ram=ram,
                                           created=time.time(),goal=d['goal'],revision=d['revision']))
            tmp.rename(dest)
        except Exception:
            shutil.rmtree(tmp,ignore_errors=True)
            raise
    return dest

def list_queue(folder):
    q=area(folder)
    nodes=[]; jobs=[]
    for key,out,pat in [('Nodes',nodes,'*.json'),('Jobs',jobs,'[0-9]*/queue.json')]:
        for item in sorted((q/key).glob(pat)):
            try:
                record=W.read(item)
                if key=='Nodes' and time.time()-record['seen']>75:
                    record['status']='offline'
                out.append(record)
            except (ValueError,KeyError,OSError):
                continue
    return nodes,jobs

def release(folder):
    """Return jobs whose worker process is gone to the waiting list. Finished stages are kept and reused.
    A job still held by a live worker keeps its project lock and is left alone."""
    q=area(folder)
    freed=[]
    for item in sorted((q/'Jobs').glob('[0-9]*/queue.json')):
        job=item.parent
        try:
            r=W.read(item)
            if r['status']!='running' and not (r['status']=='waiting' and (job/'Claim').exists()):
                continue
            seen=W.read(q/'Nodes'/(r['node']+'.json')) if r.get('node') else {}
            if seen.get('job')==job.name and seen.get('status')=='busy' and time.time()-seen['seen']<75:
                continue
            with W.lock(job):
                if W.read(item)!=r:
                    continue
                r.update(status='waiting',released=r.pop('node',''))
                W.write(item,r)
                if (job/'Claim').exists():
                    (job/'Claim').rmdir()
            freed.append(job.name)
        except (OSError,KeyError,ValueError,TypeError):
            continue
    return freed

def claim(q,node,cap,free):
    for folder in sorted((q/'Jobs').glob('[0-9]*')):
        if folder.is_symlink() or not folder.is_dir() or (folder/'Claim').exists():
            continue
        try:
            r=W.read(folder/'queue.json')
            if r['status']!='waiting' or r['version']!=W.__version__ or int(r['cores'])>cap or float(r['ram'])>free:
                continue
            # Atomic directory creation arbitrates competing machines on one share.
            (folder/'Claim').mkdir()
        except (OSError,KeyError,ValueError,TypeError):
            continue
        r.update(status='running',node=node,started=time.time())
        W.write(folder/'queue.json',r)
        return folder,r
    return None

def worker(folder,limit=1,once=False,stop=None,log=print):
    q=area(folder)
    if int(limit)<1:
        raise ValueError('Worker limit >= 1')
    capacity=W.resources(q,limit)['effective']
    node=socket.gethostname()+'-'+uuid.uuid4().hex[:8]
    record=dict(node=node,limit=capacity,version=W.__version__,status='idle',job='')
    finish=threading.Event()
    def beat():
        try:
            W.write(q/'Nodes'/(node+'.json'),dict(record,seen=time.time(),free_GiB=(W.memory() or 0)/2**30))
        except OSError:
            pass
    def ping():
        while True:
            beat()
            if finish.wait(12):
                return
    t=threading.Thread(target=ping,daemon=True)
    t.start()
    try:
        while stop is None or not (stop.exists() if isinstance(stop,Path) else stop.is_set()):
            hit=claim(q,node,capacity,(W.memory() or 0)/2**30)
            if hit:
                path,r=hit
                record.update(job=path.name,status='busy')
                beat()
                log(node+'  '+path.name)
                try:
                    state=W.run(path,expected=r['revision'],max_workers=capacity)
                    r.update(status=state['status'],run=state['id'],error=state.get('error',''))
                except Exception as e:
                    r.update(status='failed',error=str(e))
                r.update(finished=time.time())
                W.write(path/'queue.json',r)
                record.update(job='',status='idle')
            if once:
                return hit[0] if hit else None
            if not hit:
                finish.wait(4)
    finally:
        finish.set()
        t.join()
        W.write(q/'Nodes'/(node+'.json'),dict(record,status='offline',seen=time.time()))
