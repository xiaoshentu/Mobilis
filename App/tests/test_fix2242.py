"""Release 2.24.2: calibrated workspace couplings, outer energy at the MD temperature, geometry record, lost queue jobs,
file-sharing retries, workspace update, mdrun thread limit, help texts, batch files."""
import csv, io, json, os, signal, subprocess, sys, tempfile, time
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'examples/reliability')]
from mobility_tool import workbench as W, farm, ehtscale, film_reliability as F
from mobility_tool.cli import build_parser, main as cli
from mobility_tool.parallel_limits import mdrun_threads
CIF=str(ROOT/'examples/pentacene.cif')
SMALL=dict(lh='0.10',le='0.15',steps='300',walkers='60')

def fails(fun,*a,**k):
    try: fun(*a,**k)
    except (ValueError,SystemExit): return True
    return False

def scale(home):
    out={}
    for s in ('1','bench'):
        x=home/('s'+s); W.save(x,'crystal',{'cif':CIF},dict(SMALL,scale=s))
        r=W.run(x); assert r['status']=='done',r
        get=lambda n,f:W.read(x/r['stages'][n]['path']/f)
        net,kmc=get('network','network.json'),get('kmc','kmc.json')
        out[s]=[abs(net['edges'][0]['J_meV']),max(abs(e['J_meV']) for e in net['edges']),json.dumps(kmc)]
        assert bool([w for w in r['preflight']['warnings'] if 'Unscaled' in w])==(s=='1')
    assert abs(out['bench'][1]/out['1'][1]/ehtscale.K_EHT_DEFAULT['hole']-1)<1e-6
    # A command-line run with the same settings gives the same numbers as the workspace.
    with redirect_stdout(io.StringIO()):
        cli(['kmc',CIF,'--lam','0.10','--cutoff','4','--steps','300','--walkers','60','--seed','1','--eht-scale','bench','--json',str(home/'k.json')])
    def mu(d): return [v for k,v in sorted(flat(d).items()) if 'mu' in k.lower() and isinstance(v,float)]
    a,b=mu(json.loads(out['bench'][2])),mu(W.read(home/'k.json'))
    assert a and a==b
    raw=mu(json.loads(out['1'][2])); assert any(4<p/q<6.5 for p,q in zip(a,raw) if q),(a,raw)
    assert fails(ehtscale.parse,'abc')
    # projects without the field keep their old numbers
    x=home/'s1'; d=W.read(x/'work.json'); d['params'].pop('scale'); W.write(x/'work.json',d)
    assert W.load(x)['params']['scale']=='1' and not W.check(x)['errors']
    print('PASS workspace couplings calibrated, equal to the command line, old projects unchanged')

def flat(d,p=''):
    if isinstance(d,dict): return {k:v for a,b in d.items() for k,v in flat(b,p+'/'+str(a)).items()}
    if isinstance(d,list): return {k:v for a,b in enumerate(d) for k,v in flat(b,p+'/'+str(a)).items()}
    return {p:d}

def outer(home):
    import run_demo
    d=home/'film'; run_demo.fixture(d,31)
    os.rename(d/'sites.csv',d/'f_sites.csv')
    parser=build_parser()
    def net(name,*extra):
        a=parser.parse_args(['film-network','--sites',str(d/'f_sites.csv'),'--pairs',str(d/'pairs.csv'),'--lam','.16','--rate','marcus',
            '--outer-auto','--sizes','1','--seeds','2','--no-ablation','--out',str(d/name),*extra])
        with redirect_stdout(io.StringIO()): a.func(a)
        return W.read(d/(name+'.json'))['carriers']['hole']['audit']
    base=net('a'); cold=net('b','--temperature','250')
    assert base['lambda_out_eV']==cold['lambda_out_eV'] and cold['temperature_K']==250
    hot=net('c','--outer-temperature','400')
    assert abs(hot['lambda_out_eV']/base['lambda_out_eV']-.75)<1e-9
    assert 'md_geometry' not in base['flags']
    (d/'f.json').write_text(json.dumps(dict(geometry={'SYN':dict(geometry='md')})))
    assert 'md_geometry' in net('d')['flags']
    (d/'f.json').write_text(json.dumps(dict(geometry={'SYN':dict(geometry='qm')})))
    a=parser.parse_args(['film-outer','--sites',str(d/'f_sites.csv'),'--pairs',str(d/'pairs.csv'),'--out',str(d/'o')])
    with redirect_stdout(io.StringIO()): a.func(a)
    r=W.read(d/'o_lambda.json')
    assert r['provenance']['geometry']=='qm' and 'geometry_unverified' not in r['summary']['flags']
    print('PASS outer energy uses the MD temperature, geometry read from site-disorder')

def lost(home):
    x=home/'lost'; q=home/'queue'
    W.save(x,'crystal',{'cif':CIF},dict(SMALL,steps='3000',walkers='4000'),['diagnose','kmc'])
    job=farm.submit(x,q)
    code='import sys;sys.path.insert(0,sys.argv[1]);from mobility_tool.farm import worker;worker(sys.argv[2],1,True)'
    p=subprocess.Popen([sys.executable,'-c',code,str(ROOT),str(q)],start_new_session=True,stdout=subprocess.DEVNULL)
    t=time.time()
    def stage():
        try: return W.read(next((job/'Runs').glob('*/run.json')))['stages']['diagnose']['status']
        except (StopIteration,OSError,ValueError): return ''
    while stage()!='done':
        assert time.time()-t<60; time.sleep(.05)
    assert farm.release(q)==[]                     # live worker keeps its job
    os.killpg(p.pid,signal.SIGKILL) if os.name!='nt' else p.kill()
    p.wait()
    assert farm.worker(q,1,True) is None and farm.release(q)==[]      # heartbeat still fresh
    n=next((q/'Nodes').glob('*.json')); v=[json.loads(f.read_text()) for f in (q/'Nodes').glob('*.json')]
    for f in (q/'Nodes').glob('*.json'):
        r=W.read(f); r['seen']-=100; W.write(f,r)
    with W.lock(job): assert farm.release(q)==[]   # clock error: the project lock still protects a running job
    assert farm.release(q)==[job.name] and W.read(job/'queue.json')['status']=='waiting'
    d=W.read(job/'work.json'); d['params'].update(steps='300',walkers='60'); W.write(job/'work.json',d)
    assert farm.worker(q,1,True)==job
    r=W.read(sorted((job/'Runs').glob('*/run.json'))[-1])
    assert [s['status'] for s in r['stages'].values()]==['reused','done'],r
    print('PASS lost job returned, finished stage reused, live job untouched')

def files(home):
    p=home/'r.json'; real=os.replace; n=[]
    def busy(a,b):
        n.append(1)
        if len(n)<4: raise PermissionError('in use')
        return real(a,b)
    with patch.object(W.os,'replace',busy): W.write(p,{'a':1})
    assert len(n)==4 and W.read(p)=={'a':1}
    x=home/'upd'
    with redirect_stdout(io.StringIO()):
        cli(['project','workspace',str(x),'--set','cif='+CIF,'--set','lh=0.10','--set','le=0.15','--nodes','diagnose'])
        cli(['project','workspace',str(x),'--set','lh=0.12'])
    d=W.load(x)
    assert d['params']['lh']=='0.12' and d['params']['le']=='0.15' and d['nodes']==['diagnose'] and 'cif' in d['inputs']
    print('PASS sharing violation retried, workspace updated from the command line')

def limits():
    with patch.dict(os.environ,{'MOBILIS_MD_THREADS':''}):
        assert [mdrun_threads(n,platform='win32') for n in (8,64,96)]==[8,64,64] and mdrun_threads(96,platform='linux')==96
    from mobility_tool import film, mdguard
    seen=[]
    with patch('mobility_tool.parallel_limits.sys.platform','win32'),patch.object(mdguard,'run_watched',lambda c,a,*r:seen.append(a) or 'done'),tempfile.TemporaryDirectory() as t:
        film.mdrun('gmx','x',96,[],'l.log',t,echo=lambda s:None)
    assert seen[0][seen[0].index('-nt')+1]=='64'
    from mobility_tool import i18n
    from mobility_tool.public_text import OTHER, caption
    old=i18n.LANG
    try:
        for lang in ('en','zh'):
            i18n.LANG=lang
            s=caption('ORCA IP-EOM-CCSD output (lowest root = vertical IP)','eom ip')
            assert 'IP-EOM-CCSD' in s and not OTHER.search(s)
    finally: i18n.LANG=old
    root=ROOT.parent
    if (root/'Tools').is_dir():
        for f in root.glob('*/*.bat'):
            s=f.read_text()
            if f.parent.name!='App' and 'mobility_tool' in s: assert 'select_runtime.cmd' in s and '\npython ' not in s,f
    print('PASS mdrun limit, help texts, batch files')

if __name__=='__main__':
    names=sys.argv[1:] or ['scale','outer','lost','files','limits']
    with tempfile.TemporaryDirectory() as tmp:
        for n in names:
            globals()[n](*([] if n=='limits' else [Path(tmp)]))
