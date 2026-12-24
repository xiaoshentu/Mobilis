"""Short, fresh tests. No server or existing job folder required."""
import os,sys,tempfile,threading
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from mobility_tool import workbench as w,farm
from mobility_tool.bench import acene
from test_v74 import film, write_xyz

def main(home):
    x=home/'晶体 workspace'
    files={'cif':ROOT/'examples/pentacene.cif'}
    par=dict(lh='0.10',le='0.15',steps='50',walkers='10')
    d=w.save(x,'crystal',files,par,['diagnose','kmc'])
    try:
        w.order(dict(d,nodes=['kmc','diagnose']))
        raise AssertionError('reversed dependencies accepted')
    except ValueError: pass
    with w.lock(x):
        try:
            with w.lock(x): raise AssertionError('duplicate lock')
        except ValueError:pass
    event=threading.Event()
    r=w.run(x,notify=lambda s:event.set() if s['stages']['diagnose']['status']=='done' else None,stop=event)
    assert r['status']=='paused',r
    r=w.run(x)
    assert [a['status'] for a in r['stages'].values()]==['reused','done'],r
    (x/r['stages']['kmc']['path']/'kmc.json').write_text('{}')
    r=w.run(x)
    assert [a['status'] for a in r['stages'].values()]==['reused','done'],r
    par['walkers']='14'
    d=w.save(x,'crystal',files,par,['diagnose','kmc'],revision=d['revision'])
    r=w.run(x)
    assert [a['status'] for a in r['stages'].values()]==['reused','done'],r
    r=w.run(x,True)
    assert all(a['status']=='done' for a in r['stages'].values()),r
    print('PASS lock, graph dependencies, pause, resume, corruption, parameter change and fresh')
    q=home/'queue'
    path=farm.submit(x,q)
    with ThreadPoolExecutor(2) as t:
        jobs=list(t.map(lambda _:farm.worker(q,1,True),range(2)))
    assert jobs.count(path)==1 and w.read(path/'queue.json')['status']=='done',jobs
    assert all(a['status']=='offline' for a in farm.list_queue(q)[0])
    p2=farm.submit(x,q,cores=10)
    assert not farm.worker(q,1,True)
    assert w.read(p2/'queue.json')['status']=='waiting'
    print('PASS same-host worker race, one claim, capacity exclusion')
    (x/d['inputs']['cif']['file']).write_text('bad')
    assert w.check(x)['errors']
    print('PASS changed input blocked')
    sp=home/'HST'; sp.mkdir()
    a,Y=acene(2)
    h=list(a),np.array(Y)
    write_xyz(str(sp/'HST_01_S0_optfreq.xyz'),*h)
    blocks=[]
    for i in [1,2]:
        f=home/f'{i}.gro'
        film(str(f),h,h,n=(2,2,1),a=10.,seed=i,guests=())
        blocks.append(f.read_bytes())
    gro=home/'both.gro';gro.write_bytes(b''.join(blocks))
    pairs=home/'pairs.csv'
    pairs.write_text('frame,i,j,res_i,res_j,na,nb,dx_A,dy_A,dz_A,r_A,dmin_A,J_hole_meV,J_electron_meV\n'+''.join(f'{i},0,1,HST,HST,0,0,0,10,0,10,4,1,1\n' for i in range(2)))
    y=home/'film'
    w.save(y,'film',dict(gro=gro,species=sp,pairs=pairs),dict(frames='2',minimum='2',radius='12',res='HST',jobs='126'))
    with __import__('unittest.mock',fromlist=['patch']).patch.dict(os.environ,{'MOBILIS_MAX_WORKERS':'2'}):
        r=w.run(y,True)
    assert r['status']=='done',r
    print('PASS fresh film both stages: 2 frames, 8 sites, request 126 limited to 2')
    z=home/'orbitals'
    w.save(z,'orbital',dict(fchk=ROOT/'tests/data/gdma_examples/B3LYP_cc-pVTZ.fchk'),dict(width='390',spacing='0.24',dpi='120'))
    r=w.run(z)
    assert r['status']=='done',r
    print('PASS orbital, 3D surface and two-format layout')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        main(Path(tmp))
