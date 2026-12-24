"""Archive, restore, recompute and check all three public recipes."""
from test_workbench import main, Path, tempfile, w, ROOT
from mobility_tool import vault as v

def test(home):
    main(home)
    x=home/'晶体 workspace'
    (x/w.load(x)['inputs']['cif']['file']).write_bytes((ROOT/'examples/pentacene.cif').read_bytes())
    db=home/'研究库.db'
    for name,src in [('Acene',x),('Film',home/'film'),('Amide',home/'orbitals')]:
        a=v.archive(db,src,name)
        print(name,a,flush=True)
        assert 'added' in a.values()
        assert 'added' not in v.archive(db,src,name).values()
    for job in (home/'queue'/'Jobs').iterdir():
        if w.read(job/'queue.json')['status']=='done':
            assert 'added' in v.archive(db,job,'Queued').values()
    print('PASS queue snapshot import')
    rows=v.search(db,'acene done','crystal','μ_avg',0)
    assert rows
    with v.connect(db) as c:
        old=v.get(c,rows[0][0])
        assert old['assessment']['metrics']['μ_avg'][0]>0
        assert any(v.diff(old,v.get(c,k)) for k,*_ in v.search(db,'acene'))
        film=v.get(c,v.search(db,'film')[0][0])
        assert film['assessment']['grade']=='review' and film['assessment']['metrics']['frames'][0]==2
        pair=v.get(c,v.search(db,'amide')[0][0])
        assert pair['assessment']['metrics']['Δε'][0]>0
    print('PASS historical revisions, idempotence, range filter, metrics, short film warning')
    x.rename(home/'moved')
    y=home/'restored'
    v.restore(db,rows[0][0],y)
    r=w.run(y)
    assert r['status']=='done' and all(k['status']=='done' for k in r['stages'].values()),r
    assert w.read(y/r['stages']['kmc']['path']/'kmc.json')['mu_avg']==old['assessment']['metrics']['μ_avg'][0]
    print('PASS isolated restore, same-seed fresh KMC mobility')
    rev=y/'History'/(r['revision']+'.json')
    d=w.read(rev)
    d['params']['seed']='999'
    w.write(rev,d)
    assert v.archive(db,y,'Acene')[r['id']].startswith('rejected')
    with v.connect(db) as c:
        c.execute('UPDATE chunks SET block=?',(b'bad',))
        try:
            v.get(c,rows[0][0])
            raise AssertionError('Damaged archive accepted')
        except ValueError: pass
    print('PASS history tamper and damaged archive blocked')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        test(Path(tmp))
