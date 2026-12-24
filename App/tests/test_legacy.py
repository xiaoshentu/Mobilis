"""Standalone historical import. Uses packaged excerpts and small synthetic data."""
import sys, tempfile, zipfile, shutil, math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from mobility_tool import legacy as l, vault as v, workbench as w

def test(home):
    src=home/'历史 计算'
    x=src/'Acene'
    x.mkdir(parents=True)
    db=home/'store.db'
    for file in ['adf2016_transfer_integrals.out','G2_A_S0_td_error.out','gdma_examples/B3LYP_cc-pVTZ.fchk']:
        shutil.copy2(ROOT/'tests/data'/file,x)
    normal=' Entering Gaussian System\n # B3LYP/6-31G\n ----\n SCF Done:  E(RB3LYP) = -123.4D+00 A.U. after 2 cycles\n Normal termination of Gaussian 16\n'
    (x/'ok.log').write_text(normal)
    (x/'unfinished.log').write_text(normal+' Entering Link 1 = g16\n')
    (x/'dup.csv').write_text('frame,mol,res,E_cation_eV\n0,1,M,1\n0,1,M,2\n')
    (x/'samples.csv').write_text('frame,mol,res,E_cation_eV\n0,1,M,1\n1,1,M,2\n')
    (x/'pairs.csv').write_text('frame,i,j,J_hole_meV\n0,1,2,12\n')
    (x/'unsupported.json').write_text('{}')
    (x/'invalid.json').write_text('{')
    w.write(x/'lambda.json',dict(outer=dict(hole=dict(n_pairs=5,frames=2,median_eV=.013))))
    original=w.inventory(src)
    rows=l.scan(src)
    byname={Path(r['file']).name:r for r in rows}
    assert len(rows)==11 and not db.exists()
    assert len([a for a in rows if 'error' in a])==3,rows
    assert byname['ok.log']['metrics']['SCF']==[-123.4,'Hartree']
    assert byname['unfinished.log']['status']=='unknown' and not byname['unfinished.log']['metrics']
    assert byname['G2_A_S0_td_error.out']['status']=='failed'
    assert byname['B3LYP_cc-pVTZ.fchk']['metrics']['Δε_alpha'][0]>0
    assert math.isclose(byname['adf2016_transfer_integrals.out']['metrics']['V_electron'][0],-77.52)
    assert byname['samples.csv']['metrics']['frames'][0]==2
    print('PASS content detection, final Gaussian step, signed ADF V, FCHK, tables and JSON')
    assert list(l.ingest(db,src,rows).values())==['added']*8
    assert set(l.ingest(db,src,rows).values())=={'existing'}
    assert w.inventory(src)==original
    assert len(v.search(db,'ok.log'))==1
    assert len(v.search(db,'Acene','gaussian'))==3
    assert len(v.search(db,'','lambda','λ_out_median_hole',0,.02))==1
    uid=v.search(db,'','gaussian','SCF')[0][0]
    l.export(db,uid,home/'out')
    assert (home/'out/result.log').read_bytes()==(x/'ok.log').read_bytes()
    (x/'ok.log').write_text(normal+' Error termination\n')
    assert l.ingest(db,src,[byname['ok.log']])['Acene/ok.log'].startswith('rejected')
    assert len(v.search(db))==8
    print('PASS read-only scan, replay-safe import, changed file blocked, exact export')
    z=home/'examples.zip'
    with zipfile.ZipFile(z,'w') as f:
        f.writestr('../escape.log',normal)
        f.writestr('B/完整.log',normal)
    items=l.scan(z)
    assert 'error' in items[0]
    assert l.ingest(db,z,items)=={'B/完整.log':'added'}
    assert not (home/'escape.log').exists()
    with v.connect(db) as c:
        assert v.get(c,v.search(db,'','adf')[0][0])['assessment']['grade']=='review'
    print('PASS ZIP isolation, Unicode paths and independent evidence grade')
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:test(Path(tmp))
