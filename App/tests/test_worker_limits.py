"""Regression for a many-core command line. No input cache or external jobs."""
import json
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from test_v74 import cli, film, write_xyz
from mobility_tool.bench import acene
from mobility_tool.parallel_limits import worker_count
from mobility_tool import sitedisorder as sd

def main():
    with patch.dict(os.environ, {"MOBILIS_MAX_WORKERS": ""}):
        for n in (1, 32, 60, 61, 62, 96, 126, 128):
            assert worker_count(n, 5000, platform="win32") == min(61,n)
            assert worker_count(n, 5000, platform="linux") == n
        assert worker_count(126, 2, platform="win32")==2
        with patch.object(sd, "worker_count", side_effect=lambda n:worker_count(n,platform="win32")), \
             patch("concurrent.futures.ProcessPoolExecutor") as pool:
            with sd._pool(126):
                assert os.environ['OPENBLAS_NUM_THREADS']=='1'
            assert pool.call_args.kwargs['max_workers']==61
        print('PASS simulated Windows worker boundary, 126 -> 61, other platforms unchanged')
    with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {"MOBILIS_MAX_WORKERS":"2"}):
        d=Path(tmp)
        sym,Y=acene(2)
        h=list(sym),np.asarray(Y,float)
        write_xyz(str(d/'host.xyz'),*h)
        frames=[]
        for seed in range(20):
            f=d/f'{seed}.gro'
            film(str(f),h,h,n=(5,5,10),a=8.,seed=seed,guests=())
            frames.append(f.read_bytes())
        (d/'all.gro').write_bytes(b''.join(frames))
        for n in [126,1]:
            txt=cli('site-disorder','--gro',str(d/'all.gro'),'--species','HST='+str(d/'host.xyz'),
                    '--frames','20','--states','cation','--z-period','box','--jobs',str(n),'--mode','static',
                    '--radius','10','--quiet','--out',str(d/str(n)))
            data=json.loads((d/f'{n}.json').read_text(encoding='utf8'))
            assert data['workers']==dict(requested=n,effective=min(2,n))
            if n==126:
                assert 'requested=126, effective=2, sites=5000' in txt,txt[:500]
            assert len((d/f'{n}_sites.csv').read_bytes().splitlines())==5001
        assert (d/'1_sites.csv').read_bytes()==(d/'126_sites.csv').read_bytes()
        print('PASS fresh static 20 x 250: jobs 126 with cap 2 and serial, identical 5000 site rows')
if __name__=='__main__':
    main()
