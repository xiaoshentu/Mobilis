"""Synthetic three-film regression. Run from the Mobilis root."""
import csv
import json
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from mobility_tool.cli import build_parser


def fixture(folder,seed):
    folder.mkdir(parents=True, exist_ok=True)
    rng=np.random.default_rng(seed)
    atoms=list(np.ndindex((4,4,3)))
    levels=rng.normal(0,.012,len(atoms))
    with (folder/'sites.csv').open('w',newline='') as s, (folder/'pairs.csv').open('w',newline='') as p:
        sw,pw=csv.writer(s),csv.writer(p)
        sw.writerow('frame res mol x_A y_A z_A E_cation_eV E_anion_eV'.split())
        pw.writerow('frame i j res_i res_j na nb nc dx_A dy_A dz_A r_A dmin_A J_hole_meV J_electron_meV'.split())
        for f in range(20):
            for i,(x,y,z) in enumerate(atoms):
                e=levels[i]+rng.normal(0,.021)
                sw.writerow([f,'SYN',i,10*x,10*y,10*z,e,-e])
                for dx,dy,dz in [(1,0,0),(0,1,0),(0,0,1)]:
                    if z+dz>=3:
                        continue
                    j=atoms.index(((x+dx)%4,(y+dy)%4,z+dz))
                    pw.writerow([f,i,j,'SYN','SYN',(x+dx)//4,(y+dy)//4,0,dx*10,dy*10,dz*10,10,3.5,10,8])


def demo(root):
    parser=build_parser()
    def run(*args):
        a=parser.parse_args(list(map(str,args)))
        a.func(a)
    plan=dict(dirs=['seed_01','seed_02','seed_03'],seeds=[31,32,33],kind='synthetic')
    for folder,seed in zip(plan['dirs'],plan['seeds']):
        d=root/folder
        fixture(d,seed)
        paths=['--sites',d/'sites.csv','--pairs',d/'pairs.csv']
        if seed==31:
            run('film-outer',*paths,'--geometry','qm','--out',d/'check')
        run('film-network',*paths,'--lam','.16','--rate','marcus','--outer-auto','--sizes','1,2',
            '--fields','100000','200000','--seeds','3','--seed',seed,'--no-ablation','--out',d/'film_network')
    (root/'seeds.json').write_text(json.dumps(plan))
    run('film-uq','--network',root/'seed_01/film_network.json','--sigma-delta','5','--out',root/'first')
    run('film-ensemble','--plan',root/'seeds.json','--out',root/'synthetic')


if __name__=='__main__':
    demo(Path(sys.argv[1]) if len(sys.argv)>1 else Path('demo_reliability'))
