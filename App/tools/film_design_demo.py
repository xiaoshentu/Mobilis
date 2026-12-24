"""Synthetic periodic grids with independent disorder fields for regression only."""
from pathlib import Path
import sys,csv,shutil
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool.sitedisorder import write_sites_csv
from mobility_tool.filmconf import write_levels_csv
from mobility_tool.filmcoupling import write_pairs_csv


def make(folder,shapes=((6,6),(8,8),(10,10)),replicas=3):
    folder.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(root/'examples/benzene.xyz',folder/'geometry.xyz')
    with (folder/'manifest.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('material replicate point multipole levels pairs T lambda_int lambda_q lambda_out hw J_scale model conf_model structure'.split())
        for nx,ny in shapes:
            for rep in range(replicas):
                n=nx*ny
                rng=np.random.default_rng([n,rep])
                a,c,levels,pairs=[],[],[],[]
                e,s,z=rng.normal(0,.015,(3,n))
                for frame in range(3):
                    for i in range(n):
                        x,y=divmod(i,ny)
                        base=dict(frame=frame,mol=i,res='SYN',x=x*7.,y=y*7.,z=0.)
                        eps=e[i]+rng.normal(0,.003)
                        a.append(dict(**base,cation=eps))
                        c.append(dict(**base,cation=eps+z[i]))
                        levels.append(dict(**base,eH=-5.,eL=-2.,dE_cation=s[i]))
                        for dx,dy in [(1,0),(0,1)]:
                            j=(x+dx)%nx*ny+(y+dy)%ny
                            img=((x+dx)//nx,(y+dy)//ny,0)
                            pairs.append(dict(frame=frame,i=i,j=j,res_i='SYN',res_j='SYN',
                                dx=dx*7.,dy=dy*7.,dz=0.,r=7.,d_min=3.,J_hole=.01*rng.uniform(.7,1.3),
                                J_electron=0.,key=(i,j,*img),image=img))
                names=[f'{n}_{rep}_{k}.csv' for k in ['a','c','levels','pairs']]
                write_sites_csv(folder/names[0],a,['cation'])
                write_sites_csv(folder/names[1],c,['cation'])
                write_levels_csv(folder/names[2],levels)
                write_pairs_csv(folder/names[3],pairs)
                w.writerow(['SYNTHETIC',rep,*names,300,.15,.05,.03,.18,1.,'mlj','gauss','geometry.xyz'])
    return folder/'manifest.csv'


if __name__=='__main__':
    import tempfile
    from mobility_tool.design_report import run
    with tempfile.TemporaryDirectory() as tmp:
        src=make(Path(tmp),((20,20),(40,40),(40,80))) if '--large' in sys.argv else make(Path(tmp))
        path,r=run(src,Path('design_results'))
        print(path,r['sizes'])
        if r['errors']:
            raise ValueError(r['errors'])
