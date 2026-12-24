"""Run embedded scene and fallback checks without opening desktop windows."""
import sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool import scene3d as S

def check(im):
    a=np.array(im)
    assert a.shape==(300,480,3) and np.sum(a.min(2)<150)>400

def main():
    try:
        renderer=S.Renderer()
        print(renderer.label)
    except Exception as e:
        print('GL unavailable',e)
        renderer=None
    for key in ['network','orbitals']:
        data=S.example(key)
        portable=S.load(root.parent/'Examples'/'Studio3D'/(key+'.html'))
        assert portable['x']==data['x']
        if key=='network':
            assert len(data['network']['events'])==80
            layers=['structure','network']
        else:
            layers=[x['name'] for x in data['meshes']]
            assert 'HOMO' in layers and 'LUMO' in layers
        for layer in layers:
            scene=S.geometry(data,layer,5)
            check(S.software(scene,S.rotation(12,27),(480,300),1.1))
            if renderer:
                for turn in [0,84,182]:
                    check(renderer.render(scene,S.rotation(turn,25),(480,300),1.1))
        print('PASS',key,layers)
    if renderer:renderer.close()
if __name__=='__main__':main()
