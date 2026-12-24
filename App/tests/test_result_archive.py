import os
from pathlib import Path
import sys
import tempfile
import json
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool.result_archive import archive,Run,digest


def test_archive():
    with tempfile.TemporaryDirectory() as folder,patch.dict(os.environ,MOBILIS_RESULTS=folder):
        src=Path(folder)/'results.csv'
        src.write_bytes(b'alpha')
        a=archive('audit',folder,['results.csv'],[])
        src.write_bytes(b'beta')
        b=archive('audit',folder,['results.csv'],['failure'])
        assert a!=b and (a/src.name).read_bytes()==b'alpha'
        for d,state in [(a,'complete'),(b,'partial'),(Run('test').path,'incomplete')]:
            m=json.loads((d/'manifest.json').read_text(encoding='utf8'))
            assert m['status']==state
            if state!='incomplete':
                assert digest(d/src.name)==m['sha256'][src.name]
    print('PASS: independent folders, status and SHA-256')


if __name__=='__main__':
    test_archive()
