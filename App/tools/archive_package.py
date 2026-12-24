"""Create a new portable package from release files and validated run directories."""
import datetime
import json
import sys
import zipfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'mobility_tool'))
from result_archive import digest,home


def files():
    expected=json.loads((ROOT/'tools/release_checksums.json').read_text(encoding='utf8'))
    listing=json.loads((ROOT/'tools/release_files.json').read_text(encoding='utf8'))
    if set(listing)!=set(expected)|{'App/tools/release_checksums.json'}:
        raise ValueError('Release manifest mismatch')
    for name in json.loads((ROOT/'tools/release_files.json').read_text(encoding='utf8')):
        if Path(name).is_absolute() or ('/' not in name and name!='Mobilis.bat') or (
                '/' in name and name.split('/')[0] not in {'App','Manuals','Examples','Tools','Check'}):
            raise ValueError(name)
        p=ROOT.parent/name
        if not p.resolve().is_relative_to(ROOT.parent) or p.is_symlink():
            raise ValueError(name)
        if '..' in p.parts or name.startswith(('Review_', 'Test_Results/')):
            raise ValueError(name)
        if name!='App/tools/release_checksums.json' and digest(p)!=expected[name]:
            raise ValueError('Release file changed: '+name)
        yield p,name


def results(folder):
    base=folder.resolve()
    for m in ([base/'manifest.json'] if (base/'manifest.json').is_file() else sorted(base.glob('*/manifest.json'))):
        if not m.resolve().is_relative_to(base) or m.is_symlink():
            raise ValueError(m)
        data=json.loads(m.read_text(encoding='utf8'))
        if data['status']=='incomplete':
            print('Unfinished run skipped:',m.parent.name)
            continue
        for name,sha in data['sha256'].items():
            f=m.parent/name
            if f.name!=name or f.is_symlink() or digest(f)!=sha:
                raise ValueError(f'Archive integrity check failed: {f}')
            yield f,'Test_Results/'+m.parent.name+'/'+name
        yield m,'Test_Results/'+m.parent.name+'/manifest.json'


def main():
    import argparse
    parser=argparse.ArgumentParser()
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--public',action='store_true')
    group.add_argument('--results',type=Path)
    args=parser.parse_args()
    if args.public:
        sys.path.insert(0,str(ROOT))
        from tools.check_release import check
        check()
    label='Public' if args.public else 'Local_Results'
    stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')
    version=json.loads((ROOT/'.zenodo.json').read_text(encoding='utf8'))['version']
    dest=ROOT.parent.parent/('Mobilis_'+version+'_'+label+'_'+stamp+'.zip')
    tmp=dest.with_suffix('.part')
    try:
        with zipfile.ZipFile(tmp,'x',zipfile.ZIP_DEFLATED) as z:
            for path,name in (files() if args.public else results(args.results)):
                z.write(path,('Mobilis/' if args.public else '')+name)
            if not z.namelist():
                raise ValueError('No finished records selected')
        with zipfile.ZipFile(tmp) as z:
            if z.testzip():
                raise ValueError('ZIP verification failed')
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(dest)


if __name__=='__main__':
    main()
