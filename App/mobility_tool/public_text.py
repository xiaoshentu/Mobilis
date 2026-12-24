"""Public documentation profile. Internal file formats and job adapters stay compatible.

Programs that Mobilis starts or reads directly (Gaussian, ADF, ORCA, GROMACS, Python) and the Molden file
format are named in the interface and the
manuals; every other program name is replaced or left out."""
import re

HIDDEN = set()        # commands left out of the interface and the public reference
OTHER = re.compile(r'(?<![a-z0-9])(?:xtb|sobtop|gdma\d*|pysoc|lammps|openmm|gaussview|pymol|vmd|vesta|avogadro|amber\w*|antechamber|charmm\w*|packmol|multiwfn|mopac|chem3d|molclus|schr[oö]dinger software|votca|momap|nwchem|q-?chem|pyscf|vasp|gamess|molpro|cp2k|turbomole|dalton|openbabel|open babel|rdkit|dftb\+?|crest|shermo|soberep|materials studio|moltemplate|pymatgen|cclib|mdanalysis|plams|ams\d*|scm(?:license|_tmpdir)?|jmol|mercury|gaussrate|gview|obabel|ovito|gentop|acpype|tinker|chimerax|gfortran|fftw|openblas|lapack|numpy|scipy|numba|matplotlib|networkx|scikit-image|skimage|tkinter|nuitka|pythonpath|pip\d*|conda|anaconda|pypi|github|powershell|jupyter|excel|libreoffice|notepad\+\+|docker|pyinstaller)(?![a-z0-9])',re.I)


def neutral(s):
    if not isinstance(s,str):
        return s
    for a,b in [('ams: AMS2020+; classic: ADF2019-','ADF 2020+; classic: ADF2019-'),
                ('ADF / AMS','ADF'),('ADF/AMS','ADF'),('ADF (AMS)','ADF'),
                ('GDMA punch','multipole punch')]:
        s=s.replace(a,b)
    return s


def caption(s, fallback=''):
    """Neutral text. A help text that names another program keeps its content; only the name is replaced."""
    text=neutral(s)
    if not text or not OTHER.search(text):
        return text
    if not fallback:
        return fallback
    from . import i18n
    zh=i18n.LANG=='zh'
    if zh:
        text=neutral(i18n.tr_cli_zh(s))
    word='外部程序' if zh else 'external program'
    text=OTHER.sub(word,text)
    text=re.sub(word+r'(?:\s*(?:/|,|、|，|or|或|and|和)\s*'+word+')+',word,text)
    return re.sub(r'(?<=[\u4e00-\u9fff]) (?=外部程序)|(?<=外部程序) (?=[\u4e00-\u9fff])','',text) if zh else text


def form(name,p,description):
    """Modify the GUI copy of the parser only. Keep advanced CLI inputs intact."""
    import argparse
    for a in p._actions:
        if a.help==argparse.SUPPRESS:
            continue
        if any(OTHER.search(f) for f in a.option_strings) and not a.required:
            a.help=argparse.SUPPRESS
            continue
        if a.dest in ('style','adf_style') and a.default=='ams':
            a.choices=['ADF 2020+', 'classic']
            a.default='ADF 2020+'
        if a.choices and isinstance(a.choices,(list,tuple)) and any(OTHER.search(str(k)) for k in a.choices):
            keep=[k for k in a.choices if not OTHER.search(str(k))]
            if keep and a.default in keep:
                a.choices=keep
        a.help=caption(a.help,a.dest.replace('_',' '))
    p.description=caption(p.description)
    return p,caption(description)
