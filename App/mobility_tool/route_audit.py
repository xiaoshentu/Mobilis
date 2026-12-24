"""Compare a window rule with a recorded Flag K override on paired observations."""
import argparse
import csv
import json
import math
from pathlib import Path
from scipy.stats import spearmanr
from .validate_uq import positive

def audit(records):
    """flag_k is the upstream diagnostic, never inferred from rounded inputs."""
    rows, exclusions, seen = [], [], set()
    for line, item in enumerate(records, 2):
        if None in item or None in item.values():
            raise ValueError(f'Wrong number of fields at line {line}')
        r = {k: v.strip() for k, v in item.items()}
        name = r['name']
        key = (name.casefold(), r['carrier'])
        if not name or key in seen or key[1] not in ('hole','electron'):
            raise ValueError(f'Check name and carrier on line {line}')
        seen.add(key)
        if r.get('exclude'):
            exclusions.append(dict(name=name, carrier=key[1], reason=r['exclude']))
            continue
        ratio = float(r['ratio'])
        if not math.isfinite(ratio) or ratio < 0 or r['flag_k'] not in ('0','1'):
            raise ValueError(f'Invalid ratio or flag on line {line}')
        h, t, exp = (positive(r[k], f'{k} on line {line}') for k in ('mu_hop','mu_tlt','mu_exp'))
        k = r['flag_k'] == '1'
        if k and ratio >= 0.6:
            raise ValueError(f'Flag K outside hopping range on line {line}')
        window = h if ratio < 0.6 else t if ratio >= 1.5 else math.sqrt(h)*math.sqrt(t)
        rows.append(dict(name=name, carrier=key[1], ratio=ratio, flag_k=k, mu_exp=exp,
                         mu_hop=h, mu_tlt=t, window=window, override=t if k else window))
    if not rows:
        raise ValueError('No eligible observations')
    summary = {}
    y = [r['mu_exp'] for r in rows]
    for model in ('mu_hop','mu_tlt','window','override'):
        x = [r[model] for r in rows]
        errors = [abs(math.log(a)-math.log(b)) for a,b in zip(x,y)]
        rho = float(spearmanr(x,y)[0]) if min(len(set(x)),len(set(y)))>1 else None
        summary[model] = dict(factor=math.exp(math.fsum(errors)/len(y)),
                              within3=sum(e<=math.log(3)+1e-14 for e in errors), rho=rho)
    return dict(n=len(y), metrics=summary, rows=rows, excluded=exclusions)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('csv',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.csv.resolve()==args.output.resolve():
        parser.error('Choose a separate output file')
    with args.csv.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        names=reader.fieldnames or []
        if len(set(names))!=len(names) or not set('name carrier ratio flag_k mu_hop mu_tlt mu_exp'.split())<=set(names):
            parser.error('Check columns: name,carrier,ratio,flag_k,mu_hop,mu_tlt,mu_exp[,exclude]')
        result=audit(reader)
    args.output.write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(result['metrics'],indent=2))

if __name__=='__main__':
    main()
