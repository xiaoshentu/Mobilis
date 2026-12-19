"""Reproduce the sensitivity analysis with rounded Table S6 values only."""
import csv
import sys
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
from mobility_tool.route_audit import audit
with (root/'examples/route_s6.csv').open(encoding='utf-8-sig') as f:
    rows=list(csv.DictReader(f))
target,=[r for r in rows if r['name']=='C8-BTBT']
writer=csv.writer(sys.stdout)
writer.writerow(['C8_reference','n','model','factor','within3','rho'])
for ref in ('6.0','9.9','16.4',''):
    target.update(mu_exp=ref,exclude='' if ref else 'omitted')
    report=audit(rows)
    for k,m in report['metrics'].items():
        writer.writerow([ref or 'excluded',report['n'],k,m['factor'],m['within3'],m['rho']])
