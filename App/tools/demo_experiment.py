"""Run the synthetic demonstration without disclosing experimental values to the freeze step."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mobility_tool.cli import main

base=Path(__file__).resolve().parents[1]/'mobility_tool'/'cases'/'experiment'
f=main(['exp-freeze',str(base/'registry.csv'),str(base/'predictions.csv'),'--model-id','synthetic-v1'])
d=main(['exp-db',str(base/'measurements.csv')])
main(['exp-validate',str(f/'frozen.json'),str(d/'mobility.sqlite')])
