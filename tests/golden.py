# -*- coding: utf-8 -*-
"""Reference-data (golden file) comparison for tests.

    from golden import check
    check("film_mlj2_rates", {"k": rates, "mu": mu}, rtol=1e-6)

The first run (or MOBILIS_UPDATE_GOLDEN=1) writes tests/data/golden/<name>.json; later runs compare every number
with |a − b| ≤ atol + rtol·|b| and raise AssertionError listing the first differences. Keys present only on one
side are reported too. Values: numbers, strings, lists / numpy arrays (any shape), nested dicts.
"""
import json
import os
from pathlib import Path

import numpy as np

DIR = Path(__file__).resolve().parent / "data" / "golden"


def _plain(x):
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return _plain(x.tolist())
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def _compare(a, b, rtol, atol, path, out):
    if len(out) >= 20:
        return
    if isinstance(b, dict):
        if not isinstance(a, dict):
            out.append(f"{path}: expected a mapping")
            return
        for k in sorted(set(a) | set(b)):
            if k not in a:
                out.append(f"{path}/{k}: missing")
            elif k not in b:
                out.append(f"{path}/{k}: not in the reference")
            else:
                _compare(a[k], b[k], rtol, atol, f"{path}/{k}", out)
    elif isinstance(b, list):
        if not isinstance(a, list) or len(a) != len(b):
            out.append(f"{path}: length {len(a) if isinstance(a, list) else '-'} ≠ {len(b)}")
            return
        for i, (x, y) in enumerate(zip(a, b)):
            _compare(x, y, rtol, atol, f"{path}[{i}]", out)
    elif isinstance(b, (int, float)) and not isinstance(b, bool) and isinstance(a, (int, float)):
        if not abs(a - b) <= atol + rtol * abs(b):
            out.append(f"{path}: {a!r} ≠ {b!r}")
    elif a != b:
        out.append(f"{path}: {a!r} ≠ {b!r}")


def check(name, data, rtol=1e-6, atol=1e-12):
    data = _plain(data)
    f = DIR / f"{name}.json"
    if os.environ.get("MOBILIS_UPDATE_GOLDEN") or not f.exists():
        DIR.mkdir(parents=True, exist_ok=True)
        f.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
        return True
    ref = json.loads(f.read_text(encoding="utf-8"))
    diffs = []
    _compare(data, ref, rtol, atol, name, diffs)
    if diffs:
        raise AssertionError("golden data differ (MOBILIS_UPDATE_GOLDEN=1 rewrites them):\n  " + "\n  ".join(diffs))
    return True
