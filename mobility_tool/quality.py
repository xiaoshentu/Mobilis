"""Scientific checks for Mobilis input and output records. No solver is called by preflight."""
from datetime import datetime, timezone
from hashlib import sha256
from html import escape
import json
import math
from pathlib import Path
import platform

import numpy as np
import scipy

from . import __version__
from .diagnose import BAND
from .filmkmc import N_EFF_MIN
from .mobility import KB_EV, pathway_count

# Review triggers, not confidence bounds or universal validity limits.
REL_SE = .20
CODES = {
    "MULTI": "Several directions contribute. Verify secondary couplings and compare hopping with TLT.",
    "FORMAT": "Unsupported or incomplete record. Check the file type and required fields.",
    "INPUT": "Invalid parameter. Check the value, units and numeric range.",
    "ZERO": "No active coupling. Check the energy units and selected orbitals.",
    "RANK": "Path vectors span fewer directions than requested. Check the dimension and neighbours.",
    "CROSS": "Transport crossover. Compare hopping and TLT and verify dominant couplings.",
    "STRONG": "Strong coupling. Check dynamic disorder and compare TLT before using hopping results.",
    "THERMAL": "J exceeds twice the thermal energy. Check the localization assumption.",
    "RESULT": "Nonfinite or unphysical result. Inspect the source calculation before use.",
    "TENSOR": "Mobility tensor failed symmetry or positivity checks. Inspect units and paths.",
    "NETWORK": "Disconnected network or dropped pairs. Review cutoffs and the largest connected component.",
    "PROB": "Weighted path probabilities do not sum to one. Verify multiplicities and rates.",
    "GRAPH": "Incomplete crystal graph. Recompute all reference molecules and check the cutoff.",
    "STOP": "Simulation incomplete. Inspect the event limit and site energy distribution.",
    "DRIFT": "Negative field mobility estimate. Check field direction and repeat with more trajectories.",
    "NOERR": "No sampling error estimate. Repeat with independent seeds.",
    "NOISY": "Large relative standard error. Increase walkers and repeat with independent seeds.",
    "SITES": "Few effectively occupied sites. Compare larger cells and the extrapolation range.",
    "MSD": "The last MSD drops to zero. Inspect the sampling endpoint and repeat the run.",
    "DISAGREE": "The zero-field estimate differs from the network solution by over three reported standard errors.",
    "FAILED": "Failed quantum chemistry step. Check optimization and termination before reuse.",
    "WARN": "Review warnings from the original calculation.",
    "YIELD": "Quantum yield outside [0,1]. Check rate signs, loss channels and units.",
    "BALANCE": "Emission components do not sum to the total yield. Check normalization.",
    "LIFETIME": "Nonfinite or nonpositive lifetime. Check for a non-decaying state.",
    "LIMIT": "Checks cover supplied data only. They do not validate experimental accuracy.",
}


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, Path):
        return str(x)
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.generic):
        return clean(x.item())
    if isinstance(x, float) and not math.isfinite(x):
        return str(x)
    return x


def fingerprint(path):
    p = Path(path)
    h = sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return {"file": p.name, "sha256": h.hexdigest()}


def number(x):
    if isinstance(x, (bool, np.bool_)) or not isinstance(x, (int, float, np.number)):
        raise ValueError
    v = float(x)
    if not math.isfinite(v):
        raise ValueError
    return v


def valid_negative(x):
    try:
        return number(x) < 0
    except (TypeError, ValueError, OverflowError):
        return False


def valid(x, positive=False):
    try:
        return number(x) > 0 if positive else number(x) >= 0
    except (TypeError, ValueError, OverflowError):
        return False


class Report:
    def __init__(self, kind, parameters=None, files=()):
        self.data = dict(schema="mobilis.qc/1", kind=kind, version=__version__,
                         utc=datetime.now(timezone.utc).isoformat(), python=platform.python_version(),
                         numpy=np.__version__, scipy=scipy.__version__, inputs=[fingerprint(p) for p in files],
                         parameters=clean(parameters or {}), metrics={}, findings=[], status="pass",
                         thresholds=dict(crossover=list(BAND), relative_SE=REL_SE, effective_sites=N_EFF_MIN, J_over_kBT=2, deviation_SE=3, PLQY_balance=1e-6),
                         scope=CODES["LIMIT"])

    def add(self, code, field, value, error=False):
        level = "error" if error else "review"
        self.data["findings"].append(dict(level=level, code=code, field=field, value=clean(value),
                                          action=CODES[code]))
        if error or self.data["status"] == "pass":
            self.data["status"] = level

    def metric(self, key, value):
        self.data["metrics"][key] = clean(value)

    def regime(self, key, ratio, jt=None):
        self.metric(key + ".2J/lambda", ratio)
        source = key.split("/")[0] if "/" in key else "config"
        if source != key and self.data["metrics"].get(source+".2J/lambda") == ratio:
            return
        if ratio >= BAND[0]:
            self.add("STRONG" if ratio >= BAND[1] else "CROSS", key + ".2J/lambda", ratio)
        if jt is not None:
            self.metric(key + ".J/kBT", jt)
            if jt > 2 and ratio < BAND[0]:
                self.add("THERMAL", key + ".J/kBT", jt)

    def tensor(self, key, value):
        try:
            a = np.asarray(value, float)
            if a.shape != (3, 3) or not np.isfinite(a).all():
                raise ValueError
            tol = 1e-10 * max(1e-15, abs(a).max())
            if abs(a-a.T).max() > tol or np.linalg.eigvalsh(a).min() < -tol:
                raise ValueError
            self.metric(key + ".principal", np.linalg.eigvalsh(a)[::-1])
        except (ValueError, TypeError, np.linalg.LinAlgError):
            self.add("TENSOR", key, value, True)

    def config(self, d, key="config"):
        lam, dim = d.get("lambda_eV"), d.get("dimension", 3)
        temps = d.get("temperatures", [d.get("temperature", 298.15)])
        rate = d.get("rate", "marcus")
        for name, v, ok in (
                ("lambda_eV", lam, valid(lam, True)),
                ("dimension", dim, valid(dim) and dim in (1, 2, 3)),
                ("temperature_K", temps, isinstance(temps, list) and temps and all(valid(t, True) for t in temps)),
                ("rate", rate, rate in ("marcus", "marcus-lz"))):
            if not ok:
                self.add("INPUT", key+"."+name, v, True)
        if rate == "marcus-lz" and not valid(d.get("omega_eff_cm"), True):
            self.add("INPUT", key+".omega_eff_cm", d.get("omega_eff_cm"), True)
        try:
            number(d.get("deltaG_eV", 0))
        except (ValueError, TypeError, OverflowError):
            self.add("INPUT", key+".deltaG_eV", d.get("deltaG_eV"), True)
        paths = d.get("pathways")
        if not isinstance(paths, list) or not paths:
            self.add("INPUT", key+".pathways", paths, True)
            return
        couplings, vec = [], []
        for i, p in enumerate(paths):
            loc = f"{key}.pathways[{i}]"
            if not isinstance(p, dict):
                self.add("INPUT", loc, p, True)
                continue
            try:
                pathway_count(p.get("count", 1))
            except ValueError:
                self.add("INPUT", loc+".count", p.get("count"), True)
            try:
                if ("J_meV" in p) == ("J_eV" in p):
                    raise ValueError
                j = abs(number(p["J_meV"])/1000 if "J_meV" in p else number(p["J_eV"]))
                couplings.append(j)
            except (ValueError, TypeError, OverflowError):
                self.add("INPUT", loc+".J_meV/J_eV", p.get("J_meV", p.get("J_eV")), True)
                continue
            if "vector" in p:
                try:
                    v = np.array([number(x) for x in p["vector"]])
                    if v.shape != (3,) or not valid(np.linalg.norm(v), True):
                        raise ValueError
                    if j:
                        vec.append(v)
                except (TypeError, ValueError, OverflowError):
                    self.add("INPUT", loc+".vector", p["vector"], True)
            elif not valid(p.get("r"), True):
                self.add("INPUT", loc+".r", p.get("r"), True)
        if not couplings:
            return
        j = max(couplings)
        self.metric(key+".J_max_meV", j*1000)
        if not j:
            self.add("ZERO", key, j)
        if vec and all(isinstance(p, dict) and "vector" in p for p in paths):
            rank = int(np.linalg.matrix_rank(vec))
            self.metric(key+".rank", rank)
            if valid(dim) and rank < dim:
                self.add("RANK", key+".rank", rank)
        if valid(lam, True) and isinstance(temps, list) and temps and all(valid(t, True) for t in temps):
            thermal = KB_EV*min(temps)
            if thermal == 0 or not math.isfinite(2*j/lam) or not math.isfinite(j/thermal):
                self.add("INPUT", key, [lam, min(temps), j], True)
            else:
                self.regime(key, 2*j/lam, j/thermal)

    def sample(self, key, d, mu, err, exact=None, drift=False):
        if d.get("unfinished") or d.get("completed") is False:
            self.add("STOP", key, d.get("unfinished"), True)
        if drift and valid_negative(mu):
            self.add("DRIFT", key, mu)
        if err is not None and not valid(err):
            self.add("RESULT", key+".SE", err, True)
        elif not valid(mu) and not (drift and valid_negative(mu)):
            self.add("RESULT", key, mu, True)
        else:
            self.metric(key+".mu", mu)
            if not valid(err, True) or not mu:
                self.add("NOERR", key, err)
            else:
                self.metric(key+".relative_SE", err/abs(mu))
                if err/abs(mu) > REL_SE:
                    self.add("NOISY", key, err/abs(mu))
                if valid(exact) and abs(exact-mu) > 3*err:
                    self.add("DISAGREE", key, [mu, err, exact])
        if "msd_A2" in d:
            a = np.asarray(d["msd_A2"], float)
            times = d.get("msd_t", d.get("msd_t_s"))
            if times is not None:
                t = np.asarray(times, float)
                if not a.ndim or t.shape != (len(a),) or not np.isfinite(t).all() or np.any(t < 0) or np.any(np.diff(t) <= 0):
                    self.add("RESULT", key+".msd_t", times, True)
            if a.ndim not in (1, 2) or not a.size or not np.isfinite(a).all() or np.any(a < 0):
                self.add("RESULT", key+".msd_A2", "MSD", True)
            elif len(a) > 1 and not a[-1].any() and a[-2].any():
                self.add("MSD", key, a[-2:], True)

    def result(self, d, key):
        if not isinstance(d, dict):
            raise ValueError
        if d.get("warnings"):
            self.add("WARN", key, d["warnings"])
        if "mobility_cm2_Vs" in d:
            for field in ("temperature_K", "lambda_eV"):
                if field in d and not valid(d[field], True):
                    self.add("RESULT", key+"."+field, d[field], True)
            v = d["mobility_cm2_Vs"]
            self.metric(key+".mu", v)
            if not valid(v):
                self.add("RESULT", key, v, True)
            if "mobility_tensor_cm2_Vs" in d:
                self.tensor(key+".tensor", d["mobility_tensor_cm2_Vs"])
            paths = d.get("pathways", [])
            if paths and all("P" in p and "count" in p for p in paths):
                total = math.fsum(number(p["P"])*pathway_count(p["count"]) for p in paths)
                self.metric(key+".sum_count_P", total)
                if (v and abs(total-1) > 1e-8) or any(not 0 <= p["P"] <= 1 for p in paths):
                    self.add("PROB", key, total, True)
            for i, path in enumerate(paths):
                if "k_s-1" in path and not valid(path["k_s-1"]):
                    self.add("RESULT", f"{key}.pathways[{i}].k_s-1", path["k_s-1"], True)
            ratios = [number(p["two_J_over_lambda"]) for p in d.get("pathways", []) if "two_J_over_lambda" in p]
            if ratios and min(ratios) < 0:
                self.add("RESULT", key+".2J/lambda", min(ratios), True)
            if ratios:
                self.regime(key, max(ratios))
            if v == 0:
                self.add("ZERO", key, v)
        elif "mu_avg" in d:
            for name in ("hops", "target_hops", "n_sites", "estimator"):
                if name in d:
                    self.metric(key+"."+name, d[name])
            self.sample(key, d, d["mu_avg"], d.get("mu_avg_err"))
            if "mu_tensor_cm2_Vs" in d:
                self.tensor(key+".tensor", d["mu_tensor_cm2_Vs"])
            if "mu_field_cm2_Vs" in d:
                self.sample(key+".field", {}, d["mu_field_cm2_Vs"], d.get("mu_field_err"), drift=True)
            if d.get("unmatched_dimers") or d.get("missing_groups"):
                self.add("GRAPH", key, [d.get("unmatched_dimers"), d.get("missing_groups")], True)
        elif "mu_inplane" in d:
            if not valid(d["mu_inplane"]):
                self.add("RESULT", key, d["mu_inplane"], True)
            self.metric(key+".mu_inplane", d["mu_inplane"])
            n = d.get("n_eff_sites")
            self.metric(key+".n_eff_sites", n)
            for name in ("components", "occupation_largest_cluster", "dropped_pairs"):
                if name in d:
                    self.metric(key+"."+name, d[name])
            if d.get("components", 1) > 1 or d.get("dropped_pairs"):
                self.add("NETWORK", key, [d.get("components"), d.get("dropped_pairs")])
            if not valid(n, True) or n < N_EFF_MIN:
                self.add("SITES", key+".n_eff_sites", n)
            if "mu_tensor_cm2_Vs" in d:
                self.tensor(key+".tensor", d["mu_tensor_cm2_Vs"])
            for i, r in enumerate(d.get("kmc", [])):
                field = r.get("field_V_cm", 0)
                self.sample(f"{key}.kmc[{i}]", r, r.get("mu_field" if field else "mu_inplane"),
                            r.get("mu_err"), None if field else d["mu_inplane"], drift=bool(field))
        elif "two_J_over_lambda" in d:
            ratio = number(d["two_J_over_lambda"])
            if ratio < 0:
                self.add("RESULT", key, ratio, True)
            self.regime(key, ratio)
            net = d.get("collective", {})
            if net:
                self.metric(key+".network", net["status"])
                if net["status"] == "invalid_graph":
                    self.add("GRAPH", key, net.get("reason"))
                elif net["status"] == "check_network":
                    self.add("MULTI", key, net["representative_site"])
                elif net.get("flag_k"):
                    self.add("THERMAL", key, net["peak_meV"])
                for s in net.get("sites", []):
                    self.metric(key+f".site{s['site']}.J_rss_meV",s["J_rss_meV"])
            for name in ("regime", "sigma_rel", "uq"):
                if name in d:
                    self.metric(key+"."+name, d[name])
        elif "PLQY_total" in d:
            y = number(d["PLQY_total"])
            self.metric(key+".PLQY", y)
            if not 0 <= y <= 1+1e-9:
                self.add("YIELD", key, y, True)
            parts = [number(d[k]) for k in ("PLQY_prompt", "PLQY_delayed", "PLQY_phos") if k in d]
            if any(x < 0 or x > 1+1e-9 for x in parts):
                self.add("YIELD", key, parts, True)
            if len(parts) == 3 and abs(sum(parts)-y) > 1e-6:
                self.add("BALANCE", key, sum(parts)-y)
            for k, v in d.items():
                if k.startswith("tau_") and not valid(v, True):
                    self.add("LIFETIME", key+"."+k, v)
                if k.startswith("k_") and isinstance(v, (float, int)) and not valid(v):
                    self.add("RESULT", key+"."+k, v, True)
            if "multistate" in d:
                self.result(d["multistate"], key+".multistate")
        elif "energies_Ha" in d:
            if d.get("invalid_steps") or not d.get("results"):
                self.add("FAILED", key, d.get("invalid_steps"), True)
            for car, r in d.get("results", {}).items():
                self.metric(key+"."+car+".lambda_eV", r.get("lambda_eV"))
                if not valid(r.get("lambda_eV"), True):
                    self.add("RESULT", key+"."+car, r.get("lambda_eV"), True)
                for x in ("lambda1_eV", "lambda2_eV"):
                    if x in r and not valid(r[x]):
                        self.add("WARN", key+"."+car+"."+x, r[x])
        elif "pathways" in d:
            self.config(d, key)
        else:
            raise ValueError

    def inspect(self, obj):
        try:
            if isinstance(obj, dict) and "carriers" in obj:
                rows = [(f"{k}[{i}]", v) for k, data in obj["carriers"].items() if k in ("hole", "electron")
                        for i, v in enumerate(data if isinstance(data, list) else [data])]
            else:
                if isinstance(obj, dict) and isinstance(obj.get("results"), list):
                    obj = obj["results"]
                rows = [(f"row[{i}]", v) for i, v in enumerate(obj if isinstance(obj, list) else [obj])]
            if not rows:
                raise ValueError
            for key, row in rows:
                self.result(row, key)
        except (ValueError, TypeError, KeyError, AttributeError, OverflowError):
            self.add("FORMAT", "JSON", "invalid", True)
        return self

    def summary(self, lang="en", limit=8):
        tr = translator(lang)
        d = self.data
        rows = ordered(d)
        lines = [f"QC · {d['kind']} · {tr(d['status'])} ({len(rows)})"]
        metrics = [f"{k}={v:.5g}" for k,v in d["metrics"].items() if isinstance(v, (float, int))]
        if metrics:
            lines.append("  ".join(metrics[:4]))
        for r in rows[:limit]:
            val = str(r["value"])
            if r["code"] == "WARN" and isinstance(r["value"], list):
                val = str(len(r["value"]))
            lines.append(f"[{r['code']}] {r['field']} = {val[:100]}  {tr(r['action'])}")
        if len(rows) > limit:
            lines.append(f"… +{len(rows)-limit}")
        return "\n".join(lines)

    def export(self, prefix, lang="en"):
        paths = outputs(prefix)
        payload = json.dumps(self.data, ensure_ascii=False, allow_nan=False, indent=2)
        page = html_report(self.data, lang)
        for path, text in zip(paths, (payload, page)):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")
        return paths


def ordered(d):
    return sorted(d["findings"], key=lambda x: x["level"] != "error")


def translator(lang):
    from ._cli_i18n_v2 import QC_ZH
    return lambda s: QC_ZH.get(s, s) if lang == "zh" else s


def outputs(prefix):
    return [Path(str(prefix)+suffix) for suffix in (".qc.json", ".qc.html")]


def html_report(d, lang):
    tr = translator(lang)
    def fmt(v):
        return escape(json.dumps(v, ensure_ascii=False) if not isinstance(v, str) else v)
    def pairs(items):
        return "".join(f"<tr><th>{fmt(k)}</th><td>{fmt(v)}</td></tr>" for k,v in items.items())
    rows = "".join(f'<section class="{r["level"]}"><b>{r["code"]} · {fmt(r["field"])}</b>'
                   f'<p>{fmt(tr(r["action"]))}</p><code>{fmt(r["value"])}</code></section>' for r in ordered(d))
    return f"""<!doctype html><html lang="{lang}"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Mobilis · QC</title>
<style>
body{{font:16px/1.55 system-ui,sans-serif;color:#192e40;max-width:880px;margin:4% auto;padding:0 5%;overflow-wrap:anywhere}}
header{{border-top:5px solid #116767;padding:22px 0}}h1{{font-size:26px;margin:.4em 0}}
h2{{font-size:19px;margin:28px 0 8px}}small{{color:#53677a}}p{{margin:5px 0}}
section{{border-left:4px solid;padding:12px 18px;background:#f7f8fa;margin:12px 0;break-inside:avoid}}
.pass{{color:#086755}}.review{{color:#865300}}.error{{color:#9b2929}}code{{color:#485a66}}
table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{padding:8px;text-align:left;border-bottom:1px solid #dde7ea}}
th{{width:36%}}@media print{{body{{margin:0}}tr{{break-inside:avoid}}}}</style>
<header><b>MOBILIS　/　{d['version']}</b>　<small>{fmt(d['utc'])}</small>
<h1>{tr("Scientific quality checks")} · {fmt(d["kind"])}</h1>
<strong class="{d['status']}">{tr(d['status'])}　/　{len(d["findings"])}</strong>
<p>{tr(d['scope'])}</p></header>{rows}
<h2>{tr("Measured and derived values")}</h2><table>{pairs(d["metrics"])}</table>
<h2>{tr("Review thresholds")}</h2><table>{pairs(d["thresholds"])}</table>
<h2>{tr("Run record")}</h2><table>{pairs({k:d[k] for k in ("python","numpy","scipy","inputs")})}
{pairs(d["parameters"])}</table></html>"""


def preflight(config):
    q = Report("preflight", config if isinstance(config, dict) else {})
    if isinstance(config, dict) and "lambda_eV" not in config and ("lambda_e" in config or "lambda_h" in config):
        paths = config.get("pathways")
        unit = config.get("V_unit", "meV")
        if unit not in ("meV", "eV") or not isinstance(paths, list) or not all(isinstance(x, dict) for x in paths):
            q.add("FORMAT", "pathways/V_unit", unit, True)
            return q
        used = False
        for car in ("e", "h"):
            rows = [dict(x, **{"J_"+unit: x["V"+car]}) for x in paths if x.get("V"+car) is not None]
            if rows:
                q.config(dict(config, pathways=rows, lambda_eV=config.get("lambda_"+car)), car)
                used = True
        if not used:
            q.add("INPUT", "Ve/Vh", None, True)
    elif isinstance(config, dict):
        q.config(config)
    else:
        q.add("FORMAT", "config", None, True)
    return q


def check_file(path):
    p = Path(path)
    buf = p.read_bytes()
    try:
        obj = json.loads(buf.decode("utf-8-sig"))
    except (UnicodeError, json.JSONDecodeError) as e:
        q = Report("input")
        q.add("FORMAT", "JSON", str(e), True)
    else:
        if isinstance(obj, dict) and "pathways" in obj and "mobility_cm2_Vs" not in obj:
            q = preflight(obj)
        else:
            q = Report("result").inspect(obj)
    q.data["inputs"] = [dict(file=p.name, sha256=sha256(buf).hexdigest())]
    return q


def begin(a):
    """Snapshot explicitly named primary files before running a solver."""
    args = vars(a)
    params = {k:v for k,v in args.items() if k not in ("func", "qc_out", "cmd") and not callable(v)}
    if not args.get("qc_out"):
        return Report(args.get("cmd", "calculation"), params)
    paths = []
    for k in ("config", "cif", "sites", "pairs", "lambda_json", "modes", "s0", "s1", "t1", "nac", "soc_file", "energies", "input"):
        val = args.get(k)
        for f in val if isinstance(val, list) else [val]:
            if isinstance(f, (str, Path)) and f and Path(f).is_file():
                paths.append(Path(f))
    if a.cmd == "reorg-analyze":
        folder = Path(a.dir)
        paths.extend(p for p in sorted(folder.iterdir()) if p.suffix.lower() in (".log", ".out") or p.name=="reorg_manifest.json")
    if args.get("dimers"):
        paths.append(Path(a.dimers)/"dimers.json")
    if args.get("qc_out"):
        protected = paths + [Path(args[k]) for k in ("json", "out") if args.get(k)]
        if a.cmd == "film-kmc":
            protected.append(Path((a.out or "film_kmc")+".json"))
        protect(a.qc_out, protected)
    return Report(a.cmd, params, paths if args.get("qc_out") else ())


def protect(prefix, protected):
    if {p.resolve() for p in outputs(prefix)} & {Path(x).resolve() for x in protected}:
        raise ValueError("QC output collision")


def finish(a, report, result=None):
    from . import i18n
    if result is not None:
        report.inspect(result)
    if report.data["findings"] or getattr(a, "qc_out", None) or getattr(a, "cmd", None) == "qc":
        print(report.summary(i18n.CLI_LANG))
    if getattr(a, "qc_out", None):
        for p in report.export(a.qc_out, i18n.CLI_LANG):
            print("QC →", p)
    if report.data["status"] == "error" or (getattr(a, "strict", False) and report.data["findings"]):
        raise ValueError("QC: " + report.data["status"])


def command(a):
    if a.qc_out:
        protect(a.qc_out, [a.input])
    finish(a, check_file(a.input))
