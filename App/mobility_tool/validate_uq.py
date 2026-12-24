"""Transport validation on common observations and paired input propagation."""
import csv
import json
import math
from html import escape
from pathlib import Path

import numpy as np

from . import crystalbench as cb, quality
from .mobility import compute_mobility

MODELS = ("mu_calc", "mu_hop", "mu_tlt", "mu_kmc", "mu_marcus", "mu_lz")


def catalog():
    rows = []
    for item in cb.reference():
        r = dict(item)
        r["group"] = cb.scaffold(r["name"])
        r["eligible"] = cb.usable(r)
        rows.append(r)
    return rows


def positive(x, field):
    if isinstance(x, bool):
        raise ValueError(field)
    v = float(x)
    if not math.isfinite(v) or v <= 0:
        raise ValueError(field)
    return v


def read_table(path, refs):
    """A missing experimental column selects catalog matching. Never fill blank cells."""
    idx = {(cb.norm(r["name"]), r["carrier"]):r for r in refs}
    with open(path, encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames or []
        models = [k for k in MODELS if k in cols]
        builtin = "mu_exp" not in cols
        if "name" not in cols or not models or len(cols) != len(set(cols)) or (builtin and "carrier" not in cols):
            raise ValueError("CSV: name, carrier / mu_exp, " + " / ".join(MODELS))
        rows, skipped, seen = [], [], set()
        for i, record in enumerate(reader, 2):
            if None in record or None in record.values():
                raise ValueError(f"CSV #{i}")
            d = {k:v.strip() for k,v in record.items()}
            name = d["name"]
            car = d.get("carrier","").lower()
            base = name[:-4] if name.endswith(" (e)") else name
            key = cb.norm(base), car
            if not name or (not key[0] and builtin) or (car and car not in ("electron","hole")) or (builtin and not car):
                raise ValueError(f"CSV #{i}: name / carrier")
            ref = idx.get(key) if key[0] else None
            reason = None
            if builtin:
                if not ref or not ref["eligible"]:
                    reason = "unmatched" if not ref else "ineligible"
                else:
                    for k in ("direction", "T_K"):
                        if d.get(k) and (float(d[k]) if k == "T_K" else d[k]) != ref[k]:
                            reason = k
                    d.update({k:ref[k] for k in ("mu_exp","mu_exp_sd","source","group","T_K","direction","method")})
            elif not d["mu_exp"]:
                reason = "missing mu_exp"
            elif d.get("role","core") not in ("","core") or d.get("level") == "B" or d.get("kind") == "max":
                reason = "ineligible"
            if not all(d[k] for k in models):
                reason = reason or "incomplete predictions"
            if reason:
                skipped.append(dict(line=i, name=name, reason=reason))
                continue
            ident = (key[0] or base.casefold(), car)
            if ident in seen:
                raise ValueError(f"CSV #{i}: duplicate name / carrier")
            seen.add(ident)
            if d.get("T_K") not in (None,""):
                d["T_K"] = positive(d["T_K"],"T_K")
            row = dict(name=name, carrier=car, group=(d.get("group") or cb.scaffold(base)).casefold(),
                       source=d.get("source",""), T_K=d.get("T_K",""), direction=d.get("direction",""),
                       method=d.get("method",""))
            for k in ["mu_exp"]+models:
                row[k] = positive(d[k], f"CSV #{i}: {k}")
            if d.get("mu_exp_sd") not in (None,""):
                sd = float(d["mu_exp_sd"])
                if not math.isfinite(sd) or sd < 0:
                    raise ValueError(f"CSV #{i}: mu_exp_sd")
                row["mu_exp_sd"] = sd
            rows.append(row)
    if not rows:
        raise ValueError("CSV: no comparable rows " + str(skipped[:3]))
    return rows, models, skipped, builtin


def benchmark(path, refs, n, seed):
    rows, models, skipped, builtin = read_table(path, refs)
    groups, g = np.unique([r["group"] for r in rows], return_inverse=True)
    ng = len(groups)
    obs = np.array([r["mu_exp"] for r in rows])
    result = dict(reference="catalog" if builtin else "CSV", n=len(rows), families=ng, skipped=skipped,
                  models={}, paired=[], rows=rows)
    # Reuse each resampled set of families across all predictors.
    boot = {}
    for model in models:
        pred = np.array([r[model] for r in rows])
        err = np.log10(pred) - np.log10(obs)
        ae = np.abs(err)
        stats = dict(MAE=float(np.mean(abs(pred-obs))), bias_log10=float(err.mean()),
                     MAE_log10=float(ae.mean()), factor=float(10.**ae.mean()),
                     within3=float(np.mean(ae <= math.log10(3)+1e-14)))
        if ng >= 3:
            rng = np.random.default_rng(seed)
            sizes = np.bincount(g)
            sums = np.bincount(g, weights=ae)
            boot[model] = np.empty(n)
            batch = max(1,500000//ng)
            for start in range(0,n,batch):
                counts = rng.multinomial(ng,np.full(ng,1/ng),size=min(batch,n-start))
                boot[model][start:start+batch] = (counts @ sums)/(counts @ sizes)
            stats["CI95_log10"] = np.quantile(boot[model],[.025,.975]).tolist()
        # Cross-fit a single log offset. Targets from the held-out family never enter the offset.
        if ng >= 2:
            offsets = (err.sum()-np.bincount(g,weights=err))/(len(err)-np.bincount(g))
            held = err - offsets[g]
            stats["LOFO_MAE_log10"] = float(abs(held).mean())
        for i,row in enumerate(rows):
            row[model+"_log_error"] = float(err[i])
            if ng >= 2:
                row[model+"_held_log_error"] = float(held[i])
        for other, prev in result["models"].items():
            pair = dict(A=model,B=other,delta_MAE_log10=stats["MAE_log10"]-prev["MAE_log10"])
            if ng >= 3:
                pair["CI95_delta"] = np.quantile(boot[model]-boot[other],[.025,.975]).tolist()
            result["paired"].append(pair)
        result["models"][model] = stats
    return result


def propagate(cfg, rel, n, seed, omega=None):
    """Positive multiplicative draws with mean one, shared across temperatures and models."""
    cfg = dict(cfg)
    if omega is not None:
        cfg["omega_eff_cm"] = positive(omega,"omega")
    q = quality.preflight(cfg)
    if q.data["status"] == "error" or "lambda_eV" not in cfg:
        raise ValueError(q.summary() + " / lambda_eV")
    om = cfg.get("omega_eff_cm")
    if om is not None:
        om = positive(om,"omega_eff_cm")
    rates = ["marcus"] + (["marcus-lz"] if om is not None else [])
    temps = cfg.get("temperatures",[cfg.get("temperature",298.15)])
    if len(rel) != 3 or not all(quality.valid(x) and x <= 1 for x in rel):
        raise ValueError("CV: 0..1")
    width = np.sqrt(np.log1p(np.square(rel)))
    draws = np.exp(np.random.default_rng(seed).standard_normal((n,3))*width-width**2/2)
    paths = [dict(p,J_eV=p["J_meV"]/1000 if "J_meV" in p else p["J_eV"]) for p in cfg["pathways"]]
    for p in paths:
        p.pop("J_meV",None)
    output = []
    for T in temps:
        for rate in rates:
            def solve(z):
                j,lam,t = z
                ps = [dict(p,J_eV=p["J_eV"]*j) for p in paths]
                r = compute_mobility(cfg["lambda_eV"]*lam, ps, T*t, cfg.get("dimension",3),
                                     cfg.get("deltaG_eV",0), rate=rate, omega_cm=om)
                return positive(r["mobility_cm2_Vs"],"mu")
            base = solve(np.ones(3))
            eps = .001
            deriv = [(math.log(solve(np.exp(v)))-math.log(solve(np.exp(-v))))/(2*eps)
                     for v in np.eye(3)*eps]
            vals = [solve(z) for z in draws] if any(rel) else [base]*n
            lo,med,hi = np.quantile(vals,[.025,.5,.975])
            output.append(dict(T_K=T,model=rate,nominal=base,p025=lo,median=med,p975=hi,
                               S_J=deriv[0],S_lambda=deriv[1],S_T=deriv[2]))
    return dict(inputs=cfg, qc=q.data["findings"], rows=output)


def parity(b, tr):
    """Log-log parity plot with the same scale on both axes."""
    colors = ["#00756d","#c75122","#4a55a6","#79408d","#82711b","#246396"]
    values = [math.log10(r[k]) for r in b["rows"] for k in ["mu_exp", *b["models"]]]
    lo, hi = math.floor(min(values)), math.ceil(max(values))
    hi = max(hi,lo+1)
    def pos(z):
        return 75+380*(z-lo)/(hi-lo)
    parts = ['<svg viewBox="0 0 660 500" style="max-width:700px;width:100%" role="img" '
             f'aria-label="{tr("Predicted versus measured")}">']
    for z in range(lo,hi+1,max(1,math.ceil((hi-lo)/7))):
        x,y = pos(z),490-pos(z)
        parts.append(f'<path d="M{x} 35V415 M75 {y}H455" stroke="#d6e1ea"/>'
                     f'<text x="{x}" y="438" text-anchor="middle">1e{z}</text>'
                     f'<text x="62" y="{y+4}" text-anchor="end">1e{z}</text>')
    parts.append(f'<path d="M75 415L455 35" stroke="#304559" stroke-dasharray="6 4"/>'
                 f'<text x="75" y="22">{tr("Predicted")}</text>'
                 f'<text x="265" y="473" text-anchor="middle">{tr("Measured")}</text>')
    for i,k in enumerate(b["models"]):
        parts.append(f'<text fill="{colors[i]}" x="485" y="{55+30*i}">● {k}</text>')
        for r in b["rows"]:
            x,y = pos(math.log10(r["mu_exp"])),490-pos(math.log10(r[k]))
            title = escape(f'{r["name"]} · {k} = {r[k]:.5g} / {r["mu_exp"]:.5g}')
            parts.append(f'<circle cx="{x}" cy="{y}" r="5.5" fill="{colors[i]}" opacity=".8">'
                         f'<title>{title}</title></circle>')
    return "".join(parts)+"</svg>"


def report(data, lang):
    from ._cli_i18n_v2 import VALIDATION_ZH
    from .quality import translator
    def tr(s):
        return VALIDATION_ZH.get(s,s) if lang == "zh" else s

    def fmt(x):
        if isinstance(x, list):
            return "["+", ".join(fmt(v) for v in x)+"]"
        return escape(f"{x:.5g}" if isinstance(x,float) else str(x))

    def table(title, rows):
        if not rows:
            return ""
        cols = list(dict.fromkeys(k for row in rows for k in row))
        head = "".join(f"<th>{fmt(tr(k))}</th>" for k in cols)
        body = "".join("<tr>"+"".join(f'<td>{fmt(r.get(k,"—"))}</td>' for k in cols)+"</tr>" for r in rows)
        return f"<h2>{tr(title)}</h2><div><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>"

    intro = "Mobility benchmark and uncertainty"
    html = [f"""<!doctype html><html lang="{lang}"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Mobilis · {tr(intro)}</title>
<style>
body{{font:16px/1.6 system-ui,sans-serif;color:#173247;max-width:1140px;margin:3% auto;padding:0 4%}}
header{{border-top:6px solid #087771;padding-top:20px}}h1{{font-size:28px;margin:5px 0}}
h2{{font-size:19px;margin:26px 0 6px}}div{{overflow:auto}}table{{width:100%;border-collapse:collapse;font-size:14px}}
td,th{{text-align:left;padding:8px;white-space:nowrap;border-bottom:1px solid #dae4e6;font-variant-numeric:tabular-nums}}
th{{background:#164455;color:white}}tr:nth-child(even){{background:#f2f7f7}}p{{max-width:85ch}}
aside{{padding:12px 18px;background:#e9f6f2;border-left:4px solid #087771}}pre{{white-space:pre-wrap;overflow-wrap:anywhere}}
@media print{{@page{{size:landscape}}div{{overflow:visible}}td,th{{font-size:9px;padding:3px;white-space:normal;overflow-wrap:anywhere}}}}
</style><header>MOBILIS　/　{data['version']}　·　{data['utc']}<h1>{tr(intro)}</h1>μ　cm²/(V·s)</header>"""]
    if "benchmark" in data:
        b = data["benchmark"]
        html.append(f'<aside>{tr("Matched")}　{b["n"]}　 ·　{tr("Families")}　{b["families"]}　 ·　{tr("Excluded")}　{len(b["skipped"])}　 ·　{tr("Reference")}　{b["reference"]}</aside>')
        html.append(table("Common observations",[dict(model=k,**v) for k,v in b["models"].items()]))
        html.append("<p>"+tr("Raw log errors use log10(model/experiment). Factor is 10 raised to mean absolute log error. LOFO fits only a log offset outside each held-out family. Input models may already be fitted.")+"</p>")
        html.append(table("Paired differences (A minus B)",b["paired"]))
        html.append("<p>"+tr("95% percentile intervals resample whole families. Fewer than three families suppress intervals. Small panels are exploratory. Experimental spreads are descriptive only.")+"</p>")
        html.append("<h2>"+tr("Predicted versus measured")+"</h2>"+parity(b,tr))
        html.append("<p>"+tr("Check the carrier, temperature and direction against the original measurement before interpreting agreement.")+"</p>")
        html.append(table("Observations", b["rows"]))
        html.append(table("Excluded",b["skipped"]))
    if "uq" in data:
        u = data["uq"]
        html.append(table("Input propagation",u["rows"]))
        html.append("<p>"+tr("Independent mean-one lognormal multipliers scale all couplings together, reorganization energy and temperature. Shared draws across models. S is local log elasticity. The central 95% range excludes model discrepancy.")+"</p>")
        for item in u["qc"]:
            html.append(f'<aside>{fmt(item["code"])} · {fmt(translator(lang)(item["action"]))}　{fmt(item["value"])}</aside>')
    html.append(table("Crystal catalog",data["catalog"]))
    html.append("<h2>"+tr("Run record")+"</h2><pre>"+fmt(json.dumps(data["run"],ensure_ascii=False,indent=2))+"</pre></html>")
    return "".join(html)


def command(a):
    from . import i18n
    if not a.out:
        raise ValueError("--out")
    if not 100 <= a.samples <= 100000 or a.seed < 0:
        raise ValueError("100 <= samples <= 100000, seed >= 0")
    if not a.config and (a.omega_eff is not None or any(v is not None for v in (a.j_cv,a.lam_cv,a.temp_cv))):
        raise ValueError("--config")
    rel = [v if v is not None else default for v,default in zip((a.j_cv,a.lam_cv,a.temp_cv),(.1,.1,0))]
    paths = [Path(str(a.out)+s) for s in (".json",".html","_catalog.csv")]
    inputs = [Path(p) for p in (a.table,a.config) if p]
    if {p.resolve() for p in inputs} & {p.resolve() for p in paths}:
        raise ValueError("QC output collision")
    run = dict(samples=a.samples,seed=a.seed,cv_J_lambda_T=rel if a.config else None,
               inputs=[quality.fingerprint(p) for p in inputs],units="cm²/(V·s)")
    meta = quality.Report("validate-uq").data
    run.update({k:meta[k] for k in ("numpy","scipy","python")})
    data = dict(schema="mobilis.validation/1",version=meta["version"],utc=meta["utc"],run=run,catalog=catalog())
    if a.table:
        b = benchmark(a.table,data["catalog"],a.samples,a.seed)
        data["benchmark"] = b
        print(f'n={b["n"]}  groups={b["families"]}  excluded={len(b["skipped"])}')
        for k,v in b["models"].items():
            print(f'{k}  MAE_log10={v["MAE_log10"]:.5g}  ×{v["factor"]:.4g}')
    if a.config:
        cfg = json.loads(Path(a.config).read_text(encoding="utf-8-sig"))
        if not isinstance(cfg,dict):
            raise ValueError("--config JSON")
        data["uq"] = propagate(cfg,rel,a.samples,a.seed,a.omega_eff)
        for r in data["uq"]["rows"]:
            print(f'{r["model"]}  {r["T_K"]} K  μ={r["nominal"]:.5g}  P2.5–97.5=[{r["p025"]:.5g}, {r["p975"]:.5g}]')
    if a.config:
        run["omega_eff_cm"] = data["uq"]["inputs"].get("omega_eff_cm")
    payload = json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)
    html = report(data,i18n.CLI_LANG)
    paths[0].parent.mkdir(parents=True, exist_ok=True)
    paths[0].write_text(payload,encoding="utf-8")
    paths[1].write_text(html,encoding="utf-8")
    with paths[2].open("w", encoding="utf-8-sig",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(data["catalog"][0]))
        writer.writeheader()
        writer.writerows(data["catalog"])
    for p in paths:
        print("→",p)


def register(sub):
    parser = sub.add_parser("validate-uq",help="基准验证与不确定性量化")
    parser.add_argument("--table",help="实验与模型迁移率 CSV 表")
    parser.add_argument("--config",help="用于参数传播的迁移率配置 JSON")
    parser.add_argument("--omega-eff",type=float,help="同时计算 Marcus-LZ 的有效频率（cm⁻¹）")
    parser.add_argument("--j-cv",type=float,help="耦合的相对标准差（默认 0.1）")
    parser.add_argument("--lam-cv",type=float,help="重组能的相对标准差（默认 0.1）")
    parser.add_argument("--temp-cv",type=float,help="温度的相对标准差（默认 0）")
    parser.add_argument("--samples",type=int,default=2000,help="每项重采样或传播次数")
    parser.add_argument("--seed",type=int,default=11,help="验证随机种子")
    parser.add_argument("--out",default="validation",help="验证报告输出前缀")
    parser.set_defaults(func=command)
