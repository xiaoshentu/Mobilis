"""Molecule-level finite-population sampling and representativeness checks."""
import csv
import json
from pathlib import Path
import numpy as np
from .result_archive import Run, digest


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write(folder, filename, rows):
    with (Path(folder)/filename).open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def grid(levels):
    index = {}
    for r in levels:
        i, f = int(r["mol"]), int(r["frame"])
        if i < 0 or f < 0 or f in index.setdefault(i, {}):
            raise ValueError("invalid or duplicate molecule/frame")
        index[i][f] = r
    if len(index) < 2 or len({tuple(sorted(x)) for x in index.values()}) != 1:
        raise ValueError("need a complete common frame grid for at least two molecules")
    return index


def matrix(index, ids, frames, key):
    a = np.array([[float(index[i][t][key]) for t in frames] for i in ids])
    if not np.isfinite(a).all():
        raise ValueError("nonfinite proxy")
    return a


def combined_stats(x, groups=None):
    """Finite-population variance from stratified sample moments, in input units."""
    x = np.asarray(x, float)
    if x.ndim != 2 or min(x.shape) < 2 or not np.isfinite(x).all():
        raise ValueError("at least two molecules and two common frames required")
    groups = groups if groups is not None else [(0, len(x))]*len(x)
    if len(groups) != len(x):
        raise ValueError("group mismatch")
    ids = {}
    for j, (h, size) in enumerate(groups):
        ids.setdefault(h, []).append(j)
    N = sum(groups[v[0]][1] for v in ids.values())
    y = x.mean(1)
    y = y-y.mean()
    mean = moment = var_mean = dyn = 0.
    for indices in ids.values():
        n, H = len(indices), groups[indices[0]][1]
        if H < n or n < 2 or any(groups[k][1] != H for k in indices):
            raise ValueError("each stratum needs >=2 distinct observations and valid population size")
        w = H/N
        u = y[indices]
        mean += w*u.mean()
        moment += w*np.mean(u*u)
        var_mean += w*w*(1-n/H)*u.var(ddof=1)/n
        dyn += w*x[indices].var(axis=1, ddof=1).mean()
    raw = max(0., (moment-mean**2+var_mean)*N/(N-1))
    signed = float(raw-dyn/x.shape[1])
    return dict(sd_means=float(raw**.5), dynamic=float(dyn**.5), variance=signed,
                corrected=max(0., signed)**.5, unresolved=signed <= 0)


def plan(levels, n, repeat, seed, mode, strata, excluded=()):
    idx = grid(levels)
    if len({r["res"] for r in levels}) != 1 or mode not in ("random","stratified"):
        raise ValueError("plan one species at a time using random or stratified")
    if not set(excluded).issubset(idx):
        raise ValueError("unknown molecule in exclusion list")
    ids = sorted(set(idx)-set(excluded))
    ts = sorted(next(iter(idx.values())))
    if not 2 <= repeat <= len(ts) or not 2 <= n <= len(ids):
        raise ValueError("requested molecule or frame count outside eligible range (minimum 2)")
    frames = [ts[k] for k in np.rint(np.linspace(0,len(ts)-1,repeat)).astype(int)]
    rng = np.random.default_rng(seed)
    h = 1 if mode == "random" else strata
    if h < 1 or n < 2*h:
        raise ValueError("need at least two sampled molecules per stratum")
    if h > 1:
        score = matrix(idx, ids, ts, "eH").mean(1)
        ids = [ids[j] for j in np.argsort(score, kind="stable")]
    picks, ledger = [], []
    for k, pool in enumerate(np.array_split(ids,h)):
        count = n//h + int(k < n%h)
        selected = set(rng.choice(pool,count,replace=False))
        for i in pool.tolist():
            row = idx[i][ts[0]]
            ledger.append(dict(res=row["res"],mol=i,stratum=k,population=len(pool),
                               selected=int(i in selected),probability=count/len(pool),
                               weight=len(pool)/count,reason=mode if i in selected else "not_drawn"))
            if i in selected:
                picks.extend(idx[i][t] for t in frames)
    for i in sorted(set(excluded)):
        ledger.append(dict(res=idx[i][ts[0]]["res"],mol=i,stratum=-1,population=0,
                           selected=0,probability=0,weight="",reason="excluded"))
    return picks, ledger


def audit(levels, selected, key, draws=2000, seed=0):
    idx = grid(levels)
    sub = grid(selected)
    if not set(sub).issubset(idx) or draws < 100:
        raise ValueError("unknown molecules or fewer than 100 random draws")
    ids = sorted(idx)
    frames = sorted(next(iter(sub.values())))
    if len(frames)<2 or not set(frames).issubset(idx[ids[0]]):
        raise ValueError("need at least two matching frames")
    x = matrix(idx, ids, frames, key)*1000
    s = x[[j for j,i in enumerate(ids) if i in sub]]
    stats = combined_stats(s)
    rng = np.random.default_rng(seed)
    avg, var = x.mean(1), x.var(1, ddof=1)
    ref = np.empty(draws)
    for j in range(draws):
        take = rng.choice(len(ids),len(s),replace=False)
        ref[j] = avg[take].var(ddof=1)-var[take].mean()/len(frames)
    # Midrank on the signed variance avoids giving all unresolved samples rank 100.
    v = stats["variance"]
    tied = np.isclose(ref,v,atol=1e-10,rtol=1e-10)
    pct = float(100*(np.sum((ref<v)&~tied)+0.5*tied.sum())/draws)
    flags = []
    if stats["unresolved"]:
        flags.append("unresolved")
    if len(s) == len(ids):
        flags.append("census")
    elif pct < 2.5 or pct > 97.5:
        flags.append("narrow_proxy" if pct<2.5 else "wide_proxy")
    return dict(proxy=key,units="meV, meV^2",population=len(ids),sample=len(s),frames=frames,
                sample_stats=stats, population_stats=combined_stats(x),seed=seed,draws=draws,
                reference95_meV=np.percentile(np.sqrt(ref.clip(min=0)),[2.5,97.5]).tolist(),
                percentile=pct,flags=flags,reference="simple random without replacement")


def history(paths, res):
    result = {}
    for p in paths:
        rows = read(p)
        if not rows:
            raise ValueError("empty history")
        for r in rows:
            if r["res"] != res:
                continue
            i = int(r["mol"])
            if i in result and result[i]!=str(p):
                raise ValueError("molecule overlap across history files")
            result[i] = str(p)
        if str(p) not in result.values():
            raise ValueError("no matching species in history")
    return set(result)


def command(a):
    try:
        rows = read(a.levels)
        if a.res:
            rows = [r for r in rows if r["res"]==a.res]
        if len({r["res"] for r in rows})!=1:
            raise ValueError("select one species with --res")
        sample = read(a.sample)
        res = rows[0]["res"]
        sample = [r for r in sample if r["res"]==res]
        report = audit(rows,sample,a.column,a.draws,a.seed)
        report.update(res=res,levels_sha256=digest(Path(a.levels)),sample_sha256=digest(Path(a.sample)))
        folder=Run("sampling")
        folder.meta["source"]=report["levels_sha256"]
        (folder.path/"audit.json").write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf8")
        text=(f"{res} | {a.column} | n={report['sample']}/{report['population']}\n"
              f"Sample / population (meV): {report['sample_stats']['corrected']:.3f} / "
              f"{report['population_stats']['corrected']:.3f}\n"
              f"Random reference percentile: {report['percentile']:.2f}  {report['flags']}\n"
              "Proxy diagnostic only. No inference of population DFT width.\n")
        (folder.path/"summary.txt").write_text(text,encoding="utf8")
        from html import escape
        from ._report_text import page as translated
        lo, hi = report["reference95_meV"]
        pct = report["percentile"]
        title = escape(res+" · "+a.column)
        detail=escape(", ".join(report["flags"]) or "within_reference")
        page=f"""<!doctype html><html lang="zh"><meta charset="utf-8"><title>{title}</title>
<style>body{{margin:7% auto;width:88%;max-width:830px;background:#f4f7fa;color:#153047;font:17px/1.7 system-ui}}
article{{background:white;padding:5%;border-top:5px solid #007475}}b{{font-size:26px}}small{{color:#486075}}
div{{height:16px;background:linear-gradient(90deg,#ebac68 2.5%,#b4ddd5 2.5% 97.5%,#ebac68 97.5%);margin:24px 0}}
i{{display:block;position:relative;left:{pct:.5f}%;height:28px;top:-6px;width:4px;background:#163a53}}</style>
<article><small>Mobilis · 构象抽样审计</small><h1>{title}</h1>
{report['sample']} / {report['population']} 个分子 · {len(report['frames'])} 帧 · {a.draws} 次无放回抽样
<p>校正后的代理量展宽（样本 / 总体）<br><b>{report['sample_stats']['corrected']:.2f} / {report['population_stats']['corrected']:.2f} meV</b></p>
<p>随机参照百分位 <b>{pct:.2f}</b> · {detail}</p><div><i></i></div>
中间 95% 的随机子样本落在 {lo:.2f}–{hi:.2f} meV。橙色对应百分位两端各 2.5%。
<p>标记反映所选能量列的代表性。请单独验证 DFT 结果。unresolved 表示校正后方差非正，物理展宽未分辨。</p>
<small>seed {a.seed} · 详见同目录 audit.json</small></article></html>"""
        (folder.path/"report.html").write_text(translated(page),encoding="utf8")
        print(text,folder.finish("complete"))
        return folder.path
    except (ValueError,KeyError,TypeError,OSError) as e:
        raise SystemExit(f"sampling-audit: {e}") from e


def register(sub):
    p=sub.add_parser("sampling-audit",help="Audit molecule selection against matched MD frames")
    p.add_argument("levels",help="complete site-conf _conf.csv")
    p.add_argument("sample",help="conformers.csv with res,mol,frame")
    p.add_argument("--column",default="eHOMO_EHT_eV",help="proxy column in eV")
    p.add_argument("--res",help="one residue name")
    p.add_argument("--draws",type=int,default=2000,help="number of draws")
    p.add_argument("--seed",type=int,default=0,help="random seed")
    p.set_defaults(func=command)
    p=sub.add_parser("sampling-read",help="Estimate a width from a sealed probability sample")
    p.add_argument("folder",help="probability sample export")
    p.add_argument("--key",choices=["IP","EA","IP_emb","EA_emb"],default="IP",help="paired energy to analyze")
    p.add_argument("--draws",type=int,default=2000,help="number of draws")
    p.add_argument("--seed",type=int,default=0,help="random seed")
    p.set_defaults(func=collect)


def export_plan(a, levels):
    """Reserve a separate assessment set. Never append to a calibration directory."""
    root=Path(a.export)
    names=sorted({r["res"] for r in levels})
    if len(names)!=1:
        raise ValueError("select one species using --res")
    excluded=history(a.exclude,names[0])
    picks,ledger=plan(levels,a.n_conf,a.repeat_frames,a.seed,a.sampling,a.strata,excluded)
    info=dict(design=a.sampling,seed=a.seed,role="holdout" if excluded else "estimation",
              eligible=len(ledger)-len(excluded),excluded=len(excluded),selected=a.n_conf,
              trajectories=[digest(Path(g)) for g in a.gro],frames_option=a.frames,
              history_sha256=[digest(Path(p)) for p in a.exclude],
              level=a.level, proxy=audit([r for r in levels if r["mol"] not in excluded],picks,"eH",seed=a.seed))
    root.mkdir(parents=True,exist_ok=False)
    write(root,"selection.csv",ledger)
    info["ledger_sha256"]=digest(root/"selection.csv")
    (root/"sampling.json").write_text(json.dumps(info,indent=2,allow_nan=False),encoding="utf8")
    return picks


def estimate(folder,key,draws=2000,seed=0):
    from .filmconf import read_conformers
    folder=Path(folder)
    info=json.loads((folder/"sampling.json").read_text(encoding="utf8"))
    for name,tag in [("selection.csv","ledger_sha256"),("conformers.csv","picks_sha256")]:
        if digest(folder/name)!=info[tag]:
            raise ValueError("sampling manifest changed: "+name)
    groups={int(r["mol"]):(int(r["stratum"]),int(r["population"]))
            for r in read(folder/"selection.csv") if int(r["selected"])}
    records=read_conformers(str(folder))
    idx=grid(records)
    if set(groups)!=set(idx) or any(r[key] is None for r in records):
        raise ValueError("incomplete sample: finish all selected pairs before estimating")
    ids=sorted(idx)
    x=matrix(idx,ids,sorted(idx[ids[0]]),key)*1000
    labels=[groups[i] for i in ids]
    result=combined_stats(x,labels)
    if draws<100:
        raise ValueError("at least 100 bootstrap draws")
    rng=np.random.default_rng(seed)
    pools=[np.array([j for j,g in enumerate(labels) if g==h]) for h in sorted(set(labels))]
    boot=[]
    for _ in range(draws):
        order=np.arange(len(x))
        for pool in pools:
            order[pool]=rng.choice(pool,len(pool),replace=True)
        boot.append(combined_stats(x[order],labels)["corrected"])
    return dict(design=info,observable=key,units="meV, meV^2",estimate=result,
                bootstrap_seed=seed,draws=draws,bootstrap95_meV=np.percentile(boot,[2.5,97.5]).tolist(),
                boundary_fraction=float(np.mean(np.array(boot)==0)),
                warning="Within-stratum molecule bootstrap, no finite population or time-correlation adjustment")


def collect(a):
    result=estimate(a.folder,a.key,a.draws,a.seed)
    run=Run("sampling_estimate")
    (run.path/"estimate.json").write_text(json.dumps(result,indent=2,allow_nan=False),encoding="utf8")
    print(result["estimate"],result["bootstrap95_meV"],run.finish("complete"))
    return run.path
