"""Traceable reference calculations, matched transport benchmarks and DIPRO audits."""
from pathlib import Path
import csv
import json
import math
import sqlite3
from contextlib import closing
from collections import defaultdict
import numpy as np
from .result_archive import Run, digest


def read(p):
    with Path(p).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(p, rows):
    if not rows:
        return
    with p.open("w", newline="", encoding="utf-8-sig") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def save(kind, inputs, tables, summary, partial=False, render=None):
    r=Run(kind)
    r.meta["inputs"]=[dict(file=Path(p).name,sha256=digest(Path(p))) for p in inputs]
    for name,rows in tables.items():
        write(r.path/(name+".csv"),rows)
    txt=json.dumps(summary,ensure_ascii=False,allow_nan=False,indent=2)
    (r.path/"summary.json").write_text(txt,encoding="utf8")
    if render is not None:
        render(r.path,summary,tables)
    print(txt)
    print(r.finish("partial" if partial else "complete"))
    return r.path


def number(x):
    x=float(x)
    if not math.isfinite(x):
        raise ValueError("non-finite input")
    return x


def metrics(x,y):
    x,y=np.asarray(x,float),np.asarray(y,float)
    d=x-y
    return dict(n=len(x),bias=float(d.mean()),MAE=float(abs(d).mean()),
                RMSE=float(np.mean(d*d)**.5),max_abs=float(abs(d).max()),
                centered_RMSE=float(d.std()),
                r=float(np.corrcoef(x,y)[0,1]) if len(x)>1 and np.ptp(x)>0 and np.ptp(y)>0 else None)


def compare(observed,reference,keys,columns):
    def index(rows):
        d={}
        for r in rows:
            k=tuple(r[c].strip() for c in keys)
            if not all(k) or k in d:
                raise ValueError("empty or duplicate key: "+str(k))
            d[k]=r
        return d
    left,right=index(observed),index(reference)
    common=sorted(left.keys() & right.keys())
    if not common:
        raise ValueError("no matching records")
    data=[]; stats={}
    for col in columns:
        x=[number(left[k][col]) for k in common]
        y=[number(right[k][col]) for k in common]
        stats[col]=metrics(x,y)
        if min(x+y)>0:
            stats[col]["log10_RMSE"]=metrics(np.log10(x),np.log10(y))["RMSE"]
        for k,u,v in zip(common,x,y):
            data.append(dict(zip(keys,k),quantity=col,mobilis=u,reference=v,delta=u-v))
    missing=[dict(zip(keys,k),only_in="mobilis" if k in left else "reference")
             for k in sorted(left.keys() ^ right.keys())]
    return data,missing,stats


def cross(a):
    data,miss,stats=compare(read(a.model),read(a.reference),a.keys,a.columns)
    return save("crosscheck",[a.model,a.reference],dict(matched=data,unmatched=miss),
                dict(metrics=stats,unmatched=len(miss)),bool(miss))


def pair_rows(a):
    # Join by explicit displacement, including periodic image. Do not infer atom IDs.
    ref=defaultdict(list)
    tag="h" if a.carrier=="hole" else "e"
    sql=f"SELECT frame,seg1,seg2,drx,dry,drz,Jeff2{tag},has_{tag} FROM pairs"
    scale=10. if a.distance=="nm" else 1.
    js=1000. if a.squared=="eV2" else 1.
    with closing(sqlite3.connect(Path(a.database).resolve().as_uri()+"?mode=ro",uri=True)) as db:
        db.execute("PRAGMA trusted_schema=OFF")
        if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND lower(name)='pairs'").fetchone():
            raise ValueError("missing pairs table")
        for t,i,j,x,y,z,v,ok in db.execute(sql):
            if ok!=1:
                continue
            k=(int(t)-a.frame_offset,int(i)-a.id_offset,int(j)-a.id_offset)
            dr=np.array(list(map(number,(x,y,z))))*scale
            if k[1]>k[2]:
                k=(k[0],k[2],k[1]); dr=-dr
            ref[k].append([dr,math.sqrt(number(v))*js,False])
    pairs=[]; extra=[]
    for r in read(a.model):
        t,i,j=[int(r[c]) for c in ("frame","i","j")]
        dr=np.array([number(r[c+"_A"]) for c in ("dx","dy","dz")])
        if i>j:
            i,j=j,i; dr=-dr
        key=(t,i,j)
        matches=[p for p in ref.get(key,[]) if np.linalg.norm(p[0]-dr)<=a.tol]
        if len(matches)>1 or (matches and matches[0][2]):
            raise ValueError("ambiguous or duplicate image: "+str(key))
        if not matches:
            extra.append([key,dr,"mobilis"]);continue
        p=matches[0];p[2]=True
        m=abs(number(r["J_"+a.carrier+"_meV"]))
        pairs.append(dict(frame=t,i=i,j=j,dx_A=dr[0],dy_A=dr[1],dz_A=dr[2],
                          distance_error_A=np.linalg.norm(p[0]-dr),abs_J_meV=m,
                          reference_meV=p[1],delta_meV=m-p[1]))
    extra.extend((k,p[0],"reference") for k,lst in ref.items() for p in lst if not p[2])
    if not pairs:
        raise ValueError("no common enabled pairs: verify ID offsets, displacement convention and units")
    miss=[dict(frame=k[0],i=k[1],j=k[2],dx_A=d[0],dy_A=d[1],dz_A=d[2],only_in=w) for k,d,w in extra]
    return save("refpairs",[a.model,a.database],dict(pairs=pairs,unmatched=miss),
        dict(carrier=a.carrier,unmatched=len(miss),distance=a.distance,squared=a.squared,
             id_offset=a.id_offset,frame_offset=a.frame_offset,tolerance_A=a.tol,
             metrics_meV=metrics([x["abs_J_meV"] for x in pairs],[x["reference_meV"] for x in pairs])),bool(miss))


def lowdin(a,b,h,s):
    a,b,h,s=map(number,(a,b,h,s))
    if abs(s)>=1-1e-8:
        raise ValueError("linearly dependent frontier orbitals")
    return (h-.5*s*(a+b))/(1-s*s)


def check_reports(paths):
    idx={}; count=0
    for path in paths:
        doc=json.loads(Path(path).read_text(encoding="utf-8-sig"))
        if doc["format"]!="G405-v1" or doc["units"]!="meV":
            raise ValueError("expected G405-v1, meV")
        for row in doc["rows"]:
            key=tuple(row[c] for c in ("folder","xyz_sha256","engine","expected_method","expected_basis"))
            count+=1
            if key in idx:
                if idx[key]==row or row["state"]=="incomplete":
                    continue
                if idx[key]["state"]!="incomplete":
                    raise ValueError("conflicting results: "+row["folder"])
            idx[key]=row
    groups=[]; details=[]
    for k,r in idx.items():
        reason=list(r.get("notes",[]))
        state=r["state"]
        if state=="ok":
            try:
                files=r["files"]
                if len(files)!=3 or sorted(x["tag"] for x in files)!=["A","AB","B"]:
                    raise ValueError("missing A/B/AB")
                for x in files:
                    if not x["normal"] or abs(number(x["max_error_A"]))>1e-3:
                        raise ValueError("termination or coordinates")
                for name,v in r["orbitals"].items():
                    raw=number(v["J_raw_meV"]);s=number(v["S_AB"])
                    J=lowdin(1000*number(v["e_A_eV"]),1000*number(v["e_B_eV"]),raw,s)
                    err=abs(J-number(v["J_eff_meV"]))
                    norm=v["projection_completeness"]
                    if len(norm)!=2: raise ValueError("incomplete projection")
                    defect=max(abs(number(c)-1) for c in norm)
                    if err>1e-5 or defect>1e-3:
                        reason.append(name+" projection")
                    details.append(dict(folder=k[0],orbital=name,J_meV=J,error_meV=err,norm_defect=defect))
                for col,orb in [("hole_meV","HOMO"),("electron_meV","LUMO")]:
                    if abs(abs(number(r[col]))-abs(number(r["orbitals"][orb]["J_eff_meV"])))>1e-5:
                        reason.append("frontier mismatch")
            except (KeyError,TypeError,ValueError) as exc:
                reason.append(str(exc))
            if reason: state="review"
        groups.append(dict(folder=k[0],xyz=k[1],engine=k[2],method=k[3],basis=k[4],state=state,
                           hole_meV=r.get("hole_meV"),electron_meV=r.get("electron_meV"),notes=" | ".join(reason)))
    ok=[g for g in groups if g["state"]=="ok"]
    summary=dict(records=count,unique=len(idx),duplicates=count-len(idx),ok=len(ok),
                 unique_ok_xyz=len({g["xyz"] for g in ok}),review=sum(g["state"]=="review" for g in groups),
                 incomplete=sum(g["state"]=="incomplete" for g in groups),orbitals=len(details),
                 max_error_meV=max((d["error_meV"] for d in details),default=None),
                 max_norm_defect=max((d["norm_defect"] for d in details),default=None))
    return summary,groups,details


def audit(a):
    summary,groups,details=check_reports(a.files)
    todo=[r for r in groups if r["state"]!="ok"]
    return save("dipro_audit",a.files,dict(groups=groups,orbitals=details,inspect=todo),summary,bool(todo))


def seal(folder,recs,method,basis,norb):
    from .filmcoupling import write_pairs_csv
    root=Path(folder)
    file=root/"source_pairs.csv"
    write_pairs_csv(str(file),recs)
    names=["dimer.xyz","dimer_A.gjf","dimer_B.gjf","dimer_AB.gjf"]
    hashes=[{f:digest(root/f"pair_{i:05d}"/f) for f in names} for i in range(len(recs))]
    meta=dict(count=len(recs),pairs=digest(file),method=method,basis=basis,norb=norb,inputs=hashes)
    (root/"full_dft.json").write_text(json.dumps(meta,indent=1),encoding="utf8")


def project(data,n):
    """Return signed single-orbital coupling or block RMS with per-channel diagnostics."""
    from .gaussian_io import HARTREE2EV
    if n<1:
        raise ValueError("invalid orbital count")
    out=[];channels=[]
    for carrier in ("hole","electron"):
        blocks=[]
        for side in "AB":
            occ=data["nocc"+side]
            c=data["c"+side]
            start=occ-n if carrier=="hole" else occ
            if start<0 or start+n>c.shape[1]:
                raise ValueError("frontier window exceeds orbital space")
            block=c[:,start:start+n]
            blocks.append(block[:,::-1] if carrier=="hole" else block)
        C=np.column_stack(blocks)
        S=C.T@data["S"]@C
        H=C.T@data["F"]@C*HARTREE2EV*1000
        if not np.isfinite([S,H]).all() or np.linalg.eigvalsh(S).min()<1e-8:
            raise ValueError("invalid projected overlap")
        if max(np.max(abs(S[m:m+n,m:m+n]-np.eye(n))) for m in [0,n])>1e-4:
            raise ValueError("inconsistent projected norms")
        vals=[]
        for i in range(n):
            for j in range(n,2*n):
                J=lowdin(H[i,i],H[j,j],H[i,j],S[i,j])
                vals.append(J)
                channels.append(dict(carrier=carrier,orbital_A=i,orbital_B=j-n,
                    e_A_meV=H[i,i],e_B_meV=H[j,j],S_AB=S[i,j],raw_meV=H[i,j],J_eff_meV=J))
        out.append(vals[0] if n==1 else float(np.sqrt(np.mean(np.square(vals)))))
    return out,channels


def triple(folder,n,method,basis):
    from .gaussian_io import read_gjf,read_fchk,BOHR2ANG
    from .substitution import Z
    from .ti_analysis import from_fchk
    paths=[];headers=[];hashes={}
    for tag in ("A","B","AB"):
        stem=folder/("dimer_"+tag)
        logs=[stem.with_suffix(e) for e in (".out",".log") if stem.with_suffix(e).exists()]
        if len(logs)!=1:
            raise ValueError("need exactly one .out or .log per state")
        txt=logs[0].read_text(errors="replace")
        end=txt.rfind("Normal termination of Gaussian")
        if end<0 or end<max(txt.rfind(t) for t in ("Error termination","SCF Done:","Entering Gaussian System")):
            raise ValueError(tag+" unfinished")
        p=stem.with_suffix(".fchk")
        inp=read_gjf(stem.with_suffix(".gjf"))
        fields=read_fchk(p)
        if fields.get("Number of beta electrons",fields["Number of alpha electrons"])!=fields["Number of alpha electrons"] or "Beta MO coefficients" in fields:
            raise ValueError("restricted closed-shell required")
        coords=np.asarray(fields["Current cartesian coordinates"]).reshape(-1,3)*BOHR2ANG
        if not np.array_equal(fields["Atomic numbers"],[Z[x[0]] for x in inp]) or not np.allclose(
                coords,[x[1:] for x in inp],atol=1e-4,rtol=0):
            raise ValueError(tag+" geometry mismatch")
        with p.open(errors="replace") as stream:
            next(stream);headers.append(next(stream).split())
        paths.append(p)
        hashes[tag]=digest(p)
    if not headers[0] or headers[0]!=headers[1] or headers[1]!=headers[2]:
        raise ValueError("inconsistent fchk levels")
    def norm(x):
        return x.upper().replace(" ","").replace("(D,P)","**").replace("(D)","*")
    level=headers[0]
    if (len(level)<3 or norm(level[1]) not in {norm(method),"R"+norm(method)}
            or norm("".join(level[2:]))!=norm(basis)):
        raise ValueError("fchk method or basis differs from plan: "+" ".join(level))
    vals,detail=project(from_fchk(*paths),n)
    return vals,detail,hashes


def collect(a):
    from .filmcoupling import read_pairs_csv,write_pairs_csv
    root=Path(a.folder)
    meta=root/"full_dft.json"; src=root/"source_pairs.csv"
    info=json.loads(meta.read_text(encoding="utf8"))
    recs=read_pairs_csv(str(src))
    if not recs or digest(src)!=info["pairs"] or len(recs)!=info["count"] or len(info["inputs"])!=len(recs):
        raise ValueError("source pairs changed or missing")
    status=[];channels=[];bad=0
    for k,r in enumerate(recs):
        d=root/f"pair_{k:05d}"
        row=dict(pair=k,frame=r["frame"],i=r["i"],j=r["j"],state="ok",reason="",hashes="")
        try:
            for filename in ("dimer.xyz","dimer_A.gjf","dimer_B.gjf","dimer_AB.gjf"):
                if digest(d/filename)!=info["inputs"][k][filename]:
                    raise ValueError("input changed: "+filename)
            vals,details,h=triple(d,info["norb"],info["method"],info["basis"])
            r["J_hole"],r["J_electron"]=[j/1000 for j in vals]
            row["hashes"]=json.dumps(h)
            channels.extend(dict(pair=k,**v) for v in details)
        except (OSError,ValueError,KeyError,TypeError,IndexError,StopIteration,np.linalg.LinAlgError) as exc:
            row.update(state="inspect",reason=str(exc));bad+=1
        status.append(row)
    run=Run("full_dft")
    run.meta.update(input_sha256=digest(meta),count=len(recs),failed=bad)
    write(run.path/"status.csv",status);write(run.path/"orbitals.csv",channels)
    if not bad:
        write_pairs_csv(str(run.path/"dft_pairs.csv"),recs)
    print(run.finish("partial" if bad else "complete"))
    if bad:
        raise ValueError(f"{bad} incomplete or invalid pairs. No mixed network written.")
    return run.path


def register(sub):
    from .embedding203 import run
    p=sub.add_parser("ref-pairs",help="Match an exported neighbour-pair SQLite table to the Mobilis pair table")
    p.add_argument("model",help="Mobilis pairs CSV")
    p.add_argument("database",help="SQLite with pairs and Jeff2h or Jeff2e")
    p.add_argument("--carrier",choices=["hole","electron"],required=True,help="enabled carrier")
    p.add_argument("--distance",choices=["nm","A"],required=True,help="reference displacement unit")
    p.add_argument("--squared",choices=["eV2","meV2"],required=True,help="squared coupling unit")
    p.add_argument("--id-offset",type=int,required=True,help="reference minus Mobilis molecule index")
    p.add_argument("--frame-offset",type=int,required=True,help="reference minus Mobilis frame index")
    p.add_argument("--tol",type=float,default=.01,help="image displacement tolerance in Angstrom")
    p.set_defaults(func=pair_rows)
    p=sub.add_parser("transport-compare",help="Join two normalized CSV files on explicit keys")
    p.add_argument("model",help="Mobilis CSV")
    p.add_argument("reference",help="reference CSV with matched units")
    p.add_argument("--keys",nargs="+",required=True,help="unique condition and identity columns")
    p.add_argument("--columns",nargs="+",required=True,help="numeric fields in common units")
    p.set_defaults(func=cross)
    p=sub.add_parser("embedding-scan",help="3D permanent Ewald field with a finite self-consistent Thole region")
    p.add_argument("input",help="neutral periodic embedding JSON")
    p.add_argument("--radii",type=float,nargs="+",required=True,help="ordered radii in Angstrom")
    p.add_argument("--tol",type=float,default=1e-6,help="maximum relative residual")
    p.add_argument("--iterations",type=int,default=300,help="maximum solver iterations")
    p.add_argument("--threshold",type=float,default=1.,help="tolerance on last two energy changes in meV")
    p.add_argument("--eta",type=float,default=.3,help="Ewald split parameter in inverse Angstrom")
    p.set_defaults(func=run)
    p=sub.add_parser("dipro-audit",help="Deduplicate and check existing G405-v1 reports")
    p.add_argument("files",nargs="+",help="JSON reports in meV")
    p.set_defaults(func=audit)
    p=sub.add_parser("film-dft-read",help="Collect all projected Gaussian dimers from a sealed full export")
    p.add_argument("folder",help="directory generated by film-couplings --full-dft")
    p.set_defaults(func=collect)
