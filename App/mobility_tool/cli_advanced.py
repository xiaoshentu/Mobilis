# -*- coding: utf-8 -*-
"""Commands added in v1.73: excited-state tracking (state-track), diabatic couplings (diabat), and the large-scale
transport network (film-network), many-carrier KMC (film-kmc-mc, v1.80). Registered in cli.build_parser through add_parsers."""
import json
import os

import numpy as np


def _dump(obj, path):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, ensure_ascii=False, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))


# ---------------------------------------------------------------------------------------------- state-track
def cmd_state_track(a):
    from . import statetrack as ST
    steps = ST.read_steps(a.logs)
    tr = ST.track(steps, root=a.root, min_overlap=a.min_overlap)
    n = len(steps)
    print(f"{n} sets of excited states in {len(a.logs)} file(s); {len(steps[0]['states'])} states per set")
    print(f"followed: root {tr['followed'][0]} at the first step = state {tr['target']}")
    w = [ST.printed_weight(s) for st in steps for s in st["states"]]
    if w and min(w) < 0.8:
        print(f"[note] printed configurations carry only {min(w):.2f} of the weight for some states: overlaps are "
              "approximate (print more with IOp(9/40=3))")
    if tr["flips"]:
        for fl in tr["flips"]:
            should = f"root {fl['should_be']}" if fl["should_be"] else "a state above the computed ones"
            print(f"ROOT FLIP at step {fl['step']} ({os.path.basename(fl['file'])}): the optimized root "
                  f"{fl['root']} is no longer the followed state; it continues as {should}")
        print("  the geometry after the first flip is on the wrong surface; restart from the step before it "
              "(--write-restart) or follow the state with root=<n> shown above")
    else:
        print("no root flip: the optimized root keeps its character at every step")
    last = steps[-1]
    chosen = None
    if a.select:
        ref = ST.reference_state(a.ref) if a.ref else None
        ct = None
        if a.select in ("ct", "le"):
            if not (a.fchk and a.frag):
                raise ValueError("--select ct / le needs --fchk and --frag")
            from . import ctnumber as CT
            res = CT.analyse_states(a.fchk, a.logs[-1], a.frag)
            ct = {r["state"]: r["CT"] for r in res["states"]}
        chosen = ST.select_state(last["states"], a.select, a.f_min, a.mult, ref, ct)
        s = last["states"][chosen - 1]
        print(f"selected ({a.select}{', ' + a.mult if a.mult else ''}) in the last set: root {chosen}, "
              f"{s['mult']} {s['E_eV']:.3f} eV, f = {s['f']:.4f}, {ST.label(s, last['n_alpha'])}"
              + (f", CT {ct[chosen]:.2f}" if ct else ""))
    out = a.out or os.path.splitext(a.logs[-1])[0] + "_track"
    rows = ST.table(steps, tr)
    ST.write_csv(out + ".csv", rows)
    if n > 1:
        ST.plot(out + ".png", steps, tr)
        if a.color_overlap:
            ref0 = ST.reference_state(a.ref) if a.ref else steps[0]["states"][tr["followed"][0] - 1]
            ST.plot_overlap(out + "_overlap.png", steps, tr, ref0)
            from .cli_mrtadf import run_record
            run_record(out, a)
    res = {"files": a.logs, "target_state": tr["target"], "followed": tr["followed"], "flips": tr["flips"],
           "labels": tr["labels"], "min_matched_overlap": tr["overlaps"], "selected_root": chosen}
    if a.write_restart:
        if tr["flips"]:
            fl = tr["flips"][0]
            k, root = fl["prev_step"], tr["followed"][fl["prev_step"]]
        else:
            k = n - 1
            root = chosen or tr["followed"][-1]
        route = ST.restart_input(steps[k], root, ST.route_of(steps[k]["file"]), a.write_restart, a.charge,
                                 a.spin_mult)
        res["restart"] = {"file": a.write_restart, "step": k, "root": root, "route": route}
        print(f"restart input: {a.write_restart} (geometry of step {k}, {route})")
    _dump(res, out + ".json")
    print(f"Written: {out}.json, {out}.csv" + (f", {out}.png" if n > 1 else ""))


# ---------------------------------------------------------------------------------------------- diabat
def cmd_diabat(a):
    from . import diabat as DB
    from .orbcomp import parse_ranges
    states = [i + 1 for i in parse_ranges(a.states, 10000)]
    if len(states) + int(a.ground) < 2:
        raise ValueError("at least two states are needed (--states, --ground)")
    res = DB.analyse(a.fchk, a.log, states, a.frag, a.donor, a.acceptor, a.method, a.ground, a.axis, a.dipoles)
    print(f"{a.log}: donor {res['donor']} ({len(res['fragments'][res['donor']])} atoms), acceptor "
          f"{res['acceptor']} ({len(res['fragments'][res['acceptor']])} atoms)")
    for ln in DB.summary_lines(res):
        print(ln)
    if "gmh" in res["methods"] and res["methods"]["gmh"]["missing_dipoles"]:
        print(f"[note] {len(res['methods']['gmh']['missing_dipoles'])} dipoles missing in the table were set to zero")
    if len(res["basis"]) == 2:
        E1, E2 = res["E_eV"]
        dq = res["delta_q"]
        res["two_state_fcd_meV"] = 1000 * DB.two_state(E1, E2, dq[0][0], dq[1][1], dq[0][1])
        print(f"two-state FCD: |V| = {res['two_state_fcd_meV']:.1f} meV")
    out = a.out or os.path.splitext(a.log)[0] + "_diabat"
    _dump(res, out + ".json")
    print(f"Written: {out}.json")


# ---------------------------------------------------------------------------------------------- film-network
def cmd_film_network(a):
    from . import filmcoupling as FC
    from . import filmkmc as K
    from . import stochnet as SN
    from .cli import _parse_gas, _parse_lam
    sites = K.read_sites(a.sites)
    pairs = FC.read_pairs_csv(a.pairs)
    common = sorted({s["frame"] for s in sites} & {p["frame"] for p in pairs})
    if not common:
        raise ValueError("the sites and pairs CSV have no frame in common")
    sites = [s for s in sites if s["frame"] in common]
    pairs = [p for p in pairs if p["frame"] in common]
    LJ = json.load(open(a.lambda_json, encoding="utf-8")) if a.lambda_json else None
    from .film_reliability import auto_outer
    LJ = auto_outer(a, LJ)
    if not a.lam and LJ is None:
        raise ValueError(NET_NEED_LAM)
    lam_cmd = _parse_lam(a.lam) if a.lam else None
    gas_cmd = _parse_gas(a.gas)
    res_all = sorted({s_["res"] for s_ in sites})

    def params(car):
        """λ, λ_out and gas-phase levels of one carrier: command line first, then the film-lambda JSON (as film-kmc)."""
        kp = (LJ or {}).get("kmc", {}).get(car, {})
        lam = lam_cmd if lam_cmd is not None else kp.get("lam")
        if lam is None:
            raise ValueError(NET_NEED_LAM)
        if a.lam_out is not None:
            lo, src = a.lam_out, "--lam-out"
        elif kp.get("lam_out") is not None:
            lo, src = kp["lam_out"], "--lambda-json"
        else:
            lo, src = 0.1, "default"
        gas = dict(kp.get("gas", {}))
        for r_, d in gas_cmd.items():
            gas.setdefault(r_, {}).update(d)
        if a.rate == "mlj2":
            from .ratemlj2 import merge_split, parse_split
            lam = merge_split(lam, parse_split(a.lam_split), res_all, a.hw)
        return lam, lo, gas, src
    box = SN.lattice_from_pairs(sites, pairs)
    if all(b is None for b in box):
        raise ValueError("no periodic images in the pairs CSV: the film box cannot be tiled")
    sizes = [int(x) for x in str(a.sizes).replace(",", " ").split()]
    corr = None
    if any(f <= 0 for f in a.fields):
        raise ValueError("--fields must be positive (zero field is always computed)")
    if (a.experiment or a.voltages) and not a.thickness:
        raise ValueError(NET_NEED_THICKNESS)
    if (a.thickness is not None and a.thickness <= 0) or a.eps_r < 1 or (a.density is not None and a.density <= 0):
        raise ValueError("--thickness and --density must be positive, --eps-r at least 1")
    fields = list(a.fields)
    if a.voltages:
        if any(v <= 0 for v in a.voltages):
            raise ValueError("--voltages must be positive")
        fields = sorted(set(fields) | {v / (a.thickness * 1e-7) for v in a.voltages})
    with_density = bool(a.experiment or a.density)
    if with_density and not fields:
        raise ValueError(NET_NEED_FIELDS)
    if a.corr:
        v = [float(x) for x in a.corr.replace(",", " ").split()]
        if len(v) != 2:
            raise ValueError("--corr a,ξ (ξ in Å)")
        corr = (v[0], v[1])
    out = a.out or os.path.splitext(a.sites)[0] + "_network"
    result = {"sites_csv": a.sites, "pairs_csv": a.pairs, "box_A": [None if b is None else list(map(float, b))
                                                                     for b in box], "carriers": {}}
    for car in a.carriers:
        lam, lam_out, gas, lo_src = params(car)
        if lo_src == "default":
            print(NET_LAMOUT_DEFAULT)
        net = K.build_network(sites, pairs, car, gas or None, trim=a.trim)
        _, err = SN.edge_images(net, box)
        if err > 1.0:
            print(f"[note] {car}: hop vectors do not match the box by up to {err:.1f} Å (molecules wrapped "
                  "differently); results may be distorted")
        print(f"\n{car}: film of {len(net['eps'])} sites and {len(net['i'])} pairs; periodic in "
              + ", ".join("xyz"[k] for k in range(3) if box[k] is not None))

        conds = None
        if with_density:
            n_site = SN.site_density(net, box)
            conds = SN.experiment_conditions(n_site, fields, a.experiment, a.thickness, a.eps_r, a.density)

        def prog(n, s, mu):
            print(f"  supercell {n}: realization {s + 1}/{a.seeds}  μ = {mu:.3g} cm²/Vs", flush=True)
        res = SN.size_scan(net, box, sizes, lam, lam_out, a.temperature, a.rate, a.hw, a.seeds, a.couplings,
                           True, corr, a.seed, prog, a.temperatures or None, fields or None, conds,
                           not a.no_error_range)
        res["lam_out"] = lam_out
        from .film_reliability import audit
        res["audit"] = audit(a, LJ, car, lam, lam_out)
        res["audit"]["protocol"] = dict(trim=a.trim, hw=a.hw, gas=gas, corr=corr, networks=a.seeds, tof_films=a.tof_films if a.experiment=="tof" else 0)
        res["audit"]["network_seed"] = a.seed
        print(f"  energies: " + "; ".join(f"{r_} σ = {st['sigma'] * 1000:.0f} meV" for r_, st in res["species"].items())
              + f"; correlation a = {res['a']:.2f}, ξ = {res['xi_A'] / 10:.2f} nm")
        print(f"  original film: μ = {res['mu_original']:.3g} cm²/Vs")
        for r_ in res["sizes"]:
            print(f"  {r_['n']}×  L = {r_['L_A'] / 10:6.1f} nm  {r_['sites']:8d} sites  μ = {r_['mu']:.3g} "
                  f"({r_['mu_min']:.3g}–{r_['mu_max']:.3g}) cm²/Vs; effectively occupied sites {r_['n_eff_sites']:.0f}")
        unc = None
        if not a.no_ablation and res["a"] > 0:
            unc = SN.size_scan(net, box, sizes, lam, lam_out, a.temperature, a.rate, a.hw, a.seeds, a.couplings,
                               False, (res["a"], res["xi_A"]), a.seed + 1000)
            res["uncorrelated"] = {"sizes": unc["sizes"], "mu_inf": unc["mu_inf"]}
            print(f"  uncorrelated energies (same σ): μ∞ = {unc['mu_inf']:.3g} cm²/Vs")
        tag = ("converged (change below 10%)" if res["converged"]
               else "not yet converged: add a larger size (--sizes)")
        print(f"  μ∞ = {res['mu_inf']:.3g} cm²/Vs; change between the two largest sizes "
              f"{100 * (res['rel_change_last'] or 0):.0f}% ({tag})")
        if res.get("mu_T"):
            _print_network_mu_t(res, a.temperature)
        if res.get("mu_F"):
            print(f"  μ(F) of the {res['mu_F'][0]['n']}× networks (geometric mean over the realizations):")
            for x in res["mu_F"]:
                e_ = "" if x["ln_se"] is None else f"  (×/÷ {np.exp(x['ln_se']):.2f})"
                print(f"    F = {x['F']:9.3g} V/cm  μ = {x['mu']:.3g} cm²/Vs{e_}  μ(F)/μ(0) = {x['ratio']:.2f}")
            if res.get("beta_PF"):
                print(f"  Poole–Frenkel slope {res['beta_PF']['beta_cm_V_half']:.2e} (cm/V)^½, extrapolated to zero "
                      f"field {res['beta_PF']['mu0_extrapolated']:.3g} cm²/Vs")
        if res.get("conditions"):
            res["experiment"] = {"kind": a.experiment, "thickness_nm": a.thickness, "eps_r": a.eps_r,
                                 "density_given": a.density, "site_density_cm3": n_site}
            _print_network_conditions(res)
        if a.experiment == "tof" and a.tof_films > 0:
            _network_tof(a, net, box, res, fields, lam, lam_out, f"{out}_{car}_tof.png")
        if not a.no_error_range:
            from . import errorrange as ER
            res["error_range"] = ER.network(res)
            ER.show(res["error_range"], car, bool(fields))
        SN.plot(f"{out}_{car}.png", res, unc)
        result["carriers"][car] = res
    _dump(result, out + ".json")
    print(f"Written: {out}.json, " + ", ".join(f"{out}_{c}.png" for c in a.carriers))


ERROR_RANGE_HELP = "do not compute and print the numerical error range of the mobility (it is given by default)"
NET_NEED_LAM = "give --lam (internal reorganization energy) or --lambda-json (result of film-lambda)"
NET_LAMOUT_DEFAULT = ("[note] λ_out = 0.1 eV (default): film-lambda usually gives 0.02–0.09 eV; give --lambda-json or "
                      "--lam-out, otherwise the rates and the temperature dependence are too slow")


NET_NEED_THICKNESS = "--experiment and --voltages need the film thickness in nm: --thickness, e.g. 1200"
NET_NEED_FIELDS = "give the measured fields (--fields, V/cm) or voltages (--voltages with --thickness)"
NET_TOF_NOTE = ("  the density is the upper bound of a time-of-flight measurement (charge below C·V); the measured value lies "
                "between both columns")
NET_SCLC_NOTE = ("  mean density of the space-charge-limited profile; diffusion from the contacts adds carriers in films thinner "
                 "than about 100 nm")


def _print_network_conditions(res):
    """μ at the field and carrier density of a measurement (film-network --experiment / --density)."""
    ex = res["experiment"]
    print("  mobility at the measuring conditions" + (f" ({ex['kind'].upper()})" if ex["kind"] else "")
          + (f", film {ex['thickness_nm']:g} nm" if ex["thickness_nm"] else "") + ":")
    for x in res["conditions"]:
        e_ = "" if x["ln_se"] is None else f"  (×/÷ {np.exp(x['ln_se']):.2f})"
        v_ = "" if x["V"] is None else f"  {x['V']:.3g} V"
        print(f"    F = {x['F']:9.3g} V/cm{v_}  n = {x['density_cm3']:.2g} cm⁻³ ({x['fraction']:.1e} per site)  "
              f"one carrier {x['mu_single']:.3g}, at this density {x['mu']:.3g} cm²/Vs{e_}")
    if not ex["density_given"] and ex["kind"] == "tof":
        print(NET_TOF_NOTE)
    elif not ex["density_given"]:
        print(NET_SCLC_NOTE)


NET_TOF_NO_Z = "  (photocurrent transients need a film periodic along z: --z-period in site-disorder and film-couplings)"


def _network_tof(a, net, box, res, fields, lam, lam_out, png):
    """Photocurrent transients through the whole film with disorder that does not repeat along z; mobility read from the
    tangents of the averaged log I – log t curve, as in the experiment."""
    from . import filmdevice as FD
    if box[2] is None:
        print(NET_TOF_NO_Z)
        return
    print(f"  time of flight through {a.thickness:g} nm: {a.tof_films} films × {len(fields)} fields…", flush=True)
    r = FD.tof_film(net, box, res["a"], res["xi_A"], res["species"], a.thickness, fields, lam, lam_out, a.temperature,
                    a.rate, a.hw, a.tof_films, a.seed, on_progress=lambda s, F: print(
                        f"    film {s + 1}/{a.tof_films}, {F:.3g} V/cm done", flush=True))
    res["tof"] = r
    for x in r["rows"]:
        e_ = "" if x["ln_se"] is None else f"  (×/÷ {np.exp(x['ln_se']):.2f})"
        print(f"    F = {x['F']:9.3g} V/cm  μ(TOF, tangents) = {x['mu_tangent']:.3g}{e_}, μ(t½) = {x['mu_half']:.3g} cm²/Vs; "
              f"slopes {x['slopes'][0]:.2f} / {x['slopes'][1]:.2f}")
    FD.plot_transients(png, r)


def _print_network_mu_t(res, T0):
    """μ(T) of the largest random networks and its fit (film-network --temperatures)."""
    rows, ft = res["mu_T"], res.get("mu_T_fit", {})
    print(f"  μ(T) of the {rows[0]['n']}× networks (frozen; geometric mean over the realizations):")
    for x in rows:
        print(f"    T = {x['T']:5.0f} K: μ = {x['mu']:.2e} ({x['mu_min']:.1e}–{x['mu_max']:.1e}) cm²/Vs; "
              f"effectively occupied sites {x['n_eff_sites']:.0f}")
    if "sigma_GDM_eV" in ft:
        print(f"    fitted like experimental data: GDM σ = {1000 * ft['sigma_GDM_eV']:.0f} meV (R² {ft['r2_GDM']:.4f}), "
              f"Arrhenius E_a = {1000 * ft['Ea_arrhenius_eV']:.0f} meV; width of the network DOS "
              f"{1000 * ft.get('sigma_dos_eV', 0):.0f} meV")
        print("    compare a measured σ from μ(T) with the fitted σ, and a σ from TSL with the DOS width")


# ---------------------------------------------------------------------------------------------- film-units (v2.1)
UNITS_RECOMMEND_SPLIT = ("  → the carrier is localized on one unit in {p:.0f}% of the molecules: use the unit network "
                         "(film-kmc --sites {o}_sites.csv --pairs {o}_pairs.csv)")
UNITS_RECOMMEND_KEEP = ("  → the carrier is shared by the units in most molecules ({p:.0f}% localized): the molecule as "
                        "one site (the usual network) is the better model")


def cmd_film_units(a):
    from . import filmcoupling as FC
    from . import filmkmc as K
    from . import filmunits as FU
    from .cli import _parse_species
    from .morphology import read_gro
    species = _parse_species(a.species)
    units = {}
    for it in a.units:
        if "=" not in it:
            raise ValueError(FU.UNITS_SYNTAX.format(it=it))
        res, spec = (x.strip() for x in it.split("=", 1))
        if res not in species:
            raise ValueError(f"--units {it}: residue {res} is not among --species")
        sp = species[res]
        try:
            us = FU.auto_units(sp["symbols"], sp["Y"]) if spec.lower() == "auto" else FU.parse_units(spec, len(sp["symbols"]))
        except ValueError as e:
            raise ValueError(f"--units {it}: {e}")
        if len(us) < 2:
            raise ValueError(FU.UNITS_ONE.format(res=res))
        units[res] = us
        print(f"{res}: {len(us)} units, " + ", ".join(
            f"unit {u + 1} atoms {_ranges(idx)} ({sum(sp['symbols'][k] != 'H' for k in idx)} heavy)" for u, idx in enumerate(us)))
    frames = []
    for g in a.gro:
        fr = read_gro(g)
        frames += fr[-a.frames:] if a.frames else fr
    sites = K.read_sites(a.sites)
    pairs = FC.read_pairs_csv(a.pairs)
    if any(p["n_orb"] > 1 for p in pairs):
        print("[note] the pairs CSV was computed with several orbitals; only its neighbour list and images are used")

    def box_fn(f, fr, mols):
        b = np.asarray(fr["box"], float)[:3]
        return np.vstack([b, b[2]]) if a.z_period == "box" else b
    out = a.out or "film_units"
    if getattr(a, "export_fragments", ""):
        fl = FU.export_fragments(a.export_fragments, species, units)
        print(UNITS_FRAG_TXT.format(n=len(fl), d=a.export_fragments))
    per_unit, ulam_notes = _unit_lambda_args(a, species, units)
    if getattr(a, "induction", False) and a.no_loc:
        raise ValueError(UNITS_IND_NOLOC)
    if getattr(a, "induction", False):
        print(UNITS_IND_TXT.format(r=a.induction_inner))
    us_, up_, rep = FU.build(frames, species, units, sites, pairs, a.carriers, a.radius, a.eps_scale, box_fn,
                             None if a.quiet else (lambda m_: print("  " + m_, flush=True)), not a.no_loc,
                             getattr(a, "induction", False), getattr(a, "induction_inner", 10.0))
    if not us_:
        raise ValueError("no sites: use the same --gro, --frames and --species as site-disorder and film-couplings")
    lam_out_json = None
    if per_unit:
        LJ = json.load(open(a.lambda_json, encoding="utf-8")) if getattr(a, "lambda_json", "") else None
        LJ2 = FU.apply_unit_lambda(us_, up_, LJ, per_unit, units, a.carriers)
        lam_out_json = out + "_lambda.json"
        _dump(LJ2, lam_out_json)
        for res, d in LJ2["unit_lambda"]["lambda_eV"].items():
            for car, vv in d.items():
                print(f"  {res} {car}: unit λ " + ", ".join(f"unit {u + 1} {v:.3f}" for u, v in enumerate(vv)) + " eV")
        for res, labs in LJ2["unit_lambda"]["labels"].items():
            print(f"  {res}: units with different λ get their own labels {', '.join(labs)} in the sites and pairs")
        for n_ in ulam_notes:
            print("  [note] " + n_)
    FU.write_sites_csv(out + "_sites.csv", us_)
    FC.write_pairs_csv(out + "_pairs.csv", up_)
    par_ = {s["mol"]: s["parent"] for s in us_}
    n_intra = sum(1 for p in up_ if p["image"] == (0, 0, 0) and par_.get(p["i"], -1) == par_.get(p["j"], -2))
    print(f"\n{len({s['mol'] for s in us_})} unit sites, {len(up_)} unit pairs over {len(frames)} frames "
          f"({n_intra} intramolecular)")
    for key, d in rep.items():
        res, car = key.split(":")
        print(f"  {res} {car}: unit orbitals on their unit {100 * d['population_mean']:.0f}% on average "
              f"(lowest {100 * d['population_min']:.0f}%)")
        if "rms_J_intra_meV" in d:
            print(f"    intramolecular coupling rms {d['rms_J_intra_meV']:.1f} meV; unit energy difference median "
                  f"{d['median_gap_meV']:.0f} meV; σ of the unit orbital energies {d['sigma_eps_meV']:.0f} meV"
                  + (f"; localization term σ {d['sigma_E_loc_meV']:.0f} meV" if "sigma_E_loc_meV" in d else ""))
            pc = 100 * d["frac_localized"]
            print((UNITS_RECOMMEND_SPLIT if pc >= 50 else UNITS_RECOMMEND_KEEP).format(p=pc, o=out))
        if "mean_E_ind_meV" in d:
            print(f"    induction of the localized charge: mean {d['mean_E_ind_meV']:.0f} meV, σ {d['sigma_E_ind_meV']:.0f} meV "
                  f"(static part σ {d['sigma_E_loc_static_meV']:.0f} meV)")
        if d["population_mean"] < 0.7:
            print("    [note] the frontier orbitals do not separate well into the units (population < 70%): check "
                  "the unit definition")
    _dump({"units": {r: [list(map(int, u)) for u in v] for r, v in units.items()}, "report": rep,
           "sites_csv": out + "_sites.csv", "pairs_csv": out + "_pairs.csv", "eps_scale": a.eps_scale,
           "induction": bool(getattr(a, "induction", False)), "lambda_json": lam_out_json,
           "unit_lambda": None if not per_unit else LJ2["unit_lambda"]}, out + ".json")
    print(f"Written: {out}_sites.csv, {out}_pairs.csv, {out}.json" + (f", {lam_out_json}" if lam_out_json else ""))
    if lam_out_json:
        print(f"  next: film-kmc --sites {out}_sites.csv --pairs {out}_pairs.csv --lambda-json {lam_out_json}")
    else:
        print(f"  next: film-kmc --sites {out}_sites.csv --pairs {out}_pairs.csv --lambda-json … (λ per species as before)")


UNITS_FRAG_TXT = "wrote {n} capped unit fragments (H on the cut bonds) to {d}: four-point λ of each unit with reorg-gen"
UNITS_IND_TXT = ("localization term with induction: each unit's charge in the polarizable environment (self-consistent "
                 "within {r:g} Å), one cluster calculation per molecule and frame")
UNITS_IND_NOLOC = "--induction needs the localization term (remove --no-loc)"


def _unit_lambda_args(a, species, units):
    """--unit-lambda RES=λ | RES=λ1,λ2 | RES=neutral_freq,ion_freq → {res: {"values"|"factors": [...]}}."""
    import os
    from . import filmunits as FU
    out, notes = {}, []
    for it in getattr(a, "unit_lambda", None) or []:
        if "=" not in it:
            raise ValueError(FU.ULAM_SYNTAX.format(it=it))
        res, spec = (x.strip() for x in it.split("=", 1))
        if res not in units:
            raise ValueError(f"--unit-lambda {it}: residue {res} is not split (--units)")
        parts = [x.strip() for x in spec.split(",") if x.strip()]
        try:
            vals = [float(x) for x in parts]
        except ValueError:
            vals = None
        if vals is not None:
            if len(vals) not in (1, len(units[res])):
                raise ValueError(FU.ULAM_COUNT.format(res=res, n=len(vals), m=len(units[res])))
            out[res] = {"values": vals}
            continue
        if len(parts) != 2 or not all(os.path.exists(x) for x in parts):
            raise ValueError(FU.ULAM_SYNTAX.format(it=it))
        if not getattr(a, "lambda_json", ""):
            raise ValueError(FU.ULAM_NEED_PARENT.format(res=res))
        st = "cation" if "hole" in a.carriers else "anion"
        d = FU.unit_lambda_decomp(species[res], units[res], parts[0], parts[1], st, res=res)
        print(f"  {res}: λ decomposition (harmonic {d['lambda_harm_meV']:.0f} meV): ion charge on the units "
              + ", ".join(f"{100 * p_:.0f}%" for p_ in d["p"]) + "; λ share " + ", ".join(f"{100 * x:.0f}%" for x in d["share"])
              + " → λ_unit / λ_molecule " + ", ".join(f"{x:.2f}" for x in d["factors"]))
        notes += d["notes"]
        out[res] = d
    return out, notes


def _ranges(idx):
    idx = sorted(int(i) + 1 for i in idx)
    out, start = [], idx[0]
    for a_, b_ in zip(idx, idx[1:] + [None]):
        if b_ != a_ + 1:
            out.append(f"{start}" if start == a_ else f"{start}-{a_}")
            start = b_
    return ",".join(out)


# ---------------------------------------------------------------------------------------------- film-kmc-mc
def cmd_film_kmc_mc(a):
    from . import filmcoupling as FC
    from . import filmkmc as K
    from . import mckmc as MC
    from . import stochnet as SN
    from .cli import _parse_gas, _parse_lam
    sites = K.read_sites(a.sites)
    pairs = FC.read_pairs_csv(a.pairs)
    lam = _parse_lam(a.lam)
    gas = _parse_gas(a.gas)
    if a.rate == "mlj2":
        from .ratemlj2 import merge_split, parse_split
        lam = merge_split(lam, parse_split(a.lam_split), sorted({s_["res"] for s_ in sites}), a.hw)
    if a.carrier == "both":
        return _film_kmc_bipolar(a, sites, pairs, lam, gas)
    net = K.build_network(sites, pairs, a.carrier, gas or None, trim=a.trim)
    box = SN.lattice_from_pairs(sites, pairs)
    ax = "xyz".index(a.direction)
    if box[ax] is None:
        raise ValueError(f"the film is not periodic along {a.direction}: choose a periodic field direction "
                         "(--direction)")
    fracs = sorted(float(x) for x in str(a.fractions).replace(",", " ").split())
    if not fracs or fracs[0] <= 0 or fracs[-1] >= 0.5:
        raise ValueError("--fractions: carriers per site between 0 and 0.5")
    ndim = sum(b is not None for b in box)
    n_tile = a.tile
    if n_tile <= 0:                                                        # enough sites for 8 carriers at the lowest n
        n_tile = 1
        while len(net["eps"]) * n_tile ** ndim * fracs[0] < 8 and n_tile < 4:
            n_tile += 1
    if n_tile > 1:
        net, box = SN.tile(net, box, n_tile)
    per = [np.linalg.norm(b) for b in box if b is not None]
    r_cut = a.r_cut if a.r_cut > 0 else min(30.0, 0.5 * min(per))
    if r_cut > 0.5 * min(per) + 1e-9:
        print(f"[note] cut-off {r_cut:.1f} Å is above half the box ({0.5 * min(per):.1f} Å): images interact")
    field = [0.0, 0.0, 0.0]
    field[ax] = a.field
    ns = len(net["eps"])
    print(f"{a.carrier}: {ns} sites ({n_tile}× supercell), field {a.field:.3g} V/cm along {a.direction}, "
          f"ε_r = {a.eps_r:g}, Coulomb cut-off {r_cut:.1f} Å, {a.steps} hops per run")
    from .filmsclc import mean_field_mobility
    edges = K.edge_rates(net, lam, a.lam_out, a.temperature, a.rate, a.hw, tuple(field))
    single, _ = mean_field_mobility(net, edges, 1e-9, np.asarray(field), a.temperature)
    print(f"  single carrier (exact at this field): μ = {single:.3g} cm²/Vs")

    def prog(f, label, r):
        print(f"  n/N = {r['fraction']:.2g} ({r['carriers']} carriers), "
              f"{'Coulomb' if label == 'coulomb' else 'exclusion only'}: μ = {r['mu_cm2_Vs']:.3g} "
              f"± {r['mu_err']:.1g} cm²/Vs", flush=True)
    rows = MC.density_scan(net, box, lam, a.lam_out, a.temperature, fracs, field, a.rate, a.hw, a.eps_r, r_cut,
                           a.steps, a.seed, not a.no_mean_field, prog)
    print("\n  n/N       carriers   μ Coulomb   μ exclusion   μ mean field   (cm²/Vs)")
    for r in rows:
        c = r["coulomb"]["mu_cm2_Vs"] if r.get("coulomb") else float("nan")
        e = r["exclusion"]["mu_cm2_Vs"]
        m = r.get("mean_field", float("nan"))
        print(f"  {r['fraction']:<9.2g} {r['carriers']:<10d} {c:<11.3g} {e:<13.3g} {m:.3g}")
    last = rows[-1]
    if last.get("coulomb") and last["exclusion"]["mu_cm2_Vs"] > 0:
        ratio = last["coulomb"]["mu_cm2_Vs"] / last["exclusion"]["mu_cm2_Vs"]
        print(f"  Coulomb repulsion changes μ by a factor {ratio:.2f} at the highest density")
    out = a.out or os.path.splitext(a.sites)[0] + f"_mc_{a.carrier}"
    MC.plot(out + ".png", rows, single)
    _dump({"sites_csv": a.sites, "pairs_csv": a.pairs, "carrier": a.carrier, "rate": a.rate,
           "temperature_K": a.temperature, "field_V_cm": a.field, "direction": a.direction, "eps_r": a.eps_r,
           "r_cut_A": r_cut, "supercell": n_tile, "sites": ns, "mu_single_cm2_Vs": float(single), "rows": rows},
          out + ".json")
    print(f"Written: {out}.json, {out}.png")


def _film_kmc_bipolar(a, sites, pairs, lam, gas):
    """film-kmc-mc --carrier both: holes and electrons with recombination."""
    from . import filmkmc as K
    from . import mckmc as MC
    from . import stochnet as SN
    from .cli import _parse_lam
    lam_e = lam
    if a.lam_electron:
        lam_e = _parse_lam(a.lam_electron)
        if a.rate == "mlj2":
            from .ratemlj2 import merge_split, parse_split
            lam_e = merge_split(lam_e, parse_split(a.lam_split), sorted({s_["res"] for s_ in sites}), a.hw)
    net_h = K.build_network(sites, pairs, "hole", gas or None, trim=a.trim)
    net_e = K.build_network(sites, pairs, "electron", gas or None, trim=a.trim)
    box = SN.lattice_from_pairs(sites, pairs)
    ax = "xyz".index(a.direction)
    if box[ax] is None:
        raise ValueError(f"the film is not periodic along {a.direction}: choose a periodic field direction "
                         "(--direction)")
    fracs = sorted(float(x) for x in str(a.fractions).replace(",", " ").split())
    if not fracs or fracs[0] <= 0 or fracs[-1] >= 0.25:
        raise ValueError("--fractions with --carrier both: carriers of each sign per site between 0 and 0.25")
    ndim = sum(b is not None for b in box)
    n_tile = a.tile
    if n_tile <= 0:                                                        # 4 pairs at the lowest density
        n_tile = 1
        while len(net_h["eps"]) * n_tile ** ndim * fracs[0] < 4 and n_tile < 4:
            n_tile += 1
    if n_tile > 1:
        net_h, box_t = SN.tile(net_h, box, n_tile)
        net_e, _ = SN.tile(net_e, box, n_tile)
        box = box_t
    half = 0.5 * min(np.linalg.norm(b) for b in box if b is not None)
    r_cut = a.r_cut if a.r_cut > 0 else half
    r_on = MC.COULOMB_EV_A / a.eps_r / (8.617333e-5 * a.temperature)
    field = [0.0, 0.0, 0.0]
    field[ax] = a.field
    ns = len(net_h["eps"])
    print(f"holes + electrons: {ns} sites ({n_tile}× supercell), field {a.field:.3g} V/cm along {a.direction}, "
          f"ε_r = {a.eps_r:g}, Coulomb cut-off {r_cut:.1f} Å, {a.steps} hops per run")
    print("  recombination: " + ("instant when an electron and a hole meet on neighbouring molecules" if a.k_rec <= 0
                                 else f"neighbouring electron–hole pairs at {a.k_rec:.3g} s⁻¹"))
    if r_cut < r_on:
        print(f"[note] Coulomb capture radius {r_on:.0f} Å is beyond the cut-off: attraction is truncated there "
              "(larger --tile gives a larger cut-off)")

    def prog(r):
        print(f"  n/N = {r['fraction']:.2g} ({r['pairs']} pairs): μh = {r['mu_hole_cm2_Vs']:.3g}, "
              f"μe = {r['mu_electron_cm2_Vs']:.3g} cm²/Vs, {r['recombinations']} recombinations, "
              f"γ/γL = {r['gamma_ratio']:.2g}", flush=True)
    rows = MC.bipolar_scan(net_h, net_e, box, lam, lam_e, a.lam_out, a.lam_out, a.temperature, fracs, field, a.rate,
                           a.hw, a.eps_r, r_cut, a.k_rec, a.steps, a.seed, prog)
    print("\n  n/N       n / cm⁻³    μ hole      μ electron  γ / cm³ s⁻¹   γ / γ_Langevin")
    for r in rows:
        print(f"  {r['fraction']:<9.2g} {r['density_cm3']:<11.3g} {r['mu_hole_cm2_Vs']:<11.3g} "
              f"{r['mu_electron_cm2_Vs']:<11.3g} {r['gamma_cm3_s']:<13.3g} {r['gamma_ratio']:.3g}")
    ex = {}
    for r in rows:
        for k_, v in r["exciton_sites"].items():
            ex[k_] = ex.get(k_, 0.0) + v * r["recombinations"]
    tot = sum(ex.values())
    if tot:
        print("  where excitons form (molecule of the hole / of the electron): "
              + ", ".join(f"{k_} {100 * v / tot:.0f}%" for k_, v in sorted(ex.items(), key=lambda x: -x[1])))
    out = a.out or os.path.splitext(a.sites)[0] + "_mc_bipolar"
    MC.plot_bipolar(out + ".png", rows)
    _dump({"sites_csv": a.sites, "pairs_csv": a.pairs, "carrier": "both", "rate": a.rate,
           "temperature_K": a.temperature, "field_V_cm": a.field, "direction": a.direction, "eps_r": a.eps_r,
           "r_cut_A": r_cut, "capture_radius_A": r_on, "k_rec": a.k_rec, "supercell": n_tile, "sites": ns,
           "exciton_sites": {k_: v / tot for k_, v in ex.items()} if tot else {}, "rows": rows}, out + ".json")
    print(f"Written: {out}.json, {out}.png")


def add_parsers(sub):
    p = sub.add_parser("state-track", help="Follow excited states along an optimization, scan or frames by the overlap "
                       "of their excitation vectors: root flips, continuous state labels, selection of the state of "
                       "interest and a restart input on the right state")
    p.add_argument("logs", nargs="+", help="Gaussian TD outputs: one optimization log, or several outputs in order")
    p.add_argument("--root", type=int, default=None,
                   help="root followed at the first step (default: the one marked for optimization, else 1)")
    p.add_argument("--min-overlap", type=float, default=0.5,
                   help="overlap below which two states are not taken as the same state")
    p.add_argument("--select", choices=("lowest", "bright", "brightest", "match", "ct", "le"), default=None,
                   help="pick a state in the last set: lowest, lowest bright (f ≥ --f-min), brightest, best match "
                   "to --ref, largest / smallest charge-transfer number (needs --fchk, --frag)")
    p.add_argument("--mult", default=None, help="restrict the selection to Singlet, Triplet, Doublet …")
    p.add_argument("--f-min", type=float, default=0.05, help="oscillator strength of a bright state")
    p.add_argument("--ref", default=None, help="reference state FILE:N for --select match, e.g. fc_td.log:2")
    p.add_argument("--fchk", default=None, help="fchk of the last output for --select ct / le")
    p.add_argument("--frag", nargs="*", default=None, help="fragments NAME=atoms for --select ct / le, e.g. "
                   "D=1-20 A=21-40")
    p.add_argument("--color-overlap", action="store_true", help="second figure: energy of every state at every step "
                   "coloured by its overlap with the reference state (--ref, else the root followed at the first step)")
    p.add_argument("--write-restart", default=None,
                   help="write a Gaussian input on the tracked state (from the step before the first flip)")
    p.add_argument("--charge", type=int, default=0, help="charge of the restart input")
    p.add_argument("--spin-mult", type=int, default=1, help="spin multiplicity of the restart input")
    p.add_argument("--out", default="", help="prefix of the JSON, CSV and figure")
    p.set_defaults(func=cmd_state_track)

    p = sub.add_parser("diabat", help="Diabatic states and couplings between local and charge-transfer excitations "
                       "(generalized Mulliken–Hush and fragment charge difference) from one TD output and its fchk")
    p.add_argument("fchk", help="fchk of the ground state of the TD calculation")
    p.add_argument("log", help="Gaussian TD output (configurations printed for every state)")
    p.add_argument("--states", required=True, help="excited states to mix, e.g. 1-3 or 1,4")
    p.add_argument("--frag", nargs="+", required=True, help="fragments NAME=atoms, e.g. D=1-20 A=21-40 (atoms not "
                   "listed form the fragment rest)")
    p.add_argument("--donor", default=None, help="donor fragment (default: the first)")
    p.add_argument("--acceptor", default=None, help="acceptor fragment (default: the second)")
    p.add_argument("--method", choices=("gmh", "fcd", "both"), default="both", help="diabatization operator")
    p.add_argument("--ground", action="store_true", help="include the ground state (couplings to the ground state, "
                   "e.g. charge recombination)")
    p.add_argument("--axis", default=None, help="transfer axis x,y,z for GMH (default: donor → acceptor centroids)")
    p.add_argument("--dipoles", default=None, help="table 'i j μx μy μz' (e bohr) of state and transition dipoles "
                   "for GMH instead of the point-charge dipoles")
    p.add_argument("--out", default="", help="prefix of the JSON file")
    p.set_defaults(func=cmd_diabat)

    p = sub.add_parser("film-network", help="Mobility of large networks with the disorder statistics of a computed "
                       "film: the film network is tiled, site energies are redrawn as a correlated random field and "
                       "couplings by hop length; μ versus box size and its limit μ∞")
    p.add_argument("--sites", required=True, help="_sites.csv of site-disorder (as film-kmc)")
    p.add_argument("--pairs", required=True, help="_pairs.csv of film-couplings (as film-kmc)")
    p.add_argument("--lam", nargs="+", help="internal reorganization energy / eV: one value, or "
                   "RES=value per species")
    p.add_argument("--lambda-json", default="", help="JSON of film-lambda: λ, λ_out and gas-phase levels per carrier "
                   "(as film-kmc); --lam and --lam-out override it")
    p.add_argument("--outer-auto", action="store_true", help="Use equilibrium rigid QM sites to estimate outer lambda from contacts. Requires --lam")
    p.add_argument("--outer-temperature", type=float, default=300.0, help="Temperature of the equilibrium MD used by --outer-auto / K, independent of the transport temperature")
    p.add_argument("--lam-out", type=float, default=None, help="outer-sphere (classical) reorganization energy / eV; "
                   "MLJ needs a finite value (default: from --lambda-json, else 0.1)")
    p.add_argument("--rate", choices=("mlj", "mlj2", "marcus", "miller"), default="mlj", help="hopping-rate model")
    p.add_argument("--lam-split", nargs="*", default=[], help="with --rate mlj2: RES=λ1,λ2 per species (as film-kmc)")
    p.add_argument("--hw", type=float, default=0.2, help="effective quantum mode of MLJ / eV")
    p.add_argument("--gas", nargs="*", help="gas-phase levels when hosts and guests are mixed (as film-kmc)")
    p.add_argument("--carriers", nargs="+", choices=("hole", "electron"), default=["hole"], help="carrier types to compute")
    p.add_argument("--temperature", type=float, default=300.0, help="temperature / K")
    p.add_argument("--sizes", default="1,2,3,4", help="supercell sizes N (N × N, or N × N × N for boxes periodic in z)")
    p.add_argument("--seeds", type=int, default=3, help="random networks per size")
    p.add_argument("--seed", type=int, default=1, help="random seed")
    p.add_argument("--couplings", choices=("resample", "keep"), default="resample",
                   help="redraw couplings by hop length (resample) or copy them with the tiles (keep)")
    p.add_argument("--corr", default="", help="correlation a,ξ (ξ in Å) instead of the fit to the film")
    p.add_argument("--fields", type=float, nargs="*", default=[],
                   help="field strengths / V/cm: μ(F) of the largest networks and the Poole–Frenkel slope, to compare "
                   "with time-of-flight data at the measured fields, e.g. 1.66e5 2.5e5 3.33e5 4.13e5")
    p.add_argument("--experiment", choices=("", "tof", "sclc"), default="",
                   help="mobility at the conditions of a measurement: carrier density of a time-of-flight (tof, upper "
                   "bound from C·V) or space-charge-limited current (sclc) experiment, from --thickness and the fields")
    p.add_argument("--thickness", type=float, default=None, help="film thickness of the measurement / nm, e.g. 1200")
    p.add_argument("--voltages", type=float, nargs="*", default=[],
                   help="applied voltages / V (minus the built-in voltage) instead of --fields; field = V / thickness")
    p.add_argument("--density", type=float, default=None,
                   help="carrier density / cm⁻³, when it is known, instead of the value from --experiment")
    p.add_argument("--eps-r", type=float, default=3.0, help="relative permittivity of the film for --experiment")
    p.add_argument("--tof-films", type=int, default=4,
                   help="with --experiment tof: random films of the full thickness for the photocurrent transients (0 = "
                   "skip; about half a minute per film and field for 1 µm)")
    p.add_argument("--trim", type=float, default=0.0, help="drop molecules within this distance (Å) of the film surfaces")
    p.add_argument("--no-ablation", action="store_true", help="skip the comparison with uncorrelated energies")
    p.add_argument("--no-error-range", action="store_true", help=ERROR_RANGE_HELP)
    p.add_argument("--temperatures", type=float, nargs="*", default=[],
                   help="μ(T) of the largest networks at these temperatures / K, fitted like experimental data (GDM σ, "
                   "Arrhenius E_a) without the finite-size error of the film, e.g. 200 225 250 275 300 325 350")
    p.add_argument("--out", default="", help="prefix of the JSON and figures")
    p.set_defaults(func=cmd_film_network)

    p = sub.add_parser("film-units", help="Hopping units inside molecules: split molecules of weakly coupled units "
                       "(e.g. two triarylamine halves) into units with unit energies, intramolecular and intermolecular "
                       "unit couplings; sites and pairs CSV for film-kmc")
    p.add_argument("--gro", nargs="+", required=True, help="same .gro as site-disorder and film-couplings")
    p.add_argument("--species", nargs="+", required=True, help="as in site-disorder")
    p.add_argument("--units", nargs="+", required=True, metavar="RES=SPEC",
                   help="units per residue: RES=auto (split at sp³ carbons) or atom ranges RES=1-40;41-80")
    p.add_argument("--sites", required=True, help="_sites.csv of site-disorder (molecule level)")
    p.add_argument("--pairs", required=True, help="_pairs.csv of film-couplings (neighbour list and images)")
    p.add_argument("--frames", type=int, default=0, help="last N frames of each .gro (0 = all; as site-disorder)")
    p.add_argument("--carriers", nargs="+", choices=("hole", "electron"), default=["hole", "electron"],
                   help="carrier types to compute")
    p.add_argument("--radius", type=float, default=20.0, help="environment radius / Å of the localization term")
    p.add_argument("--eps-scale", type=float, default=1.0,
                   help="scale of the EHT unit-energy differences (EHT usually underestimates conformational shifts)")
    p.add_argument("--z-period", choices=("none", "box"), default="none", help="box: 3D-periodic bulk glass")
    p.add_argument("--induction", action="store_true",
                   help="localization term with induction: the charge of each unit in the polarizable environment "
                   "(Thole, as site-disorder) instead of the permanent-charge potential only")
    p.add_argument("--induction-inner", type=float, default=10.0,
                   help="--induction: molecules within this distance / Å are polarized self-consistently, the others "
                   "to first order")
    p.add_argument("--unit-lambda", nargs="+", metavar="RES=SPEC",
                   help="reorganization energy of the units: RES=λ (eV, all units), RES=λ1,λ2 (one per unit) or "
                   "RES=neutral_freq,ion_freq (frequency outputs of the molecule: atom decomposition of λ scaled by "
                   "the ion charge on each unit; needs --lambda-json). Writes <out>_lambda.json for film-kmc")
    p.add_argument("--lambda-json", default="", help="JSON of film-lambda (λ, λ_out, gas-phase levels): the unit λ "
                   "replace the molecular λ in a copy (<out>_lambda.json)")
    p.add_argument("--export-fragments", default="",
                   help="write capped unit fragments (H on the cut bonds) to this folder, for a four-point λ of each "
                   "unit (reorg-gen)")
    p.add_argument("--no-loc", action="store_true",
                   help="leave out the electrostatic localization term (charge change on one unit instead of the whole "
                   "molecule); for comparison")
    p.add_argument("--quiet", action="store_true")
    p.add_argument("--out", default="", help="prefix of the outputs (default film_units)")
    p.set_defaults(func=cmd_film_units)

    p = sub.add_parser("film-kmc-mc", help="Many carriers at once on the computed film: explicit carriers with site "
                       "exclusion and Coulomb repulsion, μ versus carrier density compared with the mean-field result "
                       "and the single carrier")
    p.add_argument("--sites", required=True, help="_sites.csv of site-disorder (as film-kmc)")
    p.add_argument("--pairs", required=True, help="_pairs.csv of film-couplings (as film-kmc)")
    p.add_argument("--lam", nargs="+", help="internal reorganization energy / eV: one value, or "
                   "RES=value per species")
    p.add_argument("--lambda-json", default="", help="JSON of film-lambda: λ, λ_out and gas-phase levels per carrier "
                   "(as film-kmc); --lam and --lam-out override it")
    p.add_argument("--lam-out", type=float, default=None, help="outer-sphere (classical) reorganization energy / eV; "
                   "MLJ needs a finite value (default: from --lambda-json, else 0.1)")
    p.add_argument("--rate", choices=("mlj", "mlj2", "marcus", "miller"), default="mlj", help="hopping-rate model")
    p.add_argument("--lam-split", nargs="*", default=[], help="with --rate mlj2: RES=λ1,λ2 per species (as film-kmc)")
    p.add_argument("--hw", type=float, default=0.2, help="effective quantum mode of MLJ / eV")
    p.add_argument("--gas", nargs="*", help="gas-phase levels when hosts and guests are mixed (as film-kmc)")
    p.add_argument("--carrier", choices=("hole", "electron", "both"), default="hole", help="carrier type of the "
                   "run; both: holes and electrons together with recombination (μ of each, recombination coefficient "
                   "against the Langevin value, where excitons form)")
    p.add_argument("--lam-electron", nargs="*", default=[], help="with --carrier both: reorganization energy of the "
                   "electrons if different from --lam")
    p.add_argument("--k-rec", type=float, default=0.0, help="with --carrier both: recombination rate of an "
                   "electron–hole pair on neighbouring molecules / s⁻¹ (0 = instant)")
    p.add_argument("--temperature", type=float, default=300.0, help="temperature / K")
    p.add_argument("--fractions", default="0.001,0.003,0.01,0.03",
                   help="carrier densities n/N (carriers per site); 10⁻³–10⁻² is typical of an OLED transport layer")
    p.add_argument("--field", type=float, default=1e5, help="field strength of the drift / V cm⁻¹")
    p.add_argument("--direction", choices=("x", "y", "z"), default="x",
                   help="field direction (must be a periodic direction of the film box)")
    p.add_argument("--eps-r", type=float, default=3.0, help="relative permittivity screening the carrier repulsion")
    p.add_argument("--r-cut", type=float, default=0.0,
                   help="Coulomb cut-off / Å (default: 30 Å or half the box, whichever is smaller; half the box "
                   "with --carrier both)")
    p.add_argument("--steps", type=int, default=40000, help="hops per run (the first half is relaxation)")
    p.add_argument("--tile", type=int, default=0,
                   help="supercell N of the film (default: smallest N with at least 8 carriers at the lowest density)")
    p.add_argument("--seed", type=int, default=1, help="random seed")
    p.add_argument("--trim", type=float, default=0.0, help="drop molecules within this distance (Å) of the film surfaces")
    p.add_argument("--no-mean-field", action="store_true", help="skip the mean-field comparison")
    p.add_argument("--out", default="", help="prefix of the JSON and figure")
    p.set_defaults(func=cmd_film_kmc_mc)
