# Mobilis 迁跃

[![tests](https://github.com/xiaoshentu/Mobilis/actions/workflows/tests.yml/badge.svg)](https://github.com/xiaoshentu/Mobilis/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23593488.svg)](https://doi.org/10.5281/zenodo.23593488)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

**A charge-transport and photophysics toolkit for organic semiconductors** — from a crystal structure or an MD
morphology to carrier mobilities, with a Tkinter GUI and a full command-line interface.

Developer: **Yarui Shi**, Anyang Normal University (安阳师范学院). 中文说明见 [README_zh.md](README_zh.md).

*Mobilis* is Latin for "movable", the root of *mobility*; 迁跃 combines 迁移 (migration) and 跃迁 (transition).
The Python package is `mobility_tool`.

## What it does

| Area | Features |
|---|---|
| Site energies | Four-point reorganization energy, IP/EA/HEP/EEP, HOMO/LUMO; λ decomposition (Huang–Rhys factors, Duschinsky matrix, internal coordinates, atoms) built-in or via Gaussian FCHT |
| Transfer integrals | Gaussian dimer projection, ADF fragment orbitals, built-in extended Hückel (EHT), ZINDO/MOO; method comparison and DFT calibration of semi-empirical couplings |
| Polarization | Atomic charges + Thole induced dipoles: P±, solid-state IE/EA, site-energy differences and σ_E |
| Transport models | Marcus/Jortner rates, mobility tensors and angular mobility, crystal-graph KMC (with exact-solution self-check), transient localization theory (TLT) with effective masses |
| Dynamic disorder (CEDS) | Coupling–energy dual surface: DFT coupling surfaces over intermolecular coordinates; thermal sampling by dimer MC, U_eq-calibrated MC, or full-crystal rigid-body MD; ⟨V⟩, σ_V, τ_c → TLT, μ(T) |
| Active learning | Gaussian-process coupling surfaces with symmetry augmentation; batch IMSE selection of the next DFT configurations; posterior intervals on ⟨V⟩ and σ_V as a stopping criterion; frame-resolved TLT with the couplings of every bond in every MD frame |
| Morphologies | GROMACS morphology → molecule mapping → neighbour list → couplings → site energies → KMC; CIF → .gro supercells |
| Photophysics | S0/S1/T1 inputs, absorption/fluorescence/phosphorescence, Stokes shift, vibronically resolved phosphorescence, energy-gap law |
| Workflow | Batch scan projects (levels, grids, validation sets, symmetry checks, reports, archives); coupling-surface database; local job runner |

External quantum-chemistry codes (Gaussian, ADF/AMS, xtb, GROMACS) are optional — Mobilis writes their inputs
and reads their outputs; EHT, KMC, TLT, CEDS sampling and the GP surfaces run inside Mobilis.

## Install

```bash
pip install mobilis-1.64.1-py3-none-any.whl     # or, from the source folder: pip install .   (pip install ".[fast]" adds numba)
conda env create -f environment.yml             # conda alternative; packaging/conda/meta.yaml is a conda-build recipe
mobilis --version                               # CLI (same as python -m mobility_tool)
mobilis-gui                                     # GUI (same as python run_gui.py)
```

Step-by-step tutorials (Chinese) with demo files are in [docs/tutorials](docs/tutorials/README.md).

Python ≥ 3.9. The GUI uses tkinter (bundled with the official Windows/macOS Python; on Linux
`sudo apt install python3-tk`). Reading ADF binary results needs PLAMS (`pip install plams`, or start Mobilis
with `$AMSBIN/amspython run_gui.py`). A Windows installer can be built with the scripts in `packaging/`.

## Quick examples

```bash
# Marcus hopping mobility from a CIF using the built-in EHT couplings
python -m mobility_tool kmc pentacene.cif --lam 0.092 --carrier hole
python -m mobility_tool tlt pentacene.cif --carrier hole

# CEDS with active learning: each round writes 10–20 ADF inputs; run them, then rerun the same command
python -m mobility_tool ceds al --cif pentacene.cif --project P --name pen --pairs 1,2,3,7
# ... when every pair reports converged:
python -m mobility_tool ceds md --cif pentacene.cif --project P --al-surfaces pen
```

Run `python -m mobility_tool <command> -h` for all options. Help and messages are in English; for Chinese use
`python -m mobility_tool --lang zh <command> ...` or set `MOBILIS_LANG=zh` (the GUI language is switched in the
interface). The full command reference is in [docs/USER_MANUAL.md](docs/USER_MANUAL.md).

## Worked example: mobility tensor of a molecular crystal

```bash
# 1  neighbour dimers within 4 Å (shortest atom-atom distance), grouped by symmetry, with Gaussian inputs
python -m mobility_tool crystal anthracene.cif --cutoff 4.0 -o dimers --program gaussian --method B3LYP --basis "6-31G(d)"
python -m mobility_tool reorg-gen dimers/G1_A.gjf -o reorg --name anthracene --carrier both
# 2  run the Gaussian jobs (dimers/run_ti.bat, reorg/run_reorg.bat), or locally:  python -m mobility_tool run dimers
# 3  reorganization energy and the mobility tensor
python -m mobility_tool reorg-analyze reorg --json anthracene_lambda.json
python -m mobility_tool mobility --dimers dimers --lam 0.137 --carrier hole --dim 3 --cif anthracene.cif
```

The angle-resolved mobility uses the projection of the random-walk diffusion tensor, μ(φ) = e/(2k_BT) Σ W r² cos²γ cos²(θ − φ).
The formula of Wen et al. (J. Phys. Chem. B 2009), which multiplies each pathway by its hopping probability, is kept as
`mobility2d --model wen` for comparison with published values; on a one-dimensional chain it gives half of the correct value
(`python -m mobility_tool mobility --lam 0.2 --path 5.0,30,2`). For cells whose molecules do not sit on inversion centres the
exact random walk on the crystal graph is solved from the homogenized rate equations; `kmc` converges to the same limit.

## Test run

`examples/test_run/run_test.py` runs a complete calculation without Gaussian or ADF (KMC against exact solutions,
dimer search and input generation, EHT/KMC/TLT, and the four-crystal anisotropy benchmark from stored B3LYP results)
in about 40 s and compares every number with `examples/test_run/expected_output/`.

## Repository layout

| Path | Contents |
|---|---|
| `mobility_tool/` | the Python package: `cli.py` (command line), `gui.py` (graphical interface), `crystal.py` (CIF, molecules, dimers, symmetry), `reorganization.py`, `transfer_integral.py`, `adf.py`, `eht.py`, `zindo.py` (quantum-chemistry inputs, outputs and built-in couplings), `mobility.py`, `transport.py`, `kmc.py`, `validation.py` (transport models; transient localization in `transport.py`), `polar.py` (site energies), `ceds.py`, `rigidmd.py`, `alsurface.py`, `phonons.py`, `frametlt.py` (dynamic disorder), `photocond.py` (photoconductivity), `database.py` (coupling-surface database), `morphology.py` (MD morphologies), plotting and analysis modules |
| `tests/` | test suite (`run_all.py`) with simulated Gaussian/ADF executables and test data |
| `examples/test_run/` | test run with inputs, driver script and expected output |
| `examples/` | small input examples (configuration file, dimer structures, pathway table) |
| `docs/USER_MANUAL.md` | user manual and command reference |
| `packaging/` | scripts for a Windows installer |
| `tools/` | developer scripts (EHT speed benchmark, icon) |
| `run_gui.py`, `Mobilis.bat` | start the graphical interface |

## Changes in 1.64.1

- **Local modes: the default split is now `npj`** (ħω_split = max(J_max, 2k_BT)); `--split-cm kT` gives the 1.63–1.64.0
  behaviour. With npj, TLT hole mobilities of rubrene (300 K) and DNTT (250 K) drop from 88 and 17.3 to 16.2 and 9.1
  cm²/Vs, and pentacene stays at 6.6 cm²/Vs; with kT the DNTT slow-mode σ_E is ≈ 0 and its μ is unchanged.
- Fix: with local modes and no coupling surface (μ = 0), `ceds` / `tlt` stopped with ZeroDivisionError; they now
  print a hint instead of the ratio. Tests test_v102, test_v103.

## Changes in 1.64.0

- **Local modes: `--split-cm npj` and `--min-cm`** (`tlt`, `ceds run / md / traj`). `--split-cm` takes a value in
  cm⁻¹, `kT` (k_BT/hc; default in 1.64.0) or `npj`: ħω_split = max(J_max, 2k_BT), the criterion of npj Comput. Mater. (2022),
  doi:10.1038/s41524-022-00915-3, with J_max the largest |⟨J⟩| of the coupling network of the carrier. `--min-cm` leaves out modes softer than
  the given frequency (default 0: all kept) and reports how much λ they carried; for gas-phase torsions of a few tens
  of cm⁻¹ (e.g. the phenyl torsions of rubrene), which are hindered in the crystal and dominate σ_E in the harmonic
  model. Imaginary frequencies in the mode files are ignored as before and now reported with a warning. Defaults and
  results without the new options are unchanged. Test test_v103.

## Changes in 1.63.0

- **Local intramolecular modes in transient-localization theory** (`localmodes.py`; `tlt --local-modes`,
  `ceds run / md / traj --local-modes-hole / --local-modes-electron`, `--split-cm`). From the reorg-decomp mode files
  of the neutral and the charged state (g_m² = S_m/2 summed over both files, Σ 2 g² ħω = λ) the modes are split at
  ω_split (default since 1.64.1: max(J_max, 2k_BT), `--split-cm npj`): the fast modes narrow every transfer integral, mean and fluctuation, by the polaron factor
  f = exp[−Σ g_m² coth(ħω_m/2k_BT)]; the slow modes give independent static site-energy disorder σ_E² =
  Σ g_m² (ħω_m)² coth(ħω_m/2k_BT) (classical limit λ_slow k_BT). The TLT is computed with and without them
  (frame-TLT: kind `frames_local`, the other kinds unchanged). Intermolecular electrostatic site-energy fluctuations
  are not included.
- **Extrinsic traps and contact resistance, as analysis options of `film-kmc`**: `--trap-fraction` makes trap sites
  (impurities at ⟨ε⟩ − `--trap-depth`, width `--trap-width`) and solves the network with them; `--trap-conc` (cm⁻³)
  treats dilute traps in equilibrium with the network (multiple trapping: μ_eff = μ Z_host/(Z_host + Z_trap) from
  the computed site energies) and adds their charge to Poisson's equation in the SCLC device (with continuation in the
  trap density at V = 0; Lampert V_TFL reported for orientation); `--rc` (Ω cm²) adds a series contact resistance and
  repeats the Mott–Gurney / Murgatroyd extraction on V + J·R_c. On an ordered network one explicit trap site and the
  dilute-trap formula agree within 1 % (depth 0.1–0.2 eV). Test test_v102 (and test_v40 for frame-TLT).

## Changes in 1.62.1

- **`bulk-run` gives the glass transition of the force field**: continuous two-line fit of ρ(T) during cooling
  (`Tg_K`, `Tg_range_K` leaving out an end point, slopes) in bulk.json, and suggests `film-setup --T-sub 0.85 Tg
  --T-final T`. Running bulk-run again on a finished directory repeats only the analysis. TAPC (GAFF, 100 K/ns):
  ρ(300 K) = 1.009 g/cm³, Tg = 458 K (453–466 K).
- **`film-setup --T-final` (and `--cool-ps`, default 1000 ps)**: deposit at `--T-sub`, cool linearly to `--T-final`,
  then relax `--final-ps` at `--T-final`; final_frames.gro holds only the frames after the cooling. A 100-molecule
  TAPC film deposited at 300 K (100 ps per 4 molecules) reached only 0.66 of the bulk density; MD vapour deposition is
  usually run near 0.85 Tg of the force field, because of the short MD time per molecule.
- film-density: wording of the frame and the void lines. Test test_v101.

## Changes in 1.62.0

- **Amorphous bulk reference `bulk-setup` / `bulk-run`**: n molecules (one or more kinds) packed at random into a
  periodic box at 0.3 g/cm³, then EM → NVT at T_melt (600 K) → NPT 1000 bar compression → NPT 1 bar melt → linear
  cooling to T (3 ns) → NPT at T (2 ns); C-rescale barostat, DispCorr = EnerPres. bulk-run is resumable (a stage is
  done when its .gro exists) and writes to bulk.json the density at T (second half of prod, error from 5 blocks) and
  ρ(T) during cooling. The density of the deposited film is compared with this glass of the same force field.
- **`film-density`**: density profile above the substrate, density of the film interior (1.5 nm from the substrate
  and from the top) and the fraction of the interior farther than 0.4 / 0.6 nm from any atom; with `--bulk bulk.json`
  the ratio film/bulk.
- **mdrun with fewer ranks when there is no domain decomposition** (film-run, bulk-run): small boxes with many threads
  ("There is no domain decomposition for N ranks …") or a box that shrank under pressure coupling are run again with
  -ntmpi halved down to 1 (from the checkpoint when there is one); the rank count that worked is kept for the next runs.
- `film-setup --box 5` = `--box 5,5`. Test test_v100.

## Changes in 1.61.1

- **`film-run`: velocities of the GROMACS .gro files are read again.** GROMACS writes velocities with the same field
  width as the positions (%8.3f / %8.4f); 1.58–1.61 expected one character more and read every velocity as zero. Each
  deposition cycle therefore started the whole film from rest, molecules not yet landed stopped in mid-air and drifted
  only thermally, the final relaxation started from 0 K, and molecules moving up were never recognised as bounced off.
  Films made with 1.58–1.61 should be deposited again (TAPC, 400 molecules, 8 × 8 nm: 0.66 g/cm³, 14 % of the film
  volume farther than 0.6 nm from any atom). Test test_v99.

## Changes in 1.61.0

- **Non-adiabatic–adiabatic unified hopping rate `--rate marcus-lz`** (`mobility`, `kmc`; `mobility.lz_rate`,
  `compute_mobility(rate=...)`, `mobility_3d`, `angular_mobility_2d`, `run_kmc(method="marcus-lz")`).
  k = κ_el ν_n exp(−ΔE‡/kT) with the Landau–Zener transmission κ_el = 2P/(1+P), P = 1 − exp(−2πγ),
  2πγ = π^(3/2) J²/(hν_n√(λkT)) (Brunschwig, Logan, Newton, Sutin 1980; Oberhofer, Blumberger 2012), and the exact
  adiabatic barrier of the two-state model (ΔG = 0: (λ − 2J)²/4λ; ΔG ≠ 0 solved numerically). For J → 0 it is the
  Marcus rate; for 2J/λ → 1 κ_el → 1 and the rate no longer grows as J². The literature form E²/4λ − Δ places the
  barrier top at the crossing point and removes the barrier already at 2J/λ ≈ 0.8 (exact value λ/20); with ΔG ≠ 0 it
  also overestimates the first-order lowering (J instead of J√(1 − ΔG²/λ²)). ν_n is given with `--omega-eff` (cm⁻¹) or
  taken as the λ-weighted rms frequency of the reorg-decomp mode files (`--modes`). Uphill rates follow detailed
  balance. The output lists 2J/λ, κ_el, the barrier and k/k_Marcus per pathway and the Marcus mobility for comparison;
  pathways without a barrier (charge delocalized) are flagged, use `tlt` / `frame-tlt` for those. Test test_v98.

## Changes in 1.60.0

- **`film-run`: the film top follows the landed molecules only.** 1.58/1.59 took the highest atom of all molecules,
  so a molecule still falling or bouncing off the substrate lifted the insertion height of the next batch and the box
  (TAPC: film top jumping 10.6 → 2.6 → 10.9 nm); that batch did not reach the film within 100 ps and was removed as
  "bounced off" at the start of the next cycle (4 of the first 32 molecules), and the box only grew (a large, mostly
  empty PME grid). Now the molecule centroids are sorted from the substrate up and the film ends at the first gap
  > 1.5 nm; molecules above it that are still falling are kept, only those moving up (bounced off) or more than 6 nm
  above the film are removed, and they are added again at the end of the deposition sequence, so the film still has
  `--n` molecules (at most 1.5 × as many insertions); the box height follows the film up and down. The screen output
  now gives the molecules in the film, the film thickness above the substrate and the molecules above it.
  Directories made by 1.58/1.59 can be continued; for a neat film the molecules removed before are deposited again.
  Test test_v97.
- `film-run --mdrun-args "..."` passes further options to mdrun (deposition and final relaxation), e.g.
  `--mdrun-args "-pin on -pinoffset 0"` and `"-pin on -pinoffset 32"` for two films on one machine, so the runs do not
  compete for the same cores (without pinning, the time per cycle of the same system varied 30-fold).

## Changes in 1.59.0

- **Fix: `film-run` failed in the second cycle with “No such moleculetype MOL”.** Mobilis identifies the molecules of
  the film by residue name, but mdrun writes the residue names of the itp `[ atoms ]` (Sobtop: MOL) into its output gro,
  so from the second cycle on `[ molecules ]` listed MOL. `film-setup` now sets the residue names of the itp copy in the
  film directory to the molecule name (first 5 characters of the moleculetype; your own itp is not changed) and prints
  the molecule name to use with `theta --resname`; `film-run` keeps the input residue names after every mdrun and
  repairs directories made by 1.58 (itp copy and the molecules already deposited, identified by atom names), so they
  can simply be continued. Test test_v96.

## Changes in 1.58.0

- `film-setup` without `--host-itp` / `--host-geom` sets up a neat film of the `--guest-itp` molecule (transport
  materials such as NPB, TAPC, TPBi); `--wt` is then not used. Test test_v95.

## Changes in 1.57.0

- **Linear-bend internal coordinates.** Near-linear units (C–C≡N, alkynes) now get two bend components; before, their
  bends were dropped and the B matrix missed two internal motions per unit. This distorted the per-coordinate
  reorganization-energy split (CNBN S1→S0: 89 meV summed over internal coordinates against 42 meV from the normal
  modes, with a spurious torsion share) and the curvilinear (`--curvilinear`) spectra (CNBN fluorescence FWHM 129 →
  48 meV). Molecules without linear units are unchanged. `reorg-decomp` reports the rank of the B matrix and warns
  when the two sums differ by more than 5%.
- `spectrum` reports the band shape of each emission band: main-peak width (a side running into a shoulder is
  replaced by the mirrored half-width of the other side), widths at 0.55 / 0.45 of the maximum, the first shoulder
  on each side, and a note when the FWHM depends on where the half-height line crosses a shoulder; plus the λ of
  the modes below 200 cm⁻¹, the broadening they give each vibronic peak, and the soft modes with S > 0.5.
- `inline-geom`: rewrites inputs that read a checkpoint (%oldchk + geom=check, guess=read, opt=readfc) with the
  geometry written out, taken from the output or fchk of the job %oldchk points to; line endings and charge /
  multiplicity kept; `--calcfc` turns readfc into calcfc. The job then runs on any machine without moving a chk
  (unfchk can fail between Gaussian revisions).
- Fixed: `film-setup`, `rolloff` and `outcouple` stopped with an error on `-h` (unescaped % in the help). A test now
  opens the help of every command in both languages.

## Changes in 1.56.0

- `film-lambda` checks the harmonic (normal-mode) λ against the four-point λ: ratio, RMSD and largest displacement
  between the neutral and ion structures, the three largest mode contributions; > 1.5× apart it is reported as
  deviating, > 2× as unreliable (large-amplitude torsions or a conformational change, beyond the harmonic
  approximation: NPB hole 0.88 vs 0.26 eV, TAPC electron 13 vs 0.24 eV). λ is the four-point value; the MLJ
  quantum / classical split, taken from the harmonic modes, is then indicative only.
- The reorganization-energy decomposition relabels topologically equivalent atoms (methyl H, flipped rings) of the
  ion structure before the projection when that lowers the RMSD and keeps the bond graph.
- `risc-rank`: one-sided permutation p-value of every Spearman ρ (exact up to 8 molecules; with 4, even ρ = 1 gives
  only p = 1/24); a warning when the SOC comes from another calculation whose triplets do not match by number
  (count below S1, T2/T3 spacing); `--dest-exp` ranks the measured ΔE_ST as a further descriptor.
- `batch1-gen --transport`: the 11 inputs of the transport pipeline (01; 04/05 ions from the S0 minimum; 08–11
  four-point; 12 polarizability; 17/20/21 CHELPG), later jobs reading the structure via %oldchk; `--newline lf` for
  Linux clusters; nosymm for symmetric start structures.

## Changes in 1.55.0

- `reopt-gen`: re-optimization input for a Gaussian opt+freq output with imaginary frequencies — the final structure
  displaced along the imaginary mode(s) (largest atomic displacement `--amp`, default 0.1 Å), `opt=(readfc,tight)`
  (or `--calcfc` when the old chk is gone), the original route, charge, multiplicity, %nprocshared and %mem otherwise
  kept, CRLF for Windows outputs. A symmetric saddle (the optimization kept a point group that the imaginary mode
  breaks, e.g. a molecule on a crystallographic inversion centre) gets `nosymm` and a reminder that the jobs using
  that structure must be redone; a flat mode (C1) only needs this structure re-optimized.
- `batch1-gen` checks the start structure for symmetry (inversion, C2, mirror through the centre of mass) and adds
  `nosymm` to every route (`--keep-symmetry` to keep it).

## Changes in 1.54.0

- `risc-rank`: does a set of computed levels and S1–Tn SOC rank the measured k_RISC of a series correctly? Marcus
  rate per triplet channel with pre-equilibrated triplets, λ scanned, channel shares, Spearman ρ against experiment
  and against simple descriptors (−ΔE_ST, −|E(T2) − E(S1)|, SOC(S1–T2)); literature values as a reference set
  (`--ref`), what-if levels / couplings (`--set`). Levels from Gaussian TD(50-50), ORCA TDDFT / STEOM or a table.
- Program versions: `status` shows the Gaussian revision and platform (from the log) or ORCA version of every job
  (also in job_status.csv, new column `version`) and warns when a molecule mixes Gaussian revisions;
  `emitter-report` lists the version of every result used and warns when S0 / S1 / T1 differ.

## Changes in 1.53.0

- `film-kmc --temperatures`: μ(T) of the frozen film (exact zero-field solution at each temperature; site energies,
  ⟨J²⟩ and λ_out of the MD temperature), analysed like experimental data — GDM σ, correlated-disorder σ, Arrhenius
  E_a, three-parameter polaron + disorder fit — next to the computed DOS width. Points where a few deep sites hold
  the carrier (effective occupied sites < 20, finite size) are left out of the fits. Plot `<out>_muT.png`.
- `--rate mlj0`: the T = 0 Jortner form common in the literature (violates detailed balance), for comparison only.
- `site-disorder --jobs N`: worker processes over the molecules of all frames (identical results; 2 processes on
  2 cores: 2.1× faster). `film-workflow --jobs N` passes it on.

## Changes in 1.52.0

- `film-workflow`: writes `run_film.bat` (GBK, CRLF) with site-disorder → film-couplings → film-lambda → film-kmc
  (optionally TOF and SCLC) for one film; finished steps are skipped, a log is written.
- GUI: new group "薄膜输运" (film transport) under 薄膜与器件 with film-workflow, site-disorder, film-couplings,
  film-lambda and film-kmc (forms generated from the command options).
- Tutorial 11: amorphous film mobility from the deposited film to TOF and SCLC.
- Fix of the documented examples: film-couplings needs its own `--out` prefix — with the same prefix as
  site-disorder its `<out>.json` replaced the site-disorder JSON that SCLC reads the cell from (film-kmc now says so).

## Changes in 1.51.0

- **Transport across the film.** `--z-period none|box|auto|<Å>` and `--trim-z` in site-disorder and film-couplings:
  a 3D-periodic MD box, or the deposited slab with rough surfaces removed and stacked along z (the contact distance
  across the stacking interface is reported). film-kmc recognizes z-periodic networks and reports μ_zz.
- **Time of flight** (`film-kmc --tof-thickness ... --tof-fields ...`): the z-periodic cell repeated to the device
  thickness, injection at the bottom, collection at the top. Exact first-passage moments (mean transit time,
  dispersion σ_t/t̄) and the photocurrent transient by Laplace inversion (fixed Talbot); transit times as in
  experiments (t½ and the intersection of the log–log asymptotes); Poole–Frenkel γ from several fields; figure.
  Checked: μ_TOF of a thick device = stationary drift mobility (1%).
- **SCLC** (`film-kmc --sclc-thickness ...`): μ(F, n) from the mean-field master equation with site exclusion
  (exact (1 − n/N) on a lattice; density dependence of the Gaussian disorder model); single-carrier device with
  drift–diffusion + Poisson (Newton, Scharfetter–Gummel, generalized Einstein relation from the same site
  energies), ohmic contacts; Mott–Gurney and Murgatroyd extraction as in experiments, with their known biases
  (diffusion of injected carriers: Mott–Gurney μ 10–30% high for a constant μ). ε_r and the contact barrier are
  input assumptions (defaults 3.0 and 0.2 eV).
- Stationary master equation solved per connected part (isolated stacks), weighted by the equilibrium occupation.

## Changes in 1.50.0

- **Reorganization energies for film transport** (`film-lambda`): internal λ per species from the batch folders —
  four-point with the single points 08–11, otherwise harmonic from the normal modes of 01 and 04 / 05 — split into one
  effective quantum mode (modes above 1000 cm⁻¹, ħω_eff = Σλω/Σλ) and a classical part for MLJ; gas-phase adiabatic
  IP / EA from the same energies. Outer λ from the frame-to-frame fluctuation of the energy gap of neighbouring
  molecules, λ_out = ⟨δΔE²⟩/2kT (linear response; equilibrium MD frames). `film-kmc --lambda-json` takes all of it
  (per-species quantum and classical λ, λ_out, gas-phase levels); command-line values still win.
- `site-disorder --geometry qm`: site energies on the reference geometry superposed onto each molecule (no
  force-field vibrations; for λ_out).
- **Faster polarizable site energies.** Sparse solver with the dipole–dipole interaction truncated at `--r-dd`
  (the charge field stays complete; default 10 Å in site-disorder, dense in film-sites) and an optional two-zone
  model `--r-pol` (self-consistent inside, first-order induction screened by Clausius–Mossotti outside). Benchmark on
  a dense film (10 sites, reference dense R = 25 Å, σ 17 / 9 meV): dense R = 20 Å 10.2 s per site, rms deviation
  2.5 / 3.3 meV (hole / electron); r_dd = 10 Å 1.05 s, 2.8 / 3.2 meV; r_dd = 10 Å with R = 25 Å 3.2 s, 1.6 / 1.4 meV;
  r_pol = 15 Å 2.0 s, 2.5 / 2.6 meV. The truncations shift all sites of one charge by the same amount (absolute
  solid-state level, up to ~0.1 eV), not the differences that set σ and the hopping.

## Changes in 1.49.0

- **Transfer integrals of a film** (`film-couplings`): all neighbour pairs (shortest heavy-atom distance < cutoff,
  periodic in x, y) of every frame, hosts and guests together, with the built-in EHT on the superposed reference
  geometry (`qm`, packing only) or on the MD coordinates (`md`, also intramolecular motion). Reports the log|J|
  distribution and ⟨J²⟩ per pair type (host–host, host–guest), the decay of ln|J| with distance, the off-diagonal
  disorder std(ln J²) and the GDM Σ, coordination numbers, and — with several frames, pairs followed through the
  trajectory — the dynamic disorder σ_J/|⟨J⟩| and ⟨J⟩²/⟨J²⟩. Representative dimers can be written for Gaussian
  (`--export-dimers`) and read back to fit J_DFT ≈ k·J_EHT (`--calibrate`, with `--pairs` no recomputation).
  Writes a pair CSV with the molecule indices of site-disorder, the input of a KMC with computed energies and couplings.
  Near-degenerate frontier orbitals (benzene-like hosts) are reported: J of a single orbital is not defined there.
- **Mobility of a film from computed energies and couplings** (`film-kmc`): reads `_sites.csv` (site-disorder) and
  `_pairs.csv` (film-couplings); per-species λ_int, λ_out, gas-phase IP / EA offsets of hosts and guests; ⟨E⟩ per
  molecule and ⟨J²⟩ per pair over the frames (or every frame separately). Rates: Marcus–Levich–Jortner, Marcus,
  Miller–Abrahams. The zero-field mobility tensor of the periodic network is solved exactly (homogenization of the
  reversible random walk; checked against Derrida's 1D ring and the stationary master equation) — no KMC noise and no
  slow equilibration in traps; field dependence from the exact stationary master equation; KMC (MSD slope, drift)
  as an optional check. Controls: no energetic disorder, and energies shuffled within each species (same σ, no
  spatial correlation). Reports the equilibrium occupation per species (trapping on guests), the equilibrium energy
  against −σ²/kT and the effective number of occupied sites (finite-size warning).
- **MLJ rate at finite temperature** (also `kmc --method jortner` and the hopping models): the quantum mode can
  absorb as well as emit (Bose occupation), so the rates obey detailed balance. The previous T = 0 form missed the
  uphill channels that absorb a thermal quantum; uphill rates with ΔE ≫ λ_out were orders of magnitude too small
  (unchanged downhill and at low temperature; results without energetic disorder change by < 0.1%).

## Changes in 1.48.0

- **Energetic disorder of films** (`site-disorder`): site energies of every molecule of a film (or of selected
  residues) with charges + Thole induction (`--mode static`: permanent charges only, fast), for cation / anion
  (and S1 / T1). Several frames split σ into a static part (σ of the frame-averaged site energies, what a hopping
  carrier sees) and a dynamic part; the widths of the electrostatic and induction terms are reported. Spatial
  correlation C(r) = ⟨δE_i δE_j⟩/σ² (minimum image in x, y), its value in the first shell, a correlation length, and the
  width of the energy difference of neighbouring sites (√2σ without correlation). Writes the per-site energies with
  positions (CSV) for a correlated-disorder KMC, a JSON and a figure.

## Changes in 1.47.0

- **Duschinsky rotation optional** (`--duschinsky full|none` in spectrum, tadf and modes; `--vib-model full|mr` in
  emitter-report). `none` pairs every initial mode with the final mode it overlaps most (maximum Σ J² assignment)
  and keeps the frequency changes and displacements without mixing. With soft aryl torsions the rectilinear rotation
  mixes the lowest modes and broadens the bands artificially: ωB97X-D fluorescence FWHM of PTZBN1/2/3 is 325 / 929 /
  710 meV with the full model and 217 / 230 / 144 meV with curvilinear displacements and no rotation (`mr`),
  against 212 / 218 / 170 meV measured in toluene. `modes` accepts `--curvilinear` and `--duschinsky` too.

## Changes in 1.46.1

- Axis indicator: equal arrow lengths on wide windows; an axis along the line of sight is drawn as ⊙ / ⊗ with its
  label beside the origin (the b and c labels no longer overlap).
- Structure bar: formulas with subscripts (C₇₈H₆₉B₂N₅, CH₂Cl₂). Surface panel renamed *Surfaces & figures*, compact
  buttons.

## Changes in 1.46.0

- **Packing views**: look along the π stack (centroid vector to the nearest parallel neighbour at 3.0–4.2 Å; centroid
  distance, interplanar distance and slip are reported, herringbone crystals fall back to the plane normal), onto the
  molecular plane, or along the long axis; extend three cells along a, b or c (whole molecules); a π-stack column of
  seven molecules seen from the side.
- **Dimers and J on the picture**: in the neighbour cluster each dimer (the selected ones, otherwise one per group) is
  linked to the reference molecule and labelled with its group, centroid distance and, after EHT, J_h / J_e.
- **Hirshfeld surface in the 3D view** (d_norm, d_e or d_i) of the selected molecule with every molecule within 6 Å
  as environment (solvent included); area, volume, shortest contact and contact percentages in the log.
- **Publication export**: single column (8.5 cm) or double column (17.8 cm), 300 dpi PNG / TIFF / PDF, white
  background, orthographic projection, light depth cue, text scaled to the width; the screen view is not changed.

## Changes in 1.45.0

- Menus in three levels, as the Tools menu of MedeA: *Charge transport*, *Photophysics*, *Films and devices* list
  their groups (e.g. Levels and reorganization, Transfer integrals, Mobility models, Disorder and morphology), each
  group a sub-menu with its interactive pages and commands; short names in the menu bar.
- **Every command opens its own calculation window** (label – field rows, required parameters first, optional ones
  in a block that folds, Run / Copy command line / Close, output and the newest figure), coloured by its domain;
  the command panel with all commands stays under Window.
- The toolbar no longer repeats the domain menus (it was cut off on smaller screens); Module overview stays.

## Changes in 1.43.0

- **Interface by property** (as the property modules of MedeA / the task panels of AMS): menus *Charge transport
  (mobility)*, *Photophysics (emission / TADF)*, *Films and devices* and *Jobs*, each with its interactive pages and
  its commands by group; coloured domain buttons in the toolbar; a **module overview** (cards per domain, shown at
  the first start, toolbar → Module overview); the command panel filters by domain and shows the domain of every
  command; the function windows carry the colour band of their domain.
- **Low-frequency modes held by the environment** (`--env-cage`, `--env-modes` in tadf / spectrum /
  emitter-report; `lowmode-env`): a harmonic cage along the low S0 modes, centred at the S0 minimum and the same
  for every state — the caged modes stiffen and the displacements between the states shrink (λ, FWHM, Stokes
  shift); the restraint per mode from MD of the molecule in its film (equipartition), relative to a run of the free
  molecule with the same force field so that force-field errors cancel.

## Changes in 1.42.0

- **`status`**: state of every Gaussian / ORCA job of a job folder — done, imaginary frequencies, error with the reason
  (memory, scratch disk, SCF, optimization steps, internal coordinates, input format, missing chk, MPI …), running,
  stopped, not started; missing fchk; next steps (formchk, batch2-gen, resubmission); `--merge-from` copies the
  finished outputs (and fchk) of a second computer's copy of the folder; table `job_status.csv`.
- **`emitter-report`**: one emitter from its batch folder to a summary — tadf (TVCF rates, multistate kinetics,
  Monte-Carlo intervals) and spectrum with the best energies available (STEOM-corrected TD-DFT, else measured
  S1/T1 as a placeholder, else TD-DFT), f(S1) from STEOM, SOC from ORCA job 15, NAC from job 13; table against the
  measured k_r, k_ISC, k_RISC, τ_p, τ_d, PLQY, peak and FWHM; figure of log10(calc/exp) with 68% intervals.
- **Static disorder in films** (`tadf --disorder`, `emitter-report --disorder`): site-by-site shifts of S1, T1, T2
  (film-sites JSON, a table e.g. from TD energies of MD snapshots, or `sigma:` with the S1–T1 correlation); every
  site gets its own gaps; the ensemble transient is analysed as in experiments (prompt and delayed windows,
  single-exponential fits, time-split yields) → apparent k_ISC, k_RISC with the range set by the non-exponential
  delayed decay; the spectrum gets the inhomogeneous broadening.
- ORCA 6 parsers checked on real outputs (cclib test data): STEOM / EOM / ADC(2) / TDDFT energies (ORCA output
  is now recognized before Gaussian), oscillator strengths from the ORCA 6 table (left–right moments for STEOM);
  the uncertainty of tadf also reports k_ISC (as extracted in experiments) and τ_prompt; no crash when no state
  decays to S0.

## Changes in 1.41.0

- **ω tuning** (`omega-gen`, `omega-read`): neutral / cation / anion single points over a grid of ω (IOp 3/107, 3/108),
  J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²], optimal ω* (parabola) and the `--method` string for the
  following batches; ω is carried into batch2-gen and the ORCA inputs (`RangeSepMu`).
- **Solvent** (`batch1-gen --solvent`, `hl-gen --solvent`): Gaussian PCM, carried into the second batch, ORCA CPCM.
- **ORCA SOC inputs** 15 / 16 (TDDFT with `dosoc`, S1 and T1 geometries) written by batch2-gen.
- **Variable-temperature comparison** (`tadf --exp-temp`): rates computed at the measured temperatures, Arrhenius
  activation energies calc. vs exp., rms log10 deviation and a figure.
- **Doped films** (`site-charges-gen`, `film-sites`, `film-exciton`): CHELPG charges of S0, S1, T1, cation and anion;
  site energies of every molecule of an MD film with Thole induction for several species (energetic disorder σ,
  solid-state IP / EA, trap depths of the emitter, inhomogeneous broadening of the emission); Förster (S1) and Dexter
  (T1, superexchange of EHT couplings) hopping between emitters, KMC diffusion, diffusion lengths and the
  diffusion-limited annihilation constants for `rolloff`.

## Changes in 1.40.3

- `batch1-gen --method`: b3lyp (default, B3LYP-D3BJ), pbe0, wb97xd, cam-b3lyp, m062x or any Gaussian method; the second
  batch and the ORCA NAC input follow it (ωB97X-D → wB97X-D3 in ORCA).
- hole-electron labels states by Gaussian's excited-state number (singlets and triplets mixed in 50-50 jobs).

## Changes in 1.40.2

- **Publication Hirshfeld figures** (default output of `hirshfeld`): the surface among its first shell of neighbours
  (thin sticks, molecules in front cut away); bar chart of the contact percentages; dense fingerprint plots from
  400 000 area-uniform surface points (viridis, `--fp-cmap`); decomposed fingerprints; every panel as its own file, bar
  charts and fingerprints also as PDF / SVG with editable text. Several CIFs give a multi-row figure
  (surface | bars | fingerprint per molecule).

## Changes in 1.40.1

- Drop-down menus in the same size as the menu bar and the body text.
- Hirshfeld: solvent molecules of solvates are part of the environment (their share of the contacts is reported);
  view fitted to the surface; d_norm colour scale up to 1.5.

## Changes in 1.40.0

- **Hirshfeld surface** (`hirshfeld`) straight from the CIF with spherical free-atom densities (no quantum-chemistry job):
  d_norm map (red = contacts shorter than the vdW sum) from both sides, 2D fingerprint plots and their decomposition
  (C···H, H···H, C···C π–π ... as % of the area), area, volume; PLY mesh and per-vertex CSV.
- **Excitation energies in the crystal field** (`embed-gen`): the environment as CHELPG background charges (Gaussian
  `charge`) against the gas phase at the same geometry: shifts of S and T states and ΔEST in the crystal; step 1
  optimizes H only and fits CHELPG once (all environment molecules are symmetry images of the monomer). Unlike ONIOM the
  wavefunction is an ordinary one, ready for hole-electron / orbital-fig.
- **No results in the program folder**: the GUI works in the folder chosen under File → Set working folder (default
  `Documents\Mobilis_results`); command-panel results go next to the first input file, and the output shows where.
  Developer scripts moved to `tools/`; a test that leaves files in the program folder fails.
- Drop-down menus 1 pt larger than the body text (was 2 pt).

## Changes in 1.39.0

- **Publication figure of frontier orbitals** (`orbital-fig`; GUI: Wavefunction tab, "Publication figure"): isosurfaces on a
  cubic-refined grid with gradient normals and Taubin smoothing, specular lighting, isovalue enclosing 80 % of |ψ|²,
  a common view with the molecular plane facing the viewer, energy levels and gap, |φ_H||φ_L| overlap and centroid
  distance; cubes, VMD and PyMOL scripts on request.
- **Hole–electron analysis** (`hole-electron`): Sr, D, H, t, Δσ from a Gaussian TD output and its fchk (LE / short-range CT / CT)
  and a figure of the hole and electron densities (Liu, Lu, Chen, Carbon 2020).
- **Geometry change** (`geom-diff`): RMSD after the fit, per-atom displacement map, largest bond-length changes.
- Orbital isosurfaces in the GUI are smooth as well.

## Changes in 1.38.1

- The test suite also passes on Chinese Windows: child output read and written as UTF-8, tests independent of the
  language saved by the GUI, the GROMACS stand-in is cross-platform, the phonopy test is skipped without PyYAML.
- Multistate PLQY strictly ≤ 1 (round-off).

## Changes in 1.38.0

- **Benchmark set of the rates** (`bench-gen`, `bench-run`): anthracene (k_r, k_ISC), azulene (k_IC), benzophenone
  (k_ISC), 4CzIPN and DABNA-type MR-TADF at the level of the paper; reference values with sources next to published TVCF
  results; `bench-run` reports log10(calc/exp).
- **First batch of jobs** (`batch1-gen`) from a CIF (host molecule), xyz, gjf or an output: S0, S1, T1, cation, anion
  opt+freq with the Windows scripts. `batch2-gen --only 06,07,13` writes only the SOC and NAC jobs; the ORCA NAC input
  can also come from the S1 output.

## Changes in 1.37.1

- Everything that reads a freq fchk (tvcf, tadf, spectrum, reorg-decomp, ht-gen …) now also accepts **Gaussian freq
  output (.log / .out, archive entry, no formchk; also the "|" separators of the Windows version)** and **ORCA .hess**.
  On a real output (PTZBN1, 53 atoms) the 153 frequencies agree with Gaussian's to < 0.01 cm⁻¹.
- Fix: with rates spanning many decades (k_TT ~ 10¹¹ next to RISC ~ 10⁰) the eigen-expansion could give a PLQY slightly
  above 1; the total yield now comes from the linear solve and delayed = total − prompt.

## Changes in 1.37.0

- **Ablation** (`tadf --ablate`, optionally `--exp k_RISC=…`): Duschinsky mixing, HT, spin-vibronic coupling, T2/T3
  and the energy correction switched off in turn; change of the rates and log deviation from experiment.
- **Roll-off** (`rolloff`): steady-state exciton kinetics with TTA and STA — EQE(J), J90, J50, steady-state triplet
  lifetime; k_TT can be fitted to measured points.
- **EQE decomposition** (`eqe-series`): Θ, η_out, η_exc, calculated and measured EQE and the implied γ·χ per emitter.
- **Shape descriptors** (`shape`): extents, aspect ratio, planarity, transition-dipole direction and Θ of a flat-lying
  molecule.

## Changes in 1.36.0

- **Outcoupling and EQE** (`outcouple`): dipole emission in the device stack by plane-wave expansion — air, substrate,
  waveguide + absorption and surface-plasmon channels, Purcell factor, spectral and positional averaging, η_out(Θ)
  scan; EQE = γ·η_exc·η_out with η_exc from the TADF kinetics (25 % singlets / 75 % triplets, Purcell-modified k_r).
- **Horizontal dipole ratio Θ** (`theta`): transition dipole from the Gaussian TD output; orientations from a
  deposited-film MD (with depth profile), a crystal facet (hkl) or an order parameter.
- **Vapour-deposition MD** (`film-setup`, `film-run`): host(s) and emitter in the doping ratio deposited batch by
  batch on a frozen substrate (GROMACS, resumable), then `theta --film`. The atom types of several Sobtop itp files are
  merged into topol.top (also in `md-setup`).

## Changes in 1.35.0

- **Hopping mobility with dynamic disorder** (`hopping`): for weakly coupled crystals (2|V|/λ ≪ 1, typical of
  MR-TADF emitters) the rates use ⟨V²⟩ = ⟨V⟩² + σ_V² (fast-fluctuation, non-Condon limit) with ⟨V⟩ and σ_V from
  `ceds mc / md / traj`; Marcus, MLJ or FGR; exact zero-field tensor on the crystal graph; static and dynamic mobility
  side by side, optional KMC check.
- **Solvates** (`cif-clean`): host and solvent molecules, SQUEEZE / solvent-mask voids (solvent per host), solvent-
  accessible void of the host lattice, desolvated P1 CIF.
- **GROMACS crystal MD** (`md-setup`): CIF + Sobtop itp/top → atom order by bond graph, supercell, reduced triclinic
  box, topol.top, EM/NVT/NPT/production mdp per temperature, run_md.bat / run_md.sh; the trajectory goes straight to
  `ceds traj` and then to `hopping`.
- **Second batch of jobs** (`batch2-gen`): PySOC TD at the S1 and T1 minima, four-point single points, polarizability,
  ORCA S1–S0 NACME, run_pysoc.bat.
- **Series** (`series`): table, four-panel figure and rank correlation with measured values across crystals.
- **GUI**: a command panel with generated forms for every command-line feature; larger menu and drop-down fonts.

## Changes in 1.34.0

- **Spin-vibronic RISC via T2** (`ht-read` → `ht_sv.csv`, `tadf --ht-sv`): T1–T2 linear vibronic couplings from the
  triplet gaps of the HT jobs (LVC model), second-order coupling V(S1,T2)λ/ΔE added to the S1–T1 operator, mean and
  range over random relative signs.
- **Mixed-level energies** (`hl-gen`, `hl-energies`, `tadf --energies`): ORCA STEOM-DLPNO-CCSD inputs; vertical
  corrections from ORCA STEOM / TDDFT or any table applied to the DFT adiabatic S1, T1, T2, T3.
- **Solid state**: `oniom-gen` (ONIOM QM:UFF clusters from the CIF, UFF types, optional embedding charges) and
  `--qm-atoms` (QM block of the cluster Hessian, environment fixed) in `tadf` / `spectrum`; `aggregate` (Holstein
  exciton spectra of the crystal in the one-particle approximation: Davydov splitting, H/J character, 0–0/0–1
  ratio, coherence number, FWHM, dilution for doped films, static and MD disorder; Clark–Spano ratio reproduced).
- **Low-frequency modes** (`modes`, `--curvilinear`, `--freeze-below`): mode-resolved λ, large-amplitude modes,
  leave-one-out rates; internal-coordinate displacements remove the rectilinear artefact of large torsions.
- **Uncertainty** (`tadf --unc-gap/--unc-soc/--unc-tn/--unc-ktt`): Monte Carlo intervals of k_ISC, k_RISC, the
  extracted k_RISC, τ_delayed and PLQY with the correlation functions computed once.
- **One run for transport and photophysics** (`optoel`, project template `optoelectronic`): hole/electron Marcus
  mobilities and regime, λ from fchk files, TADF rates, emission FWHM, Davydov splitting and aggregate emission.

## Changes in 1.33.0

- **Couplings from other programs** (`socnac.py`): SOC from PySOC (Gaussian TDDFT; table or CSV), ORCA (SOCME) or a
  table (`tadf --soc-file`); NAC from the Gaussian log or fchk of a TD frequency job, ORCA or a table.
- **Higher triplets in the TADF kinetics** (`tadf --e-t2/--e-t3`, optional `--t2/--t3` fchk files, `--k-tt`): S1 ⇄ Tn
  ISC/RISC by TVCF, T–T internal conversion with detailed balance, eigen-lifetimes and quantum yields, the share of
  each triplet in the RISC flux, the pre-equilibrium k_RISC, and the rates extracted as in experiments (two-state
  τ/Φ model), which reproduce the published k_r and k_RISC of N[B-N-B]N-2B/4B from their τ and Φ.
- **Herzberg–Teller derivatives** (`ht-gen`, `ht-read`, `htderiv.py`): Gaussian inputs at ±δ along selected normal
  modes (out-of-plane core modes for the SOC), Windows run script with PySOC, derivatives with state-sign alignment
  (dipole) or from |V|² (SOC); `tadf --ht-soc/--ht-dipole` with the SOC derivative transformed to the T1 modes for
  RISC (detailed balance kept).
- **Vibronic spectra** (`spectrum`, `spectra.py`): absorption, fluorescence and phosphorescence with peak, FWHM (nm,
  meV), Stokes shift, Gaussian broadening and comparison with measured spectra (CSV, PNG, JSON).
- **TVCF speed**: one Bunch–Kaufman factorization per matrix and time step, time step from the spectral content,
  stop on the damped integrand: 10–30× faster for large molecules (480 modes: 2 min per correlation function on 2
  cores, 0.5 GB), rates unchanged to 10⁻⁵ (`tests/bench_tvcf.py`).

## Changes in 1.32.0

- **External MD trajectories for CEDS** (`exttraj.py`, `ceds traj`): the thermal sampling can come from GROMACS,
  OpenMM, LAMMPS, AMBER or any other MD program, with flexible molecules, side chains and any force field (GAFF,
  OPLS-AA, CHARMM, fitted force fields). Native readers for .gro, .pdb and LAMMPS text dumps (triclinic boxes, wrapped,
  unwrapped or scaled coordinates); .xtc / .trr / .dcd / .nc through MDAnalysis or mdtraj. Molecules are assigned to
  the lattice sites of the crystal supercell from the centroid and orientation of their conjugated core, the core atoms
  are matched to the reference monomer, and the reference core is fitted in every frame; the fit RMSD (core
  deformation) is reported. In NPT runs the box fluctuation is left out of the pair coordinates. Same analysis and
  output as `ceds md` (σ_V, τ_c, TLT μ, lattice-stability check, `--frame-tlt`). Pair coordinates recovered from
  scrambled GRO, PDB and LAMMPS copies of a rigid-body trajectory agree to the precision of each format
  (`tests/test_v55.py`).

## Changes in 1.31.0

- **Excited-state rates from thermal vibration correlation functions** (`tvcf.py`): harmonic states with frequency
  changes and full Duschinsky rotation built from two freq fchk files; radiative rate and emission spectrum (FC and
  Herzberg–Teller), internal conversion (promoting modes, non-adiabatic coupling vector), intersystem and reverse
  intersystem crossing (spin–orbit coupling, FC and spin-vibronic). Commands `tvcf` (one process) and `tadf`
  (S0/S1/T1: k_r, k_IC, k_ISC, k_RISC, T1 decay, then the S1/T1 kinetics with prompt/delayed lifetimes and quantum
  yields); GUI section on the excited-state page. Checked against exact sums over vibrational states (1D and 2D,
  frequency change, Duschinsky rotation, HT, promoting modes; deviations 1e-13 to 3e-5), against the displaced-
  oscillator FGR rate and against detailed balance (`tests/test_v52.py`). 174 modes take about 2 minutes.
- **Deformation-potential band mobility** (`dp.py`): `dp-gen` writes strained cells (CIF or POSCAR) and the strain
  table, `dp` fits the elastic constant C and the deformation potential E₁, and gives the Bardeen–Shockley mobility
  (3D and 2D) and Boltzmann transport on the tight-binding band of the crystal with the DP relaxation time (no
  parabolic-band assumption). The Boltzmann code reproduces Bardeen–Shockley for parabolic bands (`tests/test_v53.py`).
- **Project files** (`*.mobilis.json`, `project.py`): `project new` (templates crystal / emitter / deformation),
  `project check` (every step parsed by the real argument parser), `project run` (logs and status per step,
  `--only`, `--start`, `--set`), `project show`. GUI: File → Save project / Open project keeps every setting of every
  page.
- **Tutorials**: six step-by-step tutorials in `docs/tutorials` with demo files in `examples/` (`tests/test_v54.py`
  parses every tutorial command and runs the ones that use the demo files).
- **pip / conda**: wheel with the data files (atomic densities were missing from the package before), entry points
  `mobilis` and `mobilis-gui`, extras `[fast]`, `[md]`, `[all]`; `environment.yml` and a conda-build recipe.

## Changes in 1.30.0

- **Quantum nuclear tunneling (Fermi golden rule over all modes).** New module `tunneling.py`: the hopping rate
  k = |V|²/ħ² ∫ dt exp[iΔG t/ħ − G(t)] with the Huang–Rhys factors of every intramolecular mode of both charge
  states (the two `*_modes.csv` files of `reorg-decomp`) and an optional classical part (outer sphere, or modes below
  `--classical-below`). It reduces to Marcus when all modes are classical and to Marcus–Levich–Jortner for one
  high-frequency mode (both within 0.2 %, `tests/test_v51.py`).
- New command `tunneling --modes X_neutral_modes.csv X_ion_modes.csv --cif X.cif --temps 100,200,300`: k_FGR/k_Marcus,
  k_MLJ/k_Marcus and the zero-field mobility (analytic tensor, optionally KMC with `--kmc`) at each temperature, written
  to CSV. `kmc --rate fgr --modes …` uses the same rates in the crystal-graph KMC (field, energetic disorder).
- The comparison page of the GUI and `compare_methods` can add the rows "FGR tensor" and "KMC (FGR)" (check box
  "quantum nuclear tunneling"), with the modes of the decomposition page.

## Changes in 1.29.1

- One language per run: with the Chinese interface, messages and help texts written in English are now shown in
  Chinese, and with the English interface the remaining Chinese messages are translated (≈ 400 new entries,
  `_cli_i18n_more.py`, including argparse's own texts and the reports of `diagnose` and frame-resolved TLT).
  `tests/test_v50.py` checks every message and help text of the code in both languages and runs `diagnose` and two
  help pages end to end, so a new message without a translation fails the tests.
- The EHT worker processes are closed at exit (no "Exception ignored ... weakref_cb" on Windows).

## Changes in 1.29.0

- **ORCA and xtb levels** for scans and active learning (`scan level --engine orca|xtb`): ORCA with any DFT method
  and basis (`--method "B3LYP D3BJ" --qc-basis def2-SVP`, free for academic use), xtb with GFN1/GFN2 (seconds per
  dimer). Monomer A is computed once (`run_mono.sh` / `.bat` → `mono.molden.input`); every dimer needs B and AB.
  The coupling is the dimer projection on the Molden files (`orca_2mkl -molden`, `xtb --molden`); the phase of B is
  aligned to the reference monomer through its p coefficients, so the signs of V are consistent over a scan as with
  the frozen ADF fragments. Batch files for bash and Windows; precheck, collect, surfaces and `ceds al` work as for
  ADF. Program paths from `ORCA_EXE` / `XTB_EXE` when not on PATH.
- **Faster EHT baseline with numba** (optional, `pip install numba`): the intermolecular overlap block runs as a
  compiled kernel with primitive screening (results equal to machine precision); without numba the numpy code is used.
  `python tools/bench_eht.py crystal.cif` measures both on your computer. `EHTBaseline` prepares monomer A and the
  basis once per surface.

## Changes in 1.28.3

- Parallel EHT baseline: the worker processes now run with one BLAS/LAPACK thread each. Before, every worker started
  as many BLAS threads as there are cores (MKL / OpenBLAS default), so with all cores in use the machine ran J × J
  threads and the parallel EHT could become slower than one process (rubrene MD couplings: hours instead of minutes).
  Batches of 50 000 or more configurations report progress. Numbers are unchanged.

## Changes in 1.28.2

- `ceds md`: the coupling statistics after the MD report every pair and, for pairs with 20 000 or more
  configurations, progress and remaining time (with a Δ-GP surface every configuration needs the EHT baseline:
  rubrene 1×12×8 has 1.4×10^5 configurations per pair). Numbers are unchanged.
- `ceds md`: trajectories are saved by default to `md_traj_<cif>_<supercell>` in the working folder together with
  their settings (temperature, supercell, MD settings, force field, charges, lattice) and reused when the same run is
  started again, so an interrupted or repeated analysis does not rerun the MD. `--rerun-md` forces a new MD,
  `--no-save-traj` keeps nothing, `--save-traj DIR` chooses the folder.

## Changes in 1.28.1

- `ceds md --frame-tlt`: the coupling statistics (Gaussian and marginal draws, shape, correlations) use about 300 MD
  frames (`--frame-stride K` sets every K-th frame; 30 ps at 20 fs gives K = 5); the frame-resolved Hamiltonians are
  the same N frames as before. Progress per bond with the remaining time.
- EHT baseline of Δ-GP surfaces: large batches (MD couplings, frame-resolved TLT) run in worker processes
  (`--jobs N`, default all CPU cores). Rubrene with a 1×12×8 supercell: the frame-TLT step falls from about 13 h to
  well under 1 h on 8 cores.

## Changes in 1.28.0

- `exciton`: singlet-exciton transport. Transition charges from a built-in INDO/S–CIS calculation or read from a
  Gaussian TD-DFT log (`--charges log`, input written with `--write-gjf`), TrESP couplings of all neighbour pairs
  of the crystal (optical screening f = 1/n²), the k = 0 Davydov splitting, Marcus exciton hopping rates
  (`--lambda`), the diffusion tensor, the diffusion length L = (2Dτ)^1/2 (`--tau`) and a kinetic Monte Carlo check
  (`--kmc`). `--md-ps` adds rigid-body MD of the crystal and the thermal statistics ⟨V⟩, σ_V of the exciton couplings.
- `ceds al --al-calib-report`: report-only check of the interval calibration. For every pair: c_LOO of each carrier,
  the fraction of standardized leave-one-out residuals within ±1.96, and the 95% half-width of σ_V for c = 1.5, 2.0,
  2.5 and c_LOO. Writes `<name>_calib_report.json`; no new round is written.
- `ceds md`: lattice-stability check at every temperature — U_eq against the crystallographic value of the CIF
  (warning above 2×), growth of U_eq between the two halves of the production run (above 1.3×), displacement of the
  molecular centres between the first and last quarter (above 0.5 Å) and, over a temperature series, U_eq/T against
  the lowest temperature (above 1.5×; a harmonic lattice has U_eq ∝ T). Flagged temperatures are marked in the
  summary and in the CSV (`U_eq_growth`, `drift_max_A`, `lattice_stable`).

## Changes in 1.27.0

- `photocond`: photogenerated carriers and photoconductivity under illumination. Input: excitation wavelength,
  absorption coefficient, film thickness and reflectance, intensity (one or several values, W cm⁻²) or pulse energy
  density, electric field, temperature, the electron and hole mobilities (given, or read from a `ceds md` result at the
  temperature), the permittivity, the exciton binding energy (`--eb`, or `--et` and `--eopt`) and the singlet-exciton
  lifetime. Output per intensity and field: exciton generation rate, free-carrier yield η (Onsager–Braun dissociation
  in competition with exciton decay, e.g. singlet fission), free-carrier generation G = η g, steady density n from
  Langevin recombination (reduction factor `--zeta`) and optional trap recombination (`--tau-trap`), carrier
  lifetime, Δσ = e n (μe + μh) and the photocurrent density. With several intensities the local exponent k of
  Δσ ∝ I^k is printed (0.5: bimolecular Langevin recombination, 1: monomolecular). `--fluence` adds the decay of Δσ
  after a short pulse. The same calculation is a new GUI page, Photoconductivity (Mobility menu): mobilities typed in
  or read from a `ceds md` result, ε from the Polarization page, a results table with the exponent k, plots of Δσ
  against intensity, η against field and Δσ(t) after a pulse, and CSV/PNG export.
- `ceds al --al-calib loo`: the calibration factor of the posterior intervals is taken for each pair from the
  standardized leave-one-out residuals of its DFT points (all symmetry images of a point are left out together;
  closed form with fixed hyperparameters and re-estimated baseline coefficients). The default remains the fixed
  factor c = 2.0; the report now lists c_LOO for every pair in both modes.
- `ceds md`: progress of the MD of each temperature every 5% of the steps, with elapsed and estimated remaining time.

## Changes in 1.26.0

- `ceds md --frame-tlt [N]`: transient localization with the Hamiltonians of N MD frames (default 24) on the MD
  supercell. On the same lattice the mobility is also computed with independent Gaussian draws N(⟨V⟩, σ_V) per bond
  (standard TLT) and with independent draws from the MD distribution of each bond type; the differences separate the
  effect of the non-Gaussian shape of the coupling distribution from that of correlations between bonds. The report
  gives skewness and excess kurtosis of every bond type and the correlation of the couplings of bonds that share a
  molecule; `<out>_frames.csv` holds the tables. The supercell needs at least 8 cells along both transport directions
  (12–16 recommended, e.g. `--supercell 12,12,2`). Not available for crystals with enantiomeric molecules.
- `db add / list / export`: coupling-surface database, one folder per crystal with the finished DFT dimers
  (`dimers.csv`, the same columns as `all_results.csv`, energy decomposition included), their coordinates
  (`structures.xyz`) and `record.json` (formula, point group, cell, space group, CCDC number, levels of theory,
  active-learning rounds and DFT points per pair, reorganization energies, MD pair statistics, μ(T), snapshot
  validation). `--no-cif` stores the cell and the deposition number without the structure file. `db export` merges the
  dimers of all crystals into one table for model training.
- Rigid-body MD: the neighbour list is built from molecular centroid distances first (same pair list, much faster for
  large supercells).

## Changes in 1.25.0

- `diagnose --uq`: the transport regime as a probability. The largest scaled EHT coupling is drawn from its error
  against B3LYP dimer projection in the four-crystal benchmark, λ and the phonon σ_J/|J| from log-normal distributions;
  the report gives P(hopping), P(transient localization), P(band-like), the 90 % interval of 2|J|/λ and the input that
  dominates the uncertainty (`--lam-rel`, `--uq-samples`, `--seed`).
- Scan projects: a scan folder deleted by hand is skipped with a warning instead of stopping `ceds`.

## Changes in 1.24.0

- Command-line help and messages in English (Chinese with `--lang zh` or `MOBILIS_LANG=zh`).
- `kmc-validate --cif`: adds the crystal-graph case (KMC against the homogenized exact solution) for any crystal.
- `examples/test_run`: complete test run with expected output; `docs/USER_MANUAL.md`: user manual and command reference.
- `diagnose`: transport regime from a CIF and the two reorganization energies in a few seconds (built-in EHT couplings and harmonic rigid-body phonons): 2|J|/λ, σ_J/|J|, interlayer/in-plane coupling ratio and π character of the frontier orbitals, with the recommended model and command.
- π frontier orbitals: EHT reports the π character of HOMO/LUMO and warns when a lone-pair σ orbital lies at the frontier (aza-aromatics); `--pi` (`eht-ti`, `kmc`, `tlt`; `pi=True` in Python) uses the highest occupied / lowest unoccupied π orbital instead.
- CIF reader accepts blank lines inside loop headers.
- Molecular frames: when the monomer (for example a gas-phase optimized structure) fits a crystal molecule poorly on its principal axes (pseudo-symmetric molecules such as mer-Alq3, whose principal moments are nearly degenerate), the frame is refined by a least-squares fit of the heavy atoms. Before, such molecules could be placed rotated by tens of degrees in the crystal (positive MD lattice energy).
- ZINDO couplings of molecules that coincide with the reference only after an improper operation (inversion/mirror images of non-planar molecules) fall back to a full dimer INDO/S projection instead of stopping.

The full change history is in [README_zh.md](README_zh.md) (Chinese).

## Tests

```bash
python tests/run_all.py          # all tests (no Gaussian/ADF needed: fake programs are used)
python tests/run_all.py --quick  # skips the slow GUI smoke test and test_v18 (~6 min less)
```

## Citing

If you use Mobilis, please cite:

> Y.-R. Shi, *Mobilis: a charge-transport and photophysics toolkit for organic semiconductors*, version 1.64.1 (2026).
> Zenodo. https://doi.org/10.5281/zenodo.23593488

and the program paper (Y.-R. Shi, J. Yang, submitted to Computer Physics Communications).

Metadata for citation managers is in [CITATION.cff](CITATION.cff).

## License

GNU General Public License v3.0 — see [LICENSE](LICENSE).
