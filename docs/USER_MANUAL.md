# Mobilis user manual

Mobilis 1.52.0 (developer: Yarui Shi, Anyang Normal University)

Mobilis computes charge-carrier mobilities of organic semiconductors from a crystal structure (CIF) or an MD
morphology. It prepares and reads Gaussian and ADF calculations, contains its own extended-Hückel (EHT), ZINDO/MOO and
polarizable site-energy models, and evaluates Marcus and Marcus–Levich–Jortner hopping (random-walk tensor, exact random
walk on the crystal graph, kinetic Monte Carlo) and transient localization theory. The graphical interface and the
command line call the same functions.

## 1 Installation

```bash
git clone https://github.com/xiaoshentu/Mobilis.git
cd Mobilis
pip install -r requirements.txt        # numpy, scipy, matplotlib (PyYAML for phonopy files, optional)
python run_gui.py                      # graphical interface
python -m mobility_tool -h             # command line
python tests/run_all.py --quick        # test suite (no Gaussian or ADF needed)
python examples/test_run/run_test.py   # test run with expected output (about 40 s)
```

Python ≥ 3.9 on Windows or Linux (tested in continuous integration); the GUI needs tkinter. Gaussian 16, ADF/AMS,
xtb and GROMACS are optional: Mobilis writes their inputs and batch scripts and reads their outputs.

## 2 Language

The command line prints help and messages in English. Chinese is selected with
`python -m mobility_tool --lang zh <subcommand> ...` or the environment variable `MOBILIS_LANG=zh`; a user who has
switched the GUI to Chinese keeps that setting on the command line. The GUI language is changed in the interface
(`python -m mobility_tool gui --lang en`).

## 3 Workflow: mobility tensor of a molecular crystal

| Step | Command | Result |
|---|---|---|
| Neighbour dimers | `crystal X.cif --cutoff 4.0 -o dimers --program gaussian` | `dimers/dimers.json` (groups, translations, point group) and Gaussian inputs `G*_A/B/AB.gjf` with `run_ti.bat/.sh` |
| Reorganization energy | `reorg-gen dimers/G1_A.gjf -o reorg --carrier both`, then `reorg-analyze reorg --json X_lambda.json` | four-point λ, IP, EA |
| Gaussian jobs | `run dimers` (or the batch files) | fchk files |
| Mobility | `mobility --dimers dimers --lam <λ> --carrier hole --dim 3 --cif X.cif --json X_mobility_hole.json` | couplings of each group, rates, random-walk D and μ, tensor symmetrized over the point group; the Deng–Goddard value for comparison |
| Angle-resolved mobility | GUI mobility window, or `mobility2d table.csv --model tensor` | μ(φ) from the random-walk tensor; `--model wen` gives the formula of Wen et al. |
| Crystal-graph KMC | `kmc X.cif --lam <λ>` | KMC tensor (with field, energetic disorder) |
| Check against exact solutions | `kmc-validate --cif X.cif` | 12 cases with exact mobilities |
| Transient localization | `tlt X.cif --carrier hole` | TLT mobility and effective masses |
| Polarization energies | `polar --cif X.cif --gjf esp/X`, then `polar --cif X.cif --neutral ... --cation ... --anion ...` | P±, solid-state IE/EA, site-energy differences |

Semiempirical couplings (`eht-ti`, `zindo`) can be calibrated against about 20 DFT dimers chosen across the |J|
distribution (`morph --export-dimers --calib-pairs 20`, then `--calibrate`).

## 4 Angle-resolved mobility

For hops of rate W_i along r_i the carrier stays on a site for τ = 1/ΣW and takes hop i with probability P_i = W_i τ.
The diffusion tensor is D = ½ Σ W_i r_i r_iᵀ, and its projection gives μ(φ) = e/(2k_BT) Σ W_i r_i² cos²γ_i cos²(θ_i − φ)
(default). The formula of Wen et al. replaces W_i by W_i P_i; on a one-dimensional chain it gives half of the correct
mobility (`mobility --lam 0.2 --path 5.0,30,2` prints both). The closed formula is exact when every hop has a partner
of the same rate in the opposite direction (molecules on inversion centres); otherwise Mobilis solves the homogenized
rate equations on the crystal graph, the long-time limit of the KMC.

## 5 Output files

* `dimers.json` — dimers of the reference molecule: group, centroid vector, translation, symmetry fingerprint; groups; crystal point group.
* `*_lambda.json` — four-point energies, λ for holes and electrons, IP and EA.
* `*_mobility_hole/electron.json` — for each pathway r, J, rate k and P; D and μ from the random walk; `mobility_DG_cm2_Vs` (Deng–Goddard, for comparison); the tensor and its principal values.
* `kmc_validation.csv` — case, exact μ, KMC μ, statistical error, deviation, z.

## 6 Tests

`tests/run_all.py` runs 38 scripts. External programs are replaced by simulated executables (`fake_programs.py`,
`fake_adf.py`, `fake_fchk.py`) that write outputs in the formats of Gaussian 16, ADF 2016 and formchk, so every workflow,
including job submission, resumption and collection, runs without licensed software. `examples/test_run` reproduces the
results of the program paper and compares them with stored output.

## 6a Orbital figures, hole–electron analysis, geometry change

```
mobilis orbital-fig S0.fchk --orbitals HOMO-1,HOMO,LUMO,LUMO+1 --cubes      # figure + cubes + .vmd/.pml
mobilis hole-electron S0.fchk S0_td.log --state 1 --cubes                 # Sr, D, H, t, Δσ
mobilis geom-diff S0.fchk S1.fchk T1.fchk                                  # RMSD, displacement, bonds
```

`orbital-fig` interpolates the cube 2× (cubic spline), extracts the isosurface by marching cubes with gradient normals and
smooths it (Taubin); the default isovalue encloses 80 % of |ψ|² (`--iso-frac`), so all orbitals are drawn on the same
footing. The overlap ∫|φ_H||φ_L| and the centroid distance are printed: MR-TADF emitters typically give 0.5–0.7 and < 2 Å.
`hole-electron` needs the TD output with the configurations (add `iop(9/40=4)` to print all coefficients); t > 0 means
separated hole and electron (CT). `geom-diff` fits on heavy atoms by default (`--all-atoms-fit`).

## 6b The molecule in its crystal: Hirshfeld surface and crystal-field excitation energies

```
mobilis hirshfeld crystal.cif                         # d_norm map, fingerprints, contact percentages
mobilis embed-gen --cif crystal.cif --out emb         # step 1: H-only optimization + CHELPG (Gaussian)
mobilis embed-gen --out emb                           # step 2: TD in the crystal field and in the gas phase
mobilis embed-gen --out emb                           # step 3: shifts of the excitation energies, ΔEST
```

The Hirshfeld surface is the 0.5 isosurface of w = ρ_mol / Σρ built from spherical free-atom densities; d_norm < 0 (red)
marks contacts shorter than the sum of the van der Waals radii. A large C···C fraction with its fingerprint near
d_i ≈ d_e ≈ 1.8 Å indicates π–π stacking (aggregation, excimers), small C···C with C···H "wings" a herringbone packing.
In `embed-gen` the environment molecules within `--radius` are replaced by point charges at their nuclei; the central
molecule keeps an ordinary wavefunction, so its fchk can be analysed with hole-electron and orbital-fig. Geometry
optimization in the crystal (emission, rates) needs the van der Waals interaction as well: use oniom-gen for that.

## 6c ω tuning, solvent, variable temperature

```
mobilis omega-gen S0.fchk --name PTZBN1 --omegas 0.08:0.24:0.02 --outdir tune     # 9 inputs, 3 single points each
mobilis omega-read tune/PTZBN1                    # J(ω), ω*, omega_tuning.png and the --method string
mobilis batch1-gen S0.xyz --name PTZBN1 --method "wb97xd/6-31g(d) iop(3/107=0145000000,3/108=0145000000)" \
        --solvent toluene                         # ω and solvent are carried into batch2-gen and the ORCA inputs
mobilis tadf ... --exp-temp expT.csv              # columns: T, k_RISC, k_ISC, k_r, tau_d (μs), tau_p (ns), PLQY
```

Tuning is normally done in the gas phase; `--solvent` in omega-gen gives screened tuning, a different scheme.

## 6d Doped films: site energies and exciton hopping

```
mobilis site-charges-gen jobs                     # 17–21: CHELPG charges of S0, S1, T1, cation, anion (after 01)
mobilis film-sites --gro film.gro --species HOST=jobs/mCBP GST=jobs/PTZBN1 --guest GST \
        --gas GST:IP=6.0,EA=0.3,S1=2.70,T1=2.61 --radius 30
mobilis film-exciton --gro film.gro --species HOST=jobs/mCBP GST=jobs/PTZBN1 --guest GST \
        --sites film_sites.json --mu-s1 jobs/PTZBN1/PTZBN1_02_S1_optfreq.log
```

film-sites: energy change ΔE = film − gas of every sampled molecule (static charges + Thole induction, periodic in x, y);
σ of each state, solid-state IP / EA, trap depths of the emitter in the host and the inhomogeneous FWHM (2.355 σ, also
convolved with `--spectrum`). film-exciton: Förster (S1, point dipoles screened by 1/n²) and Dexter (T1, V = 2 t_H t_L /
ΔE_CT from EHT couplings) Marcus rates between emitters, KMC diffusion coefficient, diffusion length and k = 8πDa.
`morph` / `polar` remain the tools for single-component amorphous charge transport.

## 6-0 The interface

The functions are grouped by property, as in MedeA or AMS: **Charge transport (mobility)**, **Photophysics
(emission / TADF)**, **Films and devices**, **Structure** and **Jobs**. Each has a menu (structure tools under
Build → Structure tools, Gaussian / ADF / batch jobs under Compute) and a coloured toolbar button; Window → Module
overview (or the toolbar) shows all of them as cards. The domain menus have three levels (domain → group → page or
command). Interactive pages open their own window; every command opens a calculation window of its own (required
parameters first, optional ones folded; Run, Copy command line). The command panel with all commands (filter by
domain) remains available.

Crystal view: right / left drag rotates, wheel zooms, middle drag pans; *Reset view* fits the structure to the
window. Display options: style, background (dark blue, dark grey, white, light grey, black), perspective, hydrogens,
atom numbers, **hide solvent molecules** and **short contacts** (dashed lines between atoms of different molecules
closer than the sum of their Bondi radii). The cell edges from the origin are coloured a (red), b (green), c (blue).
For figures, use *Hirshfeld surface and publication figures → Single column 8.5 cm / Double column 17.8 cm*
(300 dpi, white background, orthographic projection; the current view direction is kept).
Packing: *Along the π stack* finds the nearest neighbour whose mean plane (fitted to the core atoms) is parallel
within |n·n'| ≥ 0.85 at an interplanar distance of 3.0–4.2 Å and looks down the centroid vector, so the overlap of
the stacked molecules is visible; the log gives the centroid distance, interplanar distance and slip. *Extend along
a / b / c* shows three cells along one axis; *π stack column* shows seven molecules of the stack from the side.
In the neighbour cluster (after *Search dimers*) the dimers are linked to the reference molecule and labelled with
their group, centroid distance and, after *EHT → μ*, J_h and J_e. *Show Hirshfeld surface* draws the surface of the
selected molecule coloured by d_norm (red: contacts shorter than the vdW sum), d_e or d_i.

## 6e Job status and the emitter report

```
mobilis status MR11                                # every job: done / imag / error (reason) / running / stopped / pending
mobilis status MR11 --merge-from D:\MR11_serverB   # first copy the finished outputs of the second server
mobilis emitter-report MR11\PTZBN1 --levels S1=2.67,T1=2.51 --soc S1T1=0.27,S1T2=1.7 \
        --exp k_r=5.49e7,k_ISC=1.52e8,k_RISC=1.11e5,tau_p_ns=4.8,tau_d_us=33.5,PLQY=0.98,peak_nm=490,fwhm_nm=41
```

`status` reads the output next to every input (.gjf/.com → Gaussian, .inp → ORCA). An unfinished output written to
in the last 30 minutes (`--running-min`) counts as running, otherwise as stopped. With `--merge-from`, an output is
copied only when it is finished and the local one is not (with its fchk); inputs and chk files are not touched.

`emitter-report` picks the energies by what has finished: with the STEOM output at the S1 geometry and job 06 the
STEOM-corrected adiabatic energies and f(S1) from STEOM; otherwise the measured levels of `--levels` (T2 from the
vertical T2 − S1 of job 06 or `--t2-gap`), marked as preliminary. SOC from ORCA job 15 when it has finished, else
`--soc`. The 68% intervals come from the Monte-Carlo sampling of the gaps (`--unc-gap`), the SOC (`--unc-soc`) and
Tn − T1 (`--unc-tn`).

Program versions. `status` prints the program version of every output (Gaussian revision and platform, e.g.
`G16 A.03 (Windows)` / `G16 C.01 (Linux)`, from the header of the log; `ORCA 6.1.1`), also in job_status.csv, and
warns when one molecule mixes Gaussian revisions. `emitter-report` lists the version of every result it uses
(from the .fchk / outputs) and warns when S0, S1 and T1 — combined in the vibronic calculation — come from different
revisions. The platform alone does not change the results; the revision can (defaults, numerical details).

## 6e″ Imaginary frequencies: reopt-gen

```
mobilis reopt-gen PTZBN3_03_T1_optfreq.out NPB_01_S0_optfreq.log --outdir reopt
```

For every Gaussian opt+freq output with imaginary frequencies, a re-optimization input `<mol>_NNb_<state>_reopt.gjf`
starts from the final structure displaced along the imaginary mode(s) (`--amp`, default 0.1 Å; `--reverse` for the
other direction) with `opt=(readfc,tight)` reading the force constants from the old chk (same folder; with only the
fchk run unfchk first; `--calcfc` if the chk is gone). Two cases: a **symmetric saddle** — the optimization kept a
point group (e.g. Ci for a molecule on a crystallographic inversion centre) and the imaginary mode breaks it —
gets `nosymm` (otherwise Gaussian symmetrizes the start back), and the jobs that use the structure must be redone;
a **flat mode** (C1) is a soft torsion not converged with the default criteria, and only that structure is
re-optimized. `batch1-gen` adds `nosymm` when the start structure itself is symmetric (`--keep-symmetry` to keep the
symmetry), which avoids the symmetric saddle from the beginning.

## 6e⁗ Inputs without a checkpoint: inline-geom

```
mobilis inline-geom CNBN/CNBN_06_S1geom_soc.gjf CNBN/CNBN_07_T1geom_soc.gjf
```

An input that continues from another job (%oldchk + geom=check, guess=read, opt=readfc) runs only where that job's
chk is. `inline-geom` writes `<name>_nochk.gjf` (or into `--outdir`, or over the input with `--in-place`) with the
geometry written out, taken from the output (.log / .out) or .fchk named like the %oldchk next to the input
(`--source` for another file). %oldchk, geom=check and guess=read are removed (the SCF then starts from the default
guess: for hard ions add `scf=(xqc)`); opt=readfc is dropped, or becomes calcfc with `--calcfc`; charge,
multiplicity, line endings (CRLF / LF) and anything after the molecule section are kept. A source that did not end
normally, or whose optimization has not converged, is reported. Use it when a job moves between machines — copying a
chk is not possible across platforms, and unfchk can fail between Gaussian revisions.

## 6e‴ Transport inputs and the harmonic check of film-lambda

`mobilis batch1-gen NPB.cif --name NPB --transport --nproc 48 --newline lf` writes the 11 inputs the transport
pipeline reads (01 S0; 04/05 ions from the S0 minimum; 08–11 four-point single points; 12 polarizability; 17/20/21
CHELPG charges). Jobs after 01 read their structure via %oldchk: submit them after the job they name, in the same
folder.

`film-lambda` reports the harmonic λ next to the four-point λ with their ratio (`harmonic_ratio`), the RMSD and the
largest displacement between the neutral and ion minima and the three largest mode contributions. More than 1.5×
apart is reported as a strong deviation, more than 2× as unreliable: aryl torsions of tens of degrees or a
conformational change between neutral and ion are not small harmonic displacements (NPB hole 0.88 vs 0.26 eV; TAPC
electron 13 vs 0.24 eV, RMSD 1.0 Å). λ is always the four-point value when 08–11 exist; the MLJ quantum / classical
split still comes from the harmonic modes and is then indicative. Before the projection, topologically equivalent
atoms of the ion (the H of a methyl group, the ortho atoms of a flipped ring) are relabelled when that lowers the
RMSD and keeps the bond graph.

`risc-rank` gives each Spearman ρ a one-sided permutation p-value (exact up to eight molecules; with four, even ρ = 1
gives p = 1/24), warns when the SOC file belongs to a calculation whose triplets do not correspond by number to the
levels file, and `--dest-exp NAME=ΔE_ST` adds the measured gap as a descriptor.

## 6e′ Ranking k_RISC of a series

```
mobilis risc-rank --mol DPA-B2 DPA-B2_V.log DPA-B2_soc.out --mol DPA-B3 DPA-B3_V.log DPA-B3_soc.out ... \
        --k-exp DPA-B2=8.0e4 DPA-B3=4.0e5 DPA-B4=2.29e6 Cz-B4=3.0e5 --ref DPA-B2=B2_lit.txt ... --set DPA-B4:T2=3.12
```

Does a set of computed levels rank the measured k_RISC correctly? Levels S1, T1 … T3 from a Gaussian TD(50-50)
output, an ORCA TDDFT / STEOM output or a table (`S1 3.26`); ⟨S1|H_SO|Tn⟩ from ORCA (DOSOC), PySOC or a table
(`S1, T2, 1.12`). Each triplet converts to S1 with a Marcus rate (V²/3 with the root-sum-square SOC; the three
sublevels equally populated), the triplets are in thermal pre-equilibrium, and k_RISC = Σ p_n k_n with the share of
each channel. λ of the conversion is not known from vertical levels and is scanned (`--lam`, default 0.05 0.1
0.2 eV). The ranking is judged by Spearman ρ against `--k-exp`, next to simple descriptors (−ΔE_ST, −|E(T2) − E(S1)|,
SOC(S1–T2)). `--ref NAME=file` ranks literature values (e.g. SCS-CC2 levels and PySOC couplings) as a second set and
supplies the SOC of molecules given without one; `--set NAME:T2=…` / `NAME:SOC_T2=…` are what-if values. Absolute
rates are indicative only (vertical gaps, no vibronic structure); `tadf` / `emitter-report` give the full rates.

## 6f Static disorder of the levels in a film

```
mobilis tadf --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk ... --disorder film_sites.json --disorder-res GST
mobilis tadf ... --disorder sigma:S1=0.05,T1=0.05,T2=0.03,rho=0.95 --disorder-center
mobilis emitter-report MR11\PTZBN1 ... --disorder film_sites.json
```

A measured transient is the sum over many molecules with different environments. Each site gets its own ΔE_ST and
S1–Tn gaps (k_r ∝ E_S1³); the ensemble transient is analysed like a measurement: τ_p from the prompt decay, the
delayed window starts when the prompt components are below 1% of the delayed intensity, τ_d from a
single-exponential fit over three decades, Φ_p / Φ_d from the time split. Because the delayed decay of a disordered
ensemble is not single-exponential, the intensity-weighted and the initial delayed lifetime are also given; the
resulting range of k_RISC shows how much the extracted value depends on the fit window.
film-sites has no T2 charges: `--t2-shift none` (default) treats T2 as a local MR state without charge
redistribution. Use `--disorder-center` when the levels already refer to the film (measured), so that only the
spread is applied; leave it off for gas-phase (STEOM) levels so that the mean film − gas shift is included.

## 6h Duschinsky rotation and emitters with soft aryl torsions

The default harmonic model maps the final-state modes onto the initial ones with the rectilinear Duschinsky matrix
J = L_fᵀL_i. When a molecule carries freely rotating aryl groups (diphenylamino, N-phenyl, mesityl), the lowest modes
of S0 and S1 are torsions that the rectilinear transformation mixes strongly (|J_kk| ≈ 0.04–0.2 for PTZBN3); the
correlation function then broadens the bands far beyond the measured width. Freezing the displacements of these modes
does not help (the width comes from the mixing, not the displacement).

`--duschinsky none` pairs each initial mode with the final mode it overlaps most (an assignment that maximizes
Σ J_kl²) and sets J to the identity; frequency changes and displacements are kept. Combined with `--curvilinear`
(displacements in internal coordinates, so a torsion stays a torsion) this is the recommended model for MR-TADF
emitters with peripheral aryl groups; `emitter-report --vib-model mr` sets both. Check: PTZBN1/2/3 fluorescence FWHM
217 / 230 / 144 meV against 212 / 218 / 170 meV in toluene (full model 325 / 929 / 710 meV). `modes --duschinsky none
--curvilinear` gives the per-mode λ of the same model. Report which model was used; compare both in the SI.

Since 1.57 the internal coordinates include two linear-bend components for every near-linear unit (C–C≡N, alkynes);
without them the curvilinear displacement of cyano emitters was distorted (CNBN: FWHM 129 meV, now 48 meV against
66 meV in toluene). Molecules without linear units are unchanged.

**Reading the width.** A vibronic sideband close to the 0-0 peak can sit near half height; the FWHM then jumps by a
factor of two when the sideband's top moves a few per cent (CNBN, full model: 68 meV at 0.55 of the maximum, 109 at
0.50, 128 at 0.45). `spectrum` therefore also prints the main-peak width (the side that runs into a shoulder above
0.4 is replaced by the mirrored half-width of the other side), the widths at 0.55 / 0.45, the shoulders, and a note
when the FWHM is unstable; and the λ of the modes below 200 cm⁻¹ with the broadening they give each vibronic peak
(displaced-oscillator estimate) and the soft modes with S > 0.5. Compare spectra by shape, not by the FWHM alone.

## 6i Energetic disorder and its spatial correlation in a film

```
mobilis site-disorder --gro final_frames.gro --species HST=jobs/mCBP GST=jobs/PTZBN1 --frames 10 --out film_sd
mobilis site-disorder --gro final_frames.gro --species HST=jobs/mCBP --mode static --static-corr   # fast screen
```

Every molecule (or `--res`, `--max-sites` per frame) gets the energy change ΔE of film-sites: Δq in the potential of
the permanent charges plus the induction energy of the Thole dipoles (cross and polarization terms), cluster radius
`--radius`, periodic in x, y. Deviations δE are taken from the mean of the same residue, so the offset between host
and guest (a trap) is not counted as disorder. Output per state:

- σ (all values), σ_static (σ of the frame-averaged energy of each molecule) and σ_dyn (fluctuation around the own
  average). Fast intramolecular and packing fluctuations average out during a hop, so the Gaussian disorder model and
  the KMC take σ_static; with few frames σ_static still contains σ_dyn²/N_frames.
- widths of the static, cross and pol terms (which part of the disorder comes from permanent multipoles and which from
  induction).
- C(r) = ⟨δE_i δE_j⟩/σ² by centroid distance; the first shell is cut at the first minimum of the pair distribution
  (`--r-nn` to set it); a correlation length ξ from an exponential fit of the continuous decay after the first shell.
  Dipolar hosts give long-range correlation (correlated disorder model); induction alone gives short-range.
- σ_ΔE of neighbouring sites, compared with √2σ: the hopping rates depend on energy differences, so correlation makes
  the effective disorder smaller than σ suggests.
- the zero-field GDM factor exp[−(2σ/3k_BT)²].

`<out>_sites.csv` lists frame, residue, molecule, centroid and site energies; it is the input for a KMC with the
computed (correlated) energies instead of random Gaussian ones. Use the polarizability and ESP charges of the batch
folders (12, 17–21); with built-in charges the result is only qualitative.

## 6i′ Speed and accuracy of the polarizable site energies

The induced dipoles of a cluster of radius R (≈ 2500 atoms at 20 Å in an organic film) are found by conjugate
gradients. `--r-dd` truncates the dipole–dipole tensor (sparse matrix; the field of the charges stays complete) and
`--r-pol` limits the self-consistent zone, beyond which each atom gets μ = αF from the charges and the inner dipoles,
scaled by (ε + 2)/3ε (Clausius–Mossotti ε from the polarizability density) for the missing mutual screening.

| setting | s per site* | rms deviation hole / electron (meV) |
|---|---|---|
| dense, R = 20 Å | 10.2 | 2.5 / 3.3 |
| r_dd = 10 Å, R = 20 Å (site-disorder default) | 1.05 | 2.8 / 3.2 |
| r_dd = 8 Å, R = 20 Å | 0.73 | 3.3 / 3.2 |
| r_dd = 10 Å, R = 25 Å | 3.2 | 1.6 / 1.4 |
| r_pol = 15 Å, R = 20 Å | 2.0 | 2.5 / 2.6 |
| r_pol = 12 Å, R = 20 Å | 0.67 | 6.7 / 2.7 |

*2 cores; heptacene film at 0.08 atoms Å⁻³, reference dense R = 25 Å, deviations after removing the mean offset
(σ of the reference 17 / 9 meV). The offsets (up to ~0.1 eV) are equal for all sites of one charge: use the dense
solver for absolute solid-state IP / EA (film-sites default), the sparse one for σ, C(r) and the KMC.

## 6j Transfer integrals of a film

```
mobilis film-couplings --gro final_frames.gro --species HST=jobs/mCBP GST=jobs/PTZBN1 --frames 10 --out film_j \
        --export-dimers dimers --calib-pairs 20                  # Gaussian projection inputs of 20 pairs
mobilis film-couplings --gro final_frames.gro --species HST=jobs/mCBP GST=jobs/PTZBN1 --frames 10 --out film_j \
        --pairs film_j_pairs.csv --calibrate dimers              # after the dimer jobs: J ← k·J_EHT
```

Neighbours: shortest heavy-atom distance below `--cutoff` (4 Å), periodic in x, y. J_eff from the built-in EHT
(overlap-corrected). `--geometry qm` (default) superposes the reference geometry of each species onto every MD
molecule and rotates its orbitals, so J reflects the packing only — the usual choice with a classical force field,
whose intramolecular geometry is not reliable for couplings. `--geometry md` uses the MD coordinates (H atoms needed)
and includes intramolecular motion; J is sensitive to 0.01 Å changes where contributions cancel, so compare both.

Reported per carrier: rms J and the median |J|; per pair type (host–host carries the transport in a doped film,
host–guest decides trapping and escape); ln|J| = a − β d over the shortest distance d; std(ln J²) over the neighbour
pairs and the GDM off-diagonal parameter Σ = std(ln J²)/√2 (depends on the cutoff: report it); neighbours per molecule
and the fraction of molecules without a pair above 1 meV (isolated sites limit percolation). With several frames,
pairs are followed by molecule indices and image (stable when a molecule crosses the boundary): σ_J/|⟨J⟩| and
⟨J⟩²/⟨J²⟩. Non-adiabatic hopping rates need ⟨J²⟩, which exceeds ⟨J⟩² when J fluctuates (Troisi & Orlandi 2006).

Calibration: EHT gets the shape of J right but not the scale. `--export-dimers` writes the dimers (same geometry as
the EHT) for 20 pairs spread over the |J| range; `--calibrate` fits |J_DFT| ≈ k|J_EHT| per carrier (R² and errors
printed) and replaces the reference pairs by their DFT values. `--scale-h/--scale-e` apply a known k.
Hosts with degenerate frontier orbitals (benzene, triphenylene-type cores) are flagged; use Σ|J|² over the degenerate
set from DFT for them.

`<out>_pairs.csv`: frame, i, j (molecule indices as in site-disorder with the same --species), residues, image,
centroid vector, shortest distance, J_hole, J_electron (meV) — with `<out>_sites.csv` of site-disorder the input of
the KMC step.

## 6k Mobility of a film from computed site energies and couplings

```
mobilis site-disorder  --gro film.gro --species HST=jobs/mCBP GST=jobs/PTZBN1 --frames 10 --out film
mobilis film-couplings --gro film.gro --species HST=jobs/mCBP GST=jobs/PTZBN1 --frames 10 --out film_cpl
mobilis film-kmc --sites film_sites.csv --pairs film_cpl_pairs.csv --lam HST=0.16 GST=0.12 --lam-out 0.10 \
        --gas HST:IP=6.1,EA=1.8 GST:IP=5.7,EA=2.6 --fields 1e4 1e5 3e5
```

Site energy of a carrier on molecule i: hole IP_gas + ΔE(cation), electron −EA_gas + ΔE(anion) (ΔE from
site-disorder). The gas-phase values are only needed when hosts and guests are mixed — they set the trap depth.
λ_int per species (pair: the mean), λ_out for the environment (step 4); with `--frame-mode average` (default) the
energies are averaged per molecule (static disorder) and J² per pair over the frames (absent in a frame = 0).

Rates: MLJ at finite temperature (default; one effective mode ħω, `--hw`), Marcus, Miller–Abrahams. The finite-T
form keeps detailed balance; the T = 0 MLJ formula found in many papers does not, and then the carriers do not reach
the Boltzmann occupation — trap release is underestimated by orders of magnitude.

Zero field: single carrier on the network, periodic in x and y. The walk is reversible, so the mobility tensor
follows exactly from the corrector χ of Σ_j π_i k_ij (r_ij + χ_j − χ_i) = 0 and D = ½ Σ π_i k_ij u u (homogenization).
This replaces KMC for the zero-field value: KMC needs very long runs when the occupation sits in a few deep sites
(trap excursions give an MSD offset that MSD/t dilutes only slowly). `--fields` gives μ(F) along x and y from the
exact stationary master equation; `--kmc` adds KMC checks (zero field from the MSD slope).

Diagnostics: equilibrium occupation per species (a guest with 95% of the occupation is a trap), the equilibrium
energy compared with −σ²/kT of a Gaussian DOS, the effective number of occupied sites 1/Σπ² (below ~20 the result
depends on a few sites: take a larger film or more frames), the occupation of the largest connected cluster
(percolation). Controls: μ with all energies of a species equal (effect of energetic disorder) and with the energies
shuffled within each species (effect of the spatial correlation; geometric mean of 5 shuffles).

Limits: in-plane mobility of one carrier, no Coulomb interaction between carriers, no z periodicity (the film is a
slab). Transport across the film and the extraction for TOF / SCLC are step 6.

## 6l Reorganization energies for film-kmc

```
mobilis site-disorder --gro eq_frames.gro --species HST=jobs/mCBP GST=jobs/PTZBN1 --geometry qm --out eq
mobilis film-couplings --gro eq_frames.gro --species HST=jobs/mCBP GST=jobs/PTZBN1 --out eq_cpl
mobilis film-lambda --species HST=jobs/mCBP GST=jobs/PTZBN1 --sites eq_sites.csv --pairs eq_cpl_pairs.csv --out lam
mobilis film-kmc --sites film_sites.csv --pairs film_cpl_pairs.csv --lambda-json lam.json --fields 1e5
```

Internal λ: four-point λ = [E₊(R₀) − E₊(R₊)] + [E₀(R₊) − E₀(R₀)] from 01, 04, 08, 10 (electron: 01, 05, 09, 11);
without the single points the harmonic value from the normal modes of 01 and 04 / 05 (both shown when available —
a large difference means anharmonic soft modes). Unfinished outputs (no Normal termination) are ignored. MLJ split:
the normal-mode decomposition sorts λ by frequency; modes above `--cutoff-cm` (1000) form one quantum mode with
ħω_eff = Σλ_kω_k/Σλ_k, the rest (torsions, butterfly modes) is classical and added to λ_out in the rate. The
four-point total is split in the same proportions.

Outer λ: nuclear polarization of the film (reorientation, intermolecular vibrations) makes the energy gap of a pair
fluctuate; in linear response λ_out = ⟨δΔE_ij²⟩/2kT. Electronic polarization is instantaneous and already in the site
energies. Use equilibrium frames (e.g. 20–50 snapshots of the final relaxation at T); with 10 frames the variance has
a relative error of ~45%. `--geometry qm` in site-disorder keeps the intramolecular vibrations of the force field
(already in λ_int) out of the gap. The output also gives σ_dyn and the estimate for uncorrelated neighbours
2σ_dyn²/2kT: their ratio shows how strongly the fluctuations of neighbours are correlated.

## 6n One batch file for a film

```
mobilis film-workflow --gro eq_frames.gro --species HST=jobs\mCBP GST=jobs\PTZBN1 --z-period auto --trim-z 10 \
        --frames 20 --tof-thickness 100 1000 --tof-fields 1e5 5e5 1e6 --sclc-thickness 100 --outdir film_run
```

Writes `film_run\run_film.bat` (GBK, CRLF) with the four commands of 6i–6m: site-disorder (`--geometry qm`, used for
the KMC and for λ_out), film-couplings (prefix `<prefix>_cpl`), film-lambda, film-kmc. A step whose result file
exists is skipped (delete it to recompute); output goes to `film_workflow.log`. `--mobilis-dir` sets PYTHONPATH when
Mobilis is not installed; `--nopause` for queues; `--jobs N` runs site-disorder with N worker processes (about the
number of physical cores; identical results). The DFT calibration of the couplings needs the dimer jobs and is
not part of the batch file.

## 6o Temperature dependence μ(T)

```
mobilis film-kmc --sites f_sites.csv --pairs f_cpl_pairs.csv --lambda-json lam.json \
        --temperatures 200 225 250 275 300 325 350
```

The exact zero-field mobility at each temperature for the frozen film: site energies, ⟨J²⟩ and λ_out are those of the
MD temperature (λ_out = ⟨δΔE²⟩/2kT does not depend on T for classical fluctuations); the rates (including the Bose
occupation of the MLJ mode) and the Boltzmann occupation change. The result is fitted as experimental μ(T) is:
GDM ln μ = ln μ∞ − (2σ/3kT)², correlated disorder (3σ/5kT)², Arrhenius E_a, and ln μ = a − E_a/kT − (2σ/3kT)²
(three parameters; unstable over a narrow range). Compare the fitted σ with the computed DOS width printed next to
it, and with the σ reported from experimental μ(T): the GDM coefficient holds for Miller–Abrahams rates and
uncorrelated disorder, so with reorganization energy and correlation the fitted σ is not the DOS width. At low T the
carrier relaxes into few deep sites; points with fewer than 20 effective occupied sites (finite size) are left out of
the fits. Lattice checks (test_v89): Marcus without disorder gives E_a = λ/4 − 3/2 k T̄; Miller–Abrahams with
σ = 60 meV gives σ_GDM within 30% of σ. `--rate mlj0` (T = 0 Jortner) shows the effect of the missing detailed balance.

## 6m Across the film: z periodicity, time of flight and SCLC

```
mobilis site-disorder  --gro film.gro --species HST=jobs/mCBP --z-period auto --trim-z 10 --out f
mobilis film-couplings --gro film.gro --species HST=jobs/mCBP --z-period auto --trim-z 10 --out f_cpl
mobilis film-kmc --sites f_sites.csv --pairs f_cpl_pairs.csv --lambda-json lam.json \
        --tof-thickness 100 1000 --tof-fields 1e5 2.5e5 5e5 1e6 --sclc-thickness 100
```

z periodicity. A deposited film is a slab; transport across it (the device direction) needs a periodic cell along z.
`--z-period box` uses the box of a 3D-periodic MD; `auto` removes the surface layers (`--trim-z`) and stacks the rest
with the period t + d (centroid span plus the mean spacing, d³ = A (t + d)/N) — an artificial interface: check the
contact distance printed by film-couplings (< 2.5 Å: atoms clash; much larger: a gap), or give the period in Å. Use
the same options in both commands (the molecule indices of the two CSV files must match).

Time of flight. The device is the cell repeated to the thickness; carriers start in the bottom 1 nm (not thermalized,
as photogenerated carriers) and are collected at the top. The first-passage moments are exact (sparse linear
systems); the photocurrent comes from the Laplace transform of the master equation, inverted numerically (accurate
to ~10⁻¹² of the peak; the tail below is cut). μ from the mean transit time, from t½ and from the intersection of the
asymptotes (the usual experimental choice for dispersive transients). Thin devices give higher μ (carriers have not
relaxed in the DOS); compare several thicknesses with the experimental one. The same cell is repeated: its disorder
is periodic in z — use a cell thicker than the correlation length.

SCLC. μ(F, n) comes from the mean-field master equation with site exclusion (filling of the tail states raises μ at
high density, the effect behind the extended Gaussian disorder model). The single-carrier device is solved with
drift–diffusion + Poisson using that table and the generalized Einstein relation, ohmic contacts with the Fermi level
`--sclc-barrier` below the centre of the DOS. The J–V curve is then analysed as an experimentalist would: Mott–Gurney
where the slope is ≈ 2, Murgatroyd on the high-voltage part. Compare these extracted values, not the table, with the
measured SCLC mobility. ε_r (default 3.0) and the barrier are assumptions; report them.

## 6g Low-frequency modes in the environment

```
mobilis spectrum --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --env-cage 100 --env-below 70     # uniform cage (scan ω_env)
mobilis lowmode-env --s0 S0.fchk --traj film_md.gro --res GST --ref gas_md.xyz --below 200 --out env.json
mobilis tadf ... --env-modes env.json            # also spectrum / emitter-report --env-modes
```

The cage is a harmonic restraint ½ Σ κ_k [u_kᵀ(y − y_S0)]² along the S0 modes u_k below the cutoff, added to the
Hessian of every state; each minimum moves towards S0 by (H + K)⁺K(y − y_S0). For one displaced mode this gives
ω'² = ω² + κ and λ ∝ ω²/ω'². `--env-cage ω_env` uses κ = ω_env² for all modes below `--env-below` (one parameter
for sensitivity scans); `lowmode-env` takes κ per mode from the variance of the S0-mode coordinates in MD:
ω_eff² = k_B T/⟨δQ²⟩, and with `--ref` ω' = ω (⟨δQ²⟩_ref/⟨δQ²⟩_env)^½ so that the force field enters only as a
ratio. The trajectory atoms must follow the order of the fchk (film-setup / md-setup build it so).

## 7 Command reference

```text
usage: mobility_tool [-h] [--version]
                     {reorg-gen,reorg-analyze,ti-gen,ti-calc,mobility,reorg-decomp,adf-gen,adf-read,crystal,ipea,orbitals,fcht-gen,fcht-read,mobility2d,mobility3d,excited-gen,excited-read,rmsd,orbcomp,run,eht-ti,compare-ti,kmc,strain-scan,db,photocond,diagnose,tlt,vibronic,kmc-validate,scan,ceds,polar,morph,zindo,cif2gro,gui} ...

Mobilis — charge transport and photophysics of organic semiconductors

positional arguments:
  {reorg-gen,reorg-analyze,ti-gen,ti-calc,mobility,reorg-decomp,adf-gen,adf-read,crystal,ipea,orbitals,fcht-gen,fcht-read,mobility2d,mobility3d,excited-gen,excited-read,rmsd,orbcomp,run,eht-ti,compare-ti,kmc,strain-scan,db,photocond,diagnose,tlt,vibronic,kmc-validate,scan,ceds,polar,morph,zindo,cif2gro,gui}
    reorg-gen           Generate Gaussian inputs for four-point reorganization energies
    reorg-analyze       Read Gaussian outputs and compute the reorganization energy
    ti-gen              Generate Gaussian inputs for transfer integrals (A, B, AB)
    ti-calc             Transfer integrals from fchk files
    mobility            Mobility from Marcus theory
    reorg-decomp        Reorganization-energy decomposition: normal modes (Huang-Rhys) / internal
                        coordinates / atoms
    adf-gen             Generate ADF fragment-orbital inputs for transfer integrals
    adf-read            Read ADF transfer integrals (adf.rkf / TAPE21 / dmpkf text)
    crystal             Find neighbour dimers in a CIF and write the inputs
    ipea                Compute IP/EA/HEP/EEP/reorganization energies
    orbitals            Read HOMO/LUMO from fchk/log
    fcht-gen            Generate Gaussian FCHT inputs (Huang-Rhys / Duschinsky) in a reorganization folder
    fcht-read           Parse FCHT outputs: reorganization decomposition / Huang-Rhys factors / Duschinsky
                        matrix
    mobility2d          2D angle-resolved mobility: reads a CSV table (name,d,theta,Ve,Vh)
    mobility3d          3D anisotropic mobility: reads a CSV table (name,x,y,z,Ve,Vh,count)
    excited-gen         Generate S0/S1/T1 optimization and TD single-point inputs
    excited-read        Read absorption/fluorescence/phosphorescence, Stokes shift, RMSD
    rmsd                RMSD of two structures after superposition
    orbcomp             Orbital composition by fragments (SCPA/Mulliken)
    run                 Run the Gaussian jobs of a folder one after another on this computer, with formchk
    eht-ti              Transfer integrals with the built-in EHT (no external program)
    compare-ti          Compare transfer integrals from EHT / Gaussian / ADF
    kmc                 CIF → EHT transfer integrals → crystal-graph KMC (VOTCA style)
    strain-scan         Cell scaling (strain) scan: EHT transfer integrals → mobility
    db                  Coupling-surface database: store the DFT dimers and transport results of a crystal
                        (add), list the records (list), merge all dimers into one table (export)
    photocond           Photoconductivity under illumination: exciton generation, Onsager–Braun free-carrier
                        yield, Langevin/trap recombination, steady Δσ or pulse decay
    diagnose            Transport regime from a CIF: 2|J|/λ, phonon σ_J/|J|, interlayer coupling, π frontier
                        orbitals -> recommended model and command (a few seconds)
    tlt                 CIF → EHT transfer integrals → transient-localization (TLT) mobility and effective
                        mass
    vibronic            Vibronically resolved phosphorescence spectrum and energy-gap law from FCHT Huang-
                        Rhys factors
    kmc-validate        KMC self-check: comparison with exact solutions case by case (optionally writes a
                        CSV and a comparison figure)
    scan                Batch scan workflow: project / level / grid / validation set / symmetry check /
                        results / report / archive
    ceds                CEDS dynamic disorder and mobility vs temperature (crystal local-potential MC +
                        coupling surfaces + TLT)
    polar               Polarizable site energies (atomic charges + Thole induced dipoles): P±, solid-state
                        IE/EA, site-energy differences and σ_E
    morph               Amorphous / MD morphology: GROMACS morphology → molecule mapping → neighbours →
                        transfer integrals → site energies → KMC
    zindo               ZINDO/MOO transfer integrals (VOTCA izindo): single dimer, test set against Gaussian
    cif2gro             Write a crystal supercell as a GROMACS .gro file (starting structure / morphology
                        workflow test)
    gui                 Start the graphical interface

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit

Chinese help and messages: python -m mobility_tool --lang zh <subcommand> ... (or MOBILIS_LANG=zh)
```

### reorg-gen

```text
usage: mobility_tool reorg-gen [-h] [-o OUTDIR] [--name NAME] [--carrier {hole,electron,both}]
                               [--charge CHARGE] [--mult MULT] [--ion-mult ION_MULT] [--no-freq]
                               [--sp-method SP_METHOD] [--sp-basis SP_BASIS] [--solvent SOLVENT]
                               [--ecp-basis ECP_BASIS] [--method METHOD] [--basis BASIS] [--nproc NPROC]
                               [--mem MEM] [--extra EXTRA] [--program PROGRAM]
                               geom

positional arguments:
  geom                  Structure file (xyz / gjf / log)

options:
  -h, --help            show this help message and exit
  -o, --outdir OUTDIR   Output folder
  --name NAME           Job name (prefix of the generated files)
  --carrier {hole,electron,both}
                        Charge carrier
  --charge CHARGE       Molecular charge (default 0)
  --mult MULT           Spin multiplicity of the neutral molecule (default 1)
  --ion-mult ION_MULT   Multiplicity of the ions (default 2)
  --no-freq             No frequency calculation in the optimizations
  --sp-method SP_METHOD
                        Functional for the single points (default: same as the optimization)
  --sp-basis SP_BASIS   Basis set for the single points, e.g. 6-311G(2d,2p)
  --solvent SOLVENT     PCM solvent, e.g. dichloromethane
  --ecp-basis ECP_BASIS
                        ECP basis for heavy atoms (automatic GenECP for Pople basis + Ir etc.)
  --method METHOD       Functional/method (default B3LYP)
  --basis BASIS         Basis set (default 6-31G(d))
  --nproc NPROC         Processors per Gaussian job (%nprocshared)
  --mem MEM             Memory per Gaussian job (%mem), e.g. 16GB
  --extra EXTRA         Extra keywords, e.g. "em=gd3bj"
  --program PROGRAM     Gaussian command in the run scripts (g16/g09)
```

### reorg-analyze

```text
usage: mobility_tool reorg-analyze [-h] [--json JSON] dir

positional arguments:
  dir          Folder written by reorg-gen (with the log files)

options:
  -h, --help   show this help message and exit
  --json JSON  Save the results as json
```

### ipea

```text
usage: mobility_tool ipea [-h] [--dir DIR] [--energies E E E E E E E] [--orbitals ORBITALS]

options:
  -h, --help            show this help message and exit
  --dir DIR             Finished folder written by reorg-gen
  --energies E E E E E E E
                        Give the 7 energies manually (Hartree): E0(N) E+(C) E-(A) E+(N) E-(N) E0(C) E0(A)
  --orbitals ORBITALS   fchk or log to read HOMO/LUMO from
```

### orbitals

```text
usage: mobility_tool orbitals [-h] file

positional arguments:
  file        Gaussian fchk or log

options:
  -h, --help  show this help message and exit
```

### reorg-decomp

```text
usage: mobility_tool reorg-decomp [-h] [--bond-scale BOND_SCALE] [--top TOP] [--csv CSV] neutral ion

positional arguments:
  neutral               fchk of the frequency calculation of the neutral molecule
  ion                   fchk of the frequency calculation of the ion

options:
  -h, --help            show this help message and exit
  --bond-scale BOND_SCALE
                        Bond detection scale factor for the internal coordinates
  --top TOP             Number of largest contributions to list
  --csv CSV             Folder for the exported CSV files
```

### fcht-gen

```text
usage: mobility_tool fcht-gen [-h] [--nproc NPROC] [--mem MEM] [--clear-low-freq CLEAR_LOW_FREQ] dir

positional arguments:
  dir                   Folder with the calculations

options:
  -h, --help            show this help message and exit
  --nproc NPROC         Processors per Gaussian job (%nprocshared)
  --mem MEM             Memory per Gaussian job (%mem), e.g. 16GB
  --clear-low-freq CLEAR_LOW_FREQ
                        Value of RedDim=ClearLowFreq, e.g. 100
```

### fcht-read

```text
usage: mobility_tool fcht-read [-h] [--freq-block FREQ_BLOCK] [-o OUT] log

positional arguments:
  log                   Gaussian output (log)

options:
  -h, --help            show this help message and exit
  --freq-block FREQ_BLOCK
                        Frequency group paired with the Huang-Rhys factors (default 0)
  -o, --out OUT         Folder for csv / Origin data and figures
```

### ti-gen

```text
usage: mobility_tool ti-gen [-h] [--dimer DIMER] [--na NA] [--mono-a MONO_A] [--mono-b MONO_B] [-o OUTDIR]
                            [--name NAME] [--charge CHARGE] [--mult MULT] [--method METHOD] [--basis BASIS]
                            [--nproc NPROC] [--mem MEM] [--extra EXTRA] [--program PROGRAM]

options:
  -h, --help           show this help message and exit
  --dimer DIMER        Dimer structure file; the first na atoms are monomer A
  --na NA              Number of atoms of monomer A
  --mono-a MONO_A      Structure file of monomer A (use with --mono-b)
  --mono-b MONO_B      Structure file of monomer B
  -o, --outdir OUTDIR  Output folder
  --name NAME          Job name (prefix of the generated files)
  --charge CHARGE      Molecular charge (default 0)
  --mult MULT          Spin multiplicity of the neutral molecule (default 1)
  --method METHOD      Functional/method (default B3LYP)
  --basis BASIS        Basis set (default 6-31G(d))
  --nproc NPROC        Processors per Gaussian job (%nprocshared)
  --mem MEM            Memory per Gaussian job (%mem), e.g. 16GB
  --extra EXTRA        Extra keywords, e.g. "em=gd3bj"
  --program PROGRAM    Gaussian command in the run scripts (g16/g09)
```

### ti-calc

```text
usage: mobility_tool ti-calc [-h] [--prefix PREFIX] [-a A] [-b B] [-ab AB] [--orbitals ORBITALS]
                             [--json JSON]

options:
  -h, --help           show this help message and exit
  --prefix PREFIX      e.g. ti/dimer → reads ti/dimer_A/B/AB.fchk
  -a A                 fchk of monomer A
  -b B                 fchk of monomer B
  -ab AB               fchk of the dimer
  --orbitals ORBITALS  e.g. HOMO-1,HOMO,LUMO,LUMO+1
  --json JSON          Write the results to this json file
```

### adf-gen

```text
usage: mobility_tool adf-gen [-h] [--dimer DIMER] [--na NA] [--mono-a MONO_A] [--mono-b MONO_B] [-o OUTDIR]
                             [--name NAME] [--functional FUNCTIONAL] [--basis BASIS] [--style {ams,classic}]
                             [--quality QUALITY]

options:
  -h, --help            show this help message and exit
  --dimer DIMER         Dimer structure file (the first --na atoms are monomer A)
  --na NA               Number of atoms of monomer A in the dimer file
  --mono-a MONO_A       Structure file of monomer A
  --mono-b MONO_B       Structure file of monomer B
  -o, --outdir OUTDIR   Output folder
  --name NAME           Job name (prefix of the generated files)
  --functional FUNCTIONAL
                        ADF functional
  --basis BASIS         Basis set
  --style {ams,classic}
                        ams: AMS2020+; classic: ADF2019-
  --quality QUALITY     ADF numerical quality
```

### adf-read

```text
usage: mobility_tool adf-read [-h] file

positional arguments:
  file        ADF output: adf.rkf, TAPE21 or a dmpkf text dump

options:
  -h, --help  show this help message and exit
```

### eht-ti

```text
usage: mobility_tool eht-ti [-h] [--dimer DIMER] [--na NA] [--mono-a MONO_A] [--mono-b MONO_B]
                            [--orbitals ORBITALS] [--pi]

options:
  -h, --help           show this help message and exit
  --dimer DIMER        Dimer structure file (the first --na atoms are monomer A)
  --na NA              Number of atoms of monomer A in the dimer file
  --mono-a MONO_A      Structure file of monomer A
  --mono-b MONO_B      Structure file of monomer B
  --orbitals ORBITALS  Orbitals to analyse, e.g. HOMO,LUMO
  --pi                 Use the highest occupied / lowest unoccupied π orbital instead of HOMO/LUMO
                       (for aza-aromatics and other molecules with lone-pair σ orbitals near the
                       HOMO)
```

### zindo

```text
usage: mobility_tool zindo [-h] [--dimer DIMER] [--na NA] [--orbitals ORBITALS] [--degeneracy DEGENERACY]
                           [--cif CIF] [--monomer MONOMER] [--frame {all,core}] [--cutoff CUTOFF]
                           [--level LEVEL] [--out OUT] [--dir DIR]
                           {pair,bench-inputs,bench}

positional arguments:
  {pair,bench-inputs,bench}
                        pair: one dimer; bench-inputs: write Gaussian ZINDO and DFT inputs of the test set;
                        bench: summarize the test

options:
  -h, --help            show this help message and exit
  --dimer DIMER         pair: dimer structure (the first --na atoms are A)
  --na NA               Number of atoms of monomer A in the dimer file
  --orbitals ORBITALS   pair: fchk of a Gaussian ZINDO monomer (default: built-in INDO/S)
  --degeneracy DEGENERACY
                        Near-degeneracy threshold / meV
  --cif CIF             bench-inputs: crystal (all inequivalent neighbour pairs)
  --monomer MONOMER     bench-inputs: reference monomer (DFT-optimized structure)
  --frame {all,core}    Molecular frame: all heavy atoms or the conjugated core
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
  --level LEVEL         bench-inputs: DFT method/basis (default B3LYP/6-31G(d))
  --out OUT             bench-inputs: output folder; bench: results CSV
  --dir DIR             bench: test-set folder
```

### compare-ti

```text
usage: mobility_tool compare-ti [-h] dir

positional arguments:
  dir         Dimer folder containing dimers.json

options:
  -h, --help  show this help message and exit
```

### crystal

```text
usage: mobility_tool crystal [-h] [--ref REF] [--cutoff CUTOFF] [--centroid] [-o OUTDIR]
                             [--program {gaussian,adf}] [--method METHOD] [--basis BASIS] [--nproc NPROC]
                             [--mem MEM]
                             cif

positional arguments:
  cif                   Crystal structure (CIF)

options:
  -h, --help            show this help message and exit
  --ref REF             Index of the reference molecule (from 1)
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
  --centroid            Use the centroid-distance criterion (default: shortest atom-atom distance)
  -o, --outdir OUTDIR   Output folder
  --program {gaussian,adf}
                        Write Gaussian or ADF inputs
  --method METHOD       Gaussian method or ADF functional
  --basis BASIS         Basis set
  --nproc NPROC         Processors per Gaussian job (%nprocshared)
  --mem MEM             Memory per Gaussian job (%mem), e.g. 16GB
```

### mobility

```text
usage: mobility_tool mobility [-h] [--config CONFIG] [--lam LAM] [--path PATH] [--temp TEMP] [--dim DIM]
                              [--dimers DIMERS] [--program {gaussian,adf}] [--carrier {hole,electron}]
                              [--cif CIF] [--json JSON]

options:
  -h, --help            show this help message and exit
  --config CONFIG       json configuration file (see examples/mobility_config.json)
  --lam LAM             Reorganization energy / eV
  --path PATH           Hopping pathway 'r(Å),J(meV)[,count]', repeatable
  --temp TEMP           Temperature / K
  --dim DIM             Dimensionality n in D = Σ k r² / 2n (default 3)
  --dimers DIMERS       Folder exported by the crystal subcommand (reads J of each group)
  --program {gaussian,adf}
                        Program of the dimer results read with --dimers
  --carrier {hole,electron}
                        Charge carrier
  --cif CIF             --dimers: take the crystal point group from this CIF to symmetrize the tensor (when
                        an old dimers.json has no point group)
  --json JSON           Write the results to this json file
```

### mobility2d

```text
usage: mobility_tool mobility2d [-h] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--scale SCALE]
                                [--plot PLOT] [--model {tensor,wen}] [--label LABEL]
                                table

positional arguments:
  table                 CSV table of the hopping pathways

options:
  -h, --help            show this help message and exit
  --lam-e LAM_E         Electron reorganization energy / eV
  --lam-h LAM_H         Hole reorganization energy / eV
  --temp TEMP           Temperature / K
  --scale SCALE         Divisor converting V of the table to eV (1000 for meV)
  --plot PLOT           File name of the polar plot
  --model {tensor,wen}  tensor: corrected formula (projection of the random-walk tensor, default); wen:
                        original formula of Wen et al. (contains the hopping probability P, systematically
                        too low; for comparison with published values only)
  --label LABEL         Label of the curve in the plot
```

### mobility3d

```text
usage: mobility_tool mobility3d [-h] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--scale SCALE]
                                [--model {wen,tensor}] [--cif CIF] [--plane PLANE] [--plot PLOT]
                                [--label LABEL]
                                table

positional arguments:
  table                 CSV table of the hopping pathways

options:
  -h, --help            show this help message and exit
  --lam-e LAM_E         Electron reorganization energy / eV
  --lam-h LAM_H         Hole reorganization energy / eV
  --temp TEMP           Temperature / K
  --scale SCALE         Divisor converting V of the table to eV (1000 for meV)
  --model {wen,tensor}  wen: 3D extension of the formula of Wen et al. (consistent with the 2D plot);
                        tensor: random-walk mobility tensor
  --cif CIF             Crystal (draws the axes a, b, c and gives the crystallographic directions of the
                        principal axes)
  --plane PLANE         Transport plane of the cross-section (xy / xz / yz)
  --plot PLOT           File name of the 3D figure (an .html of the same name is also written)
  --label LABEL         Label of the curve in the plot
```

### kmc

```text
usage: mobility_tool kmc [-h] --lam LAM [--carrier {hole,electron}] [--rate {marcus,jortner}]
                         [--lam-out LAM_OUT] [--hw HW] [--sigma SIGMA] [--supercell SUPERCELL]
                         [--field FIELD] [--temp TEMP] [--cutoff CUTOFF] [--walkers WALKERS]
                         [--steps STEPS] [--pi]
                         cif

positional arguments:
  cif                   Crystal structure (CIF)

options:
  -h, --help            show this help message and exit
  --lam LAM             Internal reorganization energy / eV
  --carrier {hole,electron}
                        Charge carrier
  --rate {marcus,jortner}
                        Rate expression: marcus or jortner (Marcus–Levich–Jortner)
  --lam-out LAM_OUT     Outer-sphere reorganization energy / eV
  --hw HW               Effective mode energy ħω of the MLJ rate / eV
  --sigma SIGMA         Gaussian energetic disorder σ / eV
  --supercell SUPERCELL
                        Supercell size (cells per axis)
  --field FIELD         V/cm, e.g. '1e4 0 0'
  --temp TEMP           Temperature / K
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
  --walkers WALKERS     Number of KMC walkers
  --steps STEPS         KMC hops per walker
  --pi                  Use the highest occupied / lowest unoccupied π orbital instead of
                        HOMO/LUMO (for aza-aromatics and other molecules with lone-pair σ orbitals
                        near the HOMO)
```

### kmc-validate

```text
usage: mobility_tool kmc-validate [-h] [--quick] [--cif CIF] [--cutoff CUTOFF] [--out OUT]

options:
  -h, --help       show this help message and exit
  --quick          Fewer walkers and cases (about 1/3 of the time)
  --cif CIF        Cell with several molecules: add a comparison of crystal-graph KMC with the homogenized
                   exact solution for this crystal (built-in EHT couplings)
  --cutoff CUTOFF  Neighbour criterion: shortest atom-atom distance / Å
  --out OUT        Output file
```

### diagnose

Transport-regime diagnosis. Example: `python -m mobility_tool diagnose pentacene.cif --lam-h 0.092 --lam-e 0.132`.
With `--uq` the regime is also given as a probability: the largest scaled EHT coupling is drawn from its error against
B3LYP dimer projection in the four-crystal benchmark (holes: ln-error −0.06 ± 0.09, electrons −0.06 ± 0.30), λ from a
log-normal of relative width `--lam-rel` (default 0.10) and σ_J/|J| from a log-normal of width 0.15. The report lists
P(hopping) = P(2|J|/λ < 1), P(transient localization), P(band-like), the 90 % interval of 2|J|/λ and whether the coupling
or λ dominates the uncertainty; with P ≥ 0.9 one model is recommended, otherwise the case is marked borderline.

```text
usage: mobility_tool diagnose [-h] --lam-h LAM_H --lam-e LAM_E [--temp TEMP] [--cutoff CUTOFF]
                              [--supercell SUPERCELL] [--no-phonons] [--uq]
                              [--uq-samples UQ_SAMPLES] [--lam-rel LAM_REL] [--seed SEED]
                              [--json JSON]
                              cif

positional arguments:
  cif                   Crystal structure (CIF)

options:
  -h, --help            show this help message and exit
  --lam-h LAM_H         Hole reorganization energy / eV
  --lam-e LAM_E         Electron reorganization energy / eV
  --temp TEMP           Temperature / K
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å
  --supercell SUPERCELL
                        Supercell of the lattice dynamics, e.g. 3,3,2 (default: >= 16 Å)
  --no-phonons          Skip the lattice dynamics (no σ_J/|J|)
  --uq                  Regime probabilities from the EHT calibration error, λ and σ_J/|J|
                        uncertainties (Monte Carlo)
  --uq-samples UQ_SAMPLES
                        Monte Carlo samples of --uq
  --lam-rel LAM_REL     Relative uncertainty of λ for --uq
  --seed SEED           Random seed of --uq
  --json JSON           Write the full result to this JSON file
```

### tlt

```text
usage: mobility_tool tlt [-h] [--carrier {hole,electron}] [--sigma SIGMA] [--htau HTAU]
                         [--plane PLANE] [--size SIZE] [--realizations REALIZATIONS] [--temp TEMP]
                         [--cutoff CUTOFF] [--pi]
                         cif

positional arguments:
  cif                   Crystal structure (CIF)

options:
  -h, --help            show this help message and exit
  --carrier {hole,electron}
                        Charge carrier
  --sigma SIGMA         σ_J/|J|
  --htau HTAU           ħ/τ_in / meV
  --plane PLANE         Transport plane (e.g. ab)
  --size SIZE           Cells per axis of the TLT Hamiltonian (0 = automatic)
  --realizations REALIZATIONS
                        Number of disorder realizations
  --temp TEMP           Temperature / K
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
  --pi                  Use the highest occupied / lowest unoccupied π orbital instead of
                        HOMO/LUMO (for aza-aromatics and other molecules with lone-pair σ orbitals
                        near the HOMO)
```

### strain-scan

```text
usage: mobility_tool strain-scan [-h] [--axis {a,b,c,all}] [--range RANGE] [--lam-e LAM_E] [--lam-h LAM_H]
                                 [--temp TEMP] [--cutoff CUTOFF]
                                 cif

positional arguments:
  cif                 Crystal structure (CIF)

options:
  -h, --help          show this help message and exit
  --axis {a,b,c,all}  Strain axis (a, b, c or all)
  --range RANGE       Strain range start:stop:step in %
  --lam-e LAM_E       Electron reorganization energy / eV
  --lam-h LAM_H       Hole reorganization energy / eV
  --temp TEMP         Temperature / K
  --cutoff CUTOFF     Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
```

### polar

```text
usage: mobility_tool polar [-h] --cif CIF [--monomer MONOMER] [--frame {all,core}] [--gjf GJF]
                           [--level LEVEL] [--neutral NEUTRAL] [--cation CATION] [--anion ANION]
                           [--polar-log POLAR_LOG] [--alpha-mean ALPHA_MEAN] [--radii RADII]
                           [--ip-gas IP_GAS] [--ea-gas EA_GAS] [--traj TRAJ] [--md-frames MD_FRAMES]
                           [--md-centers MD_CENTERS] [--md-r MD_R] [--out OUT] [--quiet]

options:
  -h, --help            show this help message and exit
  --cif CIF             Crystal structure (CIF)
  --monomer MONOMER     Rigid monomer (xyz / gjf / log or project.json); default: the molecule in the
                        crystal
  --frame {all,core}    Molecular frame: all heavy atoms or the conjugated core
  --gjf GJF             Only write the Gaussian inputs for ESP charges and polarizability (give the file-
                        name prefix)
  --level LEVEL         Method/basis for --gjf (default B3LYP/6-31G(d))
  --neutral NEUTRAL     Gaussian output of the neutral molecule (ESP charges, pop=mk)
  --cation CATION       Gaussian output of the cation (neutral geometry)
  --anion ANION         Gaussian output of the anion (neutral geometry)
  --polar-log POLAR_LOG
                        Gaussian output with polar results: scales the atomic polarizabilities to the DFT
                        molecular polarizability
  --alpha-mean ALPHA_MEAN
                        Target mean molecular polarizability / Å³
  --radii RADII         Cluster radii / Å (with a largest radius ≥ 26 Å the induction term is extrapolated
                        as 1/R, otherwise with a Born tail; 14,18,22 for a quick estimate)
  --ip-gas IP_GAS       Gas-phase ionization energy / eV (gives the solid-state IE)
  --ea-gas EA_GAS       Gas-phase electron affinity / eV
  --traj TRAJ           Full-crystal MD trajectory (npz from ceds md --save-traj): thermal fluctuation σ_E
  --md-frames MD_FRAMES
                        Number of MD frames for σ_E
  --md-centers MD_CENTERS
                        Molecules computed per frame (shared among the sublattices)
  --md-r MD_R           Cluster radius for snapshots / Å
  --out OUT             Results CSV (a .png of the same name is also written)
  --quiet               Less output
```

### morph

```text
usage: mobility_tool morph [-h] --gro GRO [--traj TRAJ] [--frame FRAME] --monomer MONOMER
                           [--resname RESNAME] [--elements ELEMENTS] [--geometry {qm,md}] [--cutoff CUTOFF]
                           [--coupling {eht,zindo,none}] [--zindo-orbitals ZINDO_ORBITALS]
                           [--degeneracy DEGENERACY] [--import-j IMPORT_J] [--export-dimers EXPORT_DIMERS]
                           [--max-pairs MAX_PAIRS] [--collect-dft COLLECT_DFT] [--level LEVEL]
                           [--calib-pairs CALIB_PAIRS] [--calibrate CALIBRATE]
                           [--calibrate-csv CALIBRATE_CSV] [--calib-no-replace] [--scale-h SCALE_H]
                           [--scale-e SCALE_E] [--site-energy {none,static,polar}] [--site-r SITE_R]
                           [--neutral NEUTRAL] [--cation CATION] [--anion ANION] [--lam-h LAM_H]
                           [--lam-e LAM_E] [--temp TEMP] [--field FIELD] [--walkers WALKERS] [--steps STEPS]
                           [--out OUT] [--quiet]

options:
  -h, --help            show this help message and exit
  --gro GRO             Morphology (.gro, may have several frames, or .pdb); the topology when --traj is
                        given
  --traj TRAJ           .xtc / .trr / .dcd trajectory (needs MDAnalysis or mdtraj)
  --frame FRAME         Frame index (from 0)
  --monomer MONOMER     Reference monomer (DFT-optimized structure: xyz / gjf / log / project.json)
  --resname RESNAME     Residue name to map (default: the most frequent residue with the same heavy-atom
                        count as the monomer)
  --elements ELEMENTS   Atom-name to element map, e.g. "CA=C,HA=H"
  --geometry {qm,md}    qm: superposed reference monomer; md: MD atom coordinates
  --cutoff CUTOFF       Neighbour criterion: shortest heavy-atom distance / Å
  --coupling {eht,zindo,none}
                        eht: built-in EHT; zindo: ZINDO/MOO (VOTCA izindo)
  --zindo-orbitals ZINDO_ORBITALS
                        fchk of a Gaussian ZINDO monomer calculation for ZINDO/MOO (default: built-in
                        INDO/S)
  --degeneracy DEGENERACY
                        Near-degeneracy threshold / meV (0 = no merging)
  --import-j IMPORT_J   Read transfer integrals from a CSV (pair, J_hole_meV, J_electron_meV)
  --export-dimers EXPORT_DIMERS
                        Folder for the Gaussian projection inputs of the neighbour pairs
  --max-pairs MAX_PAIRS
                        --export-dimers writes only the first N pairs (0 = all)
  --collect-dft COLLECT_DFT
                        Read back the Gaussian results (fchk) of the --export-dimers folder
  --level LEVEL         Gaussian method/basis (default B3LYP/6-31G(d))
  --calib-pairs CALIB_PAIRS
                        --export-dimers writes only N representative pairs chosen across the |J|
                        distribution (for DFT calibration, typically 15–30)
  --calibrate CALIBRATE
                        Calibrate EHT / ZINDO with the finished Gaussian dimers of this folder: one scale
                        factor k for holes and one for electrons
  --calibrate-csv CALIBRATE_CSV
                        As --calibrate, with reference J from a CSV (pair, J_hole_meV, J_electron_meV)
  --calib-no-replace    After calibration, pairs with a reference value also use k × semiempirical (default:
                        use the reference value)
  --scale-h SCALE_H     Manual hole scale factor k (J ← k·J_semiempirical)
  --scale-e SCALE_E     Manual electron scale factor k
  --site-energy {none,static,polar}
                        Site energies: static = electrostatics of atomic charges; polar = electrostatics +
                        Thole induction (about 0.5 s per molecule)
  --site-r SITE_R       Site-energy cutoff radius / Å (static default 30, polar default 14)
  --neutral NEUTRAL     Gaussian output of the neutral molecule (ESP charges)
  --cation CATION       Gaussian output of the cation (ESP charges)
  --anion ANION         Gaussian output of the anion (ESP charges)
  --lam-h LAM_H         Hole reorganization energy / eV (runs KMC if given)
  --lam-e LAM_E         Electron reorganization energy / eV
  --temp TEMP           Temperature / K
  --field FIELD         Field for an additional field mobility / V cm⁻¹ (averaged along x, y, z)
  --walkers WALKERS     Number of KMC walkers
  --steps STEPS         KMC hops per walker
  --out OUT             Output prefix (writes _sites.csv, _pairs.csv and .png)
  --quiet               Less output
```

### cif2gro

```text
usage: mobility_tool cif2gro [-h] --cif CIF [--monomer MONOMER] [--frame {all,core}] [--supercell SUPERCELL]
                             [--resname RESNAME] --out OUT

options:
  -h, --help            show this help message and exit
  --cif CIF             Crystal structure (CIF)
  --monomer MONOMER     Replace the molecules of the crystal by this monomer (e.g. a DFT-optimized
                        structure)
  --frame {all,core}    Molecular frame: all heavy atoms or the conjugated core
  --supercell SUPERCELL
                        Supercell size (cells per axis)
  --resname RESNAME     Residue name in the .gro file
  --out OUT             Output file
```

### ceds

Frame-resolved TLT (`ceds md --frame-tlt`). The MD supercell is used as the TLT lattice: every in-plane bond of every
frame gets its coupling from the surface of its pair. Example:
`python -m mobility_tool ceds md --cif rubrene.cif --project proj --al-surfaces al --temps 300 --supercell 1,12,12 --frame-tlt 24 --out rubrene_frames.csv`.
The report compares three sets of Hamiltonians on the same lattice: independent Gaussian draws N(⟨V⟩, σ_V) per bond
(standard TLT), independent draws from the MD distribution of each bond type (“MD marginals”) and the couplings of the
MD frames. “shape” is marginals against Gaussian, “correlation” is frames against marginals; ± is the jackknife standard
error over the frames. The transport plane is chosen from the couplings at the crystal geometry and printed before the
MD starts; the supercell needs at least 8 cells along both of its directions.

External MD trajectories (`ceds traj`). The thermal sampling can come from another MD program instead of the
rigid-body MD: GROMACS, OpenMM, LAMMPS, AMBER or any program that writes .gro, .pdb (MODEL/CRYST1) or a LAMMPS text
dump; .xtc, .trr, .dcd and .nc are read through MDAnalysis or mdtraj when one of them is installed. The molecules can
be flexible and carry side chains (alkyl chains of C8-BTBT, for instance), and any force field can be used (GAFF,
OPLS-AA, CHARMM, a fitted force field). Each molecule is assigned to a lattice site of the crystal supercell on the
first frame (centroid and orientation of its conjugated core), the core atoms are matched to the reference monomer, and
in every frame the reference core is fitted to them (Kabsch). The fit gives the molecular frame used by the coupling
surfaces; its RMSD measures the deformation of the core and is reported (warning above 0.25 Å, because the
rigid-body surfaces do not describe core deformations). In NPT runs the origins are placed in the average box, so the
box fluctuation is left out of the pair coordinates. The core is the largest fused ring system unless `--core-atoms`
is given. The box must be a supercell of the CIF cell with the same axis order; its size is found from the box
lengths (or `--traj-supercell`). Give one trajectory per temperature:
`python -m mobility_tool ceds traj --cif c8btbt.cif --project proj --al-surfaces al --md-top npt.gro --traj npt_250K.xtc,npt_300K.xtc --temps 250,300 --skip-ps 100 --out c8btbt_ext.csv`.
For LAMMPS dumps without an element column use `--type-map 1:C,2:H,3:S`; when the file has no times give the frame
interval with `--dt-frame` (fs), because τ_c and ħ/τ depend on it. The output is the same as for `ceds md`
(σ_V, τ_c, TLT μ, lattice-stability check, `--frame-tlt`). The mapping was checked on rigid-body trajectories written
as GRO, PDB and LAMMPS files after rotation, wrapping, reordering of molecules and atoms and addition of side chains:
the pair coordinates agree to the precision of each format (`tests/test_v55.py`).

```text
usage: mobility_tool ceds [-h] --cif CIF [--project PROJECT] [--monomer MONOMER] [--frame {all,core}] [--name NAME]
                          [--level LEVEL] [--source {project,eht}] [--eht-fallback] [--temps TEMPS]
                          [--samples SAMPLES] [--n-local N_LOCAL] [--htau HTAU] [--cutoff CUTOFF] [--scale SCALE]
                          [--ueq UEQ] [--ueq-from-cif] [--g-csv G_CSV] [--fdx-csv FDX_CSV] [--slip-csv SLIP_CSV]
                          [--dy-line DY_LINE] [--model {grid,r2}] [--gphi-csv [GPHI_CSV ...]]
                          [--local-csv [LOCAL_CSV ...]] [--sigma-only] [--pairs PAIRS] [--out OUT]
                          [--supercell SUPERCELL] [--md-charges MD_CHARGES] [--md-equil MD_EQUIL] [--md-prod MD_PROD]
                          [--md-dt MD_DT] [--md-every MD_EVERY] [--md-rc MD_RC] [--htau-list HTAU_LIST]
                          [--raw-geometry] [--frame-tlt [N_FRAMES]] [--frame-stride K] [--jobs JOBS]
                          [--save-traj SAVE_TRAJ] [--no-save-traj] [--rerun-md] [--traj TRAJ] [--n-snap N_SNAP]
                          [--md-half] [--md-k MD_K] [--md-top MD_TOP] [--traj-stride TRAJ_STRIDE] [--skip-ps SKIP_PS]
                          [--skip-frames SKIP_FRAMES] [--dt-frame DT_FRAME] [--timestep TIMESTEP]
                          [--type-map TYPE_MAP] [--core-atoms CORE_ATOMS] [--resname RESNAME]
                          [--traj-supercell TRAJ_SUPERCELL] [--ph-quantum] [--ph-htau-auto] [--ph-gamma]
                          [--ph-real PH_REAL] [--ph-external PH_EXTERNAL] [--ph-structure PH_STRUCTURE]
                          [--ph-length-unit {auto,angstrom,bohr}] [--ph-phase {positions,cell}] [--al-init AL_INIT]
                          [--al-abs AL_ABS] [--al-seed AL_SEED] [--al-batch AL_BATCH] [--al-target AL_TARGET]
                          [--al-pool AL_POOL] [--al-delta {auto,on,off}] [--al-goal {auto,sigma,mu}]
                          [--al-calib {auto,fixed,loo}] [--al-mu-target AL_MU_TARGET] [--al-calib-report]
                          [--al-budget [N_BOOT]] [--al-budget-sigma-e AL_BUDGET_SIGMA_E] [--al-mu-draws AL_MU_DRAWS]
                          [--al-surfaces AL_SURFACES] [--force]
                          {run,local,md,traj,snapshots,validate,al,phonons}

positional arguments:
  {run,local,md,traj,snapshots,validate,al,phonons}
                        run: local MC for σ_V and μ(T); local: DFT local scans for the crystal dimers; md: full-
                        crystal rigid-body MD for σ_V and μ(T); snapshots: configurations from the MD trajectory as
                        ADF batches for direct frame-by-frame calculation; validate: snapshot results compared with
                        the coupling surfaces; al: active learning of the coupling surfaces (the first run writes ADF
                        batch 1; run again after the calculations to fit and write the next batch until convergence);
                        phonons: rigid-body lattice dynamics, contribution of each phonon branch to σ_V and the
                        mobility (killer phonons); traj: flexible-molecule trajectory from an external MD program
                        (GROMACS, OpenMM, LAMMPS, AMBER) instead of the rigid-body MD

options:
  -h, --help            show this help message and exit
  --cif CIF             Crystal structure (CIF)
  --project PROJECT     Scan project (source of the coupling surfaces / destination of local scans)
  --monomer MONOMER     Rigid monomer (xyz / gjf / log or project.json); default: the scan-project monomer or the
                        molecule in the crystal
  --frame {all,core}    Molecular-frame definition without a scan project (with a project its setting is used)
  --name NAME           Name of the local scan
  --level LEVEL         Computational level of the scan project
  --source {project,eht}
                        Source of the coupling surfaces
  --eht-fallback        Use built-in EHT surfaces for dimers without DFT surfaces
  --temps TEMPS         Temperatures / K, e.g. 100,150,200,250,300
  --samples SAMPLES     Monte Carlo samples per temperature
  --n-local N_LOCAL     Configurations of a local scan
  --htau HTAU           ħ/τ_in / meV
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
  --scale SCALE         Pair-potential scale
  --ueq UEQ             Target U_eq / Å² (calibrates the fluctuation amplitude to the crystallographic displacement
                        parameters)
  --ueq-from-cif        Take U_iso / U_aniso from the CIF as the target
  --g-csv G_CSV         Product model: results table (results.csv) of the G(z, Δy, φ) grid at Δx = 0
  --fdx-csv FDX_CSV     Product model: results table of the Δx scan of a rotated dimer (gives f(Δx))
  --slip-csv SLIP_CSV   Product model: without a Δx scan, take f(Δx) from one row of a parallel-dimer slip map
                        (results.csv or slip_full.csv)
  --dy-line DY_LINE     Δy / Å of the slip-map row used for f(Δx)
  --model {grid,r2}     grid: bicubic G grid × f(Δx); r2: rotation model f·g(Δy,φ)·exp[−β(Δy)(z−4.8)]
  --gphi-csv [GPHI_CSV ...]
                        r2 model: results table of the dense φ scan (fitted with the G grid for g)
  --local-csv [LOCAL_CSV ...]
                        Local-scan results table (results.csv with a group column): fit the local surface directly
                        without ADF outputs
  --sigma-only          Compute σ_V only, no TLT
  --pairs PAIRS         local / snapshots: process only these groups, e.g. "3,7"; "parallel" = all parallel neighbours
                        (snapshots: all neighbours by default)
  --out OUT             Results CSV (md also writes a .png of the same name)

md (full-crystal rigid-body MD):
  --supercell SUPERCELL
                        Supercell na,nb,nc
  --md-charges MD_CHARGES
                        Atomic charges for the MD electrostatics: Gaussian output (ESP charges from pop=mk preferred);
                        recommended for molecules with N/O/metals
  --md-equil MD_EQUIL   Equilibration time per temperature / ps
  --md-prod MD_PROD     Sampling time per temperature / ps
  --md-dt MD_DT         Time step / fs
  --md-every MD_EVERY   Store a frame every this many steps
  --md-rc MD_RC         Non-bonded cutoff / Å (LJ switching starts at rc−1)
  --htau-list HTAU_LIST
                        Also compute μ for these ħ/τ (meV), e.g. "2,10"
  --raw-geometry        Do not shift the mean structure back to the experimental one (use the force-field mean
                        structure)
  --frame-tlt [N_FRAMES]
                        md: TLT with the Hamiltonians of N_FRAMES MD frames on the MD supercell (default 24), compared
                        with independent Gaussian draws and with independent draws from the MD distributions on the
                        same lattice. Needs a supercell of at least 8 cells along the two transport directions, e.g.
                        --supercell 12,12,2 (each layer of the supercell is one TLT lattice)
  --frame-stride K      md --frame-tlt: evaluate the coupling statistics on every K-th MD frame (default: about 300
                        frames, i.e. K = 5 for 30 ps)
  --jobs JOBS           EHT baseline of Δ-GP surfaces: number of processes for large batches (default: all CPU cores)
  --save-traj SAVE_TRAJ
                        Folder for the trajectory of each temperature (npz)
  --no-save-traj        md: do not keep the trajectories (by default they are saved to md_traj_<cif>_<supercell> in
                        the working folder and reused when the same run is started again)
  --rerun-md            md: run the MD again even if a saved trajectory with the same settings exists
  --traj TRAJ           snapshots: use a saved trajectory (npz) instead of running MD; traj: external MD trajectories,
                        one per temperature (comma-separated, in the order of --temps)
  --n-snap N_SNAP       snapshots: number of configurations per dimer
  --md-half             local: set the local-scan range from the full-crystal MD fluctuations (±k·σ)
  --md-k MD_K           local --md-half: range ±k·σ_MD

traj (external MD trajectories; --temps, --htau, --htau-list, --frame-tlt, --out as for md):
  --md-top MD_TOP       traj: topology / starting structure (.gro, .pdb or LAMMPS dump); required when --traj is .xtc
                        / .dcd etc.
  --traj-stride TRAJ_STRIDE
                        traj: use every n-th frame
  --skip-ps SKIP_PS     traj: discard the initial equilibration / ps (when the file has times)
  --skip-frames SKIP_FRAMES
                        traj: number of initial frames to discard
  --dt-frame DT_FRAME   traj: frame interval / fs (required when the file has no times; otherwise τ_c and ħ/τ are
                        meaningless)
  --timestep TIMESTEP   traj: LAMMPS time step / fs (converts TIMESTEP into time)
  --type-map TYPE_MAP   traj: atom type or atom name → element, e.g. "1:C,2:H,3:S" (LAMMPS dumps without an element
                        column)
  --core-atoms CORE_ATOMS
                        traj: atom numbers (from 1) of the reference monomer used in the fit; default: the largest
                        fused ring system
  --resname RESNAME     traj: only molecules with this residue name (with solvent or dopant molecules)
  --traj-supercell TRAJ_SUPERCELL
                        traj: number of unit cells na,nb,nc in the MD box (default: from the box lengths)

phonons (phonon-resolved dynamic disorder; force field, --supercell, --md-charges, --md-rc as for md):
  --ph-quantum          Quantum (Bose–Einstein) phonon occupation; default classical k_BT/ω²
  --ph-htau-auto        Take ħ/τ of TLT from the phonons (σ²-weighted mean ħω) instead of --htau
  --ph-gamma            Also report the Γ-point-only result for comparison
  --ph-real PH_REAL     TLT realizations (the numerical derivative for each branch uses the same random numbers)
  --ph-external PH_EXTERNAL
                        External (DFT) phonons: phonopy mesh.yaml / qpoints.yaml / band.yaml with eigenvectors
                        (--eigvecs); the mesh must be complete (MESH_SYMMETRY = .FALSE.) and the cell the same as the
                        CIF. CRYSTAL, VASP, QE etc. through the phonopy interface
  --ph-structure PH_STRUCTURE
                        phonopy.yaml, when the --ph-external file has no structure (qpoints.yaml)
  --ph-length-unit {auto,angstrom,bohr}
                        Length unit of the external file (auto: compared with the CIF cell)
  --ph-phase {positions,cell}
                        Phase convention of the eigenvectors: positions = phonopy (with fractional atomic
                        coordinates); cell = cell translations only

al (active-learning coupling surfaces):
  --al-init AL_INIT     Configurations per neighbour pair in round 1
  --al-abs AL_ABS       Absolute convergence floor / meV: a σ_V half-width below it also counts as converged (weakly
                        coupled dimers)
  --al-seed AL_SEED     Finished configurations of existing scans (comma separated) as initial training data, e.g. a
                        previous local scan rub_local; read only in the first run, then included in every round
  --al-batch AL_BATCH   Configurations per unconverged neighbour pair in each later round
  --al-target AL_TARGET
                        Convergence criterion: relative uncertainty of σ_V (95% half-width)
  --al-pool AL_POOL     Candidate pool: MD configurations per neighbour pair
  --al-delta {auto,on,off}
                        Δ-learning: GP mean β₀ + β₁·V_EHT, learning only the DFT − EHT difference (on by default for
                        new tasks; existing tasks keep their setting, switch with on / off)
  --al-goal {auto,sigma,mu}
                        Target of point selection and stopping: sigma = σ_V interval of each pair (default); mu =
                        interval of the TLT mobility, selecting points over all pairs by the posterior variance of μ
                        (v1.21). Existing tasks keep their setting; switch with sigma / mu
  --al-calib {auto,fixed,loo}
                        Calibration of the posterior intervals: fixed = fixed factor c = 2.0 (default, set on
                        pentacene); loo = c of each pair from the standardized leave-one-out residuals of its DFT
                        points. Both modes list c_LOO in the report. Existing tasks keep their setting
  --al-mu-target AL_MU_TARGET
                        Stopping criterion of --al-goal mu: relative 95% half-width of μ (default 0.01)
  --al-calib-report     Report the leave-one-out calibration factor c_LOO of each pair and the 95% interval of σ_V for
                        c = 1.5/2.0/2.5/c_LOO (report only; the selection is unchanged)
  --al-budget [N_BOOT]  al: error budget of the mobility (surface posterior, thermal samples, TLT realizations, ħ/τ,
                        σ_E); N_BOOT = number of bootstrap resamples of the thermal samples (default 40)
  --al-budget-sigma-e AL_BUDGET_SIGMA_E
                        Site-energy disorder σ_E / meV for --al-budget, hole and electron (e.g. "31,46", from polar)
  --al-mu-draws AL_MU_DRAWS
                        Posterior draws propagating the surface uncertainty to the TLT mobility after convergence (0 =
                        off)
  --al-surfaces AL_SURFACES
                        run / md: use the GP surfaces fitted by this active-learning task (overrides other sources)
  --force               al: continue even if the previous round has unfinished configurations
```

### db

Coupling-surface database. `db add <db> <name> --project <scan project>` stores the finished DFT dimers of a crystal;
`--cif`, `--ccdc`, `--al`, `--lambda`, `--md-csv` and `--validation` add the structure, the active-learning summary, the
reorganization energies, the MD results and the snapshot validation to `record.json`. A record is replaced with
`--overwrite`. `db list <db>` prints one line per crystal; `db export <db>` writes all dimers of all crystals to
`<db>/all_dimers.csv` (column `crystal` first) and a summary table.

```text
usage: mobility_tool db [-h] [--project PROJECT] [--cif CIF] [--no-cif] [--ccdc CCDC] [--al AL]
                        [--lambda REORG] [--md-csv MD_CSV] [--validation VALIDATION] [--note NOTE]
                        [--overwrite] [--out OUT]
                        {add,list,export} db [key]

positional arguments:
  {add,list,export}     Action
  db                    Database folder
  key                   add: record name of the crystal, e.g. rubrene_605654

options:
  -h, --help            show this help message and exit
  --project PROJECT     add: scan project of the crystal (folder with project.json)
  --cif CIF             add: crystal structure (cell and space group are stored; the file is copied)
  --no-cif              add: do not copy the CIF (structures that may not be redistributed)
  --ccdc CCDC           add: CCDC / COD deposition number
  --al AL               add: name of the active-learning task (ceds al --name)
  --lambda REORG        add: reorganization-energy result (<name>_lambda.json)
  --md-csv MD_CSV       add: result csv of ceds md (pair statistics, mobility against temperature)
  --validation VALIDATION
                        add: result csv of ceds validate (surfaces against direct snapshots)
  --note NOTE           add: free text stored in the record
  --overwrite           add: replace an existing record of the same name
  --out OUT             export: output csv (default <db>/all_dimers.csv)
```

### photocond

Photoconductivity under illumination. The chain is: exciton generation g = Φ(1 − R)(1 − e^(−αd))/d; free-carrier
yield η = k_d/(k_d + 1/τ_S) with the Braun dissociation rate k_d = 3k_L/(4πa³)·exp(−E_b/kT)·I₁(2√(2b))/√(2b),
b = e³F/(8πε₀ε_r k²T²) and a = e²/(4πε₀ε_r E_b); Langevin recombination k_L = e(μe + μh)/(ε₀ε_r) (times `--zeta`),
with optional trap recombination: ηg = k_r n² + n/τ_t; Δσ = e n (μe + μh). The mobilities are the ground-state
(polaron) mobilities, because photogenerated carriers relax within picoseconds. Example (pentacene, 300 K):
`python -m mobility_tool photocond --md-csv pentacene_md.csv --temp 300 --eps 4.3 --eb 0.5 --tau-s 0.08 --wavelength 670 --alpha 1e5 --thickness 50 --refl 0.1 --intensity "0.01 0.1 1" --field 1e5 --fluence 1 --out pc.csv`.
The yield depends exponentially on E_b; give E_b from band-edge gaps (or GW-BSE), not from the site-energy gap of `polar`.

```text
usage: mobility_tool photocond [-h] [--md-csv MD_CSV] [--mu-e MU_E] [--mu-h MU_H] --eps EPS [--eb EB]
                               [--et ET] [--eopt EOPT] [--tau-s TAU_S] --wavelength WAVELENGTH --alpha ALPHA
                               [--thickness THICKNESS] [--refl REFL] [--intensity INTENSITY] [--field FIELD]
                               [--temp TEMP] [--fluence FLUENCE] [--zeta ZETA] [--tau-trap TAU_TRAP]
                               [--out OUT]

options:
  -h, --help            show this help message and exit
  --out OUT             result csv

transport (from ceds md or given):
  --md-csv MD_CSV       result csv of ceds md: μe, μh at --temp
  --mu-e MU_E           electron mobility / cm² V⁻¹ s⁻¹
  --mu-h MU_H           hole mobility / cm² V⁻¹ s⁻¹
  --eps EPS             relative permittivity (polar: Lorentz–Lorenz)

excitons:
  --eb EB               exciton binding energy / eV
  --et ET               solid-state transport gap / eV (band edges)
  --eopt EOPT           optical gap / eV (E_b = E_t − E_opt)
  --tau-s TAU_S         singlet-exciton lifetime / ps (fission, radiative and non-radiative decay; default
                        1000)

sample and illumination:
  --wavelength WAVELENGTH
                        excitation wavelength / nm
  --alpha ALPHA         absorption coefficient at the wavelength / cm⁻¹
  --thickness THICKNESS
                        film thickness / nm
  --refl REFL           reflectance
  --intensity INTENSITY
                        intensity / W cm⁻², one or several values
  --field FIELD         electric field / V cm⁻¹, one or several values
  --temp TEMP           temperature / K
  --fluence FLUENCE     pulse energy density / μJ cm⁻² (adds the decay of Δσ after a pulse)

recombination:
  --zeta ZETA           reduction factor of Langevin recombination
  --tau-trap TAU_TRAP   trap-assisted (monomolecular) lifetime / ns
```

### scan

```text
usage: mobility_tool scan [-h]
                          {new,level,grid,valid,check,clone,import,status,precheck,collect,cp,ti,report,archive} ...

positional arguments:
  {new,level,grid,valid,check,clone,import,status,precheck,collect,cp,ti,report,archive}
                        Action
    new                 Create a scan project
    level               Add a computational level (writes mono.run)
    grid                Parameter grid (z / Δx / Δy / γ / θ / φ, written start:stop:step or a,b,c)
    valid               Random validation set (Latin hypercube)
    check               Symmetry-equivalence check
    clone               Recompute the same configurations at another level (functional / basis comparison)
    import              Import a scan folder written by make_dimers.py
    status              Progress of all scans
    precheck            Pre-run check / repair of completion marks
    collect             Parse the outputs and write results.csv
    cp                  Gaussian counterpoise-corrected interaction-energy inputs
    ti                  Gaussian transfer-integral inputs (level comparison)
    report              Analysis and report (distance decay, slip maps, separability, V–S, models,
                        validation, level comparison, energies, reorganization)
    archive             Archive (all_structures.xyz, all_results.csv, README, raw outputs)

options:
  -h, --help            show this help message and exit
```

**ORCA and xtb levels (1.29.0).** Besides ADF, a level can be computed with ORCA or xtb:

```text
python -m mobility_tool scan level proj --engine orca --method "B3LYP D3BJ" --qc-basis def2-SVP --nprocs 8
python -m mobility_tool scan level proj --engine xtb --gfn 1
```

Run `monomer/<level>/run_mono.sh` (Windows: `run_mono.bat`) once: it computes monomer A and writes
`mono.molden.input`, the phase reference of every dimer of the level. The batch files of a scan then compute B and AB
for each dimer (`outputs/<id>/`). The coupling is obtained by the dimer projection on the Molden files, with the
orbital signs of B aligned to the reference monomer, so V keeps its sign over the scan and can be fitted by the coupling
surfaces and the active-learning loop exactly like ADF data. Set `ORCA_EXE` (full path, needed for parallel ORCA) or
`XTB_EXE` if the programs are not on PATH. Use a basis without diffuse functions: the projection needs all basis
functions (`%scf Sthresh 1e-8 end` is written into the ORCA input). The column `phase_B_hole` / `phase_B_electron` of
the results shows how well B's orbital matches the moved reference orbital (±1 for a rigid copy).

### excited-gen

```text
usage: mobility_tool excited-gen [-h] [-o OUTDIR] [--name NAME] [--method METHOD] [--basis BASIS]
                                 [--sp-basis SP_BASIS] [--solvent SOLVENT] [--nstates NSTATES]
                                 [--charge CHARGE] [--mult MULT] [--nproc NPROC] [--mem MEM]
                                 geom

positional arguments:
  geom                 Structure file (xyz / gjf / log)

options:
  -h, --help           show this help message and exit
  -o, --outdir OUTDIR  Output folder
  --name NAME          Job name (prefix of the generated files)
  --method METHOD      Method (functional)
  --basis BASIS        Basis set
  --sp-basis SP_BASIS  Basis set of the single points
  --solvent SOLVENT    PCM solvent
  --nstates NSTATES    Number of excited states
  --charge CHARGE      Molecular charge (default 0)
  --mult MULT          Spin multiplicity of the neutral molecule (default 1)
  --nproc NPROC        Processors per Gaussian job (%nprocshared)
  --mem MEM            Memory per Gaussian job (%mem), e.g. 16GB
```

### excited-read

```text
usage: mobility_tool excited-read [-h] dir name

positional arguments:
  dir         Folder with the calculations
  name        Job name used by excited-gen

options:
  -h, --help  show this help message and exit
```

### vibronic

```text
usage: mobility_tool vibronic [-h] --ev EV [--temp TEMP] [--fwhm FWHM] log

positional arguments:
  log          Gaussian output (log)

options:
  -h, --help   show this help message and exit
  --ev EV      Vertical emission energy / eV
  --temp TEMP  Temperature / K of the vibronic spectrum
  --fwhm FWHM  Line width (FWHM) / eV
```

### tunneling

Hopping rate with quantum nuclear tunneling (Fermi golden rule over the Huang–Rhys factors of all intramolecular
modes of both charge states; Nan et al., Phys. Rev. B 79, 115203 (2009)). Input: the two mode files of `reorg-decomp`.
Prints λ (quantum / classical), k_FGR/k_Marcus and k_MLJ/k_Marcus at ΔG = 0 for each temperature; with `--cif` also
the zero-field mobility from FGR and from Marcus with the same λ (EHT couplings), and with `--kmc` a KMC check.
The same rates are available in `kmc --rate fgr --modes …`. Limits checked in `tests/test_v51.py`: all modes
classical → Marcus, one high-frequency mode → Marcus–Levich–Jortner.

```
python -m mobility_tool tunneling --modes pen_neutral_modes.csv pen_ion_modes.csv --cif pentacene.cif --temps 100,200,300 --out fgr.csv
```

```
usage: mobility_tool tunneling [-h] --modes MODES [MODES ...] [--temps TEMPS]
                               [--lam-out LAM_OUT]
                               [--classical-below CLASSICAL_BELOW] [--cif CIF]
                               [--carrier {hole,electron}] [--cutoff CUTOFF]
                               [--kmc] [--sigma SIGMA] [--pi] [--out OUT]

options:
  -h, --help            show this help message and exit
  --modes MODES [MODES ...]
                        mode files of reorg-decomp: <prefix>_neutral_modes.csv
                        and <prefix>_ion_modes.csv
  --temps TEMPS         temperatures / K, e.g. 100,200,300
  --lam-out LAM_OUT     classical (outer-sphere) reorganization energy / eV
  --classical-below CLASSICAL_BELOW
                        treat modes below this frequency / cm⁻¹ classically
                        (default 0: all quantum)
  --cif CIF             crystal: mobility tensor with EHT couplings (FGR and
                        Marcus, same λ)
  --carrier {hole,electron}
                        Charge carrier
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å
                        (default 4.0)
  --kmc                 --cif: also run KMC with the FGR rates (checks the
                        tensor)
  --sigma SIGMA         --kmc: Gaussian site-energy disorder / eV
  --pi                  use the highest occupied / lowest unoccupied π
                        orbitals
  --out OUT             write the table to this csv file
```

### tvcf

Excited-state decay rates from thermal vibration correlation functions (harmonic potentials with frequency changes
and Duschinsky rotation; Peng et al., J. Chem. Phys. 126, 114302 (2007); Niu et al., J. Phys. Chem. A 114, 7817
(2010)). The two states come from freq fchk files (same atoms, same order); give at least one coupling:
`--mu` / `--fosc` (radiative rate and emission spectrum, `--ht-dipole` adds Herzberg–Teller), `--nac` (internal
conversion from the Cartesian non-adiabatic coupling vector at the initial geometry) or `--soc` (intersystem
crossing, `--ht-soc` adds the spin-vibronic part, `--triplet-initial` for T → S). Writes `<out>_rates.csv` and
`<out>_spectrum.csv`. Tutorial: docs/tutorials/04.

```
python -m mobility_tool tvcf --initial S1.fchk --final S0.fchk --fosc 0.05 --nac nac.txt --temps 77,300 --out S1S0
```

```
usage: mobility_tool tvcf [-h] [--initial INITIAL] [--final FINAL] [--modes MODES] [--de DE] [--temps TEMPS]
                          [--mu MU] [--mu-debye] [--fosc FOSC] [--e-vert E_VERT] [--ht-dipole HT_DIPOLE]
                          [--nac NAC] [--nac-modes NAC_MODES] [--soc SOC] [--ht-soc HT_SOC]
                          [--triplet-initial] [--n-refr N_REFR] [--floor-cm FLOOR_CM]
                          [--damping-fs DAMPING_FS] [--out OUT]

options:
  -h, --help            show this help message and exit
  --initial INITIAL     freq fchk of the initial state (e.g. S1 or T1)
  --final FINAL         freq fchk of the final state (e.g. S0, or T1 for ISC)
  --modes MODES         instead of fchk files: table of frequencies and Huang–Rhys factors (displaced
                        oscillators, same frequencies in both states)
  --de DE               adiabatic energy gap E_initial − E_final / eV (default: from the fchk total
                        energies)
  --temps TEMPS         temperatures / K, e.g. 77,300
  --mu MU               transition dipole (a.u., e·a0): |μ| or μx,μy,μz → radiative rate
  --mu-debye            --mu (and --mu-s1 / --mu-t1) are in debye
  --fosc FOSC           oscillator strength instead of --mu (with --e-vert)
  --e-vert E_VERT       vertical energy / eV belonging to --fosc (default: --de)
  --ht-dipole HT_DIPOLE
                        Herzberg–Teller: table 'mode, dμx, dμy, dμz' (a.u. per √amu·a0, initial-state normal
                        modes in increasing frequency)
  --nac NAC             non-adiabatic coupling ⟨Φ_f|∂Φ_i/∂R⟩ at the initial geometry, one row per atom
                        (bohr⁻¹; ORCA output or any table) → internal conversion
  --nac-modes NAC_MODES
                        non-adiabatic coupling per initial-state mode, table 'mode, value' (a.u. per
                        √amu·a0)
  --soc SOC             spin–orbit coupling / cm⁻¹ (root of the sum of |⟨S|H_SO|T_m⟩|² over the triplet
                        sublevels) → intersystem crossing
  --ht-soc HT_SOC       spin-vibronic (HT) part of the SOC: table 'mode, dSOC' (cm⁻¹ per √amu·a0)
  --triplet-initial     the initial state is the triplet (T → S): average over its three sublevels (factor
                        1/3)
  --n-refr N_REFR       refractive index of the medium (k_r ∝ n²)
  --floor-cm FLOOR_CM   raise frequencies below this value / cm⁻¹ to it
  --damping-fs DAMPING_FS
                        Gaussian damping time / fs (Gaussian broadening σ ≈ 0.93 eV·fs / τ)
  --out OUT             prefix of the output files (<prefix>_rates.csv, <prefix>_spectrum.csv)
```

### tadf

Kinetics of an emitter from the freq fchk files of S0, S1 and T1: k_r and k_IC (S1 → S0), k_ISC (S1 → T1),
k_RISC (T1 → S1, averaged over the triplet sublevels), the T1 decay (`--soc-t1s0`, `--mu-t1`), then the rate
equations: prompt and delayed lifetimes and quantum yields.

* Couplings can be read from other programs: `--soc-file` takes the PySOC output (Gaussian TDDFT; table or `-c` CSV),
  the ORCA SOCME block or a table `S1, T2, value` and picks S1–T1, S0–T1, S1–T2 and S1–T3; `--nac` takes the
  Gaussian log or fchk of a TD frequency job (NAC is computed by default in TD frequency jobs, or with `TD(NAC)`),
  the ORCA output or a table.
* Higher triplets: `--e-t2` / `--e-t3` (adiabatic energies; `--t2` / `--t3` freq fchk files optional, otherwise the
  T1 surface is used at that energy) with their SOC to S1. T(n+1) → T(n) internal conversion has the rate `--k-tt`
  (default 10¹¹ s⁻¹; upward by detailed balance). The output gives the eigen-lifetimes, quantum yields, the share of
  each triplet in the RISC flux of the delayed phase, the pre-equilibrium k_RISC, and the rates an experiment would
  extract from τ and Φ with the two-state model (`k_RISC = k_p k_d Φ_d / (k_ISC Φ_p)`), which is what the measured
  k_RISC values in the literature are.
* Herzberg–Teller: `--ht-dipole` (dμ/dQ, S1 modes) and `--ht-soc` (dSOC(S1,T1)/dQ, S1 modes) from `ht-read`. The SOC
  derivative is transformed to the T1 modes for k_RISC, so the two rates keep detailed balance.
* Second-order spin-vibronic coupling (`--ht-sv`, table written by `ht-read` from the same SOC jobs): the T1–T2
  linear vibronic coupling λ_k is obtained from the triplet gaps at ±δ (equal-curvature LVC model,
  gap² = (Δ0 + κQ)² + 4λ²Q²) and gives the effective S1–T1 coupling V(S1,T2) λ_k / ΔE(T2−T1) per mode. Its sign
  relative to the direct coupling is not determined by energies, so `--sv-samples` random sign sets are used and
  the mean and range of k_ISC and k_RISC are reported.
* Energies: `--energies` takes the corrected adiabatic energies of `hl-energies`.
* Solid state: `--qm-atoms N` uses the QM block of the Hessian of ONIOM cluster fchk files (`oniom-gen`);
  `--freeze-below` sets the displacements of low-frequency modes to zero; `--curvilinear` takes the displacement
  between the minima in internal coordinates (large torsions without the rectilinear artefact).
* Uncertainty: `--unc-gap` (σ of ΔE_ST, eV), `--unc-soc` (lognormal σ of every SOC), `--unc-tn`, `--unc-ktt`
  (range of k_TT): Monte Carlo over the parameters with the correlation functions computed once; medians, 68% and
  95% intervals of k_ISC, k_RISC, the extracted k_RISC, τ_delayed and PLQY.

```
python -m mobility_tool tadf --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --fosc 0.02 --soc-file soc_S1geom.csv --e-t2 2.70 --ht-soc ht_soc.csv --out tadf.json
```

```
usage: mobility_tool tadf [-h] --s0 S0 --s1 S1 --t1 T1 [--e-s1 E_S1] [--e-t1 E_T1] [--fosc FOSC] [--e-vert E_VERT]
                          [--mu-s1 MU_S1] [--mu-t1 MU_T1] [--mu-debye] [--soc SOC] [--soc-t1s0 SOC_T1S0]
                          [--soc-file SOC_FILE] [--t2 T2] [--t3 T3] [--e-t2 E_T2] [--e-t3 E_T3] [--soc-t2 SOC_T2]
                          [--soc-t3 SOC_T3] [--ht-dipole HT_DIPOLE] [--ht-soc HT_SOC] [--qm-atoms QM_ATOMS]
                          [--unc-gap UNC_GAP] [--unc-soc UNC_SOC] [--unc-tn UNC_TN] [--unc-ktt UNC_KTT]
                          [--unc-samples UNC_SAMPLES] [--freeze-below FREEZE_BELOW] [--curvilinear]
                          [--energies ENERGIES] [--ht-sv HT_SV] [--sv-samples SV_SAMPLES] [--k-tt K_TT] [--nac NAC]
                          [--temps TEMPS] [--n-refr N_REFR] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS]
                          [--out OUT]

options:
  -h, --help            show this help message and exit
  --s0 S0               freq fchk of S0
  --s1 S1               freq fchk of S1 (TD-DFT opt + freq)
  --t1 T1               freq fchk of T1
  --e-s1 E_S1           adiabatic S1 energy above S0 / eV (default: from the fchk files)
  --e-t1 E_T1           adiabatic T1 energy above S0 / eV (default: from the fchk files)
  --fosc FOSC           S1 → S0 oscillator strength
  --e-vert E_VERT       vertical S1 energy / eV belonging to --fosc (default: --e-s1)
  --mu-s1 MU_S1         instead of --fosc: |μ(S1→S0)| / a.u.
  --mu-t1 MU_T1         |μ(T1→S0)| / a.u. from SOC-TDDFT → phosphorescence rate
  --mu-debye            --mu-s1 / --mu-t1 are in debye
  --soc SOC             S1–T1 spin–orbit coupling / cm⁻¹ (or from --soc-file)
  --soc-t1s0 SOC_T1S0   T1–S0 spin–orbit coupling / cm⁻¹ → non-radiative T1 decay (or from --soc-file)
  --soc-file SOC_FILE   spin–orbit couplings from PySOC (Gaussian; table or -c CSV), ORCA (SOCME block) or a table
                        'S1, T2, value': S1–T1, S0–T1, S1–T2, S1–T3 are taken from it
  --t2 T2               freq fchk of T2 (optional: without it the T1 surface is used at the energy --e-t2)
  --t3 T3               freq fchk of T3 (optional, as --t2)
  --e-t2 E_T2           adiabatic T2 energy above S0 / eV → T2 in the kinetics
  --e-t3 E_T3           adiabatic T3 energy above S0 / eV → T3 in the kinetics
  --soc-t2 SOC_T2       S1–T2 spin–orbit coupling / cm⁻¹ (or from --soc-file)
  --soc-t3 SOC_T3       S1–T3 spin–orbit coupling / cm⁻¹ (or from --soc-file)
  --ht-dipole HT_DIPOLE
                        Herzberg–Teller dμ/dQ along the S1 modes (table of ht-read: 'mode, dμx, dμy, dμz', a.u. per
                        √amu·a0) → k_r and the spectrum
  --ht-soc HT_SOC       Herzberg–Teller dSOC(S1,T1)/dQ along the S1 modes (table of ht-read: 'mode, dSOC', cm⁻¹ per
                        √amu·a0) → k_ISC and k_RISC
  --qm-atoms QM_ATOMS   cluster (ONIOM) fchk files: the first N atoms are the molecule; its Hessian block with the
                        environment fixed is used (oniom-gen)
  --unc-gap UNC_GAP     uncertainty of ΔE_ST / eV (standard deviation) → intervals of the rates, lifetimes and PLQY
  --unc-soc UNC_SOC     relative uncertainty of every SOC (lognormal σ, e.g. 0.3)
  --unc-tn UNC_TN       uncertainty of Tn − T1 / eV
  --unc-ktt UNC_KTT     range of k_TT / s⁻¹ for the uncertainty, e.g. 1e10,1e12
  --unc-samples UNC_SAMPLES
                        Monte Carlo samples of the uncertainty
  --freeze-below FREEZE_BELOW
                        set the displacements of modes below this frequency / cm⁻¹ to zero (low-frequency torsions
                        hindered in the solid)
  --curvilinear         displacement between the minima in internal coordinates (large torsions of peripheral groups
                        without the rectilinear artefact)
  --energies ENERGIES   adiabatic energies from hl-energies (JSON): E_S1, E_T1, E_T2, E_T3 (explicit --e-* options
                        take precedence)
  --ht-sv HT_SV         second-order spin-vibronic S1–T1 coupling via T2 along the S1 modes (table of ht-read: 'mode,
                        dV_sv', cm⁻¹ per √amu·a0)
  --sv-samples SV_SAMPLES
                        random relative signs of the spin-vibronic terms (mean and range are reported)
  --k-tt K_TT           internal conversion T(n+1) → T(n) / s⁻¹ (the upward rate follows from detailed balance)
  --nac NAC             S1–S0 non-adiabatic coupling at the S1 geometry → internal conversion: Gaussian log or fchk of
                        TD(NAC) / a TD freq job, ORCA output, or a table (bohr⁻¹, one row per atom)
  --temps TEMPS         Temperatures / K, e.g. 100,150,200,250,300
  --n-refr N_REFR       refractive index of the medium (k_r ∝ n²)
  --floor-cm FLOOR_CM   raise frequencies below this value / cm⁻¹ to it
  --damping-fs DAMPING_FS
                        Gaussian damping time / fs
  --out OUT             write the results to this JSON file
```

### spectrum

Vibronic absorption (S0 → S1), fluorescence (S1 → S0) and, with `--t1`, phosphorescence (T1 → S0) from the same
correlation functions: peak, FWHM (nm and meV), Stokes shift, optional Gaussian broadening (`--broaden`, FWHM in
meV, for the inhomogeneous width in solution or film) and comparison with measured spectra (`--exp-abs`,
`--exp-fl`, `--exp-phos`: two columns, nm or eV). `--shift` moves each calculated band onto the measured peak before
the shapes are compared. Writes `<prefix>_<T>K.csv`, `<prefix>_<T>K.png` and `<prefix>_summary.json`.

```
python -m mobility_tool spectrum --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --exp-fl PL_toluene.txt --temps 300 --out em
```

```
usage: mobility_tool spectrum [-h] --s0 S0 --s1 S1 [--t1 T1] [--e-s1 E_S1] [--e-t1 E_T1] [--fosc FOSC]
                              [--e-vert E_VERT] [--mu MU] [--mu-debye] [--ht-dipole HT_DIPOLE] [--temps TEMPS]
                              [--broaden BROADEN] [--damping-fs DAMPING_FS] [--floor-cm FLOOR_CM] [--exp-abs EXP_ABS]
                              [--exp-fl EXP_FL] [--exp-phos EXP_PHOS] [--shift] [--unit {nm,eV}] [--out OUT]

options:
  -h, --help            show this help message and exit
  --s0 S0               freq fchk of S0
  --s1 S1               freq fchk of S1
  --t1 T1               freq fchk of T1 → phosphorescence
  --e-s1 E_S1           adiabatic S1 energy / eV (default: from the fchk files)
  --e-t1 E_T1           adiabatic T1 energy / eV (default: from the fchk files)
  --fosc FOSC           oscillator strength (only needed with --ht-dipole)
  --e-vert E_VERT       vertical energy / eV belonging to --fosc
  --mu MU               instead of --fosc: |μ(S1→S0)| / a.u.
  --mu-debye            --mu is in debye
  --ht-dipole HT_DIPOLE
                        dμ/dQ along the S1 modes (table of ht-read)
  --temps TEMPS         Temperatures / K, e.g. 100,150,200,250,300
  --broaden BROADEN     additional Gaussian broadening, FWHM / meV (inhomogeneous: solvent, film)
  --damping-fs DAMPING_FS
                        Gaussian damping time / fs (homogeneous width)
  --floor-cm FLOOR_CM   raise frequencies below this value / cm⁻¹ to it
  --exp-abs EXP_ABS     measured absorption spectrum (two columns: nm or eV, intensity)
  --exp-fl EXP_FL       measured fluorescence (PL) spectrum
  --exp-phos EXP_PHOS   measured phosphorescence spectrum
  --shift               move each calculated band onto the measured peak before the shapes are compared and plotted
  --unit {nm,eV}        x axis of the figure
  --out OUT             prefix of the output files (<prefix>_<T>K.csv / .png, _summary.json)
```

### hl-gen / hl-energies

Mixed-level excitation energies: vibrations from DFT, energies from a higher-level method.
E_adiab(X) = E_adiab^DFT(X) + [E_vert^HL(X) − E_vert^DFT(X)] with both vertical energies at one geometry; higher
triplets as E_adiab(T1) + [E_vert^HL(Tn) − E_vert^HL(T1)]. `hl-gen` writes the ORCA input (STEOM-DLPNO-CCSD or
bt-PNO-STEOM-CCSD, singlets and triplets with `DoTriplet true`); `hl-energies` reads Gaussian TD, ORCA TDDFT, ORCA
STEOM or a table (`S1 2.84`, e.g. SCS-CC2 from another program) and writes the JSON read by `tadf --energies`.

```
python -m mobility_tool hl-gen --geom S0.fchk --out S0_steom.inp
python -m mobility_tool hl-energies --dft-vert S0_td.out --hl-vert S0_steom.out --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk
```

```
usage: mobility_tool hl-gen [-h] --geom GEOM [--method {steom,bt-steom}] [--nroots NROOTS] [--nproc NPROC]
                            [--maxcore MAXCORE] [--charge CHARGE] [--mult MULT] --out OUT

options:
  -h, --help            show this help message and exit
  --geom GEOM           fchk or xyz file with the geometry (usually S0, S1 or T1)
  --method {steom,bt-steom}
                        Method (functional)
  --nroots NROOTS       excited states of each multiplicity
  --nproc NPROC         Processors per Gaussian job (%nprocshared)
  --maxcore MAXCORE     memory per core / MB
  --charge CHARGE       Molecular charge (default 0)
  --mult MULT           Spin multiplicity of the neutral molecule (default 1)
  --out OUT             ORCA input file to write
```

```
usage: mobility_tool hl-energies [-h] --dft-vert DFT_VERT --hl-vert HL_VERT [--s0 S0] [--s1 S1] [--t1 T1]
                                 [--e-s1 E_S1] [--e-t1 E_T1] [--n-triplets N_TRIPLETS] [--out OUT]

options:
  -h, --help            show this help message and exit
  --dft-vert DFT_VERT   DFT vertical energies (Gaussian TD 50-50 output or table)
  --hl-vert HL_VERT     high-level vertical energies at the same geometry (ORCA STEOM / TDDFT output, or a table 'S1
                        2.84', e.g. from SCS-CC2)
  --s0 S0               freq fchk of S0 (for the DFT adiabatic energies)
  --s1 S1               freq fchk of S1
  --t1 T1               freq fchk of T1
  --e-s1 E_S1           DFT adiabatic S1 energy / eV instead of the fchk files
  --e-t1 E_T1           DFT adiabatic T1 energy / eV instead of the fchk files
  --n-triplets N_TRIPLETS
                        number of triplets in the output (T1 … Tn)
  --out OUT             Output file
```

### aggregate

Vibronic exciton spectra of the crystal: Holstein Hamiltonian in the one-particle approximation (Spano) on a
periodic supercell with TrESP couplings; effective high-frequency mode and line width from the S0/S1 fchk files.
Reports the Davydov splitting, absorption and emission peaks and FWHM, the 0–0/0–1 emission ratio against the
monomer (H/J character) and the coherence number (0–0 emission of one exciton relative to one molecule). `--conc`
dilutes the emitters on the lattice (doped films), `--sigma-static` adds site-energy disorder and `--md-ps` draws
the contact couplings from their thermal distribution (rigid-body MD). Checked against the Clark–Spano A1/A2 ratio
of H and J chains (within 1%).

```
usage: mobility_tool aggregate [-h] --cif CIF [--cutoff CUTOFF] [--charges CHARGES] [--active ACTIVE] [--mu MU]
                               [--screening SCREENING] [--n-refr N_REFR] [--s0 S0] [--s1 S1] [--cut-cm CUT_CM]
                               [--omega OMEGA] [--hr HR] [--e00 E00] [--sigma SIGMA] [--vmax VMAX]
                               [--supercell SUPERCELL] [--r-max R_MAX] [--conc CONC] [--sigma-static SIGMA_STATIC]
                               [--realizations REALIZATIONS] [--md-ps MD_PS] [--md-equil MD_EQUIL] [--temp TEMP]
                               [--seed SEED] [--out OUT]

options:
  -h, --help            show this help message and exit
  --cif CIF             Crystal structure (CIF)
  --cutoff CUTOFF       contact distance for the dimers / Å
  --charges CHARGES     'indo' or a Gaussian log with transition charges (as exciton)
  --active ACTIVE       INDO/S–CIS active space (occupied and virtual orbitals)
  --mu MU               rescale the transition charges to this transition dipole / D
  --screening SCREENING
                        screening factor of the Coulomb coupling
  --n-refr N_REFR       refractive index; screening = 1/n² unless --screening is given
  --s0 S0               freq fchk of S0 (effective mode, S and E00 from S0/S1)
  --s1 S1               freq fchk of S1
  --cut-cm CUT_CM       modes above this frequency form the effective mode
  --omega OMEGA         without fchk files: effective mode / meV
  --hr HR               without fchk files: Huang–Rhys factor of the effective mode
  --e00 E00             0–0 energy of the monomer / eV (default from the fchk files)
  --sigma SIGMA         Gaussian width of each line / meV (default: from the low-frequency modes)
  --vmax VMAX           vibrational quanta of the effective mode
  --supercell SUPERCELL
                        periodic supercell of the exciton Hamiltonian
  --r-max R_MAX         range of the couplings / Å
  --conc CONC           fractions of occupied sites (emitter concentration), e.g. 1,0.3,0.05
  --sigma-static SIGMA_STATIC
                        static site-energy disorder σ / meV
  --realizations REALIZATIONS
                        disorder / dilution realizations
  --md-ps MD_PS         rigid-body MD for the dynamic disorder of the couplings / ps
  --md-equil MD_EQUIL   MD equilibration / ps
  --temp TEMP           Temperature / K
  --seed SEED           random seed of the realizations
  --out OUT             JSON (and PNG) to write
```

### oniom-gen

ONIOM (QM:UFF) cluster from the CIF: the central molecule (high layer) and every molecule with an atom within
`--radius` (low layer, UFF types from connectivity, frozen). With per-atom charges of the monomer (`--charges`,
e.g. RESP from Multiwfn) the QM region is electrostatically embedded. Inputs for S0, S1 and T1 opt + freq; the
rates and spectra in the crystal follow with `--qm-atoms N` (QM block of the Hessian, environment fixed: no rigid
modes are projected out, the cage turns them into librations).

```
usage: mobility_tool oniom-gen [-h] --cif CIF [--radius RADIUS] [--charges CHARGES] [--level LEVEL] [--nproc NPROC]
                               [--mem MEM] --out OUT

options:
  -h, --help         show this help message and exit
  --cif CIF          Crystal structure (CIF)
  --radius RADIUS    environment: molecules with an atom within this distance of the central molecule / Å
  --charges CHARGES  per-atom charges of the monomer in the atom order of the crystal molecule (Multiwfn .chg or one
                     value per line) → electrostatic embedding
  --level LEVEL      QM method/basis of the high layer
  --nproc NPROC      Processors per Gaussian job (%nprocshared)
  --mem MEM          Memory per Gaussian job (%mem), e.g. 16GB
  --out OUT          folder for the inputs
```

### modes

Mode-resolved diagnostics of one transition: λ and Huang–Rhys factor per mode, Duschinsky purity, large-amplitude
low-frequency modes (ω < 150 cm⁻¹ and S > 0.5), the rate (k_IC with `--nac`, otherwise the FC rate) with the
displacement (and NAC) of one candidate mode removed at a time, and λ from Cartesian against internal-coordinate
displacements.

```
usage: mobility_tool modes [-h] --initial INITIAL --final FINAL [--nac NAC] [--de DE] [--temp TEMP] [--top TOP]
                           [--low-cm LOW_CM] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS] [--out OUT]

options:
  -h, --help            show this help message and exit
  --initial INITIAL     freq fchk of the initial state
  --final FINAL         freq fchk of the final state
  --nac NAC             non-adiabatic coupling (as tadf --nac) → k_IC instead of the FC rate
  --de DE               adiabatic gap / eV (default from the fchk files)
  --temp TEMP           Temperature / K
  --top TOP             candidate modes for the leave-one-out rates
  --low-cm LOW_CM       low-frequency range for the candidates / cm⁻¹
  --floor-cm FLOOR_CM   raise frequencies below this value / cm⁻¹ to it
  --damping-fs DAMPING_FS
                        Gaussian damping time / fs
  --out OUT             CSV of the per-mode table
```

### optoel

Charge transport and photophysics of one crystal in one run: EHT couplings (π frontier orbitals), Marcus hopping
mobility tensor of holes and electrons with the regime check 2|J|/λ, λ_h and λ_e from the neutral and ion fchk
files (harmonic, both surfaces), TADF rates, molecular emission FWHM, Davydov splitting and aggregate emission. The
project template `optoelectronic` runs it with `spectrum` and `aggregate`.

```
usage: mobility_tool optoel [-h] --cif CIF --s0 S0 --s1 S1 --t1 T1 [--cation CATION] [--anion ANION] [--lam-h LAM_H]
                            [--lam-e LAM_E] [--fosc FOSC] [--soc SOC] [--soc-file SOC_FILE] [--nac NAC] [--e-t2 E_T2]
                            [--energies ENERGIES] [--j-scale J_SCALE] [--cutoff CUTOFF] [--temp TEMP] [--no-exciton]
                            [--out OUT]

options:
  -h, --help           show this help message and exit
  --cif CIF            Crystal structure (CIF)
  --s0 S0              freq fchk of S0
  --s1 S1              freq fchk of S1
  --t1 T1              freq fchk of T1
  --cation CATION      freq fchk of the cation → λ_h
  --anion ANION        freq fchk of the anion → λ_e
  --lam-h LAM_H        λ_h / eV instead of --cation
  --lam-e LAM_E        λ_e / eV instead of --anion
  --fosc FOSC          S1 → S0 oscillator strength
  --soc SOC            S1–T1 SOC / cm⁻¹
  --soc-file SOC_FILE  SOC from PySOC / ORCA / table (as tadf)
  --nac NAC            S1–S0 NAC (as tadf)
  --e-t2 E_T2          adiabatic T2 energy / eV (with --soc-file)
  --energies ENERGIES  adiabatic energies from hl-energies (JSON)
  --j-scale J_SCALE    factor on the EHT couplings (e.g. from a DFT calibration)
  --cutoff CUTOFF      Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
  --temp TEMP          Temperature / K
  --no-exciton         skip the exciton couplings and aggregate spectrum
  --out OUT            JSON with all results
```

### hopping

Hopping mobility with dynamic (thermal) coupling disorder for weakly coupled crystals (2|V|/λ ≪ 1, typical of MR-TADF
emitters). With couplings that fluctuate faster than a hop (non-Condon, fast-modulation limit) the rate is the golden-
rule rate with ⟨V²⟩ = ⟨V⟩² + σ_V²; ⟨V⟩ and σ_V per dimer group and temperature come from the first table of any `ceds
mc / md / traj` result csv, or a plain table. Rates: Marcus, Marcus–Levich–Jortner (effective mode ħω, a fraction
`--f-classical` of λ classical) or FGR over all modes. The zero-field tensor is the exact homogenized random walk on
the full crystal graph (all molecules of the cell); μ_static (⟨V⟩² only) and μ_dynamic are reported side by side, with
an optional KMC check. Groups with ⟨V⟩ ≈ 0 by symmetry transport only through σ_V.

```
usage: mobility_tool hopping [-h] --cif CIF --stats STATS [--lam LAM] [--lam-h LAM_H] [--lam-e LAM_E]
                             [--model {marcus,mlj,fgr}] [--hw HW] [--f-classical F_CLASSICAL] [--lam-out LAM_OUT]
                             [--modes MODES [MODES ...]] [--classical-below CLASSICAL_BELOW] [--temps TEMPS]
                             [--carrier {hole,electron,both}] [--cutoff CUTOFF] [--kmc] [--out OUT]

options:
  -h, --help            show this help message and exit
  --cif CIF             Crystal structure (CIF)
  --stats STATS         ceds mc / md / traj result csv (<V>, σ_V per group and T) or a table: group, hole, electron,
                        sigma_hole, sigma_electron (meV)
  --lam LAM             reorganization energy / eV (both carriers)
  --lam-h LAM_H         λ of holes / eV
  --lam-e LAM_E         λ of electrons / eV
  --model {marcus,mlj,fgr}
                        rate expression
  --hw HW               MLJ effective mode / eV
  --f-classical F_CLASSICAL
                        MLJ: fraction of λ from low-frequency modes, treated classically (default 0.3)
  --lam-out LAM_OUT     classical (outer-sphere) λ / eV, added to λ
  --modes MODES [MODES ...]
                        FGR: mode files of reorg-decomp (<prefix>_neutral_modes.csv, <prefix>_ion_modes.csv)
  --classical-below CLASSICAL_BELOW
                        FGR: modes below this / cm⁻¹ classical
  --temps TEMPS         Temperatures / K (default: those of --stats; 300 for a table)
  --carrier {hole,electron,both}
                        Charge carrier
  --cutoff CUTOFF       Neighbour criterion: shortest atom-atom distance / Å (as in ceds)
  --kmc                 independent KMC check of the tensor
  --out OUT             csv of μ_static, μ_dynamic per T and carrier
```

### cif-clean

Solvates: splits the cell into molecules, classifies them by formula (host = largest), reads the PLATON SQUEEZE /
Olex2 solvent-mask blocks (void volume, electrons → solvent molecules per host), computes the solvent-accessible void
of the host lattice (probe-occupiable volume, grid) and writes the desolvated P1 CIF. A void above 5% means the host
lattice is held up by the solvent: couplings can use the crystal structure, an MD should keep the solvent.

```
usage: mobility_tool cif-clean [-h] [--out OUT] [--probe PROBE] [--json JSON] cif

positional arguments:
  cif            Crystal structure (CIF)

options:
  -h, --help     show this help message and exit
  --out OUT      desolvated CIF (P1, host molecules only)
  --probe PROBE  probe radius / Å for the void (default 1.2, as PLATON)
  --json JSON    report as JSON
```

### md-setup

GROMACS crystal MD from the CIF and the Sobtop (GAFF / AMBER) itp or top of the molecule: every crystal molecule is
matched atom by atom to the itp order by bond-graph isomorphism (elements from the masses), the supercell is chosen so
that every box width is at least 2 (r_c + 0.15 nm), the box is reduced to the GROMACS triclinic form, and topol.top,
em / nvt / npt / prod mdp per temperature (Parrinello–Rahman, anisotropic with fixed angles; frames every 5 fs),
run_md.bat (Windows) and run_md.sh are written. The production run ends as a whole-molecule .gro trajectory that `ceds
traj` reads directly (reduced boxes are mapped back to the supercell basis).

```
usage: mobility_tool md-setup [-h] --cif CIF --itp ITP [ITP ...] [--outdir OUTDIR] [--name NAME]
                              [--supercell SUPERCELL] [--rc RC] [--temps TEMPS] [--nvt-ps NVT_PS] [--npt-ps NPT_PS]
                              [--prod-ps PROD_PS] [--out-fs OUT_FS] [--keep-solvent]

options:
  -h, --help            show this help message and exit
  --cif CIF             Crystal structure (CIF)
  --itp ITP [ITP ...]   Sobtop .itp / .top of the molecule (and of the solvent with --keep-solvent)
  --outdir OUTDIR       output directory
  --name NAME           system name (default: the CIF name)
  --supercell SUPERCELL
                        na,nb,nc (default: every box width ≥ 2 (r_c + 0.15 nm))
  --rc RC               cut-off / nm
  --temps TEMPS         Temperatures / K, e.g. 100,150,200,250,300
  --nvt-ps NVT_PS       NVT equilibration / ps
  --npt-ps NPT_PS       NPT lattice equilibration / ps
  --prod-ps PROD_PS     production / ps (frames every --out-fs)
  --out-fs OUT_FS       frame interval of the production run / fs
  --keep-solvent        keep the explicit solvent molecules (needs their itp)
```

### batch2-gen

Second batch of quantum-chemistry jobs from the first (one folder per molecule, NAME_01_S0_optfreq …
NAME_05_anion_optfreq): TD(50-50) at the S1 and T1 minima with the rwf kept for PySOC, the four single points of the
four-point λ, the polarizability, and (once the S1 fchk exists) an ORCA TDDFT S1–S0 NACME input; same level and
resources as job 01, %oldchk + geom=check, CRLF line ends, run_pysoc.bat (GBK).

```
usage: mobility_tool batch2-gen [-h] [--molecules MOLECULES [MOLECULES ...]] [--nstates NSTATES] [--overwrite] root

positional arguments:
  root                  folder of batch 1 (one sub-folder per molecule with NAME_01_S0_optfreq.gjf …)

options:
  -h, --help            show this help message and exit
  --molecules MOLECULES [MOLECULES ...]
                        only these molecule folders
  --nstates NSTATES     TD states of the SOC jobs
  --overwrite           rewrite existing batch-2 inputs
```

### series

Multi-crystal summary from optoel JSON files: one row per crystal (λ, J_max, μ of holes and electrons, ΔE_ST, k_r,
k_ISC, k_RISC, τ_d, PLQY, emission peak and FWHM, Davydov splitting, I00/I01, N_coh) as csv and markdown, a four-panel
figure (mobilities, k_RISC vs ΔE_ST, PLQY vs mobility, FWHM) and, with `--exp`, the Spearman rank correlation of
calculated and measured values.

```
usage: mobility_tool series [-h] [--exp EXP] [--out OUT] json [json ...]

positional arguments:
  json        optoel --out JSON files (one per crystal)

options:
  -h, --help  show this help message and exit
  --exp EXP   measured values: csv with name, PLQY_exp, kRISC_exp, peak_exp_nm, fwhm_exp_nm, mu_h_exp, mu_e_exp
  --out OUT   prefix of the output files (.csv, .md, .png)
```

### outcouple

OLED outcoupling and EQE. The emitting dipoles sit in the EML of the device stack; the power they dissipate per in-
plane wavevector, K(u), follows from the plane-wave expansion (Chance–Prock–Silbey; Neyts 1998; Furno 2012) with the
Fresnel coefficients of the layers above and below, for horizontal (TE + TM) and vertical (TM) dipoles weighted by Θ.
The flux into the glass and the incoherent glass/air exit give the channels air (η_out), substrate, waveguide +
absorption and surface plasmons / evanescent coupling, and F = ∫K du is the Purcell factor. Averages over the PL / EL
spectrum and the emitter positions in the EML. EQE = γ η_exc η_out with η_exc from the TADF kinetics (25 % singlets,
75 % triplets, k_r → F k_r; tadf --out JSON) or from the PLQY (q_eff = Fq/(1 − q + Fq)). Optical constants: built-in
approximate tables (glass, ITO, Al, Ag, LiF, Liq, HATCN, organic films) or measured n, k files (--nk NAME=file).

```

```

### theta

Horizontal dipole ratio Θ = ⟨sin²θ⟩ of the S1→S0 transition dipole (θ to the film normal; 2/3 isotropic, 1 fully
horizontal). The dipole and its reference geometry come from the Gaussian TD log (the last transition-dipole block,
e.g. of the S1 optimization). Orientations: a film structure or trajectory (--film, the emitter residues mapped by
Kabsch, depth profile), a crystal facet parallel to the substrate (--cif --hkl, or a scan of the low-index facets) or
an order parameter S.

```
usage: mobility_tool theta [-h] [--log LOG] [--state STATE] [--film FILM] [--resname RESNAME] [--zmin ZMIN]
                           [--zmax ZMAX] [--cif CIF] [--hkl HKL] [--S S] [--out OUT]

options:
  -h, --help         show this help message and exit
  --log LOG          Gaussian TD log (S1 optimization): transition dipole and geometry
  --state STATE      excited state of the transition dipole
  --film FILM        film structure / frames (.gro / .pdb), normal = z
  --resname RESNAME  residue name of the emitter in --film
  --zmin ZMIN        only molecules with centroid z ≥ zmin / Å
  --zmax ZMAX        only molecules with centroid z ≤ zmax / Å
  --cif CIF          crystal (CIF) for facet orientations
  --hkl HKL          contact plane, e.g. 001 or 1,0,-1 (default: scan of low-index facets)
  --S S              order parameter S → Θ = (2 − 2S)/3
  --out OUT          JSON (for outcouple --theta-json)
```

### film-setup

Vapour-deposition MD of a doped emitter film for Θ (GROMACS): host(s) and emitter, in the doping ratio (wt%, error-
diffusion sequence), are dropped batch by batch with random orientation and a velocity towards the film onto a frozen
double layer of LJ carbon; the film is thermostatted at the substrate temperature, the box is periodic in x, y with a
vacuum gap (ewald-geometry 3dc). Writes topol.top with the atom types of all Sobtop itp files merged, deposit.mdp,
final.mdp, film.json and run_film.bat / .sh.

```

```

### film-run

Runs the deposition of film-setup with GROMACS, cycle by cycle (resumable: film.json and film_current.gro hold the
state); molecules that bounce off are removed; at the end a relaxation run gives final_frames.gro for theta --film.

```
usage: mobility_tool film-run [-h] [--gmx GMX] [--nt NT] [--cycles CYCLES] dir

positional arguments:
  dir              film-setup directory

options:
  -h, --help       show this help message and exit
  --gmx GMX        GROMACS executable
  --nt NT          threads for mdrun
  --cycles CYCLES  stop after this many cycles (continue later)
```

### rolloff

Efficiency roll-off of a TADF OLED from steady-state kinetics: generation G = J/(e d) with 25 % singlets and 75 %
triplets, first-order rates from tadf (k_r × Purcell factor), triplet–triplet and singlet–triplet annihilation (k_TT,
k_ST: parameters, typical 10⁻¹³–10⁻¹¹ cm³ s⁻¹, or fitted to measured EQE(J) points with k_ST = 10 k_TT). Reports the
low-current photons per exciton, the steady-state triplet lifetime τ_T = T/G (the intrinsic figure of merit: fast RISC
→ short τ_T → small roll-off), EQE(J)/EQE(0), J90 and J50. Charge imbalance, polaron quenching and field effects are
not included, so compare trends within a series.

```

```

### eqe-series

EQE decomposition across emitters: one row per `outcouple --out` JSON (written with --name and --exp-eqe) with Θ,
Purcell factor, η_out, η_exc, calculated and measured EQE and the implied γ·χ = EQE_exp/(η_out η_exc); markdown / csv
table, Spearman correlation and a figure (power channels per device; calculated vs measured EQE).

```
usage: mobility_tool eqe-series [-h] [--out OUT] json [json ...]

positional arguments:
  json        outcouple --out JSON files (with --name and --exp-eqe)

options:
  -h, --help  show this help message and exit
  --out OUT   prefix of the output files (.csv, .md, .png)
```

### shape

Shape descriptors of molecules (heavy atoms): extents L1 ≥ L2 ≥ L3 of the equivalent ellipsoid, aspect ratio, rms
deviation from the best plane; with a Gaussian TD log also the angle of the transition dipole to the long axis and to
the molecular plane and Θ_flat, the horizontal dipole ratio of a molecule lying flat (the upper bound for a face-on
film). For correlations with measured Θ and FWHM across a series.

```
usage: mobility_tool shape [-h] [--state STATE] [--out OUT] files [files ...]

positional arguments:
  files          geometries (fchk / xyz / log / gro); a Gaussian TD log also gives the transition dipole

options:
  -h, --help     show this help message and exit
  --state STATE  excited state of the transition dipole
  --out OUT      csv
```

### batch1-gen

First batch of Gaussian jobs for one molecule: S0, S1 (TD), T1 (TD triplets), cation and anion opt+freq at
B3LYP-D3BJ/6-31G(d) from a CIF (the first whole host molecule, solvent left out), xyz, gjf, Gaussian output / fchk or
ORCA .hess; CRLF line ends and the GBK Windows scripts run_g16_windows.bat (skips finished jobs) and
set_resources.bat.

```
usage: mobility_tool batch1-gen [-h] --name NAME [--outdir OUTDIR] [--states STATES] [--nproc NPROC] [--mem MEM] geom

positional arguments:
  geom             structure: CIF, xyz, gjf, Gaussian log / fchk, ORCA hess

options:
  -h, --help       show this help message and exit
  --name NAME      molecule name (folder and file prefix)
  --outdir OUTDIR  folder of the job set
  --states STATES  states to optimize
  --nproc NPROC    %nprocshared
  --mem MEM        %mem
```

### bench-gen

Benchmark set of the photophysical rates at the level of the paper: anthracene (k_r, k_ISC), azulene (k_IC ≈ 10¹²
s⁻¹), benzophenone (k_ISC ≈ 10¹¹ s⁻¹) built from approximate geometries, plus any molecule given with --add
NAME=structure (4CzIPN, DABNA-1, ν-DABNA from a CIF). Writes the job folders, reference.json (measured values with
their sources, published TVCF values; unverified entries are flagged) and README_benchmark.md.

```
usage: mobility_tool bench-gen [-h] [--outdir OUTDIR] [--add ADD [ADD ...]] [--nproc NPROC] [--mem MEM]

options:
  -h, --help           show this help message and exit
  --outdir OUTDIR      benchmark folder
  --add ADD [ADD ...]  more molecules NAME=structure (CIF / xyz), e.g. 4CzIPN=4CzIPN.cif
  --nproc NPROC        %nprocshared
  --mem MEM            %mem
```

### bench-run

Evaluates the benchmark folder: for every molecule with S0/S1/T1 outputs and a PySOC table, tadf with the higher
triplets from the TD(50-50) job at the S1 minimum and the NAC from ORCA if present; table of calculated and measured
rates, log10(calc/exp) and the published TVCF values.

```
usage: mobility_tool bench-run [-h] [--T T] [--out OUT] root

positional arguments:
  root        benchmark folder (bench-gen)

options:
  -h, --help  show this help message and exit
  --T T       temperature / K
  --out OUT   JSON / markdown prefix
```

### ht-gen / ht-read

Herzberg–Teller derivatives by finite differences. `ht-gen` writes Gaussian inputs at ±δ along selected normal modes
of the initial state (dimensionless δ: the same fraction of the zero-point amplitude for every mode, at most 0.1 Å
per atom), a Windows run script (`run_ht.bat`, which also calls PySOC for `--kind soc`) and `manifest.json`.
`--modes auto` takes, for the SOC, the modes with the largest out-of-plane displacement of the conjugated core times
the thermal amplitude (the promoting modes between planar ππ* states). `ht-read` collects the results: the
transition dipoles are aligned with the reference (arbitrary state signs); for the SOC, |V|² at ±δ gives the
diagonal HT strength and its sign relative to V0. The tables go to `tadf` / `tvcf` / `spectrum` (`--ht-soc`,
`--ht-dipole`), and the strongest promoting modes are listed.

```
python -m mobility_tool ht-gen --fchk S1.fchk --kind soc --top 40 --out ht_soc
python -m mobility_tool ht-read ht_soc --pair S1,T1
```

```
usage: mobility_tool ht-gen [-h] --fchk FCHK [--kind {soc,dipole}] [--modes MODES] [--top TOP] [--step STEP]
                            [--fmin FMIN] [--fmax FMAX] [--temp TEMP] [--route ROUTE] [--nproc NPROC] [--mem MEM]
                            [--charge CHARGE] [--mult MULT] --out OUT

options:
  -h, --help           show this help message and exit
  --fchk FCHK          freq fchk of the initial state (S1 for emission and ISC)
  --kind {soc,dipole}
  --modes MODES        auto, all, or mode numbers (1-based, increasing frequency), e.g. 1-20,35
  --top TOP            auto: number of modes (soc: largest out-of-plane core displacement × thermal amplitude; dipole:
                       lowest frequencies)
  --step STEP          displacement in dimensionless units of each mode (default 1 for dipole, 0.5 for soc)
  --fmin FMIN          only modes above this frequency / cm⁻¹
  --fmax FMAX          only modes below this frequency / cm⁻¹
  --temp TEMP          temperature of the thermal amplitudes / K
  --route ROUTE        Gaussian route line (default: TD-B3LYP-D3(BJ)/6-31G(d), nosymm; soc: 50-50 with 6d 10f gfinput
                       for PySOC)
  --nproc NPROC        Processors per Gaussian job (%nprocshared)
  --mem MEM            Memory per Gaussian job (%mem), e.g. 16GB
  --charge CHARGE      Molecular charge (default 0)
  --mult MULT          Spin multiplicity of the neutral molecule (default 1)
  --out OUT            folder for the inputs
```

```
usage: mobility_tool ht-read [-h] [--state STATE] [--pair PAIR] [--temp TEMP] [--out OUT] dir

positional arguments:
  dir            folder written by ht-gen (with manifest.json)

options:
  -h, --help     show this help message and exit
  --state STATE  dipole: excited state of the transition dipole
  --pair PAIR    soc: singlet and triplet, e.g. S1,T1 or S1,T2
  --temp TEMP    Temperature / K
  --out OUT      table to write (default <dir>/ht_<kind>.csv)
```

TVCF performance (v1.33.0): one Bunch–Kaufman factorization per complex symmetric matrix and time step serves the
log determinant and every solve, the time step is limited by the spectral content (not by a fixed cap) and the
integration stops when the damped correlation function has decayed. Synthetic molecules with realistic Duschinsky
mixing (`tests/bench_tvcf.py`, 2 cores): 150 modes 9 s, 300 modes 26 s, 480 modes 2 min per correlation function,
0.5 GB memory; the rates agree with the previous time grid to 10⁻⁵.

### dp-gen / dp

Deformation-potential band mobility (Bardeen & Shockley, Phys. Rev. 80, 72 (1950)). `dp-gen` writes homogeneously
strained cells for periodic DFT and the strain table; fill in the total energies and the band edges (referenced to
the vacuum level or a core level) and run `dp`, which fits C and E₁ per axis and gives the Bardeen–Shockley
mobility (`--mass`, or the tight-binding mass along the axis with `--cif`) and Boltzmann transport on the
tight-binding band with the DP relaxation time. Tutorial: docs/tutorials/05.

```
python -m mobility_tool dp-gen pentacene.cif --strains=-1,-0.5,0,0.5,1 --axes a,b --format poscar
python -m mobility_tool dp pentacene_dp_strain_table.csv --cif pentacene.cif --mass 1.5 --out dp.csv
```

```
usage: mobility_tool dp-gen [-h] [--strains STRAINS] [--axes AXES] [--format {cif,poscar}] [--out OUT] cif

positional arguments:
  cif                   Crystal structure (CIF)

options:
  -h, --help            show this help message and exit
  --strains STRAINS     strains / %, written as --strains=-1,-0.5,0,0.5,1
  --axes AXES           lattice vectors to strain, e.g. a,b
  --format {cif,poscar}
  --out OUT             prefix of the written files
```

```
usage: mobility_tool dp [-h] [--dim {2,3}] [--size SIZE] [--mass MASS] [--cif CIF] [--cutoff CUTOFF] [--pi]
                        [--kgrid KGRID] [--temp TEMP] [--out OUT]
                        table

positional arguments:
  table            strain table: axis, strain, energy_eV, vbm_eV, cbm_eV, volume_A3 (2D: area_A2)

options:
  -h, --help       show this help message and exit
  --dim {2,3}      3: bulk crystal (C in GPa); 2: monolayer (C in N/m)
  --size SIZE      volume / Å³ (2D: area / Å²) of the unstrained cell, if not in the table
  --mass MASS      effective mass(es) / m_e for Bardeen–Shockley, one value or one per axis of the table
  --cif CIF        crystal: tight-binding band from EHT couplings → effective masses and Boltzmann transport
  --cutoff CUTOFF  Neighbour criterion: shortest atom-atom distance / Å (default 4.0)
  --pi             use the highest occupied / lowest unoccupied π orbitals
  --kgrid KGRID    k points per periodic direction for Boltzmann transport
  --temp TEMP      Temperature / K
  --out OUT        write the results to this csv file
```

### project

Project files (`*.mobilis.json`) keep the variables, the calculation steps and the GUI settings of a study.
`project new` (templates `crystal`, `emitter`, `deformation`), `project check`, `project show`, `project run`
(`--only`, `--start`, `--set NAME=VALUE`, `--keep-going`; output in `logs/<step>.log`, status in
`<project>.status.json`). In the GUI: File → Save project / Open project. Tutorial: docs/tutorials/06.

```
usage: mobility_tool project [-h] [--template {crystal,emitter,deformation}] [--set NAME=VALUE]
                             [--only ONLY] [--start START] [--keep-going]
                             {new,show,check,run} file

positional arguments:
  {new,show,check,run}  Action
  file                  project file, e.g. pentacene.mobilis.json

options:
  -h, --help            show this help message and exit
  --template {crystal,emitter,deformation}
                        new: crystal (transport with EHT couplings), emitter (TVCF S1/T1 kinetics) or
                        deformation (deformation-potential band mobility)
  --set NAME=VALUE      new / run: set a variable of the project, e.g. --set cif=pentacene.cif
  --only ONLY           run: only these steps (comma-separated names)
  --start START         run: start from this step
  --keep-going          run: continue after a failed step
```

### rmsd

```text
usage: mobility_tool rmsd [-h] [--heavy] a b

positional arguments:
  a           First structure
  b           Second structure

options:
  -h, --help  show this help message and exit
  --heavy     Use heavy atoms only
```

### orbcomp

```text
usage: mobility_tool orbcomp [-h] [--frag FRAG] [--orbitals ORBITALS] [--method {scpa,mulliken}] fchk

positional arguments:
  fchk                  Gaussian formatted checkpoint file

options:
  -h, --help            show this help message and exit
  --frag FRAG           e.g. "Ir:1" or "L1:2-30", repeatable; automatic partition if not given
  --orbitals ORBITALS   Orbitals to analyse, e.g. HOMO,LUMO
  --method {scpa,mulliken}
                        Partition method: scpa or mulliken
```

### run

```text
usage: mobility_tool run [-h] [--gaussian GAUSSIAN] [--scratch SCRATCH] [--pattern PATTERN] dir

positional arguments:
  dir                  Folder with the calculations

options:
  -h, --help           show this help message and exit
  --gaussian GAUSSIAN  Path of g16.exe or its folder
  --scratch SCRATCH    Gaussian scratch folder
  --pattern PATTERN    Glob pattern of the input files (default *.gjf)
```

### gui

```text
usage: mobility_tool gui [-h] [--lang {zh,en}]

options:
  -h, --help      show this help message and exit
  --lang {zh,en}  Interface language (default: the last setting)
```
