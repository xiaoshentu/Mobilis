# 12 Example case mCP: hole mobility of an amorphous host compared with experiment

> **Before you start**: tutorial 01. Tutorial 11 explains the film workflow, tutorial 03 the reorganization energy.
> **Other programs**: none. The case contains the results of the steps that need GROMACS (🟡) and Gaussian (🔴); all other steps are 🟢. The
> commands for repeating those steps are given below.
> **Two versions** (since 2.26.2): the **demo** starts from a hand-drawn structure and finishes in about 20 minutes on 4 cores (sections 2–9).
> The **formal version** uses production inputs bundled with the case (40 frames of equilibrium MD, DFT four-point λ, couplings calibrated on
> dimers, σ from distributed multipoles) and is compared with the time-of-flight (TOF) experiment point by point (section 11). Its built-in steps
> take about 10 minutes.

mCP (1,3-bis(9-carbazolyl)benzene, C30H20N2) is a common wide-gap host of blue phosphorescent and TADF devices, where it forms an **amorphous
film**. The case starts from a hand-drawn, unoptimized structure and goes through molecule → force field → amorphous phase → transfer integrals →
energetic disorder → mobility, and ends with the measured values. It is also a template: with your own files the same commands work for another
molecule.

> **About crystals**: an early test of mCP used an artificial P1 cell (one molecule per cell, density 0.85 g/cm³, far below the real value). It
> only showed that the crystal commands run. Its numbers have no physical meaning, so it is not part of the case. For the real crystal take the
> CIF from a structure database and follow tutorial 02.

## 0 The whole case in three commands

```
..\..\Tools\MobilisCLI.bat case open mcp
cd mcp_case
..\..\Tools\MobilisCLI.bat case run mcp --dir .
..\..\Tools\MobilisCLI.bat case compare mcp --dir .
```

- `case open` copies the case to the folder `mcp_case` (`--to` chooses another place) and lists all steps with their commands.
- `case run` runs all 🟢 steps in turn. `--only cpl,sd` runs some of them, `--quiet` hides their output.
- `case compare` reads the results in the folder and shows them beside the measured values of mCP in `bench-ref --dataset exp4`. Before there are
  results it uses the reference results of the case (`--reference` shows them at any time). `--out mcp_results` also writes a csv that
  `bench-ref --results` can read.
- `case list` lists all cases, `case info mcp` shows the steps without copying anything.
- `--track formal` selects the formal version: `case run mcp --dir . --track formal` runs its built-in steps and
  `case compare mcp --dir . --track formal` compares point by point at the TOF conditions (section 11). Without it the demo is used.
  `case info mcp --track all` lists the steps of both.

**In the interface**: File → Open example case… (also on the home page as "mCP film vs experiment" and in the Help menu). Choose a folder and press the button that copies the case
there; it becomes the working folder. "Open" beside a step opens the command window with all fields filled in; press Run. One button runs all
built-in steps, another shows the comparison with experiment. Steps that need other programs are marked orange or red, and a note says that their
results are included. The track selector at the top switches between demo, formal and all; the list, the run button and the comparison follow it.

## 1 Contents of the case

| File | Content | Origin |
|---|---|---|
| `mol/mCP_handdrawn.pdb` | hand-drawn structure, not optimized (carbazole–benzene dihedral 20°) | starting structure |
| `mol/mCP_S0.xyz`, `mCP_cation.xyz`, `mCP_anion.xyz` | optimized neutral molecule, cation and anion (dihedral 46°) | semi-empirical GFN2 optimization |
| `mCP/` | job folder: reference structure and ESP charges of the three charge states (`*_chelpg.chg`) | B3LYP/6-31G(d) at the S0 structure |
| `reference/lambda.json` | four-point λ, vertical gas-phase IP and EA | B3LYP/6-31G(d) single points at the three structures |
| `md/mCP_bulk_frames.gro`, `md/bulk.json` | bulk MD of 250 molecules, last 4 frames at 300 K (10 ps apart); ρ(T) on cooling | `ff-build` + `bulk-setup` + GROMACS |
| other files in `reference/` | reference output of steps 4–6 (json, csv, figures) | Mobilis |

**Level of theory**: the geometries come from a semi-empirical optimization, and λ and the charges are B3LYP single points at these geometries, not
full DFT optimizations. This is enough to run the workflow and get the right order of magnitude. For a publication, put the output of the Gaussian
jobs written in step 2 (B3LYP-D3BJ optimization, four-point energies, CHELPG, polarizability) into `mCP/` and repeat steps 4–6 (section 9).

**The demo is simplified** so that it finishes within minutes on an ordinary computer. The formal version replaces each simplification by a
production input:

| Item | Demo | Formal version (bundled, section 11) |
|---|---|---|
| Inner reorganization energy λ | estimate 2λ1 = 0.09 eV (single points at semi-empirical structures) | B3LYP-D3BJ/6-31G(d), four points: 0.075 eV |
| Outer reorganization energy λ_out | `--lam-out 0` | gap fluctuations in 40 frames of equilibrium MD: 0.034 eV (`film-outer` gives 0.032) |
| Bulk MD | 250 molecules, fast cooling, 200 ps at 300 K, 4 frames | same box, 5 ns more at equilibrium (ρ = 1.160 g/cm³), 40 frames |
| Transfer integrals | EHT, not calibrated | EHT × k with k_h = 2.28 (20 DFT dimers, R² = 0.97) |
| Site energies | ESP point charges + Thole polarization, σh 117 meV | distributed multipoles (DMA) + polarization, σh 137 meV (static 135 meV) |
| Comparison | zero-field μ∞ with the value extrapolated to zero field | TOF transient of a 1.2 µm film at the four measured fields |

Use the numbers of the demo to learn the commands and check the program. Do not quote them as results for mCP; quote the formal version.

## 2 Step 1: check the structure

```
..\..\Tools\MobilisCLI.bat shape mol/mCP_handdrawn.pdb mol/mCP_S0.xyz --out shape.csv
..\..\Tools\MobilisCLI.bat geom-diff mol/mCP_S0.xyz mol/mCP_handdrawn.pdb --top 4
```

| | L1 / L2 / L3 (Å) | Carbazole–benzene dihedral |
|---|---|---|
| Hand-drawn | 17.6 / 8.8 / 2.9 | 20° |
| Optimized | 16.5 / 7.2 / 6.2 | 46° (DFT literature about 50–55°) |

The drawing is almost flat (L3 only 2.9 Å). The RMSD between the structures is 1.08 Å, and the C–N bonds of the drawing are about 0.06 Å too short.
**A force field or couplings made from the drawing would give wrong packing and wrong J.** Always optimize S0 first (job 01 of step 2).

## 3 Step 2: quantum chemistry jobs (🔴, results included)

```
..\..\Tools\MobilisCLI.bat batch1-gen mol/mCP_S0.xyz --name mCP --transport --outdir gaussian_jobs --newline lf
```

This writes 11 jobs: 01 S0, 04 / 05 ion optimizations, 08–11 four-point single points, 12 polarizability, 17 / 20 / 21 CHELPG charges. Later jobs read
the structure from an earlier chk. Leave out `--newline lf` on Windows. Put the output into `mCP/` with unchanged names and step 5 will use it.

Results included in the case (`reference/lambda.json`):

| Quantity | Value | Remark |
|---|---|---|
| λh | about 0.09 eV (2 × λ1 = 2 × 0.044) | twice the relaxation of the cation; the charge is shared by two carbazoles, so λ is small |
| λe | about 0.23 eV (2 × 0.113) | |
| Vertical gas-phase IP / EA | 6.59 / −0.44 eV | adiabatic 6.55 / −0.33 eV; B3LYP gives too low IPs (M06-2X in the literature: 7.38 eV) |
| Dipole moment | 1.18 D | ESP charges |

The other half λ2 (energy of the neutral molecule at the ion structure) is close to 0 here and slightly negative for holes: the semi-empirical
structures are not B3LYP minima, and the four-point method needs all structures optimized at one level. The case therefore uses 2λ1; the json holds
both. Section 7 shows the influence of λ (from 0.09 to 0.15 eV μ falls by only 30%).

## 4 Step 3: force field and amorphous phase (🟢 + 🟡)

```
..\..\Tools\MobilisCLI.bat ff-build mol/mCP_S0.xyz --name mCP --out ff
..\..\Tools\MobilisCLI.bat bulk-setup --itp ff/mCP.itp --geom ff/mCP.gro --n 250 --T-melt 700 --melt-ps 150 --cool-ps 400 --prod-ps 200 --outdir bulk
..\..\Tools\MobilisCLI.bat bulk-run bulk --nt 4
```

The last command needs GROMACS; its result is included.

- `ff-build` needs no other topology program: 52 atoms, 58 bonds, 152 dihedrals. The two N–C bonds between carbazole and benzene are soft
  torsions with a general barrier (listed in the report; refine them with `torsion-gen` / `torsion-fit`). Charges are fast Gasteiger charges by
  default; with the output of job 17 use `--charges` for ESP charges.
- `bulk-setup` / `bulk-run`: 250 molecules (13000 atoms) loosely packed → melt at 700 K and compress at 1000 bar → cool to 300 K in 400 ps → 200 ps
  NPT at 300 K, about 1 ns in all and 1.2 h on 4 cores.
- Density at 300 K: **1.107 ± 0.010 g/cm³**. The last 4 frames (170–200 ps) are `md/mCP_bulk_frames.gro`.
- `bulk-run` also fits Tg = 579 K from ρ(T). Cooling at about 1000 K/ns is more than ten orders of magnitude faster than DSC, so this is far
  above the measured 55–66 °C. To predict Tg cool slowly and calibrate with known materials (`tg-calib`). The case does not compare it.

## 5 Step 4: transfer integrals of the neighbours (🟢, about 2 minutes)

```
..\..\Tools\MobilisCLI.bat film-couplings --gro md/mCP_bulk_frames.gro --species mCP=mCP --z-period box --frames 4 --orbitals 2 --out mcp_cpl
```

- `--z-period box`: the box is periodic in all three directions.
- `--orbitals 2`: mCP has two carbazoles. HOMO and HOMO−1 are only about 0.1 eV apart, LUMO and LUMO+1 almost degenerate (2 meV in EHT). With one
  orbital J depends on how the degenerate orbitals happen to mix and has no definite meaning (the program says so). √(ΣJ²/n²) over 2 orbitals does
  not depend on the mixing.
- MD coordinates are used automatically for flexible molecules (94% of the molecules differ from the reference by more than 0.5 Å RMSD).

Result: 4601 neighbour pairs in 4 frames, 9.2 neighbours per molecule; holes rms J = 6.4 meV, median |J| 2.4 meV; electrons rms J = 9.1 meV. These are
EHT values, **not calibrated with DFT** (section 9).

## 6 Step 5: site energies and energetic disorder (🟢, about 15 minutes)

```
..\..\Tools\MobilisCLI.bat site-disorder --gro md/mCP_bulk_frames.gro --species mCP=mCP --z-period box --frames 4 --jobs 4 --gas mCP:IP=6.60,EA=-0.44 --out mcp_sd
```

- `--species mCP=mCP`: reference structure and ESP charges of three charge states come from the folder `mCP/` (`*_01_S0_optfreq.xyz` and
  `*_chelpg.chg`). Without the polarizability job 12 the built-in Thole polarizabilities are used.
- Geometry `auto` (default): the conformations in the MD differ strongly from the reference (median RMSD 1.96 Å), so MD coordinates are used. **Do not
  use `--geometry qm` here**: the rigid reference structure would overlap with neighbours and σ would rise above 340 meV (the program warns).
- `--gas`: vertical gas-phase IP / EA of step 2, needed for the solid-state levels.

Results (4 frames × 250 molecules):

| | Holes (cation) | Electrons (anion) |
|---|---|---|
| total width σ | **117 meV** | 135 meV |
| static / dynamic | 110 / 47 meV | 126 / 54 meV |
| correlation C of neighbours | 0.17 | 0.16 |
| solid-state level | IE mean 5.95 eV, **onset 5.72 eV** | EA mean 0.05 eV, onset 0.32 eV |
| polarization energy (electrostatic + induction) | −0.16 − 0.49 eV | −0.16 + 0.65 eV |

Without DFT charges (`--species mCP=mCP/mCP_01_S0_optfreq.xyz`, built-in charges and frontier-orbital Δq) σh is 161 meV, too large. Use ESP charges for
molecules that contain nitrogen.

The default dipole–dipole cutoff (`--r-dd 10`) shifts the absolute levels by up to about 0.1 eV and leaves σ unchanged. For accurate IE and EA add
`--r-dd 0` (tutorial 11, section 2).

## 7 Step 6: mobility and box size (🟢, about 1 minute)

```
..\..\Tools\MobilisCLI.bat film-kmc --sites mcp_sd_sites.csv --pairs mcp_cpl_pairs.csv --lam 0.09 --rate marcus --carriers hole --temperatures 250 275 300 325 350 --out mcp_kmc
..\..\Tools\MobilisCLI.bat film-network --sites mcp_sd_sites.csv --pairs mcp_cpl_pairs.csv --lam 0.09 --lam-out 0 --rate marcus --carriers hole --out mcp_net
```

**film-kmc** (box of 250 molecules, exact at zero field):

| T / K | 250 | 275 | 300 | 325 | 350 |
|---|---|---|---|---|---|
| μh in the plane (cm²/Vs) | 4.6e-5 | 1.1e-4 | **2.3e-4** | 4.4e-4 | 7.7e-4 |

- At 300 K the average over directions is 1.9e-4 and the value across the film 1.3e-4. With λh = 0.15 eV the in-plane value is 1.6e-4.
- Fitted like an experiment, μ(T) gives a GDM σ of 77 meV and an Arrhenius E_a of 213 meV. The fitted σ is smaller than the width of the density of
  states (110 meV). This is normal with a reorganization energy and spatial correlation. Compare TSL with the σ of step 5.
- The program reports 3 effectively occupied sites: in a box of 250 molecules the carrier rests on the few deepest sites, and the result depends on
  them. The next command therefore varies the size.

**film-network** (large networks with the statistics of the film, 3 random networks per size):

| Supercell | 1× | 2× | 3× | 4× | 5× | 6× |
|---|---|---|---|---|---|---|
| sites | 250 | 2000 | 6750 | 16000 | 31250 | 54000 |
| μh (cm²/Vs) | 3.5e-4 | 4.5e-4 | 1.2e-4 | **8.8e-5** | 0.2–1.1e-4 | 1.7e-4 (1 network) |

The default sizes 1–4× take about 1 minute and give μ∞ = 8.8e-5 cm²/Vs. The two largest sizes differ by 39%, so the program reports "not
converged". 5× and 6× (run separately, more than ten minutes each) scatter around 1e-4. With σ = 110 meV deep sites are rare, and each network draws
different ones. Take μ∞ of the demo as an order of magnitude only (about 1e-4 cm²/Vs). Since 2.26.4 film-network prints the 95% numerical range and
a warning: for the site energies of the formal version (σ/kT ≈ 5.2) a trial with the 2× cell and 3 networks gave 2.3e-5 – 6.2e-4, and the
statistical error of σ alone changes μ by ÷3.6 / ×2.9. **This is a numerical (sampling) error, not the error against experiment**, which is the
subject of sections 8 and 11.

## 8 Step 7: comparison with experiment

```
..\..\Tools\MobilisCLI.bat case compare mcp --dir . --out mcp_results
..\..\Tools\MobilisCLI.bat bench-ref --dataset exp4 --detail
```

The second command lists methods and sources of the measured values.

| Quantity | Mobilis | Experiment | Comparison |
|---|---|---|---|
| Hole mobility μh (300 K) | 8.8e-5 (μ∞); 2.3e-4 (box of 250 molecules) | 1.0e-4 (TOF extrapolated to zero field); 2.8–4.9e-4 (1.66–4.13e5 V/cm) | μ∞ looks close at zero field, partly because errors cancel (see below); the box value is about 2 times high |
| Energetic disorder of holes σh | 0.117 eV | 0.140 eV (TSL) | 23 meV low |
| Ionization energy of the film (onset) | 5.72 eV | 5.9 (UPS) / 5.98 (PESA) | 0.2 eV low |

The measured μh was obtained by TOF at room temperature on a 1.2 µm film. Four fields were read from figure 7b of the paper, and the zero-field value
is extrapolated from them. The μ of the demo is a zero-field value and belongs beside that one. σh is a TSL value from a table in the literature
without its original source (grade B).

**Why the zero-field value of the demo seems right**: its errors have opposite signs. Point charges give a σh (117 meV) that is about 20 meV too small,
which alone raises μ by more than a factor of ten. The uncalibrated EHT couplings are too small (k = 1 instead of 2.28), and because μ ∝ k² this lowers
μ about five times. λ_out = 0 adds a third error. Most of this cancels by chance. With production inputs (formal version) and a TOF
simulation at the measured fields, single morphologies give 0.12–2.5 of the measurement and the mean of 4 independent morphologies 0.76–0.84
(95% range 0.2–3, section 11). Judge the method by this result. The measured zero-field value is itself a Poole–Frenkel
extrapolation from fields above 1.66e5 V/cm and has a considerable error.

A similar simulation in the literature (12 hosts, DFT multipoles and polarization) gives σh 127 meV, IE 6.14 eV and μh 2.4e-4 for mCP; see
`bench-ref --dataset mondal2021`.

## 9 Where the deviations come from and what to improve

In order of their effect:

1. **Transfer integrals are not calibrated.** EHT and DFT differ by a factor k, and μ ∝ k². `film-couplings ... --export-dimers calib --calib-pairs 20`
   writes Gaussian inputs for 20 representative dimers, and `film-couplings ... --pairs mcp_cpl_pairs.csv --calibrate calib` then determines k. Twenty
   dimers of each molecule gave for holes: mCP 2.28, TAPC 2.34, NPB 2.07, CBP 2.00 (19 crystals: 2.27), which raises μ 4–5 times. This does not
   "close the gap": it acts against point 3, and both must be done. With its own k, λ_out and multipole σ each molecule compares with TOF at the
   same fields as follows: TAPC 1.0–1.6 times high, NPB 2.7–3.6 times high, CBP 1.0–2.3 times high, mCP 0.76–0.84 of the measurement (mean of 4 independent
   morphologies, section 11).
2. **λ is an estimate.** The Gaussian jobs of step 2 give the true four-point λ. From 0.09 to 0.15 eV μ falls by about 30%.
3. **σ is 20 meV too small**, and μ depends on σ exponentially (from 117 to 140 meV the GDM formula lowers μ by more than ten times). The main reason is
   the point charges, which cannot represent the quadrupole of carbazole; σ of all four molecules is about 30% too small because of this. With
   distributed multipoles (the Mobilis command `dma` turns a Gaussian fchk into a punch file; then `site-disorder --multipoles mCP=…punch
   --ion-multipoles mCP:cation=…punch`) σh of mCP is 137 meV (original box) and 122 meV (mean of 4 independent
   morphologies); TSL gives 140 meV (TAPC 66 / measured 67, NPB 76 / 88, CBP 107 / 100–125
   meV). Multipoles take about 10 times longer, so the formal version uses 2 frames. Other possible improvements are the general barriers of the two
   soft N–C torsions (`torsion-gen` / `torsion-fit`), the polarizability job 12 and the conformational term (`site-conf`, tutorial 11).
4. **Outer reorganization energy.** The demo uses λ_out = 0. The formal version takes λ_out = 0.034 eV from the gap fluctuations in 40 frames of
   equilibrium MD (`film-lambda` or `film-outer`). λ and λ_out belong to different degrees of freedom and are not counted twice; even in the worst case
   the correction changes μ by a factor of about 1.3.
5. **The box size does not converge.** With σ/kT ≈ 5.2 the carrier rests on a few of the deepest sites (3–12 effectively occupied). Larger cells contain
   deeper traps, and the steady-state μ keeps falling (formal inputs: 4× 4.4e-5, 6× 1.4e-5 cm²/Vs). The formal version therefore simulates the
   experiment itself: the TOF transient of a 1.2 µm film, in which carriers do not reach the deepest traps during their flight.
6. **IE is 0.2 eV low**, mainly because of the B3LYP gas-phase IP. Use ω tuning (`omega-gen --eps 3`), and `--r-dd 0` for accurate absolute levels.

With built-in methods and DFT single points the demo differs from experiment by a factor of 2–6 in μ, 20% in σ and 0.2 eV in IE, and part of this
agreement is cancellation. After points 1–5 and averaging over 4 independent morphologies (the formal version) μ is 0.76–0.84 of the
measurement at the measured fields, with a 95% range of 0.2–3.

## 10 Use your own molecule

1. Put the optimized structure into `mol/`, use your own name in `--name` of step 2, run the jobs in Gaussian and put the output into the folder of
   that name.
2. Step 3: change `--name` of `ff-build` and `--n` of `bulk-setup`. Use at least 250 molecules, more if possible.
3. Steps 4–6: change only `--species NAME=FOLDER`. Use `--orbitals 2` for molecules with two or more weakly coupled units.
4. `bench-ref --dataset exp4` contains TAPC, NPB, CBP and mCP only. For another molecule write the measured values into a csv and use
   `bench-ref --results`.

## 11 Formal version: production inputs at the TOF conditions

```
..\..\Tools\MobilisCLI.bat case info mcp --track formal
..\..\Tools\MobilisCLI.bat case run mcp --dir . --track formal
..\..\Tools\MobilisCLI.bat case compare mcp --dir . --track formal --out mcp_formal_results
```

All inputs are in the folders `formal/` and `ensemble/`. The results of the four steps that need other programs (🔴 / 🟡) are included; the three 🟢 steps take about 10
minutes:

| Step | Content | Included result |
|---|---|---|
| f_lam 🔴 | four-point λ, B3LYP-D3BJ/6-31G(d) | `formal/lambda_dft.json`: λh = 0.075 eV |
| f_md 🟡 | 5 ns more equilibrium MD of the demo box at 300 K, 40 frames | `formal/mCP_eq_last2.gro` (last 2 frames), `formal/eq_density.xvg` (ρ = 1.160 g/cm³) |
| f_cal 🔴 | DFT transfer integrals of 20 dimers, calibration of EHT | `formal/mcp_cpl_dft.json`: k_h = 2.28 (R² 0.97), k_e = 1.50; `formal/cpl_eq_pairs.csv` (40 frames, already multiplied by k) |
| f_sd 🔴 | site energies from distributed multipoles, 2 frames × 250 molecules | `formal/sd_eq_dma_sites.csv`: σh = 137 meV (static 135), IE onset 5.65 eV |
| f_outer 🟢 | gap fluctuations of point-charge site energies in 40 frames → λ_out | `mcp_formal_outer_lambda.json`: median 0.032 eV |
| f_tof 🟢 | TOF simulation of a 1.2 µm film at 4 fields (4 films per field) | `mcp_formal_tof.json` |
| f_ens 🟢 | summary and 95% range of 4 independent morphologies (`film-ensemble`) | `ensemble/form_1…4/`: TOF result and multipole σ of each morphology; writes `mcp_formal_ens_ensemble.json` |

```
..\..\Tools\MobilisCLI.bat film-outer --sites formal/sd_eq_sites.csv --pairs formal/cpl_eq_pairs.csv --geometry md --out mcp_formal_outer
..\..\Tools\MobilisCLI.bat film-network --sites formal/sd_eq_dma_sites.csv --pairs formal/cpl_eq_last2_pairs.csv --lam 0.075 --lam-out 0.034 --rate marcus --carriers hole --sizes 1 --seeds 1 --no-ablation --fields 1.66e5 2.5e5 3.33e5 4.13e5 --experiment tof --thickness 1200 --tof-films 4 --out mcp_formal_tof
..\..\Tools\MobilisCLI.bat film-ensemble --plan ensemble/seeds.json --filename mcp_formal_tof.json --out mcp_formal_ens
```

- `few_frames` from `film-outer` means that some pairs are in contact in fewer than 20 frames, `geometry_unverified` that the site energies used MD
  coordinates (flexible molecule). Both are expected here. Its 0.032 eV agrees with the 0.034 eV of `film-lambda`, which the TOF step uses.
- `--experiment tof --thickness 1200` simulates the transient current at the measured thickness and voltages. μ is read from the crossing of the two
  tangents in the double-logarithmic plot, as in the experiment; the t½ value is given too. The steady-state μ of the 1× network printed first (about
  1.8e-3) belongs to a periodic box of 250 molecules, is not converged and must not be compared with experiment.

Results of a **single morphology, the original box of the case** (4 random films; the scatter between them is about ×/÷ 1.3, which is a numerical error, not the error against
experiment):

| Field (V/cm) | 1.66e5 | 2.50e5 | 3.33e5 | 4.13e5 |
|---|---|---|---|---|
| computed μh (TOF, tangents) | 4.05e-5 | 4.56e-5 | 6.27e-5 | 8.02e-5 |
| measured (Wu 2007, figure 7b) | 2.8e-4 | 3.9e-4 | 4.4e-4 | 4.9e-4 |
| computed / measured | 0.14 (6.9 times low) | 0.12 (8.6 times low) | 0.14 (7.0 times low) | 0.16 (6.1 times low) |

More films give steadier numbers: the average of 24 random devices is 4.2e-5 at 1.66e5 V/cm and 8.1e-5 cm²/Vs at 4.13e5 V/cm, **6.6 and 6.1 times
low**. The ratio between these fields is 1.9 (measured 1.75), so the field dependence is about right.

**One morphology is not enough**: μ is extremely sensitive to σ. A σ smaller by 10% (about 14 meV) raises μ 5–6 times. The multipole site energies of
250 molecules in 2 frames give only 500 energies, and a few of the deepest sites determine the tail of the transient, so σ differs by more than 10 meV
between morphologies. Therefore 4 **independent morphologies** were made (random seeds 2101–2104, each with its own box, melted at 700 K, cooled to
300 K in 2 ns, then 3 ns of production with 20 frames). All went through the same steps (couplings with k_h 2.28, multipole site energies, λ 0.075,
λ_out 0.034, 1.2 µm TOF):

| Morphology | ρ (g/cm³) | σh (meV) | μh at 1.66e5 | μh at 4.13e5 | computed / measured |
|---|---|---|---|---|---|
| original box | 1.160 | 137 | 4.1e-5 | 8.0e-5 | 0.12–0.16 |
| morphology 1 | 1.164 | 125 | 9.5e-5 | 1.9e-4 | 0.34–0.39 |
| morphology 2 | 1.162 | 126 | 1.8e-4 | 3.3e-4 | 0.61–0.68 |
| morphology 3 | 1.163 | 123 | 2.5e-4 | 4.7e-4 | 0.82–0.96 |
| morphology 4 | 1.163 | 115 | 7.1e-4 | 9.2e-4 | 1.9–2.5 |
| **geometric mean of the 4 independent morphologies** | | **122 ± 5** | **2.4e-4** | **4.1e-4** | **0.76–0.84** |
| experiment | | 140 (TSL, grade B) | 2.8e-4 | 4.9e-4 | |

- The μ that `film-ensemble` prints first (about 9.6e-4) is the zero-field steady-state value and must not be compared with experiment. The TOF values
  of the table are in `by_field` of `mcp_formal_ens_ensemble.json`, and `case compare --track formal` reads them.
- The 95% range from `film-ensemble` (t distribution, 4 morphologies) is 0.2–3 times the measured value, and the program sets the flag
  morphology_unresolved: the mean has not converged to within 25%. This range is the numerical error between morphologies, **not the error against
  experiment**.
- The 4 independent morphologies differ by 5–7 times, and by 12–17 times together with the original box. The relation is consistent: the larger σh,
  the lower μ. A material with σ/kT ≈ 5 needs the average over several independent morphologies.
- The original box comes from the fast cooling of the demo (about 1000 K/ns). Its preparation differs, so it is not part of the mean. It has the largest
  σh and the lowest TOF mobility; one box cannot tell whether fast cooling or sampling is the reason. With it the mean of 5 morphologies is 0.52–0.60 of
  the measurement.
- The mean σh of 122 meV is below the 140 meV from TSL. That value has no original source (grade B), and μ is close to TOF at all 4 fields (ratio
  between the outer fields 1.7, measured 1.75), so the 18 meV are not taken as a deviation of the method for now. It cannot be excluded either that a σ
  that is too small cancels other errors.
- λ_out of morphology 1 from its own 20 frames is 0.033 eV, in agreement with the 0.034 eV used here.

The same procedure at the same fields gives, computed / measured, TAPC 1.0–1.6, NPB 2.7–3.6, CBP 1.0–2.3 and mCP 0.76–0.84 (4 independent
morphologies). TAPC, NPB and CBP have one morphology each so far.

## Checkpoints

| Step | What you should see |
|---|---|
| `case open` | `mol/`, `mCP/`, `md/`, `reference/`, `formal/` and `case.json` in `mcp_case` |
| `shape` | hand-drawn structure L3 = 2.9 Å, optimized 6.2 Å |
| `film-couplings` | 4601 neighbour pairs; rms J of holes 6.4 meV |
| `site-disorder` | σh 117 meV (static 110, dynamic 47); IE onset 5.72 eV |
| `film-kmc` / `film-network` | 2.3e-4 cm²/Vs in the plane at 300 K, 3 effectively occupied sites; μ∞ 8.8e-5 (1–4×, not converged) |
| `case compare` | three lines: μh, σh, IE; measured 1.0e-4 cm²/Vs (zero field), 0.14 eV, 5.9 eV |
| `case run --track formal` | f_outer: median λ_out 0.032 eV, 40 frames; f_tof: TOF μh at 4 fields; f_ens: 4 morphologies, flag morphology_unresolved |
| `case compare --track formal` | six lines: μh at 4 fields (computed / measured 0.76–0.84), σh 0.122 eV, IE 5.68 eV |
