# 11 Mobility of amorphous films: from the deposited film to TOF and SCLC

> **Before you start**: a deposited film from tutorial 10, section 3 (`film-setup` / `film-run`, repeated in section 1 below), and one folder of quantum chemistry jobs per molecule with the layout of `batch1-gen` / `batch2-gen` (section 0). Tutorials 02 (hopping and TLT) and 03 (reorganization energy) explain the models.
> **Other programs**: GROMACS (🟡), Gaussian (🔴). `film-kmc` in sections 5 and 6 is 🟢. Use folders with English names and no spaces.

Starting from a deposited (doped) amorphous film, this tutorial computes energetic disorder, transfer integrals of the neighbours and reorganization energies, then the mobility in the plane and across the film, and finally the mobility that a TOF or SCLC experiment would extract.

| Step | Command | Result |
|---|---|---|
| 1 Film | `film-setup`, `film-run` | equilibrated frames of the deposition MD (.gro) |
| 2 Energetic disorder | `site-disorder` | site energy of every molecule, σ, spatial correlation C(r) |
| 3 Transfer integrals | `film-couplings` | J of all neighbour pairs, off-diagonal and dynamic disorder |
| 4 Reorganization energy | `film-lambda` | inner λ (molecule), outer λ (film), gas-phase IP / EA |
| 5 Mobility | `film-kmc` | mobility at zero and finite field, controls and diagnosis |
| 6 Devices | `film-kmc --tof-… --sclc-…` | TOF transients and transit times, SCLC J–V curve and extracted values |

`film-workflow` writes steps 2–6 into one batch file `run_film.bat` (section 8).

**First time? Read section 10 first.** It lists every command from the Gaussian jobs of a molecule to its mobility in the order of the work, what to check at each step, and common errors, for a bulk glass of 400 molecules. Sections 1–9 explain the steps and their options.

## 0 Quantum chemistry results you need

One job folder per molecule (host and guest), as written by `batch1-gen` / `batch2-gen`:

| Job | Used for |
|---|---|
| 01 S0 opt+freq | reference structure, Hessian of the neutral molecule |
| 04 / 05 cation / anion opt+freq | inner λ (harmonic), quantum and classical parts for MLJ |
| 08–11 four-point single points | inner λ (four-point), gas-phase IP / EA |
| 12 polarizability | atomic polarizabilities of the Thole model |
| 17–21 CHELPG charges (`site-charges-gen`) | charges of the neutral molecule and the ions → site energies |

Without 17–21 the program uses built-in charges and the site energies are only qualitative. Without 08–11 it uses the harmonic λ. Both are reported.

## 1 Depositing the film

```
..\..\Tools\MobilisCLI.bat film-setup --guest-itp EMT1.itp --guest-geom EMT1_01_S0_optfreq.fchk --host-itp mCBP.itp --host-geom mCBP.fchk --wt 3 --n 400 --outdir film
..\..\Tools\MobilisCLI.bat film-run film
```

Use equilibrated frames of the final relaxation for everything below, for example 20–50 frames at least 10 ps apart. With few frames the static disorder σ_static is too large (it still contains σ_dyn²/N_frames) and the outer λ is uncertain (about 45% error of the variance with 10 frames).

## 2 Energetic disorder and its spatial correlation

```
..\..\Tools\MobilisCLI.bat site-disorder --gro film/eq_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --z-period auto --trim-z 10 --out film
```

- `--geometry auto` (default): the reference structure is fitted onto rigid molecules (`qm`, so force-field vibrations are not counted twice). Flexible molecules (median RMSD above 0.5 Å, which includes nearly all triarylamines and carbazoles) keep the MD coordinates. **Do not force `--geometry qm` for flexible molecules**: the rigid structure
  overlaps with its neighbours and the fluctuations of couplings and site energies become one or two orders of magnitude too large (the program warns).
- `--r-dd 10` (default) cuts dipole–dipole interactions at 10 Å and solves a sparse system, about 10 times faster than the dense one with an error of about 3 meV per site. The cutoff only shifts all sites of one charge state together, by at most about 0.1 eV. σ and energy differences are not affected.
- **For absolute solid-state IP / EA** (comparison with UPS / IPES or device levels) use `--r-dd 0` (dense) or `film-sites`.
- `--z-period` and `--trim-z`: transport across the film (section 6) needs periodicity along z.
- `--jobs 32` shares the molecules of all frames between processes. The result is identical to one process. Use about the number of physical cores.

Reading the output: σ is split into a static and a dynamic part (the mobility uses the static part), and into electrostatic and induction terms. C(r) has a correlation length ξ. The width σ_ΔE of the energy difference of neighbours divided by √2σ is below 1 when energies are correlated; a hop then feels less disorder than σ suggests.

## 3 Transfer integrals of the neighbours

```
..\..\Tools\MobilisCLI.bat film-couplings --gro film/eq_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --z-period auto --trim-z 10 --out film_cpl --export-dimers dimers --calib-pairs 20
```

`--z-period` and `--trim-z` must be exactly those of step 2, because the molecule numbers of the two CSV files must match. EHT gives relative couplings only and is calibrated with a few DFT dimers.

EHT is computed for **all** neighbour pairs (`film_cpl_pairs.csv`). `--export-dimers dimers` also writes Gaussian projection inputs for `--calib-pairs` **representative pairs** (default 20, usually 15–30). They are taken at equal intervals from the list sorted by |J_h| + |J_e|, from weak to strong, without pairs below 1 meV, and
come with `run_all_dimers.bat`, which can be resumed. `--engine adf` uses ADF fragments as the reference. When the dimers have finished:

```
..\..\Tools\MobilisCLI.bat film-couplings --gro film/eq_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --z-period auto --trim-z 10 --out film_cpl --pairs film_cpl_pairs.csv --calibrate dimers
```

The program fits |J_DFT| ≈ k|J_EHT| for holes and electrons (through the origin, all finished pairs with |J_DFT| > 1 meV) and prints R² and the mean relative error of |J| before and after. All couplings are multiplied by k, and the reference pairs take their DFT values (`--calib-no-replace` keeps k·J_EHT). Without dimer calculations set k by hand with
`--scale-h` and `--scale-e`. The calibrated couplings are in `film_cpl_calib_pairs.csv`; use this file from now on. Keep a separate prefix (`film_cpl`) for couplings: the command also writes `<prefix>.json` and would overwrite the JSON of site-disorder, from which SCLC reads the cell size. The program warns about molecules
with nearly degenerate frontier orbitals (benzene or triphenylene cores), where J of a single orbital has no definite meaning.

## 4 Reorganization energy

```
..\..\Tools\MobilisCLI.bat film-lambda --species HST=jobs/mCBP GST=jobs/EMT1 --sites film_sites.csv --pairs film_cpl_pairs.csv --out lam
```

- Inner λ: four-point values with 08–11, otherwise from the normal modes of 01 and 04 / 05. Both are listed when available; a large difference means anharmonic soft modes.
- MLJ: modes above 1000 cm⁻¹ are merged into one quantum mode (ħω_eff), the rest is classical.
- Outer λ: λ_out = ⟨δΔE²⟩/2kT from the fluctuation between frames of the site-energy difference ΔE of two neighbours. Electronic polarization is instantaneous. It is part of the site energies, not of λ.

## 5 Mobility

```
..\..\Tools\MobilisCLI.bat film-kmc --sites film_sites.csv --pairs film_cpl_calib_pairs.csv --lambda-json lam.json --fields 1e4 1e5 3e5 --out film_kmc
```

- Rates use the MLJ formula at finite temperature. The T = 0 form that is common in the literature violates detailed balance: uphill hops cannot absorb thermal quanta and carriers hardly leave traps.
- The zero-field mobility is the exact solution of the periodic network and has no statistical noise. The mobility in a field solves the steady-state master equation exactly. `--kmc` adds a KMC run as a check.
- Two controls: energies averaged over molecules of one species (no energetic disorder), and energies shuffled within a species (same σ, no spatial correlation). They show the effect of disorder and of its correlation.
- Diagnosis: equilibrium occupation of the guest (is it a trap?), mean equilibrium energy against −σ²/kT, and the number of effectively occupied sites. Below 20 the result depends on a few deep sites because the film is too small; the program says so.

## 6 Across the film: z periodicity, TOF and SCLC

A deposited film is a finite slab along z, but transport through a device needs periodicity along z:

- `--z-period box`: the MD box is a bulk with three periodic directions.
- `--z-period auto --trim-z 10`: 1 nm of rough surface is cut off on both sides and the rest is stacked along z. The interface is artificial. film-couplings reports the shortest atom distance across it; if it is below 2.5 Å, atoms collide and a larger period is needed (`--z-period <Å>`).

film-kmc detects the z periodicity and gives μ_zz and μ_zz / μ_in-plane.

TOF:

```
..\..\Tools\MobilisCLI.bat film-kmc --sites film_sites.csv --pairs film_cpl_calib_pairs.csv --lambda-json lam.json --tof-thickness 100 1000 --tof-fields 1e5 2.5e5 5e5 1e6 --out film_kmc
```

The periodic cell is repeated along z to the device thickness. Carriers start in the lowest 1 nm and are collected at the top. Three transit times are given: the mean, the time t½ at which half of the charge is collected, and the intersection of the two asymptotes of the log–log transient, which experiments use for dispersive transport.
Several fields give the Poole–Frenkel slope γ. Thin devices show a higher μ because carriers have not relaxed in the density of states, so use the thickness of the experiment. For strong disorder, `film-network --experiment tof` uses full-thickness random films whose energies do not repeat along z (user manual, version 2.21.0).

SCLC:

```
..\..\Tools\MobilisCLI.bat film-kmc --sites film_sites.csv --pairs film_cpl_calib_pairs.csv --lambda-json lam.json --sclc-thickness 100 --eps-r 3.0 --sclc-barrier 0.2 --out film_kmc
```

The program first computes a table μ(F, n) (mean-field master equation with exclusion; with energetic disorder μ grows with the carrier density), then solves drift–diffusion and Poisson equations of a single-carrier device for the J–V curve, and extracts the mobility as an experiment does, with Mott–Gurney (range with slope ≈ 2) and Murgatroyd
(high voltage). Compare these extracted values with experiment, not the table.

- ε_r and the contact barrier are assumptions. State them in a paper.
- Even for a constant mobility, diffusion of carriers injected by an ohmic contact makes the Mott–Gurney fit 10–30% too high, and the Murgatroyd fit underestimates γ. Measured data have the same bias.

### Temperature dependence μ(T)

```
..\..\Tools\MobilisCLI.bat film-kmc --sites film_sites.csv --pairs film_cpl_calib_pairs.csv --lambda-json lam.json --temperatures 200 225 250 275 300 325 350 --out film_kmc
```

Every temperature is an exact zero-field solution of a frozen film: site energies, J² and λ_out are those at the MD temperature, only rates and Boltzmann occupation change. The program fits the data like an experiment: σ of the GDM, σ of correlated disorder, Arrhenius energy and a three-parameter fit (polaron + disorder), next to the calculated
width of the density of states. Published σ values often come from a GDM fit of μ(T), so this is the fair comparison. The GDM prefactor (2/3)² was derived for Miller–Abrahams rates and uncorrelated disorder; with reorganization energy and correlation the fitted σ is not the true width. Temperatures with fewer than 20 effectively occupied sites depend on the film size and are left
out of the fit (open symbols).

If there are fewer than 20 such sites at room temperature (σ above about 3 kT with 400 molecules), film-kmc extrapolates automatically: it solves the frozen film between 300 and 1000 K, takes the 5 lowest temperatures with at least 20 effectively occupied sites (`--nd-neff`), fits ln μ = a − (2σ/3kT)² and extrapolates to the non-dispersive limit of a large system (Lukyanov and Andrienko 2010;
Mondal et al. 2021). The last line gives the conclusion as a range between the direct solution and the extrapolated value. For σ/kT above about 4 a box of 400 molecules has only one or two effectively occupied sites and a single number has not converged, so compare this range with experiment. A long extrapolation (say from 550 to 300 K) depends on the assumed 1/T² form; report it together with the direct solution.
`--no-auto-range` switches it off. In the interface the range is in the table "Mobility conclusion" below the output.

## 6.1 Troubleshooting

First decide whether an unusual result comes from the film model (frames, size, surface, charges) or is real physics.

| Output | Possible cause | Next step |
|---|---|---|
| The guest holds far more carriers than its share (for example > 50% with 3 wt%); trap depth > 0 in site-disorder | HOMO (holes) or LUMO (electrons) of the guest lies in the gap of the host: a trap | Compare the IP / EA of host and guest (gas phase and solid, in `lam.json` and site-disorder) with CV or UPS. A real trap means a trap-limited mobility, which is a result in itself. For the dependence on concentration make one film for each `--wt`: isolated traps at low concentration (μ falls with doping), guest-to-guest paths at high concentration (μ rises again). A host with better matching levels makes traps shallower; a lower concentration only makes them fewer |
| Fewer than 20 effectively occupied sites | Film too small, a few deep sites decide | ① Look at these sites in `film_sites.csv`: near a surface (increase `--trim-z`), odd conformation, or built-in charges because jobs 17–21 are missing? ② Use at least 20 frames. ③ Best: a larger film (`film-setup --n`, `--box`). ④ Otherwise report the result as size-limited |
| Mean equilibrium energy far below −σ²/kT | Deep non-Gaussian tail or guest trap | Look at the guest occupation; without a guest look for outliers in the site energies |
| The largest connected cluster holds only a small part of the occupation | Neighbour cutoff or J too small, network does not percolate | Increase `--cutoff` in film-couplings; check the calibrated J |
| σ_static too large with fewer than 10 frames | It still contains σ_dyn²/N_frames | 20–50 frames at least 10 ps apart |
| Large error of λ_out | Too few frames | Add frames; state their number |
| Four-point and harmonic inner λ differ much | Soft anharmonic modes (torsions) | Use the four-point value and say so |
| σ_ΔE / (√2σ) clearly below 1 | Spatially correlated energies | Normal; the shuffled control shows the size of the effect |
| R² of the DFT calibration < 0.8 | Orbitals of EHT and DFT do not correspond (near degeneracy, two weakly coupled chromophores) | Read the warning; compare R² with 1 and 2 orbitals (section 10.6); raise `--calib-pairs` to 30; use `--geometry auto` for flexible molecules |
| Shortest distance across the interface < 2.5 Å | Atoms collide when the film is stacked | Give a larger `--z-period <Å>` in both steps |
| μ_zz / μ_in-plane very small (≪ 0.1) | Flat-lying molecules with π stacking in the plane, or couplings cut at the interface | Compare with Θ (tutorial 10) and with other values of `--trim-z` and `--z-period` |
| TOF mobility rises as the film gets thinner | Carriers not relaxed in thin devices | Normal; use the thickness of the experiment, and the intersection of the asymptotes for dispersive transients |
| Mott–Gurney value 10–30% above the table μ(F, n) | Bias of the extraction | Normal; compare extracted values and state ε_r and barrier |
| `--kmc` disagrees with the exact solution | Occupation on a few sites, the KMC error is underestimated | Use the exact solution |

## 7 Result files

| File | Content |
|---|---|
| `film_sites.csv` | frame, residue, molecule, centroid, site energies of the states |
| `film.json`, `film.png` | σ (static / dynamic / terms), C(r), σ_ΔE |
| `film_cpl_pairs.csv` / `film_cpl_calib_pairs.csv` | frame, i, j, image, centroid vector, shortest distance, J_h, J_e (meV) |
| `lam.json` | inner λ (four-point / harmonic, quantum / classical), ħω_eff, outer λ, gas-phase IP / EA |
| `film_kmc.json` | mobility tensor, field dependence, controls, diagnosis, TOF and SCLC results |
| `film_kmc_tof.png`, `film_kmc_sclc.png` | transient photocurrent; J–V curve with Mott–Gurney fit |
| `film_kmc_mu_n.csv`, `film_kmc_mu_n_profile.csv` | μ against carrier density n and field F (`--sclc-fracs` sets the densities); n(x), F(x), μ(x) in the device at the highest voltage. Mean field: above n/N of about 0.05 only a trend |
| `film_kmc_muT.png` | ln μ against 1/T² with the GDM fit |

## 8 One batch file

```
..\..\Tools\MobilisCLI.bat film-workflow --gro eq_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --z-period auto --trim-z 10 --frames 20 --tof-thickness 100 1000 --tof-fields 1e5 5e5 1e6 --sclc-thickness 100 --jobs 32 --outdir film_run
```

This writes `film_run\run_film.bat` with the four commands of steps 2–6. Steps whose result file exists are skipped; delete the file to repeat a step. The log is `film_workflow.log`. The DFT calibration of section 3 needs dimer jobs and is not part of the batch file.

## 9 Times (measured on 2 cores)

| Step | Time |
|---|---|
| site-disorder with polarization (R = 20 Å, r_dd = 10 Å) | about 1 s per molecule and frame (cluster of about 2500 atoms) |
| site-disorder, permanent charges only | about 0.006 s per molecule and frame |
| film-couplings (48 atoms per molecule) | about 0.012 s per pair |
| film-kmc, exact solution and controls (10 000 sites) | about 10 s, plus 1.5 s per field |
| TOF (16 000 sites, with transients) | about 40 s |

Site energies with polarization for 1000 molecules and 10 frames take about 3 h in one process and shorten roughly with the number of cores in `--jobs`. All other steps together take less than an hour.

## Checkpoints

There are no demonstration files. Before a result goes into a paper, check:

| Check | Acceptable |
|---|---|
| Frames | ≥ 20 frames, ≥ 10 ps apart, in site-disorder and film-couplings |
| Molecule numbers | identical `--z-period`, `--trim-z` and `--frames` in steps 2 and 3 |
| DFT calibration | R² ≥ 0.8 for holes and electrons with ≥ 15 pairs |
| Diagnosis | ≥ 20 effectively occupied sites; the largest cluster holds most of the occupation |
| Controls | μ without energetic disorder is higher than the result; if not, check the site energies. The shuffled control shows the effect of correlation |
| Experiment | thickness of the TOF experiment; extracted Mott–Gurney / Murgatroyd values for SCLC; report σ and the σ of the GDM fit |

## 10 Checklist: one material from start to mobility

The order of the real work, for a bulk glass of 400 CBP molecules. For another molecule replace `CBP` by its name. Every step says what to check. Do not go on before the check is passed.

### 10.0 Folders

- One folder per material, for example `E:\MD\CBP`. **English names, no spaces.**
- Put the starting structure `CBP.pdb` there. The commands create the subfolders `E:\MD\CBP\CBP\` (Gaussian jobs) and `E:\MD\CBP\bulk_CBP_400\` (bulk MD and all transport calculations).
- Copy `flat_jobs.py` and `restore_jobs.py` from App\tools to `E:\MD\CBP` (used in section 10.5).

### 10.1 Gaussian jobs of one molecule

```
..\..\Tools\MobilisCLI.bat batch1-gen E:/MD/CBP/CBP.pdb --name CBP --transport --nproc 32 --mem 40GB --newline lf --outdir E:/MD/CBP
```

For molecules with nearly degenerate frontier orbitals (two or three weakly coupled units, such as mCP or MTDATA) add `--xqc`. The SCF of the ion jobs (04, 05, 08, 09, 20, 21) may oscillate between the units and stop after 128 cycles with `Convergence failure`; `scf=xqc` then switches to quadratic convergence. Jobs that converge normally are not affected, so add it when in doubt.

The 11 inputs (B3LYP-D3BJ/6-31G(d)) read the chk of earlier jobs through `%oldchk`. **Keep them in one folder and submit them in this order**:

1. 01;
2. after 01: 04, 05, 08, 09, 12, 17, 20, 21;
3. after 04: 10; after 05: 11.

Then convert the chk of 01, 04 and 05 to fchk on the node. The other jobs need only the log:

```
formchk CBP_01_S0_optfreq.chk CBP_01_S0_optfreq.fchk
formchk CBP_04_cation_optfreq.chk CBP_04_cation_optfreq.fchk
formchk CBP_05_anion_optfreq.chk CBP_05_anion_optfreq.fchk
```

| Job | Copy back | Used for |
|---|---|---|
| 01 | log + fchk | force field (ff-build, bulk-setup), Hessian in film-lambda |
| 04, 05 | log + fchk | mode decomposition in film-lambda |
| 08–12, 17, 20, 21 | log | four-point energies, polarizability, CHELPG charges of three charge states |

You need not copy chk files, but do not delete the chk of 01, 04 and 05 before all jobs of the material have finished.

**Check job 01 before the next step**:

- `Normal termination` twice (optimization and frequencies) and no negative frequency.
- A sensible structure (for example a carbazole–phenyl dihedral of about 50°; hand-drawn structures are often too flat).
- Near degeneracy: look at the last `Alpha occ. / virt. eigenvalues` in the log. If HOMO and HOMO−1 or LUMO and LUMO+1 are only some tens of meV apart (mCP: 25 / 4 meV), use 2 orbitals in section 10.4; with several hundred meV (CBP: 181 / 463 meV) 1 orbital is enough. Compute both and let the R² of the DFT calibration decide.

### 10.2 Force field

The bulk MD in GROMACS needs an itp. The simplest way is to generate it from the optimized structure with charges from the Gaussian CHELPG job:

```
..\..\Tools\MobilisCLI.bat ff-build E:/MD/CBP/CBP/CBP_01_S0_optfreq.fchk --name CBP --charges E:/MD/CBP/CBP/CBP_17_S0_chelpg.log --out E:/MD/CBP/ff
```

Copy the itp from `ff` to `E:\MD\CBP\CBP.itp`. An itp from another topology program works as well, for example GAFF atom types with bonds and angles fitted to the Hessian. **Check the itp in both cases**:

- The charges in `[ atoms ]` add up to 0 and are not all zero; number and order of the atoms are those of job 01.
- `[ bonds ]`, `[ angles ]` and `[ dihedrals ]` are complete.
- Atom types make sense: `nh` for the N of a triarylamine, `na` for the N of carbazole, `c3` / `hc` for methyl (its rotation has no barrier in GAFF).

### 10.3 Bulk glass of 400 molecules

```
..\..\Tools\MobilisCLI.bat bulk-setup --itp E:/MD/CBP/CBP.itp --geom E:/MD/CBP/CBP/CBP_01_S0_optfreq.fchk --n 400 --T 300 --T-melt 600 --rho0 0.3 --melt-ps 1000 --cool-ps 3000 --prod-ps 2000 --seed 2 --outdir E:/MD/CBP/bulk_CBP_400
..\..\Tools\MobilisCLI.bat bulk-run E:/MD/CBP/bulk_CBP_400
```

- Melt at 600 K, cool to 300 K in 3 ns (100 K/ns), run 2 ns at 300 K. After an interruption the same `bulk-run` continues.
- The run begins with a speed test of about 40 s that chooses the number of threads, and stops with a message if the computer is far too slow. `--nt 32` fixes the number.
- To run on another computer: `..\..\Tools\MobilisCLI.bat job-pack --md E:/MD/CBP/bulk_CBP_400 --out E:/MD/CBP/job --zip`. Copy the package there, start `1_check.bat`, then `2_run.bat`. The last 20 frames are extracted automatically (`--frames`, `--frame-ps`).
- Look at `bulk.json` for the density at 300 K and Tg. Tg from MD is about 100 K above DSC because cooling is so fast.
- Production stores one frame every 10 ps. Take the 21 frames of the last 200 ps (bulk-run does not make this file):

```
cd /d E:\MD\CBP\bulk_CBP_400
echo 0 | gmx trjconv -s prod.tpr -f prod.xtc -o bulk_frames.gro -b 1800
```

  Use the same command for all materials. The first line of site-disorder should then report 21 frames.

### 10.4 Site energies, transfer integrals, reorganization energy

Run in `E:\MD\CBP\bulk_CBP_400`:

```
..\..\Tools\MobilisCLI.bat site-disorder --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --z-period box --mode full --radius 20 --out cbpbulk
..\..\Tools\MobilisCLI.bat film-couplings --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --z-period box --orbitals 2 --out cbpbulk_cpl
..\..\Tools\MobilisCLI.bat film-couplings --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --z-period box --orbitals 1 --out cbpbulk_cplh1
..\..\Tools\MobilisCLI.bat film-lambda --species CBP=E:/MD/CBP/CBP --sites cbpbulk_sites.csv --pairs cbpbulk_cpl_pairs.csv --out cbpbulk_lambda
..\..\Tools\MobilisCLI.bat film-kmc --sites cbpbulk_sites.csv --pairs cbpbulk_cpl_pairs.csv --lambda-json cbpbulk_lambda.json --carriers hole electron --temperatures 200 225 250 275 300 325 350 --tof-thickness 100 --tof-fields 2e5 4e5 --out cbpbulk_kmc_eht
```

- `--species CBP=E:/MD/CBP/CBP` points to the Gaussian job folder with reference structure, CHELPG charges of three charge states and polarizability.
- The name on the left of `=` is the **residue name in the MD**. bulk-setup prints it and writes it to `names` in `bulk.json`. The molecule name `CBP_01_S0_optfreq` of an itp becomes the residue name `CBP` (job suffix removed, at most 5 characters; MTDATA becomes `MTDAT`). If the name is wrong, the program lists the names in the frames.
- Flexible molecules use MD coordinates automatically (the output says "MD coordinates used"). Do not add `--geometry qm`.
- The two runs with 1 and 2 orbitals list the pairs in the same order, so one set of DFT dimers calibrates both.
- "Imaginary frequencies" in film-lambda affect only the harmonic split into quantum and classical parts, not the four-point λ. Mention it in the paper.
- The last command gives the uncalibrated mobility, to see the order of magnitude.

### 10.5 Calibration dimers and conformer single points (on a cluster)

```
..\..\Tools\MobilisCLI.bat film-couplings --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --z-period box --orbitals 2 --pairs cbpbulk_cpl_pairs.csv --export-dimers cbp_dimers --calib-pairs 20 --level "B3LYP/6-31G(d)" --nproc 32 --mem 40GB --out cbp_export
..\..\Tools\MobilisCLI.bat site-conf --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --export cbp_conf --n-conf 12 --repeat-frames 4 --level "wB97XD/6-31G(d)" --nproc 32 --mem 40GB
```

The jobs are spread over the subfolders `pair_xxxxx/` and `conf_xxx/` with repeated names. Flatten them into one folder before the upload:

```
python E:\MD\CBP\flat_jobs.py E:\MD\CBP\bulk_CBP_400 E:\MD\CBP\CBP_gaussian_flat cbp_dimers cbp_conf
```

If section 10.1 needed `--xqc`, add `--xqc` here too: the conformer jobs then get `scf=xqc`, merged with other `scf=` options. Conformers from MD are away from the minimum and their ion SCF oscillates more easily. The dimers are neutral and stay unchanged.

This gives `dimers\D001–D060.gjf` (20 pairs × A, B, AB) and `conformers\C001–C144.gjf` (48 conformers × neutral, cation, anion), each with its own %chk and LF line ends. `job_map.csv` records where each job came from. When the dimers have finished, run on the node:

```
for f in D*.chk; do formchk $f ${f%.chk}.fchk; done
```

Copy back `dimers\*.log`, `dimers\*.fchk` and `conformers\*.log` (the projection method needs the orbital coefficients of the dimers; conformers need only the log), then:

```
python E:\MD\CBP\restore_jobs.py E:\MD\CBP\CBP_gaussian_flat E:\MD\CBP\bulk_CBP_400
```

It finally lists missing jobs and jobs without normal termination. Repeat those and run it again.

### 10.6 Calibration, conformational term, mobility

```
..\..\Tools\MobilisCLI.bat film-couplings --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --orbitals 2 --pairs cbpbulk_cpl_pairs.csv --calibrate cbp_dimers --out cbpbulk_cplcal
..\..\Tools\MobilisCLI.bat film-couplings --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --orbitals 1 --pairs cbpbulk_cplh1_pairs.csv --calibrate cbp_dimers --out cbpbulk_cplh1cal
..\..\Tools\MobilisCLI.bat site-conf --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --calibrate cbp_conf --conf-model auto --seed 0 --sites cbpbulk_sites.csv --out cbpbulk_conf_s0
..\..\Tools\MobilisCLI.bat film-kmc --sites cbpbulk_conf_s0_sites.csv --pairs cbpbulk_cplcal_pairs.csv --lambda-json cbpbulk_lambda.json --carriers hole --temperatures 200 225 250 275 300 325 350 --tof-thickness 100 --tof-fields 2e5 4e5 --out cbpbulk_kmc_conf
```

- `--orbitals` must agree with the `--pairs` file, otherwise the error CPL_ORB_MISMATCH appears.
- Fewer than 20 reference pairs in the fit is normal because pairs with |J_DFT| ≤ 1 meV are left out. Use the number of orbitals with the higher R².
- `auto` in site-conf maps EHT levels to DFT ionization energies if R² ≥ 0.5 (independent of the seed). Otherwise it draws Gaussian offsets with the static σ of the DFT conformers; try several `--seed`. `--conf-model gauss` serves as an upper limit.
- Conformational term in its surroundings: export with `--embed 15` (single points with embedding charges as well) and read with `--conf-source env`. The electrostatic and induction shifts that site-disorder gives for the same molecule and frame are subtracted from the embedded IP; what remains is the conformational term that acts in the film (screened by the neighbours). For TAPC the static σ is 66 meV in the gas phase and only
  27 meV with embedding. Take the gas-phase value (`gas`, default) as an upper limit and `env` as closer to the film. The embedding charges do not polarize, so a small induction error remains in `env`.
- If the box is too small (σ/kT > 4), film-network estimates the limit of a large system and computes μ(T) on large networks, which gives σ of the GDM and E_a without finite-size effects. `--lambda-json` takes λ and λ_out from film-lambda; without it λ_out is 0.1 eV, usually too large:

```
..\..\Tools\MobilisCLI.bat site-conf --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --calibrate cbp_conf --conf-source env --conf-model gauss --seed 0 --sites cbpbulk_sites.csv --out cbpbulk_confenv_s0
..\..\Tools\MobilisCLI.bat film-network --sites cbpbulk_conf_s0_sites.csv --pairs cbpbulk_cplcal_pairs.csv --lambda-json cbpbulk_lambda.json --carriers hole --sizes 1,2,3 --seeds 3 --temperatures 250 275 300 325 350 --out cbpbulk_net
```

- Hopping units inside a molecule: for molecules made of two weakly coupled units, such as TAPC, ask first whether the carrier sits on one unit. film-units splits the molecule at sp³ carbon atoms and reports the share of molecules with a carrier localized on one unit. If it is ≥ 50%, use its unit sites and pairs (same λ), otherwise keep one site per molecule. CBP has no sp³ carbon and needs no such step. Example for TAPC:

```
..\..\Tools\MobilisCLI.bat film-units --gro bulk_frames.gro --species TAPC=E:/MD/TAPC/TAPC --frames 0 --units TAPC=auto --sites tapcbulk_sites.csv --pairs tapcbulk_cplcal_pairs.csv --carriers hole --z-period box --out tapcbulk_units
..\..\Tools\MobilisCLI.bat film-kmc --sites tapcbulk_units_sites.csv --pairs tapcbulk_units_pairs.csv --lambda-json tapcbulk_lambda.json --carriers hole --temperatures 200 225 250 275 300 325 350 --out tapcbulk_kmc_units
```

- Reliability of the conformational term: the line on the conformer sample at the end of `--calibrate` gives the bootstrap interval (68%) and standard error of the static σ, and the number of molecules needed for a standard error of 10 meV (`--sampling-target`). With 12 molecules the error is usually 20–35 meV. `--extend-molecules` adds molecules to the same export folder where the EHT distribution has gaps; finished jobs stay as they are.
  `--relax` also exports partial relaxations (bonds and angles of the neutral molecule are optimized with the rotatable torsions frozen at their MD values, ions as single points at that geometry). Read them with `--conf-source relax` to remove the noise of force-field bond lengths. `--conf-polarize` recomputes the energies in a polarizable environment with the ion charges of each conformer:

```
..\..\Tools\MobilisCLI.bat site-conf --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --export cbp_conf --extend-molecules 12 --repeat-frames 4 --relax --out cbpbulk_conf_more
..\..\Tools\MobilisCLI.bat site-conf --gro bulk_frames.gro --species CBP=E:/MD/CBP/CBP --frames 0 --calibrate cbp_conf --conf-source relax --conf-polarize --conf-model gauss --seed 0 --sites cbpbulk_sites.csv --out cbpbulk_confrlx_s0
```

- Reorganization and induction energy of units: a charge on one unit has a larger λ than the whole molecule (about twice if the DFT ion is spread over two units) and polarizes its neighbours more. `--unit-lambda TAPC=neutral_freq_output,cation_freq_output` converts the atomic decomposition of the molecular λ with the ion charges of the units (needs `--lambda-json`), or give values directly, `TAPC=0.20,0.21`. `--induction` adds the induction energy of
  the localized charge to the unit sites (one cluster calculation per molecule and frame, about 10 minutes for 400 molecules and one frame). Pass the `_lambda.json` it writes to film-kmc:

```
..\..\Tools\MobilisCLI.bat film-units --gro bulk_frames.gro --species TAPC=E:/MD/TAPC/TAPC --frames 1 --units TAPC=auto --sites tapcbulk_sites.csv --pairs tapcbulk_cplcal_pairs.csv --carriers hole --z-period box --induction --unit-lambda TAPC=TAPC_01_S0_optfreq.log,TAPC_04_cation_optfreq.log --lambda-json tapcbulk_lambda.json --out tapcbulk_unitsl
..\..\Tools\MobilisCLI.bat film-kmc --sites tapcbulk_unitsl_sites.csv --pairs tapcbulk_unitsl_pairs.csv --lambda-json tapcbulk_unitsl_lambda.json --carriers hole --temperatures 200 225 250 275 300 325 350 --out tapcbulk_kmc_unitsl
```

- Repeat film-kmc without the conformational term (`--sites cbpbulk_sites.csv`) and for electrons (`--carriers electron`, with the original site energies because they have no conformational term) to complete the table of a paper.

- Error range: film-kmc and film-network print a 95% numerical range after the mobility. It contains only the statistical error of the calculation (sampling of σ, random networks, box size), not the error against experiment. If the program says that the calculation is not complete, increase `--sizes` or `--seeds`. If it says that only the order of magnitude is meaningful, do not use the value to rank similar materials. Differences between morphologies need `film-ensemble`.

### 10.7 Times (workstation with two EPYC 7C13, 400 NPB molecules)

| Step | Time |
|---|---|
| Bulk MD (31 000 atoms, 7 ns, 32 threads) | 15.8 h (about 13 h for 52 and 22 h for 109 atoms per molecule) |
| site-disorder (21 frames, 8400 site energies, 16 processes) | 33 min |
| film-couplings (54 000 pairs, EHT) | 77 min |
| film-lambda | 15 s |
| film-kmc (both carriers, zero field, fields, two TOF devices) | about 5 min |
| Gaussian: about 11 + 60 + 144 jobs per material | in parallel on a cluster while the MD runs |

The MD can start as soon as jobs 01 and 17 and the force field are ready.

### 10.8 Errors seen in practice

| Symptom | Cause | What to do |
|---|---|---|
| GROMACS or a batch file cannot find a file | Path with spaces or non-ASCII characters | Move to a path such as `E:\MD\molecule` |
| The program runs but the txt file is empty | Output redirected with `> file 2>&1` is written at the end | Wait for the end |
| CPL_ORB_MISMATCH | `--orbitals` differs from the pairs file | `--orbitals 1` for pairs with 1 orbital, 2 for 2 |
| Fewer than 20 pairs in the calibration | Pairs with J_DFT ≤ 1 meV are left out | Normal |
| film-lambda: 2 imaginary frequencies | Structure 01, 04 or 05 is not a minimum | Four-point λ is not affected; mention it |
| σ of site-disorder is several hundred meV too large, with a warning | `--geometry qm` forced for a flexible molecule | Remove the option |
| restore_jobs.py lists missing jobs | Jobs failed or were not copied back | Repeat, copy and run it again |
| Gaussian: `Convergence failure -- run terminated` in an ion job after 128 cycles | Nearly degenerate frontier orbitals | Add `scf=xqc` (`--xqc` of batch1-gen and flat_jobs.py) |
| Gaussian optimization alternates between two energies for hundreds of steps | The electronic state of the ion switches between units | Stop and continue from the chk with `opt=(calcfc,maxstep=10) geom=check guess=read scf=xqc` (leave an empty line after the route section) |
| site-disorder: none of the residue names given in --species … | Not the residue name of the MD | Use a name from the list or from `names` in bulk.json |
| `'gmx' is not recognized as an internal or external command` | GROMACS is not in PATH | Give the full path, for example `--gmx E:\gromacs2026\bin\gmx.exe` |
