# 09 Solvated crystals, GROMACS MD and hopping with dynamic disorder

> **Before you start**: tutorials 02 (regimes and TLT) and 03 (λ_h, λ_e for `hopping`). Step 2 needs the S0 fchk of the first job batch (🔴), a force-field itp and GROMACS (🟡). The second batch in step 4 needs Gaussian (🔴). Step 1 `cif-clean` and
> `ceds md --source eht` in section 3.1 are 🟢.
> **Used later**: job folders (layout of `batch1-gen` / `batch2-gen`) → `optoel` in tutorial 08 and `--species HST=jobs/…` in tutorial 11. Use folders with English names and no spaces.

Crystals of MR-TADF emitters often contain solvent and have weak couplings (2|V|/λ ≪ 1), so carriers hop. The thermal fluctuation σ_V of a coupling is then often as large as its mean ⟨V⟩ or larger, and a static crystal structure gives a mobility that is clearly too
low. The workflow:

```
CIF ─ cif-clean ─→ CIF without solvent + void report
    └ md-setup (force-field itp) ─→ GROMACS ─→ ceds traj (σ_V) ─→ hopping (mobility from ⟨V²⟩)
first Gaussian batch ─ batch2-gen ─→ second batch (SOC, four-point λ, polarizability, NAC) ─→ optoel ─→ series (several crystals)
```

## 1 Solvent and voids

```
..\..\Tools\MobilisCLI.bat cif-clean crystal.cif --out crystal_desolv.cif --json crystal_clean.json
```

The output gives the number of each solvent molecule (per cell and per host molecule), volume and electron count of voids masked by SQUEEZE / Olex2, converted to molecules of CH2Cl2, CHCl3 and others, and the void accessible to solvent in the host lattice without solvent
(probe 1.2 Å, as in PLATON).

Compute transfer integrals and exciton couplings from the original CIF: the molecular positions already contain the effect of the solvent. With voids above about 5% a desolvated lattice shrinks or rearranges in MD, so keep the solvent explicitly
(`md-setup --keep-solvent`, needs an itp of the solvent). Solvent removed by SQUEEZE can be put back with `gmx insert-molecules` using the reported numbers.

## 2 Crystal MD in GROMACS

1. Prepare the force field from the fchk of job 01 (S0): RESP charges and an itp (GAFF, bonded parameters of elements such as B from the Hessian), or generate it directly with `ff-build`.
2. Build supercell and inputs from the CIF:

```
..\..\Tools\MobilisCLI.bat md-setup --cif crystal.cif --itp MOL.itp --outdir md --temps 200,250,300
```

The atom order of the itp may differ from the CIF; atoms are matched by the bond graph. Every direction of the supercell is at least 2 (r_c + 0.15 nm), and the box is reduced to the triclinic form that GROMACS requires. Every temperature runs NVT, NPT (anisotropic, fixed cell angles)
and production (one frame every 5 fs).

3. Run `md/run_md.bat` on the computer with GROMACS (on Linux `bash run_md.sh`). The result is `prod_<T>K_frames.gro` with whole molecules.

## 3 σ_V and the hopping mobility

```
..\..\Tools\MobilisCLI.bat ceds traj --cif crystal.cif --source eht --traj md/prod_300K_frames.gro --temps 300 --out ceds_traj.csv
..\..\Tools\MobilisCLI.bat hopping --cif crystal.cif --stats ceds_traj.csv --lam-h 0.15 --lam-e 0.20 --model mlj --kmc --out hop.csv
```

`hopping` gives μ_static (from ⟨V⟩²), μ_dynamic (from ⟨V⟩² + σ_V²) and their ratio. It warns when 2√⟨V²⟩/λ exceeds 0.5: hopping no longer applies and the TLT mobility of section 3.1 should be used. Without MD, use the result of `ceds run` (local MC) or a table of your own
with the columns group, hole, electron, sigma_hole, sigma_electron in meV.

## 3.1 When hopping does not apply: TLT with `ceds`

If 2√⟨V²⟩/λ ≥ 0.5, the coupling is comparable to the reorganization energy and the charge is no longer localized on one molecule. No new calculation is needed, because `ceds traj` has already computed the TLT mobility:

- **Output of `ceds traj`**: besides ⟨V⟩ and σ_V of every pair (in `ceds_traj.csv` for `hopping`) it prints a table "MD + TLT" with μh and μe (and values for σ = 0), the correlation time τc of the couplings and ħ/τc. Outside the hopping regime use the μ of this table.
  `--sigma-only` skips it.
- **The coupling surface sets the absolute values.** `--source eht` takes minutes. σ_V/|⟨V⟩| and the relative size of the pairs are reliable, but EHT couplings are less than half of the DFT values ([Benchmarks](benchmarks.md), section 2), so TLT mobility and 2√⟨V²⟩/λ come out
  too low. If 2√⟨V²⟩/λ is above about 0.2 with EHT, it will probably exceed 0.5 with DFT couplings. `--eht-scale bench` multiplies the EHT surface by the calibration factors (k_h = 2.27, k_e = 2.67, as in `diagnose`) as an estimate without a DFT surface.
- **For numbers use a DFT coupling surface.** Active learning builds a Gaussian-process surface (ADF fragments 🔴): each round writes 10–20 dimer inputs; run them and repeat the same command until every pair is reported as converged. Then use the surfaces on the same trajectory:

```
..\..\Tools\MobilisCLI.bat ceds al --cif crystal.cif --project=P --name cry --pairs 1,2,3
..\..\Tools\MobilisCLI.bat ceds traj --cif crystal.cif --project=P --al-surfaces cry --traj md/prod_300K_frames.gro --temps 300 --out ceds_traj_dft.csv
```

  `--pairs` lists the groups with couplings that matter in the output of `ceds traj`. The options `--al-goal`, `--al-target` and `--al-budget` set the aim and the limits of the active learning.

**Smallest example without GROMACS** (🟢, in `examples`): `ceds md` replaces GROMACS by a rigid-body MD of the whole crystal.

```
..\..\Tools\MobilisCLI.bat ceds md --cif pentacene.cif --source eht --temps 300 --out pen_ceds_md.csv
..\..\Tools\MobilisCLI.bat hopping --cif pentacene.cif --stats pen_ceds_md.csv --lam-h 0.098 --lam-e 0.132 --model mlj --out hop.csv
```

The first run does 30 ps of MD (4×3×2 supercell, 48 molecules, about 10 minutes) and keeps the trajectory in `md_traj_pentacene_4x3x2`. Later runs read it (about 2–4 minutes). Measured with version 2.26.1: G1 holes ⟨V⟩ = 30.4 meV, σ_V = 12.0 meV (σ/|V| = 0.40). The table "MD + TLT" gives μh = 4.09 and μe = 6.36 cm² V⁻¹ s⁻¹ at 300 K (27.4 and 28.7 with σ = 0) and τc = 600 fs. `hopping` reports 2√⟨V²⟩/λ = 0.67 for holes and advises TLT; for electrons it is 0.48. Rigid-body MD has no vibrations inside the molecule. Use GROMACS trajectories for flexible molecules or
molecules with alkyl chains.

## 4 Second batch and several crystals

After the first batch (01–05, optimization + frequencies):

```
..\..\Tools\MobilisCLI.bat batch2-gen gaussian_jobs
```

This writes the inputs 06–12 into every molecule folder, and 13 (NAC with ORCA) if the S1 fchk exists. Run them with `run_g16_windows.bat` of the first batch and obtain the SOC table (tutorial 07, step 2). Run `optoel --out NAME_optoel.json` for every crystal and collect the results:

```
..\..\Tools\MobilisCLI.bat series EMT1_optoel.json EMT2_optoel.json EMT3_optoel.json --exp exp.csv --out series
```

The columns of `exp.csv` are name, PLQY_exp, kRISC_exp, peak_exp_nm, fwhm_exp_nm, mu_h_exp and mu_e_exp; leave out what you do not have. For molecules computed at one level of theory, the rank correlation with experiment (Spearman ρ) says more than the absolute error.

All commands can also be run from the interface: find the command, fill in files and parameters and click Run.

## Checkpoints

| Step | Normal |
|---|---|
| 1 `cif-clean` | number of solvent molecules agrees with the formula in the CIF; explicit solvent in MD for voids > 5% |
| 2 GROMACS MD | distortion of the conjugated core reported by `ceds traj` (RMSD of the fit) below 0.25 Å on average; above that the program warns that a rigid surface does not describe it |
| 3 `ceds traj` | σ_V/\|⟨V⟩\| of 0.3–1 (larger for weak pairs in solvated crystals); τc of a few hundred fs |
| 3 `hopping` | μ_dynamic / μ_static ≥ 1; a ratio above 3 means small mean couplings and transport driven by fluctuations |
| 3.1 smallest example | the values given above (the random seed of the MD depends on the temperature only, so equal settings give equal trajectories; last digits may differ between platforms) |
| 4 `series` | Spearman ρ of calculation against experiment |
