# 02 Mobility of a crystal

> **Before you start**: tutorial 01. Use the λ of pentacene given here, or your own values from `reorg-analyze` (tutorial 03).
> **Other programs**: the DFT couplings of step 2 need Gaussian or ADF (🔴). Everything else is 🟢.

The example is `examples/pentacene.cif` (pentacene, room-temperature structure). All steps use the built-in EHT transfer integrals and take
a few minutes. For accurate results replace step 2 by dimer calculations in Gaussian or ADF; the later steps stay the same.

## 1. Neighbour dimers 🟢

```
..\..\Tools\MobilisCLI.bat crystal pentacene.cif --cutoff 4.0 -o pen_dimers
```

This finds all neighbours of a reference molecule with a shortest atom–atom distance below 4 Å, groups them by symmetry and writes a Gaussian
input for each independent dimer to `pen_dimers`. `--program adf` writes ADF fragment inputs.

## 2. Transfer integrals

Built-in EHT (seconds, for screening and trends) 🟢:

```
..\..\Tools\MobilisCLI.bat tlt pentacene.cif --carrier hole --temp 300
```

EHT couplings are about half of the B3LYP values or less. A calibration on 19 crystals gives factors of 2.27 for holes and 2.67 for electrons
([Benchmarks](benchmarks.md), section 2). Order and anisotropy are reliable, absolute values need DFT. `tlt`, `kmc` and `ceds` use unscaled EHT
couplings by default. Add `--eht-scale bench` for the calibration factors, which `diagnose` always uses, or `--eht-scale k_h,k_e` for your own.

Gaussian projection method 🔴: run all inputs in `pen_dimers` (`..\..\Tools\MobilisCLI.bat run pen_dimers`, or `run_ti.bat` / `run_ti.sh`), then compute the mobility from
the couplings of each group:

```
..\..\Tools\MobilisCLI.bat mobility --dimers pen_dimers --cif pentacene.cif --lam 0.098 --carrier hole
```

`--dimers` reads the folder written by `crystal`, `--cif` symmetrizes the tensor over the point group of the crystal.
(`mobility --path 'r,J[,count]'` takes distances and couplings typed by hand.)

## 3. Choose a transport model 🟢

Let the program judge which model applies, from the ratio of coupling to reorganization energy and from the dynamic and energetic disorder. It needs λ
for both carriers:

```
..\..\Tools\MobilisCLI.bat diagnose pentacene.cif --lam-h 0.098 --lam-e 0.132 --temp 300
```

`diagnose`, `compare` and the interface use the same limits (J is EHT × k):

| 2\|J\|/λ | Regime | Models |
|---|---|---|
| < 0.6 | hopping | Marcus / MLJ / KMC, `mobility` |
| 0.6–1.5 | intermediate (cannot be decided within the error of EHT) | run hopping and TLT, decide with DFT couplings of the main dimers |
| ≥ 1.5 | transient localization; band-like if σ_J/\|J\| < 0.1 | TLT (hopping models do not apply) |

Holes in pentacene have 2|J|/λ = 1.46, at the upper end of the intermediate range, and electrons 1.29. Both are close to the limit of transient
localization, so run TLT and KMC and settle the question with DFT couplings of the main dimers. The line "Command" of the output gives the suggested
next step, including σ_J/|J| from the lattice dynamics.

**In the interface**: open the CIF with File → Open structure and click ① Diagnose transport mechanism. The methods in the mobility menu are
then marked ✓ (suitable), ⚠ (intermediate, use with care) or ✗ (unsuitable, greyed out). The reasons are under Diagnosis … View reasons. Tick "Allow
methods that do not apply" if you need one anyway.

## 4. TLT and KMC 🟢

```
..\..\Tools\MobilisCLI.bat tlt pentacene.cif --carrier hole --temp 300 --sigma 0.3
..\..\Tools\MobilisCLI.bat tlt pentacene.cif --carrier electron --temp 300 --sigma 0.3
..\..\Tools\MobilisCLI.bat kmc pentacene.cif --lam 0.098 --carrier hole --temp 300
```

`--sigma` is the dynamic disorder σ_V/|J| (default 0.3, independent of `--eht-scale`). The value from `diagnose` in step 3 (0.44 for holes) suits this
crystal better. Tutorial 09, section 3.1, shows how to obtain σ_V from MD. The KMC makes Marcus hops on the crystal graph and accepts a field
(`--field`) and energetic disorder (`--sigma`); `--rate fgr --modes …` uses quantum rates with all vibrations (mode tables from tutorial 03, step 2).

## 5. Compare models 🟢

```
..\..\Tools\MobilisCLI.bat kmc-validate --cif pentacene.cif
```

This checks the KMC against 12 cases with exact solutions, one of them the graph of this crystal. The command `compare` puts TLT, several Marcus rates,
Miller–Abrahams, GDM and the band model in one table and says for each whether it applies.

## 6. Collect the evidence: benchmark panel

After these steps, one figure and one table can hold all error estimates of a study: EHT against DFT couplings (`compare-ti --csv`), posterior intervals
of σ_V (`ceds al`), KMC against exact solutions (`kmc-validate --out`) and the regime of 2|J|/λ (`diagnose --json`).

```
..\..\Tools\MobilisCLI.bat diagnose pentacene.cif --lam-h 0.098 --lam-e 0.132 --temp 300 --json diagnose.json
..\..\Tools\MobilisCLI.bat kmc-validate --cif pentacene.cif --out kmc_validation.csv
..\..\Tools\MobilisCLI.bat bench-summary . --out pentacene_benchmark
```

`bench-summary` finds these files in the folder (add others with `--files`) and writes `pentacene_benchmark.png` (2×2 panels) and
`pentacene_benchmark_errors.csv`. In the interface: Summary & comparison → Benchmark and reliability panel.

## Checkpoints

Measured with version 2.26.1. EHT, `diagnose` and TLT are deterministic and should give the same numbers. The KMC is random and varies within its error.

| Step | Quantity | Value |
|---|---|---|
| 1 `crystal` | neighbours and groups | 12 neighbours, 6 groups; centroid distances G1 4.762 Å, G2 5.221 Å, G3 6.265 Å |
| 3 `diagnose` | holes | J_max = 71.6 meV (G1), 2\|J\|/λ = 1.46, σ_J/\|J\| = 0.44, intermediate |
| 3 `diagnose` | electrons | J_max = 84.8 meV, 2\|J\|/λ = 1.29, σ_J/\|J\| = 0.31, intermediate |
| 4 `tlt` holes (σ = 0.3) | principal μ | 6.633, 3.272 cm² V⁻¹ s⁻¹, L ≈ 18.4 Å, band width 108.5 meV |
| 4 `tlt` electrons (σ = 0.3) | principal μ | 6.722, 4.189 cm² V⁻¹ s⁻¹, L ≈ 19.3 Å, band width 127.4 meV |
| 4 `tlt` holes (σ = 0.44) | principal μ | 3.878, 2.085 cm² V⁻¹ s⁻¹, L ≈ 14.2 Å |
| 4 `tlt` holes (σ = 0.3, `--eht-scale bench`) | principal μ | 7.746, 2.908 cm² V⁻¹ s⁻¹, band width 246.2 meV (= 108.5 × 2.27) |
| 4 `kmc` holes | principal μ | about 2.0, 1.4, 0.010 cm² V⁻¹ s⁻¹, mean 1.15 ± 0.03 (±5% between runs) |
| 5 `kmc-validate` | last line | all within 3 statistical errors; exact value of the crystal graph 1.041 |

Orders of magnitude: TLT with EHT couplings gives hole mobilities of 1–10 cm² V⁻¹ s⁻¹, like the measured values of pentacene single crystals (about 1 to
some tens of cm² V⁻¹ s⁻¹, strongly dependent on the sample). The Marcus KMC is several times lower. Hopping models underestimate the mobility when
2|J|/λ approaches or exceeds 1.

Counterparts in `examples/test_run`: step 1 ↔ test_run step 3 (anthracene), step 4 ↔ step 4, step 5 ↔ step 1 (perylene), EHT against DFT ↔ step 5.
