# Benchmarks and validation

This page collects the accuracy tests and answers the question how far a method may be off for your system. Every item names its source (test script, output of `examples/test_run`, or release), so you can repeat it.

## 1. KMC against exact solutions (`kmc-validate`, test_run step 1)

Twelve cases with analytical or numerical exact solutions: one-dimensional chain, two-dimensional layer (electrons in Ir-BB), weakly coupled third direction, crystal graph with several molecules per cell, temperature dependence, drift mobility and Einstein relation, and energetic disorder of 30 / 60 / 90 meV (exact
solution of Derrida for a ring).

| Case | Exact / cm² V⁻¹ s⁻¹ | KMC | Deviation |
|---|---|---|---|
| Chain, μxx | 1.309 | 1.301 ± 0.036 | −0.6% |
| Two-dimensional, μxx (Ir-BB electrons) | 26.23 | 26.9 ± 0.7 | +2.6% |
| Crystal graph (pentacene) | 1.041 | 1.014 ± 0.016 | −2.6% |
| Disorder σ = 60 meV | 0.0618 | 0.0607 ± 0.0020 | −1.8% |
| Disorder σ = 90 meV | 0.00361 | 0.00376 ± 0.00027 | +4.2% |

All 12 cases agree within 3 statistical errors. `kmc-validate --cif crystal.cif` adds the graph of your own crystal; its CSV and 300 dpi plot can go into the supporting information of a paper.

## 2. Built-in EHT / ZINDO couplings against B3LYP dimers (test_run step 5)

26 dimer groups in naphthalene, anthracene, perylene and phenanthrene against the Gaussian projection method with B3LYP/6-31G(d). Only groups with |J_DFT| > 1 meV count; k is the factor of |J_DFT| ≈ k |J_method| through the origin:

| Method | Carrier | Groups | k | Pearson r | Mean relative error after scaling |
|---|---|---|---|---|---|
| EHT | hole | 17 | 2.87 | 0.988 | 21% |
| EHT | electron | 20 | 2.14 | 0.893 | 40% |
| ZINDO | hole | 17 | 0.95 | 0.978 | 27% |
| ZINDO | electron | 20 | 1.18 | 0.872 | 50% |

Since version 2.14.1 the default factors come from a larger set of **19 crystals: k_h = 2.27, k_e = 2.67**. `diagnose` always uses them, and `tlt`, `kmc` and `ceds` use them with `--eht-scale bench`. The values of the four crystals above are available as `--eht-scale hc4`. Order and trends are reliable, single dimers can be off by some tens of
percent, and electrons are worse than holes. Calibrate with DFT couplings of at least a few main dimers before drawing quantitative conclusions (`compare-ti`, `optoel --j-scale`, `film-couplings --calibrate`).

## 3. Pentacene: Δ-learned coupling surfaces and dynamic disorder

Test set: ADF dimer calculations at 400 MD snapshots, four pairs.

| Quantity | Δ-GP (default) | plain GP |
|---|---|---|
| DFT points per pair for a coupling RMSE < 1 meV | 16 | 40 |
| DFT points per pair for an error of σ_V < 5% | 24 | 32 |
| DFT points per pair for an error of the TLT mobility < 5% | 12 | 20 |
| DFT dimers of all four pairs when the convergence criterion stops | 138 (error of σ_V ≤ 1.3%) | 218 |
| Share of 52 checks with the DFT value inside the 95% interval of σ_V (widened by 2.0) | 98% | 96% |

Active learning aimed at the mobility (`--al-goal mu`) reaches an error below 0.3% for both carriers with 128 DFT dimers.

## 4. Excited-state rates (TVCF, `tests/test_v52.py`)

FC, HT and promoting-mode rates agree with exact sums over vibrational states (one and two dimensions, with frequency changes and Duschinsky rotation) to between 1e-13 and 3e-5. Forward and backward rates obey detailed balance. The rate benchmark `bench-gen` / `bench-run` compares with experiment: k_r and k_ISC of anthracene, k_IC of
azulene, k_ISC of benzophenone, 4CzIPN and MR-TADF emitters of the DABNA type, each with its reference.

## 5. Films

- The exact zero-field mobility (homogenization of a reversible random walk on a periodic network) agrees with the ring of Derrida and with the steady-state master equation.
- Site energies with polarization: the cutoff `--r-dd 10` differs from a dense solution with R = 25 Å by 2.8 / 3.2 meV per site (holes / electrons) and is about 10 times faster.
- Aggregate spectra: the one-particle approximation agrees within 1% with H/J chains and the Clark–Spano formula (tutorial 08).

## 6. Comparing with experiment

- Crystal mobility: find the regime with `diagnose` first, then choose a model. Hopping models do not apply when 2|J|/λ is near or above 1.
- k_RISC: compare the line of `tadf` that is extracted as in experiments (tutorial 07, step 7).
- Θ: absolute values of deposition MD are too high; calibrate with molecules of the same series (tutorial 10, section 3.1).
- Series of molecules: the rank correlation (Spearman ρ in `series` and `eqe-series`) says more than the absolute error.
