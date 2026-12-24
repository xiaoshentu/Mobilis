# Mobilis tutorials

[中文版](../tutorials/README.md)

Run the commands of these tutorials from the folder App/examples.

## 0. Five minutes with the built-in models (no other program needed)

Run the five commands below in `examples` (about 40 s in total). They take you along a complete chain: crystal structure
→ transport regime → mobility → excited-state rates → light output of a device.

```
..\..\Tools\MobilisCLI.bat diagnose pentacene.cif --lam-h 0.098 --lam-e 0.132 --temp 300
..\..\Tools\MobilisCLI.bat tlt pentacene.cif --carrier hole --temp 300 --sigma 0.44
..\..\Tools\MobilisCLI.bat kmc-validate --cif pentacene.cif
..\..\Tools\MobilisCLI.bat tadf --s0 tvcf_demo/s0.fchk --s1 tvcf_demo/s1.fchk --t1 tvcf_demo/t1.fchk --fosc 0.02 --soc 0.8 --soc-t1s0 0.3 --temps 300 --out tadf.json
..\..\Tools\MobilisCLI.bat outcouple --stack "glass / ITO 100 / NPB 40 / EML 20 / TPBi 40 / LiF 1 / Al" --lam 455 --theta 0.9 --tadf tadf.json
```

| Command | What it does | What you should see |
|---|---|---|
| `diagnose` (about 7 s) | Built-in EHT couplings and rigid-body lattice dynamics; finds the transport regime and suggests commands | Holes: 2\|J\|/λ = 1.46, "intermediate regime", suggests KMC and TLT with `--sigma 0.44` |
| `tlt` (about 8 s) | Transient localization mobility with that dynamic disorder | Principal values of μ about 3.9 and 2.1 cm² V⁻¹ s⁻¹ |
| `kmc-validate` (about 17 s) | Checks the KMC against 12 cases with exact solutions | Last line: all within 3 statistical errors |
| `tadf` (about 5 s) | k_r, k_ISC, k_RISC and the S1/T1 kinetics of a demonstration force field | k_ISC = 4.43e+06, k_RISC = 7.83e+04 s⁻¹, delayed lifetime 21.4 μs |
| `outcouple` (about 1 s) | Puts `tadf.json` into an OLED | Purcell factor 1.38, η_out ≈ 28.7%, EQE (γ = 1) ≈ 28.7% |

## 1. Find a tutorial by task

| I want to … | Shortest way | Other programs |
|---|---|---|
| get the hole or electron mobility of a crystal | 02: `crystal` → `diagnose` → `tlt` or `kmc` (EHT couplings, seconds). For accurate values run the dimers written by `crystal` in Gaussian or ADF, then `mobility --dimers` | 🟢 / 🔴 |
| get the reorganization energy λ, Huang–Rhys factors and quantum tunnelling rates | 03: `reorg-gen` → Gaussian → `reorg-analyze` → `reorg-decomp` → `tunneling` → `isotope` | 🔴 |
| get k_r, k_IC, k_ISC and k_RISC of a TADF emitter | 04 (method and demonstration) → 07 (real molecules: SOC, NAC, HT, accurate ΔE_ST, and the k_RISC to compare with experiment) | 🔴 + 🟡 (ORCA) |
| include the dynamic disorder from MD in a crystal mobility | 09: `md-setup` → GROMACS → `ceds traj` → `hopping`; outside the hopping regime use TLT (09, section 3.1) | 🟡 + 🔴 (force-field charges) |
| predict η_out, Θ and EQE of an OLED | 10: `outcouple` (built in) → `theta` → `theta-calib` (section 3.1) → `outcouple --tadf` → `eqe-series` | 🟢 / 🔴 |
| get mobility, TOF and SCLC of an amorphous (doped) film | 11: `film-setup` → `film-run` → `film-workflow` in one batch file (section 8) | 🟡 GROMACS + 🔴 |
| get a band mobility from deformation potentials | 05: `dp-gen` → periodic DFT → `dp` | periodic DFT |
| let others repeat my results | 06: project files, `project new / check / run` | 🟢 |
| see one real molecule from start to finish and compare with experiment | 12: `case open mcp` → `case run` → `case compare` (amorphous host mCP, all intermediate results included) | 🟢 |

## 2. How the tutorials depend on each other

An arrow means that an output file of one tutorial is an input of the next. Tutorial 01 comes before all others. Where the
output of an earlier tutorial is missing, some commands can use the demonstration files in `examples` (section 3).

```mermaid
graph LR
  T01[01 First run] --> T02[02 Crystal mobility]
  T01 --> T03[03 Reorganization energy]
  T01 --> T04[04 TVCF / TADF]
  T01 --> T05[05 Deformation potential]
  T01 --> T06[06 Project files]
  T03 -- "λ_h, λ_e → --lam" --> T02
  T03 -- "*_modes.csv → kmc --rate fgr" --> T02
  T04 --> T07[07 MR-TADF workflow]
  T04 -- "tadf.json → outcouple --tadf" --> T10[10 Θ and EQE]
  T07 -- "tadf.json → outcouple / rolloff" --> T10
  T07 -- "energies.json, soc_*.csv → optoel" --> T08[08 Excitons and optoelectronics]
  T09[09 Solvated-crystal MD] -- "job folders → optoel / series" --> T08
  T09 -- "job folders → --species" --> T11[11 Film mobility]
  T10 -- "film frames of film-setup / film-run" --> T11
  T02 -. "dynamic disorder outside the hopping regime: ceds" .-> T09
  T01 --> T12[12 Example case mCP]
  T11 -. "complete example of the same workflow" .-> T12
```

The same as a table:

| File | Written by | Read by |
|---|---|---|
| λ_h, λ_e (`reorg.json`) | 03 `reorg-analyze` | 02 `diagnose --lam-h/--lam-e`, `kmc --lam`, `mobility --lam`; 09 `hopping --lam-h/--lam-e` |
| `*_neutral_modes.csv`, `*_ion_modes.csv` | 03 `reorg-decomp --csv` | 03 `tunneling --modes`; 02 `kmc --rate fgr --modes` |
| `tadf.json` | 04 / 07 `tadf --out` | 10 `outcouple --tadf`, `rolloff --tadf` |
| `energies.json` | 07 `hl-energies` | 07 `tadf --energies`; 08 `optoel --energies` |
| `ht_soc/ht_soc.csv`, `ht_soc/ht_sv.csv` | 07 `ht-read` | 07 `tadf --ht-soc`, `--ht-sv` |
| Job folders (`01_S0_optfreq` … `12`) | 09 `batch1-gen` / `batch2-gen` + Gaussian | 08 / 09 `optoel`; 11 `--species HST=jobs/…` of `site-disorder`, `film-couplings`, `film-lambda` |
| `ceds_traj.csv` (⟨V⟩, σ_V) | 09 `ceds traj` | 09 `hopping --stats` |
| Film frames `film/*.gro` | 10 / 11 `film-setup` + `film-run` | 10 `theta --film`; 11 steps 2–6 |
| `theta.json` | 10 `theta --out` | 10 `outcouple --theta-json` |
| `*_optoel.json` | 08 / 09 `optoel --out` | 09 `series` |
| `*_oc.json` | 10 `outcouple --out` | 10 `eqe-series` |

The line "Before you start" of each tutorial names the tutorials or files it needs.

## 3. What each step needs and how far the demonstration files go

Levels: 🟢 built in (Mobilis and the files in `examples` are enough); 🟡 results of a free program (ORCA for academic use,
GROMACS); 🔴 results of a commercial program (Gaussian, ADF). Commands that only write input files (`crystal`, `reorg-gen`,
`ht-gen` and others) are 🟢 themselves; the table counts what the final result needs. The level of every command is in
[Command requirements](command_requirements.md).

| Tutorial | Content | Runs with the demonstration files | Needs real calculations |
|---|---|---|---|
| [01 Installation and first run](01_first_run.md) | Installation, folders, where to start | all 🟢 | — |
| [02 Mobility of a crystal](02_crystal_mobility.md) | CIF → neighbour dimers → EHT transfer integrals → TLT, KMC, comparison of models, diagnosis | steps 1, 3, 4, 5 and the EHT part of step 2 🟢 | J by Gaussian projection or ADF fragments in step 2 🔴 |
| [03 Reorganization energy and tunnelling](03_reorganization_energy.md) | Four-point λ, normal-mode decomposition, Fermi golden rule hopping rates | writing the inputs in step 1 🟢 | results of steps 1–3 need Gaussian log / fchk 🔴 |
| [04 Excited-state rates and TADF](04_excited_state_rates.md) | TVCF: k_r, emission spectrum, k_IC, k_ISC, k_RISC, S1/T1 kinetics | steps 2, 3 and 4 🟢 (`tvcf_demo`) | step 1: fchk of a real molecule 🔴; SOC, NAC 🟡 (ORCA) or 🔴 |
| [05 Deformation-potential mobility](05_deformation_potential.md) | Strained cells, fit, three mobilities | steps 1 and 3 🟢 (`dp_demo`) | step 2: periodic DFT |
| [06 Project files](06_project_files.md) | Save, check and repeat a complete study | all 🟢 | — |
| [07 Photophysics of MR-TADF emitters](07_mrtadf_workflow.md) | SOC / NAC, spectra and FWHM, HT and spin-vibronic coupling, accurate ΔE_ST, T2/T3 kinetics, uncertainties, low modes, crystal environment, series of molecules | none (check the syntax with `-h`) | all: Gaussian 🔴, ORCA 🟡 |
| [08 Excitons in crystals](08_excitons_optoelectronics.md) | Aggregate spectra (Davydov splitting, H/J, concentration), transport and photophysics in one run | none | fchk of S0/S1/T1 (and ions) 🔴 |
| [09 Solvated crystals, GROMACS MD and dynamic disorder](09_crystal_md_hopping.md) | Solvent and voids, crystal MD, σ_V → ⟨V²⟩ hopping mobility, change to TLT, second job batch, several crystals | step 1 `cif-clean` 🟢; section 3.1 `ceds md --source eht` 🟢 | step 2 charges and itp (S0 fchk 🔴), GROMACS 🟡; step 4 Gaussian 🔴 |
| [10 Dipole orientation Θ, outcoupling and EQE](10_theta_eqe.md) | Dipole emission in a layer stack, η_out(Θ), Purcell effect, exciton yield, prediction and calibration of Θ, comparison with EQE_max | step 1 🟢; step 2 with the `tadf.json` of tutorial 04 🟢 | step 3 S1 TD log 🔴, deposition MD 🟡; inputs of `tadf` in step 5 🔴 |
| [11 Mobility of amorphous films](11_film_mobility.md) | Energetic disorder and its correlation, transfer integrals and DFT calibration, inner and outer λ, exact mobility, z periodicity, TOF and SCLC, batch file, troubleshooting; section 10 is a complete checklist | none | film MD 🟡; job folders 🔴; calibration in section 3 🔴 |
| [12 Example case mCP](12_mcp_case.md) | Complete example of a real molecule compared with measured μ, σ and IE | all 🟢 (MD and DFT results are included) | repeating the MD 🟡; repeating λ and charges 🔴 |
| [13 General examples](13_examples.md) | Small exercises with teaching data | all 🟢 | — |

## 4. Checkpoints and `examples/test_run`

`examples/test_run/run_test.py` is a regression check of the whole chain (about 40 s). It runs a general transport example in
five steps, compares every number with `expected_output/` and says in the last line whether they agree.

| test_run step | Content | Tutorial |
|---|---|---|
| 1 | `kmc-validate --cif perylene.cif`: KMC against 12 exact solutions | 02, step 5 |
| 2 | `mobility --lam 0.2 --path 5.0,30,2`: one-dimensional chain, random walk and formula of Wen et al. (the latter gives half) | 02, step 2 (`mobility`) |
| 3 | `crystal anthracene.cif`, `reorg-gen`: neighbour dimers and Gaussian inputs | 02 step 1, 03 step 1 |
| 4 | `kmc`, `tlt`: EHT couplings of anthracene, KMC on the crystal graph and TLT | 02, step 4 |
| 5 | B3LYP / ZINDO / EHT couplings of 26 dimer groups in 4 crystals and 108 mobility tensors | 02 step 2 (EHT against DFT), 03 (B3LYP λ) |

## 5. Paths

Use folders with English names and no spaces for calculations. GROMACS, ORCA and Gaussian for Windows often fail in paths with
spaces or non-ASCII characters. This applies to all tutorials that use other programs (03, 04, 07–11).

## 6. How reliable are the methods?

[Benchmarks and validation](benchmarks.md) collects the comparisons with exact solutions, DFT and experiment: KMC against 12 exact
solutions, EHT / ZINDO against B3LYP couplings, the Δ-learned coupling surfaces of pentacene, TVCF against sums over states, and the
exact film mobility.
