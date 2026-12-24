# Command requirements

🟢 Built in: only Mobilis is needed (inputs are CIF, xyz, tables or files written by Mobilis).
🟡 Needs results of a free program: ORCA (free for academic use) or GROMACS.
🔴 Needs results of a commercial program: Gaussian (fchk / log) or ADF.
Commands with ✓ in the column "Writes inputs" only write input files of another program and are 🟢 themselves. Their results are read by the commands that follow.

Without any other program, the 🟢 commands already cover crystal mobility (EHT couplings with TLT, KMC, diagnosis and comparison of models), the check of the KMC, fits of deformation potentials (fill in the table yourself), light output and colour of devices, and project files.

## Transport in crystals

| Command | Level | Writes inputs | Notes |
|---|---|---|---|
| `crystal` | 🟢 | ✓ | neighbour dimers and symmetry groups; Gaussian / ADF dimer inputs |
| `diagnose` | 🟢 |  | built-in EHT × k (B3LYP calibration of 19 crystals) and rigid-body lattice dynamics |
| `tlt`, `kmc`, `kmc-validate`, `eht-ti` | 🟢 |  | built-in EHT couplings (`--eht-scale bench` for the calibration factors); `kmc --rate fgr --modes` needs the mode tables of tutorial 03 (🔴) |
| `compare-ti` | 🟢 / 🔴 |  | EHT and ZINDO built in; the DFT column needs Gaussian / ADF results |
| `mobility --dimers` | 🔴 |  | J from Gaussian projection or ADF fragments; 🟢 with J typed in `--path` |
| `mobility --table` (formerly `mobility2d`, `mobility3d`) | 🟢 |  | J from any source; columns d, theta for two and x, y, z for three dimensions |
| `ceds run / md --source eht` | 🟢 |  | built-in EHT surface with local MC or rigid-body MD |
| `ceds local / al / snapshots` | 🔴 | ✓ | DFT coupling surface (ADF) |
| `ceds traj` | 🟡 |  | MD trajectory (GROMACS and others); couplings can use `--source eht` |
| `hopping` | 🟢 |  | reads results of `ceds` or your own table |
| `dp-gen` | 🟢 | ✓ | strained cells (POSCAR / CIF) |

## Molecular properties

| Command | Level | Writes inputs | Notes |
|---|---|---|---|
| `reorg-gen` | 🟢 | ✓ | four-point inputs |
| `reorg-analyze`, `ipea`, `reorg-decomp` | 🔴 |  | Gaussian log / fchk |
| `tunneling` | 🔴 |  | mode tables of `reorg-decomp` |
| `isotope` | 🔴 |  | frequency fchk of neutral molecule and ion |
| `fcht-gen` / `fcht-read` | 🔴 | ✓ | FCHT in Gaussian |
| `batch1-gen`, `batch2-gen` | 🟢 | ✓ | first and second batch of Gaussian jobs (`batch2-gen` also writes ORCA NAC inputs) |

## Excited states and photophysics

| Command | Level | Writes inputs | Notes |
|---|---|---|---|
| `tvcf`, `tadf`, `spectrum`, `modes` | 🔴 |  | frequency fchk of the states (Gaussian); `examples/tvcf_demo` runs as it is |
| `--soc` / `--soc-file` | 🟡 |  | type a value, or make the table with `orca-soc` |
| `--nac` | 🟡 / 🔴 |  | ORCA `nacme` or Gaussian `TD(NAC)` |
| `hl-gen` / `hl-energies` | 🟡 + 🔴 | ✓ | ORCA STEOM-DLPNO-CCSD and Gaussian TD |
| `orca-read`, `dh-energies`, `dh-decomp`, `dh-check` | 🟡 |  | ORCA outputs and inputs of double-hybrid functionals |
| `aggregate`, `optoel` | 🔴 |  | fchk of S0/S1/T1 (and ions); transition charges built in by default |
| `oniom-gen` | 🔴 | ✓ | ONIOM inputs for Gaussian |
| `rolloff`, `series`, `eqe-series` | 🟢 |  | read JSON files written by Mobilis |

## OLED devices and films

| Command | Level | Writes inputs | Notes |
|---|---|---|---|
| `outcouple`, `color`, `device-diagram` | 🟢 |  | built-in refractive indices and levels; `--nk`, `--levels` for your own |
| `theta --log` | 🔴 |  | Gaussian TD log of the S1 optimization; 🟢 with the order parameter in `--S` |
| `theta-calib` | 🟢 |  | JSON of `theta --out` or numbers, and measured Θ (tutorial 10, section 3.1) |
| `film-setup` / `film-run` | 🟡 | ✓ | deposition MD in GROMACS; the itp can come from `ff-build` |
| `site-disorder`, `film-couplings`, `film-lambda` | 🔴 |  | Gaussian job folders (charges, polarizability, four-point λ); built-in charges or harmonic λ are used and reported when files are missing |
| `film-couplings --export-dimers` / `--calibrate` | 🔴 | ✓ | Gaussian projection (or `--engine adf`) |
| `film-kmc`, `film-network` | 🟢 |  | read CSV / JSON of the steps before |
| `md-setup`, `cif-clean` | 🟢 | ✓ | `md-setup` writes GROMACS inputs (needs a force-field itp 🟡) |

## Workflow

| Command | Level | Notes |
|---|---|---|
| `project new / check / run / show` | as the steps in it | the template `crystal` is 🟢 |
| `project workspace / resume / enqueue / release` | 🟢 | research workspace and server queue |
| `mobilis-vault` | 🟢 | material database |
| `run` | 🔴 | runs Gaussian jobs on this computer |
| `gui` | 🟢 | interface; every page needs what its command needs |
| `case list / info / open / run / compare` | 🟢 | built-in example of a real molecule (mCP); results of the GROMACS and Gaussian steps are included and `case run` runs the steps inside Mobilis (tutorial 12) |

All options are in the [command reference](../COMMANDS.md) or shown by `..\..\Tools\MobilisCLI.bat <command> -h`.
