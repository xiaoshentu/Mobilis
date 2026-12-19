# Mobilis 迁跃

v2.17.2 adds network-audit for periodic rank, old and current layer selection, image shifts and optional CEDS MD replay. Run `python -m mobility_tool network-audit --help`.

v2.17.1 fixes TLT layer selection under periodic site translations. Run `python tests/test_periodic_layer.py` for an offline check. The TLT result includes `layer_audit`. Use `--plane auto` for automatic selection in the tlt command.

v2.17.0 adds site-resolved coupling moments, periodic connectivity, shared-scale sensitivity and offline HTML reports to diagnose. Use python -m mobility_tool.network_review --help for optional geometry-matched DFT substitutions. These exploratory flags leave model selection unchanged.

v2.16.1 adds a paired comparison of the window rule and the Flag K override. Run `python -m mobility_tool.route_audit examples/route_s6.csv audit.json` from the source directory. The example uses rounded values and is not an independent validation set.

[v2.16.0 benchmark validation and uncertainty](docs/COMMANDS.md#cmd-validate-uq)

[![tests](https://github.com/xiaoshentu/Mobilis/actions/workflows/tests.yml/badge.svg)](https://github.com/xiaoshentu/Mobilis/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23593488.svg)](https://doi.org/10.5281/zenodo.23593488)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

**A charge-transport and photophysics toolkit for organic semiconductors** — from a crystal structure or an MD
morphology to carrier mobilities, with a Tkinter GUI and a full command-line interface.

Developer: **Yarui Shi**, Anyang Normal University (安阳师范学院). 中文说明见 [README_zh.md](README_zh.md).

*Mobilis* is Latin for "movable", the root of *mobility*; 迁跃 combines 迁移 (migration) and 跃迁 (transition).
The Python package is `mobility_tool`.

> **Mobilis 2.0 (2026-12)**: the amorphous-film workflow from molecule to measurement is the main line; film mobilities
> are reported as a range when the cell is too small, and the conformational term can be taken in the environment.
> See [CHANGELOG.md](CHANGELOG.md) and docs/Mobilis_2.0_更新说明.md (Chinese).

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
| Photophysics | S0/S1/T1 inputs, absorption/fluorescence/phosphorescence, Stokes shift, vibronically resolved phosphorescence, energy-gap law; ECD / CPL with g_abs / g_lum (vibronic, Herzberg–Teller), resonance Raman, two-photon absorption; Förster radius and hyperfluorescence kinetics; CIE colour and angular colour shift, T1 sublevels and τ(T) |
| OLED materials | Energy-level diagram of the stack, film refractive indices n_o / n_e, bond dissociation energies in S0 / S1 / T1 / ions, sublimation enthalpy and evaporation window |
| Workflow | Batch scan projects (levels, grids, validation sets, symmetry checks, reports, archives); coupling-surface database; local job runner |

External quantum-chemistry codes (Gaussian, ADF/AMS, xtb, GROMACS) are optional — Mobilis writes their inputs
and reads their outputs; EHT, KMC, TLT, CEDS sampling and the GP surfaces run inside Mobilis.

## Install

```bash
pip install mobilis-2.17.0-py3-none-any.whl     # or, from the source folder: pip install .   (pip install ".[fast]" adds numba)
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
interface). The user manual is [docs/USER_MANUAL.md](docs/USER_MANUAL.md); every command and option is listed in [docs/COMMANDS.md](docs/COMMANDS.md).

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
`mobility --table T.csv --model wen` for comparison with published values; on a one-dimensional chain it gives half of the correct value
(`python -m mobility_tool mobility --lam 0.2 --path 5.0,30,2`). For cells whose molecules do not sit on inversion centres the
exact random walk on the crystal graph is solved from the homogenized rate equations; `kmc` converges to the same limit.

## Test run

`examples/test_run/run_test.py` runs a complete calculation without Gaussian or ADF (KMC against exact solutions,
dimer search and input generation, EHT/KMC/TLT, and the four-crystal anisotropy benchmark from stored B3LYP results)
in about 40 s and compares every number with `examples/test_run/expected_output/`.

## Repository layout

| Path | Contents |
|---|---|
| `mobility_tool/` | the Python package: `cli.py` (command line), `gui.py` (graphical interface), `crystal.py` (CIF, molecules, dimers, symmetry), `reorganization.py`, `transfer_integral.py`, `adf.py`, `eht.py`, `zindo.py` (quantum-chemistry inputs, outputs and built-in couplings), `mobility.py`, `transport.py`, `kmc.py`, `validation.py` (transport models; transient localization in `transport.py`), `polar.py` (site energies), `ceds.py`, `rigidmd.py`, `alsurface.py`, `phonons.py`, `frametlt.py` (dynamic disorder), `photocond.py` (photoconductivity), `fret.py`, `chiroptic.py`, `raman.py`, `tpa.py` (energy transfer and hyperfluorescence, ECD / CPL, resonance Raman, two-photon absorption), `colorimetry.py`, `bde.py`, `refractive.py`, `evaporation.py`, `devicestack.py`, `phosphor.py` (OLED colour, stability and levels), `database.py` (coupling-surface database), `morphology.py` (MD morphologies), plotting and analysis modules |
| `tests/` | test suite (`run_all.py`) with simulated Gaussian/ADF executables and test data |
| `examples/test_run/` | test run with inputs, driver script and expected output |
| `examples/` | small input examples (configuration file, dimer structures, pathway table) |
| `docs/USER_MANUAL.md` | user manual and command reference |
| `docs/tutorials/` | step-by-step tutorials 01–11 with demo files, command dependency levels, benchmarks (Chinese) |
| `CHANGELOG.md`, `CHANGELOG_zh.md` | change history (English summary; complete Chinese log) |
| `packaging/` | scripts for a Windows installer |
| `tools/` | developer scripts (EHT speed benchmark, icon) |
| `run_gui.py`, `Mobilis.bat` | start the graphical interface |

## Documentation

- **Five-minute tour without external programs**: five commands from a CIF to a mobility, excited-state rates and device
  outcoupling, in [docs/tutorials/README.md](docs/tutorials/README.md) (section 0; the tutorials are in Chinese, the commands
  are the same in English).
- **Which commands need external programs**: [docs/tutorials/命令依赖等级.md](docs/tutorials/命令依赖等级.md)
  (🟢 built-in only, 🟡 free codes such as ORCA, PySOC, Multiwfn/Sobtop, GROMACS, xtb; 🔴 Gaussian or ADF results).
- **Command reference**: [docs/USER_MANUAL.md](docs/USER_MANUAL.md) or `python -m mobility_tool <command> -h`.
- **Change history**: [CHANGELOG.md](CHANGELOG.md) (English summary) and [CHANGELOG_zh.md](CHANGELOG_zh.md) (complete, Chinese).

## Benchmarks

| Check | Result |
|---|---|
| KMC against 12 exact solutions (`kmc-validate`) | all within 3 standard errors (mean deviation about 2–3%) |
| Built-in EHT couplings against B3LYP dimer projection (4 acene-type crystals, 26 dimer groups) | after scaling, r = 0.99 (holes) and 0.89 (electrons) |
| EHT scale factors (v2.14.1, 19 crystals: 45 calibration dimers + the 26 groups above) | k_h = 2.27, k_e = 2.67; leave-one-crystal-out error factor 2.1 (holes) and 2.2 (electrons) for \|J_DFT\| ≥ 20 meV |
| Δ-learning coupling surfaces of pentacene (test set: direct ADF calculations on 400 MD snapshots) | 16 DFT points per pair give a coupling RMSE < 1 meV and 12 points a TLT mobility error < 5%; σ_V error ≤ 1.3% at automatic convergence |
| TVCF rates against exact vibronic sums over states | deviations 1e-13 to 3e-5 (frequency changes, Duschinsky rotation, Herzberg–Teller) |

Details and sources: [docs/tutorials/基准与验证.md](docs/tutorials/基准与验证.md).

## Tests

```bash
python tests/run_all.py          # all tests (no Gaussian/ADF needed: fake programs are used)
python tests/run_all.py --quick  # skips the slow GUI smoke test and test_v18 (~6 min less)
```

## Citing

If you use Mobilis, please cite:

> Y.-R. Shi, *Mobilis: a charge-transport and photophysics toolkit for organic semiconductors*, version 2.16.0 (2026).
> Zenodo. https://doi.org/10.5281/zenodo.23593488

and the program paper (Y.-R. Shi, J. Yang, submitted to Computer Physics Communications).

Metadata for citation managers is in [CITATION.cff](CITATION.cff).

## License

GNU General Public License v3.0 — see [LICENSE](LICENSE).
