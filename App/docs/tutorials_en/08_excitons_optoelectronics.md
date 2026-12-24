# 08 Excitons in crystals, transport and photophysics in one run

> **Before you start**: tutorials 02 (transport regime), 03 (origin of λ) and 04 / 07 (excited-state rates). `--soc-file` and `--energies` of step 2 come from tutorial 07, steps 2 and 5. The fchk files of S0, S1, T1, cation and anion can
> come from the job batch of tutorial 09, step 4. **Other programs**: Gaussian 🔴, ORCA 🟡 for the SOC table.

## 1. Aggregate spectra: Davydov splitting, H/J character, concentration

```
..\..\Tools\MobilisCLI.bat aggregate --cif crystal.cif --s0 S0.fchk --s1 S1.fchk --conc 1,0.3,0.1,0.02 --out agg.json
```

* Transition charges come from the built-in INDO/S–CIS by default. ESP charges of the Gaussian transition density are more accurate (`exciton --write-gjf` writes the input, `--charges` reads the result). `--mu` scales them to a TD-DFT or measured
  transition dipole.
* Effective vibration and line width come from the S0/S1 fchk files. Modes above 800 cm⁻¹ form the vibronic progression, low modes the Gaussian width.
* Output: Davydov splitting; maxima and FWHM of absorption and emission at every concentration; the 0–0/0–1 emission ratio against the single molecule (larger: J type, smaller: H type); the coherence number (0–0 emission of an exciton in units of one
  molecule).
* `--conc` dilutes the emitter at random on the crystal lattice. The spectrum approaches that of a single molecule as the concentration falls. In this model the guests occupy sites of the original crystal without clustering and the host is a dark
  vacancy, so distances and relative orientations are those of the crystal. Real host–guest films are amorphous and guests may cluster or orient differently. Use the result for trends with concentration only, and exciton couplings on an MD film
  (`film-setup`, tutorials 10 and 11) for numbers.
* `--sigma-static 30` adds energetic disorder, `--md-ps 5` coupling fluctuations from rigid-body MD.
* The model is the one-particle approximation of the Holstein Hamiltonian (Spano). It agrees within 1% with the absorption ratios of H/J chains from the Clark–Spano formula.

## 2. Transport and photophysics of a crystal

```
..\..\Tools\MobilisCLI.bat optoel --cif crystal.cif --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --cation cation.fchk --anion anion.fchk --fosc 0.6 --soc-file soc_S1geom.csv --energies energies.json --out optoel.json
```

One table gives J_max, 2|J|/λ, Marcus mobility and transport regime of holes and electrons; λ_h and λ_e from the frequency fchk files; k_r, k_IC, k_ISC, k_RISC, delayed lifetime and PLQY; maximum and FWHM of the single molecule; Davydov splitting, FWHM of the
crystal emission and coherence number. EHT couplings are about half of the DFT values; correct them with `--j-scale` from a DFT calibration. Outside the hopping regime compute dynamic disorder and the TLT mobility with `ceds`.

A project file runs all steps at once:

```
..\..\Tools\MobilisCLI.bat project new MRTADF.mobilis.json --template optoelectronic --set cif=crystal.cif
..\..\Tools\MobilisCLI.bat project check MRTADF.mobilis.json
```

`project check` tests parameters and files only. Replace `check` by `run` when it passes.

## Checkpoints

| Check | Normal |
|---|---|
| Concentration series of `aggregate` | at `--conc` 0.02 maximum and FWHM are close to the single molecule (`spectrum`, tutorial 07, step 3) |
| 0–0/0–1 emission ratio | above the single molecule for J type, below for H type; consistent with the sign of the Davydov splitting and the arrangement of the transition dipoles |
| Regime in `optoel` | the same as `diagnose` gives (tutorial 02); EHT couplings times `--j-scale` (about 2–3, see [Benchmarks](benchmarks.md), section 2) agree with DFT values of the main dimers |
| Photophysics in `optoel` | the same k_r, k_ISC and k_RISC as `tadf` with the same inputs (tutorial 07, step 7) |
| `project check` | passes; if not, add the missing fchk files or tables it names |
