# 10 Dipole orientation Θ, outcoupling and EQE

> **Before you start**: step 1 needs nothing (🟢). Step 2 needs the `tadf.json` of `tadf --out`: from tutorial 07, step 7, for real molecules, or from tutorial 04, step 4, for practice (without `--tadf` only η_out is computed and the exciton yield is `--plqy`). Step 3 needs the Gaussian TD
> log of the S1 optimization (🔴); a deposited film needs a force-field itp and GROMACS (🟡). Inputs of `tadf` in step 5 as in tutorial 07. Use folders with English names and no spaces.

The external quantum efficiency of an OLED is EQE = γ · η_exc · η_out. The charge balance γ is usually close to 1. η_exc is the number of photons per exciton; it follows from the TADF kinetics and includes the radiative efficiency q_eff. η_out depends mainly on the orientation Θ of the emitting
dipoles: about 20% for isotropic and about 34% for fully horizontal dipoles. This tutorial computes these factors and compares the product with a published EQE_max.

## 1 Outcoupling: η_out and Θ

Write the stack from the substrate side, thicknesses in nm, with one layer called EML. The last layer (metal cathode) is treated as infinitely thick:

```
..\..\Tools\MobilisCLI.bat outcouple --stack "glass / ITO 100 / HATCN 5 / NPB 30 / EBL 10 / EML 20 / HBL 10 / DPPyA 30 / LiF 0.5 / Al" --lam 455 --theta 0.92 --plqy 0.96 --scan-theta --plot oc.png --out oc.json
```

The output gives the Purcell factor F, the shares of the energy that go to air, substrate modes, waveguide modes with absorption, and surface plasmons, η_out, EQE, and η_out for Θ = 0.6–1.0. `--spectrum` takes a measured or calculated PL spectrum and averages over it. The emission zone is the mean of 20%, 50% and 80% of
the EML by default (`--z`).

Built-in approximate refractive indices cover glass, ITO, Al, Ag, LiF, Liq, HATCN and organic layers with n ≈ 1.75–1.8. Replace them by ellipsometry data with `--nk ITO=ito_nk.csv NPB=npb_nk.csv` (columns λ in nm, n, k).

## 2 Exciton use: η_exc

```
..\..\Tools\MobilisCLI.bat outcouple --stack device.txt --spectrum PL.csv --theta 0.92 --tadf tadf_2B.json --exp-eqe 24.2
```

`--tadf` reads k_r, k_IC, k_ISC, k_RISC and k_nr(T1) from `tadf --out` and computes the photon yield for 25% singlets and 75% triplets. `--singlet-fraction 0.2,0.25,0.3` changes or scans the share of singlets. With `--singlet-fraction` but without `--tadf` the emitter is an ordinary fluorophore. `eqe-series --singlet-fraction` repeats a whole
series. k_r is multiplied by the Purcell factor because the cavity changes the radiative rate.

## 3 Predicting Θ

The log of the S1 optimization holds the transition dipole and its geometry:

```
..\..\Tools\MobilisCLI.bat theta --log MOL_02_S1_optfreq.out --cif MOL.cif
..\..\Tools\MobilisCLI.bat theta --log MOL_02_S1_optfreq.out --film film/final_frames.gro --resname MOL --out theta.json
```

The first command gives Θ for low-index planes parallel to the substrate and applies only to crystalline or textured films. The second is for deposited films, which come from two steps:

```
..\..\Tools\MobilisCLI.bat film-setup --guest-itp MOL.itp --guest-geom MOL_01_S0_optfreq.fchk --host-itp HOST.itp --host-geom HOST.fchk --wt 3 --n 400 --outdir film
..\..\Tools\MobilisCLI.bat film-run film
```

## 3.1 Calibrating Θ (required)

> **Do not use absolute Θ values from deposition MD directly.** All-atom MD deposits about 10⁹ times faster than experiments. The surface has no time to relax and the calculated molecules lie too flat (Scherer et al., Adv. Energy Mater. 14, 2403124 (2024)). Calibrate with molecules of the same series
> that have a measured Θ. **Without such molecules, calculated Θ values only rank molecules of one series** and must not go into `outcouple` as absolute values.

**Form of the calibration.** Θ is converted to the orientational order parameter S of the transition dipole (the same as `theta --S`):

  S = 1 − 3Θ/2，Θ = (2 − 2S)/3

Isotropic: Θ = 2/3, S = 0. Fully horizontal: Θ = 1, S = −1/2. MD exaggerates the anisotropy, so S is scaled by one factor k:

  S_exp ≈ k · S_calc，k = Σ S_exp S_calc / Σ S_calc² (least squares through the origin over the reference molecules)

  Θ_cal = (2 − 2k · S_calc)/3 = 2/3 + k (Θ_calc − 2/3)

The deviation from isotropy is thus reduced by k (k < 1 when MD lies too flat). One reference molecule is enough to fix k, and isotropic molecules stay isotropic. With 4 or more references that span a range of Θ_calc, a line S_exp = a + b S_calc can be fitted for comparison.

**Steps:**

1. Choose references with the same type of backbone, the same host and doping, and Θ measured in the same way (angle-resolved PL). Use at least 3 that cover the range expected for your molecules. The example below uses the invented references REF1–REF6 (78, 82, 85, 88, 91, 94%) and the invented emitters EMT1–3; neither the names nor the numbers belong to real molecules.
2. Run `film-run` for references and new molecules (for example EMT1–3) with **exactly the same** `film-setup` options (`--host-itp`, `--wt`, `--n`, `--box`, `--T-sub`, `--cycle-ps`, `--final-ps`), then `theta --film … --resname … --out MOL_theta.json` for each.
3. `theta-calib` gives k, the leave-one-out error and the calibrated Θ (measured values as fractions or percent):

```
..\..\Tools\MobilisCLI.bat theta-calib --ref REF1_theta.json=78 REF2_theta.json=82 REF3_theta.json=85 REF4_theta.json=88 REF5_theta.json=91 REF6_theta.json=94 --predict EMT1_theta.json EMT2_theta.json EMT3_theta.json --out theta_calib.json --write-dir theta_cal
```

   It prints k, the leave-one-out error (rms, mean and largest |ΔΘ|), Spearman ρ and Θ_calc → Θ_cal of every molecule. It warns when there are too few references, when the calculated values are saturated, or when the leave-one-out error is not small against the spread of the measured values. For many molecules
   use a table (`--table theta_calib.csv`, columns name, theta_calc, theta_exp; leave theta_exp empty for new molecules). With 4 or more references, compare `--model linear` (or `auto`).

4. Decide whether absolute values are justified. If the mean leave-one-out |ΔΘ| is clearly smaller than the spread of the measured Θ, the calibrated Θ is a prediction and the leave-one-out error its uncertainty. Otherwise, or if all Θ_calc are nearly equal and close to 100%, report the ranking only.
5. Use `outcouple --theta-json theta_cal/EMT1_theta_cal.json` (the calibrated value, not the JSON of `theta --out`) and add `--scan-theta` to show how much η_out depends on Θ. State the references, k and the leave-one-out error in a paper; all are in `theta_calib.json`.

Longer deposition cycles (`--cycle-ps`) and a warmer substrate (`--T-sub`) reduce the bias itself, but calibration is still needed.

## 4 Comparison with a measured EQE

Compute η_out(Θ), η_exc and EQE of every device and compare with EQE_max. EQE_max / (η_out · PLQY) is the implied γ·χ. A value clearly below 1 points to exciton quenching (TTA / STA), charge imbalance or wrong optical parameters. Follow section 6.

## 5 Ablation, roll-off and summary

Which part of the physics sets the rate, and how well does it agree with experiment?

```
..\..\Tools\MobilisCLI.bat tadf --s0 s0.fchk --s1 s1.fchk --t1 t1.fchk --soc-file soc.csv --e-t2 2.75 --ablate --exp k_RISC=1.0e5,k_r_S1=1.5e8 --out tadf_MOL.json
```

Starting from the full model, the program switches off Duschinsky mixing, HT, spin-vibronic coupling, T2/T3 and the accurate energies one after the other. It lists the rates, k_RISC relative to the full model and the logarithmic deviation from the measured values.

Efficiency roll-off (k_TT and k_ST are parameters; k_TT is fitted when measured points are given):

```
..\..\Tools\MobilisCLI.bat rolloff --tadf tadf_MOL.json --d 20 --exp 0.01:30.4,10:24.5 --plot rolloff.png
```

The steady-state triplet lifetime τ_T is a property of the molecule: faster RISC, shorter τ_T, less roll-off. The model has no charge imbalance and no polaron quenching, so use it for trends within a series.

Run `outcouple --name MOL --exp-eqe 30.4 --out MOL_oc.json` once for every device, then:

```
..\..\Tools\MobilisCLI.bat eqe-series A_oc.json B_oc.json C_oc.json --out eqe_series
..\..\Tools\MobilisCLI.bat shape A_02_S1_optfreq.out B_02_S1_optfreq.out --out shape.csv
```

`eqe-series` lists Θ, η_out, η_exc, calculated and measured EQE and the implied γ·χ. `shape` gives aspect ratio, planarity and Θ of a molecule lying flat, to relate Θ and FWHM to molecular shape.

## 6 Troubleshooting

When the implied γ·χ = EQE_max / (η_out · PLQY) differs from 1, check optics, then excitons, then charges. The first two can be checked with data; the last can only be inferred after the others are ruled out.

| Output | Possible cause | Next step |
|---|---|---|
| γ·χ < 0.8 | ① Optics: thicknesses, indices, emission zone or Θ are wrong | Compare the stack with the paper; use `--nk` with ellipsometry data and `--spectrum` with the measured PL; look at η_out in `--scan-theta` and use the calibrated Θ of section 3.1 |
| (continued) | ② η_exc too high: calculated PLQY or k_RISC differs from experiment | Repeat with the measured film PLQY (`--plqy`) instead of `--tadf`; if they differ much, go back to the checkpoints of tutorial 07 |
| (continued) | ③ Charge imbalance or quenching (TTA, STA, polarons) | Conclude this only after ① and ②; fit k_TT with `rolloff`, check injection barriers and emitter traps with `device-diagram`; an EQE_max at very low luminance often means charge imbalance |
| γ·χ > 1 (unphysical) | η_out too low: Θ too small or wrong distance to the cathode; or the measured device had light extraction | Check thicknesses and Θ, the measuring conditions, and the PLQY used |
| η_out much below similar devices (< 20% at Θ > 0.85) | EML too close to the cathode, large plasmon loss | Look at the plasmon share; check the ETL thickness and `--z` |
| F ≫ 1 and η_exc changes clearly | The cavity changes k_r, which competes with k_RISC and k_nr | Real physics; compare with F = 1 (`--plqy`) |
| Calculated Θ close to 100% for all molecules | Saturation because deposition is too fast | Increase `--cycle-ps` and `--T-sub`; use Θ for ranking only |
| `theta --cif` and `--film` differ much | Θ of crystal planes holds only for crystalline or textured films | Use `--film` for amorphous films |
| Unreasonable k_TT in `rolloff` | Model without charge imbalance and polaron quenching | Compare trends and τ_T; do not report k_TT |
| Good rank correlation in `eqe-series`, absolute values too high | The same electrical loss (γ·χ < 1) in all devices | Acceptable; report the mean γ·χ and ρ |

## Checkpoints

Device of step 1 (`--lam 455 --theta 0.92 --plqy 0.96`):

| Output | Value |
|---|---|
| Purcell factor F | 1.376 |
| Energy | air 28.8%, substrate modes 33.4%, waveguide and absorption 23.7%, plasmons / evanescent 14.0% |
| η_out, EQE (γ = 1) | 28.8%, 28.0% (q_eff = 97.1%) |
| `--scan-theta` | η_out = 19.9% at Θ = 0.67 and 31.9% at Θ = 1.00 |

Step 2 with the demonstration `tadf.json` of tutorial 04 (`--tadf tadf.json --exp-eqe 24.2`, otherwise as step 1): η_exc = 100%, EQE (γ = 1) = 28.8%, implied γ·χ = 24.2 / 28.8 ≈ 0.84.
