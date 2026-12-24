# 04 Excited-state rates and TADF

> **Before you start**: tutorial 01. **Other programs**: none for steps 2–4 with `examples/tvcf_demo` (🟢). Real molecules need Gaussian fchk files (🔴);
> SOC and NAC come from ORCA (🟡) or Gaussian (🔴).
> **Used later**: `tadf.json` → `outcouple --tadf` and `rolloff --tadf` in tutorial 10. Tutorial 07 has the complete workflow of a real MR-TADF emitter (SOC table,
> HT, spin-vibronic coupling, accurate ΔE_ST, T2/T3). Use folders with English names and no spaces.

The thermal vibration correlation function (TVCF) method computes the decay rates of excited states in the harmonic approximation, including frequency changes and
Duschinsky rotation:

| Process | Coupling | Option |
|---|---|---|
| Radiative decay k_r and emission spectrum | transition dipole (or oscillator strength), optional Herzberg–Teller derivatives | `--mu` / `--fosc`, `--ht-dipole` |
| Internal conversion k_IC | S1–S0 non-adiabatic coupling vector | `--nac` |
| Intersystem crossing k_ISC / reverse k_RISC | spin–orbit coupling, optional derivatives | `--soc`, `--ht-soc` |

## 1. Gaussian calculations

Optimize every state, compute its frequencies and keep the fchk:

```
# S0:  #p B3LYP/6-31G(d) opt freq
# S1:  #p B3LYP/6-31G(d) TD(nstates=5,root=1) opt freq
# T1:  #p B3LYP/6-31G(d) opt freq   (multiplicity 3, or TD(triplets,root=1))
formchk S0.chk S0.fchk
```

Take the oscillator strength from the TD output at the S1 geometry. ORCA gives the S1–T1 spin–orbit coupling (`%tddft dosoc true end`). The non-adiabatic
coupling comes from ORCA (`%tddft nacme true end`) or from `TD(NAC)` in Gaussian 16, one line x y z per atom in bohr⁻¹. The total energies in the fchk files give
the adiabatic gaps, or set them with `--de`.

`tvcf_demo` holds frequency fchk files of S0, S1 and T1 and one S1–S0 non-adiabatic coupling file (a **model force field** of benzene with random numbers, not quantum
chemistry). It covers all commands of steps 2, 3 and 4.

## 2. One process: radiative decay and internal conversion S1 → S0

```
..\..\Tools\MobilisCLI.bat tvcf --initial tvcf_demo/s1.fchk --final tvcf_demo/s0.fchk --fosc 0.05 --nac tvcf_demo/nac.txt --temps 77,300 --out bz
```

The output gives k_r, emission maximum and k_IC at each temperature and writes `bz_rates.csv` and `bz_spectrum.csv`.

## 3. One process: intersystem crossing

```
..\..\Tools\MobilisCLI.bat tvcf --initial tvcf_demo/s1.fchk --final tvcf_demo/t1.fchk --soc 0.8 --temps 300
..\..\Tools\MobilisCLI.bat tvcf --initial tvcf_demo/t1.fchk --final tvcf_demo/s1.fchk --soc 0.8 --triplet-initial --temps 300
```

The second command is the reverse process T1 → S1 (negative gap, averaged over the three sublevels).

## 4. Complete S1 / T1 kinetics

```
..\..\Tools\MobilisCLI.bat tadf --s0 tvcf_demo/s0.fchk --s1 tvcf_demo/s1.fchk --t1 tvcf_demo/t1.fchk --fosc 0.02 --soc 0.8 --soc-t1s0 0.3 --temps 300 --out tadf.json
```

This computes k_r, k_IC, k_ISC, k_RISC and the non-radiative decay of T1, solves the S1/T1 rate equations and gives prompt and delayed lifetimes and the quantum yield.

## 5. Notes

- Large-amplitude modes below about 50 cm⁻¹ are not harmonic. Raise them with `--floor-cm 50`.
- `--damping-fs` sets the broadening (default 500 fs, σ ≈ 2 meV). Large molecules are insensitive to it; internal conversion in small molecules may depend on it.
- `tests/test_v52.py` compares FC, HT and promoting-mode results with exact sums over states and checks detailed balance.

## Checkpoints

The calculation is deterministic, so the demonstration files should give these numbers. They have no physical meaning.

| Command | Result |
|---|---|
| Step 2 `tvcf` S1 → S0 | 30 modes, adiabatic ΔE = 3.0000 eV; 77 K: k_r = 1.668e+07 s⁻¹, maximum 434 nm, k_IC = 4.202e+03 s⁻¹; 300 K: 1.660e+07 s⁻¹, 435 nm, 1.725e+03 s⁻¹ |
| Step 3 ISC (S1 → T1) | ΔE = 0.1500 eV, 300 K: k_ISC = 4.429e+06 s⁻¹ |
| Step 3 RISC (T1 → S1) | ΔE = −0.1500 eV, 300 K: 7.828e+04 s⁻¹ (still labelled k_ISC; the direction is T1 → S1) |
| Step 4 `tadf` | ΔE_ST = 150 meV; k_r = 6.64e+06, k_ISC = 4.43e+06, k_RISC = 7.83e+04 s⁻¹; prompt 90.1 ns, delayed 21.4 μs, PLQY = 1.000 (0.600 prompt, 0.400 delayed) |

Self-check: k_r is proportional to the oscillator strength, so step 4 (`--fosc 0.02`) gives 0.4 times the k_r of step 2 (`--fosc 0.05`). k_ISC and k_RISC go with the square of the
SOC: doubling `--soc` multiplies both by 4. Real MR-TADF emitters have k_r of about 10⁷–10⁸ s⁻¹ and k_RISC of about 10³–10⁶ s⁻¹. If you are orders of magnitude away, check
ΔE_ST first (tutorial 07, step 5).
