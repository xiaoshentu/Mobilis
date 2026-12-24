# 07 Photophysics of MR-TADF emitters (Gaussian and ORCA, Windows)

> **Before you start**: tutorial 04 (inputs and outputs of TVCF). **Other programs**: Gaussian 🔴; ORCA 🟡 (spin–orbit coupling, step 5, step 6b).
> **Used later**: `tadf.json` → `outcouple --tadf` and `rolloff` in tutorial 10; `energies.json`, `soc_S1geom.csv` → `optoel` in tutorial 08.
> Written for Windows (`run_ht.bat` and so on). Use folders with English names and no spaces.

Starting from quantum chemistry outputs, this tutorial gives the emission spectrum and its FWHM, k_r, k_IC, k_ISC and k_RISC (with T2/T3 and Herzberg–Teller terms), and a k_RISC
extracted in the same way as in experiments, which can be compared directly with published values.

## 1. First batch of Gaussian jobs

Optimization + frequencies of S0, S1 and T1 of every molecule, for example B3LYP-D3(BJ)/6-31G(d), then `formchk`. The TD frequency job of S1 also computes the S0–S1 non-adiabatic
coupling (NAC); k_IC is read from this output.

At the S1 geometry run one vertical TD calculation with singlets and triplets:

```
%oldchk=S1.chk
%chk=S1geom_soc.chk
%rwf=S1geom_soc.rwf
#p td(50-50,nstates=10) b3lyp/6-31g(d) em=gd3bj 6d 10f gfinput geom=check guess=read
```

## 2. Spin–orbit coupling

Run a TDA calculation with `dosoc true` in ORCA at the S1 geometry (the settings that `..\..\Tools\MobilisCLI.bat ht-gen --program orca` writes can serve as a model), then write the table for `tadf`:

```
..\..\Tools\MobilisCLI.bat orca-soc S1geom_soc.out --out soc_S1geom.csv
```

An adiabatic energy of T2 or T3 can be taken as E(T1, adiabatic) + [E(Tn) − E(T1)], the vertical difference at the T1 geometry.

## 3. Spectra and FWHM

```
..\..\Tools\MobilisCLI.bat spectrum --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --exp-fl PL.txt --temps 300 --out em
```

The output gives maxima and FWHM (nm, meV) of absorption, fluorescence and phosphorescence, the Stokes shift, and against a measured PL spectrum the differences in maximum and FWHM and
the overlap of the shapes, with the plot `em_300K.png`. Add inhomogeneous broadening of a solution or film with `--broaden 30` (FWHM in meV). `--shift` moves the calculated spectrum to the
measured maximum before the shapes are compared.

## 4. Herzberg–Teller derivatives (optional, they often decide ISC)

```
..\..\Tools\MobilisCLI.bat ht-gen --fchk S1.fchk --kind soc --top 40 --out ht_soc
```

`ht_soc` holds the inputs of the reference structure and of 40 modes displaced by ±δ, and `run_ht.bat`. Set the program folder at the top of the batch file and run it. When all jobs have
finished:

```
..\..\Tools\MobilisCLI.bat ht-read ht_soc --pair S1,T1
```

This writes `ht_soc/ht_soc.csv` and lists the most important promoting modes. Derivatives of the transition dipole work in the same way (`--kind dipole`); they usually matter only for weak
emission.

## 5. Accurate energies (ΔE_ST)

TD-DFT often gives ΔE_ST of MR-TADF emitters 0.1–0.5 eV too large, and k_RISC depends on it exponentially. At the S0 (or S1) geometry run one Gaussian TD (50-50) and one ORCA
STEOM-DLPNO-CCSD calculation:

```
..\..\Tools\MobilisCLI.bat hl-gen --geom S0.fchk --out S0_steom.inp
..\..\Tools\MobilisCLI.bat hl-energies --dft-vert S0_td.out --hl-vert S0_steom.out --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --out energies.json
```

`energies.json` holds the corrected adiabatic energies of S1, T1, T2 and T3 for `--energies` in step 7. Results of another method can be given to `--hl-vert` as a table with lines such as
`S1 2.84` and `T1 2.70`.

## 6. Spin-vibronic coupling through T2

The SOC jobs of step 4 also give the T1 and T2 energies at the displaced structures. `ht-read` derives the linear vibronic coupling λ_k between T1 and T2 from them and writes
`ht_soc/ht_sv.csv` (second-order coupling V(S1,T2) λ_k / ΔE). `tadf --ht-sv ht_soc/ht_sv.csv` adds it to the S1–T1 coupling. From energies alone its sign against the direct coupling is unknown, so the
program averages over random signs and gives a range.

**Fixing the sign**: add `--overlap` when writing the jobs (Gaussian writes extra fchk files; with `--program orca` the script writes TDA + DOSOC inputs and converts the orbitals to Molden files)
and when reading them:

```
..\..\Tools\MobilisCLI.bat ht-gen --fchk S1.fchk --kind soc --top 40 --program orca --overlap --out ht_soc
..\..\Tools\MobilisCLI.bat ht-read ht_soc --pair S1,T1 --overlap
```

The program computes determinant overlaps of the T1 and T2 wave functions at each displaced structure with those at the reference and obtains λ_k with its sign. If ORCA gives the complex SOC
components, the second-order coupling is also split into a part parallel to ⟨S1|H_SO|T1⟩ (interferes with the direct coupling) and a perpendicular part (only adds). The first line of `ht_sv.csv` then
says `signs=fixed`, and `tadf` gives definite k_ISC and k_RISC instead of a range. If only the magnitudes of the SOC are known (`coherence=unknown`), the relative signs between the modes are fixed and
one overall sign remains; the program gives both cases.

## 6b. Double-hybrid energies from ORCA, inverted gaps and matching states between geometries

- `orca-read output.out --out energies.json` checks an ORCA output (TDA states, energies after the (D) correction, ground-state energy, SOC, imaginary modes and zero-point energy of a .hess) and
  writes the vertical excitation energies.
- `dh-energies --at-s0 S0_sp.out --at-s1 S1_sp.out --at-t1 T1_sp.out --out energies.json` combines adiabatic energies by definition B: E_X = min over the S1/T1 geometries of
  [E0(g) − E0(S0)] + ω_X(g), and lists the values at all three geometries. `--zpe-s0/--zpe-s1/--zpe-t1` (fchk or .hess) add E00. `tadf` uses the electronic adiabatic energies because the rates already
  contain the zero-point energy.
- `orca-soc output.out` turns a DOSOC result into the table of `--soc-file` (root of the summed squares; complex components are kept).
- `state-match --a-wfn S0.molden --a-states S0.out --b-wfn T1.molden --b-states T1.out` pairs excited states at different geometries by wave-function overlap (or transition density or NTO) and detects changes
  of order. Give the result to `orca-soc --map` to relabel a SOC table.
- For ΔE_ST < 0 (inverted gap) `tadf` takes RISC from the correlation function (downhill) and ISC from detailed balance (uphill), and sorts the triplets by energy. It also prints a diagnosis of delayed
  fluorescence with an inverted gap: equilibrium constant, emission yields under optical and electrical excitation, triplet harvesting, S1/T1 pre-equilibrium and Marcus activation energy. `--balance on` uses
  detailed balance for the uphill direction with a normal gap as well.

## 7. Rates and kinetics

```
..\..\Tools\MobilisCLI.bat tadf --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --fosc 0.64 --soc-file soc_S1geom.csv --nac S1.out --energies energies.json --ht-soc ht_soc/ht_soc.csv --ht-sv ht_soc/ht_sv.csv --unc-gap 0.05 --unc-soc 0.3 --unc-ktt 1e10,1e12 --temps 300 --out tadf.json
```

Output:

* rates of all channels: k_r, k_IC, k_ISC of S1→Tn, k_RISC of Tn→S1 (FC and HT results);
* kinetics of all states: prompt and delayed lifetimes, quantum yield, share of every triplet in the RISC flux, k_RISC of the triplet pre-equilibrium;
* k_r, k_ISC and k_RISC extracted with the two-state model of τ and Φ used in experiments. Published k_RISC values are defined in this way, so compare this line.

Internal conversion between triplets (`--k-tt`) is 10¹¹ s⁻¹ by default. The conclusion is robust when the result does not depend on it. The `--unc-*` options propagate the uncertainty of ΔE_ST, SOC, Tn − T1 and k_TT to
the median and the 68% / 95% intervals of k_RISC, the delayed lifetime and the PLQY.

## 8. Check the low modes

```
..\..\Tools\MobilisCLI.bat modes --initial S1.fchk --final S0.fchk --nac S1.out
```

This lists large-amplitude low modes (torsions of outer phenyl or mesityl groups), k_IC after removing each of them, and λ in internal coordinates. If k_IC comes mainly from such modes, compare with `tadf --curvilinear`
(displacements in internal coordinates) or `--freeze-below 100` (hindered in the solid). The most reliable way is the crystal calculation of step 9.

## 9. Crystal environment

```
..\..\Tools\MobilisCLI.bat oniom-gen --cif crystal.cif --charges S0_resp.chg --out oniom
```

Optimize and compute frequencies for the S0/S1/T1 inputs in `oniom`, then add `--qm-atoms N` to `tadf` / `spectrum` (N is the number of QM atoms printed). Aggregation and doping are treated in tutorial 08.

## 10. Cost

The time of a TVCF run grows with the number of modes: about 10 s for 150, 30 s for 300 and 2 min for 480 modes (2 cores) per correlation function, with about 0.5 GB of memory. `tadf` with T2, T3 and HT needs 6–8 correlation
functions.

## Checkpoints

There are no demonstration files. Judge your results with this table:

| Check | Normal | If not, look at |
|---|---|---|
| Spectrum (step 3) | maximum within about 0.2 eV of the measured PL; FWHM close to experiment after `--broaden` | maximum: S1 energy of the functional; FWHM too large: low modes (step 8) |
| k_r (step 7) | within a factor of 2–3 of the k_r extracted from measured τ and Φ | oscillator strength (`--fosc` at the S1 geometry) |
| FC and HT results of k_RISC (step 7) | HT ≥ FC; a large difference means that HT is the main channel | whether all HT jobs of step 4 finished |
| Dependence on `--k-tt` | share of T2 does not change (robust) | if it changes, k_RISC depends on relaxation between triplets; report a range |
| Intervals of `--unc-*` | measured k_RISC inside the 95% interval | ΔE_ST (step 5); an error of 0.05 eV is about a factor of 7 in the rate |
| `modes` (step 8) | k_IC changes little when one low mode is removed | k_IC set by one or two torsions: `--freeze-below 100` or step 9 |

For several molecules, the rank correlation is more telling than the absolute error (`series` in tutorial 09, step 4).

## Papers on a series: several functionals and reproducible figures

For several molecules of a series and two or more double-hybrid functionals. Every step writes a `_run.json` with command, parameters and checksums of the inputs.

1. **Check before submitting**　`dh-check folder_with_ORCA_inputs --scratch scratch_drive --ref-output a_finished_output`. Correct everything marked as an error.
2. **Sort the ORCA outputs**　Single points at the S0, S1 and T1 geometries for every molecule and functional, named `molecule_S0geom_method.out` and so on, SOC outputs `molecule_S1geom_soc.out`, all in one folder.
3. **Make the table**　`dh-energies --methods folder --out cmp.json` writes `cmp_table.csv`. Add the measured values `dest_exp` (eV), `k_exp` (s⁻¹) and `series`.
4. **Compare**　`dh-energies --methods cmp_table.csv --figure --out cmp.json` gives the plot of calculated against measured ΔE_ST `cmp_gap.png`, the level diagram `cmp_levels.png` (first method solid, second dashed) and the error table in
   `cmp.md`. Read the section on the reliability of inverted gaps first: if a molecule is inverted with some functionals only, do not claim an inverted gap.
5. **Origin of the inversion**　`dh-decomp cmp_table.csv --geometry S1 --out dd` shows which term makes the difference between S1 and T1.
6. **Ranking**　`risc-rank --methods cmp.json --series A --shift 0 0.3 0.05 --noise 0.02 --figure --exclude molecule=reason --out rank`. A reasonable `--noise` is the standard deviation of the difference between two functionals in step 4. With only 3 molecules,
   pure chance gives ρ = 1 with probability 1/6, so state the number of molecules in the text.
7. **Two triplet minima**　`triplet-minima --mol name UKS_opt TD_opt SP_at_UKS SP_at_TD`. The total energies of the two optimizations belong to different methods and cannot be subtracted.
8. **Other figures**　`spin-frag anion=file cation=file`; `carrier-fig table.csv --template` writes an empty table, fill it in and run again without `--template`; `eqe-series *_outcouple.json --waterfall`; `state-track optimization.out --color-overlap`.

| Symptom | What to do |
|---|---|
| A state is marked as uncertain | H→L character is spread over two triplets or its weight is below 30%. Report both sets of energies and check with wave-function overlaps (`--wfn-s1`, `--wfn-t1`, one molecule at a time) |
| ρ of the ΔE_ST ranking does not change in the shift scan | This must be so and proves nothing about robustness. Look at ρ of k_RISC and at the column with random errors |
| Low overlap when the SOC table is assigned | The triplets of the functional used for the SOC differ from those of the double hybrid. Take the share of this channel as a rough guide only |
