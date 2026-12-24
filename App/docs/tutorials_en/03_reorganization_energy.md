# 03 Reorganization energy and quantum tunnelling

> **Before you start**: tutorial 01. **Other programs**: Gaussian (🔴); writing the inputs in step 1 is 🟢.
> **Used later**: λ_h, λ_e (`reorg.json`) → `--lam` in tutorials 02 and 09; mode tables `*_modes.csv` → step 3 here and `kmc --rate fgr` in tutorial 02.
> Use folders with English names and no spaces.

## 1. Four-point reorganization energy

```
..\..\Tools\MobilisCLI.bat reorg-gen benzene.xyz -o reorg --carrier both --method B3LYP --basis 6-31G(d)
```

This writes to `reorg` the optimization + frequency inputs of the neutral molecule and the ions and four single points. Run them in Gaussian (on this
computer: `..\..\Tools\MobilisCLI.bat run reorg`), then:

```
..\..\Tools\MobilisCLI.bat reorg-analyze reorg --json reorg.json
```

The result is λ = λ₁ + λ₂ for holes and electrons.

## 2. Normal-mode decomposition

It needs the frequency fchk of both states (`formchk benzene_neutral.chk`):

```
..\..\Tools\MobilisCLI.bat reorg-decomp reorg/benzene_neutral.fchk reorg/benzene_cation.fchk --csv benzene_hole
```

`benzene_hole_neutral_modes.csv` and `benzene_hole_ion_modes.csv` list frequency, Huang–Rhys factor S and share of λ of every mode. The output also splits λ
over internal coordinates (bonds, angles, dihedrals) and atoms.

## 3. Quantum tunnelling

The Marcus rate treats all vibrations classically, but the C=C stretching modes (about 1600 cm⁻¹) are quantum at room temperature. The Fermi golden rule
rate uses the Huang–Rhys factors of all modes:

```
..\..\Tools\MobilisCLI.bat tunneling --modes benzene_hole_neutral_modes.csv benzene_hole_ion_modes.csv --temps 100,200,300
```

The output gives k_FGR/k_Marcus at the same λ and the ratio to Marcus–Levich–Jortner at each temperature. Add `--cif crystal.cif` for the mobility
tensor and `--kmc` for a KMC with the same rates. In the command `kmc` the option is `--rate fgr --modes …`.

## 4. Isotope effect

The Marcus rate depends on λ only, and in the harmonic approximation λ does not depend on the masses, so Marcus theory has no isotope effect. The tunnelling
rate falls when the modes that carry λ become softer (negative isotope effect). `isotope` reads the two fchk files of `reorg-decomp`, changes the masses
and diagonalizes the Hessian again (displacements and force constants stay the same):

```
..\..\Tools\MobilisCLI.bat isotope reorg/benzene_neutral.fchk reorg/benzene_cation.fchk --sub D 13C D@1,2 --temps 100,200,300 --out iso.csv
```

`--sub` accepts `D` (all H), `13C`, `D@aromatic` / `D@alkyl` (only H on aromatic or alkyl carbon), `D@7-12` (atom numbers) and several of them. The output
gives k(substituted)/k(natural) and μ(natural)/μ(substituted) at each temperature and the share of every mode. Do not divide the "C–H modes" by √2 by hand:
λ is carried mainly by ring modes that contain some H motion, and the modes mix anew when the masses change.

## Checkpoints

This tutorial has no demonstration files because it needs Gaussian results. Check your own results with this table:

| Check | Normal |
|---|---|
| λ₁ and λ₂ of `reorg-analyze` | Similar (usually within 10% for rigid π systems). A large difference means that one optimization reached another minimum or that an ion has imaginary modes |
| Reference values | `examples/test_run/benchmark/2 reorganization energies/` holds B3LYP/6-31G(d) results of the same workflow: anthracene λ_h = 0.137 eV (0.068 + 0.070), λ_e = 0.198 eV; naphthalene 0.185 and 0.259 eV; perylene 0.145 and 0.173 eV. The anthracene inputs that `test_run` step 3 writes should reproduce them |
| Sum of the mode λ in `reorg-decomp` | Close to the four-point λ. The difference measures anharmonicity (soft torsions). With imaginary modes the decomposition is unreliable |
| k_FGR/k_Marcus of `tunneling` | Above 1, and larger at lower temperature |
| `isotope` | λ is the same for all substitutions; k(substituted)/k(natural) ≤ 1. Deuteration changes rigid acenes by a few percent at most; the effect is clear only when the substituted positions carry λ |

The ions of benzene have a Jahn–Teller distortion. Benzene is used here only because it is small. To practise the four-point method, take a molecule without
degenerate frontier orbitals such as anthracene.
