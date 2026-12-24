# 05 Band mobility from deformation potentials

> **Before you start**: tutorial 01; compare the result with the TLT values of tutorial 02. **Other programs**: steps 1 and 3 are 🟢 (demonstration table
> `examples/dp_demo`); step 2 needs a periodic DFT program.

Deformation-potential theory (Bardeen–Shockley) gives the band mobility limited by acoustic phonons. It needs the total energy and the band edges of strained cells from
periodic DFT.

## 1. Strained cells

```
..\..\Tools\MobilisCLI.bat dp-gen pentacene.cif --strains=-1,-0.5,0,0.5,1 --axes a,b --format poscar --out dp/pentacene
```

This writes 10 cells strained along a and b (POSCAR; `--format cif` for CIF) and the table `dp/pentacene_strain_table.csv` to be filled in.

## 2. Periodic DFT

Run a single point or an optimization at fixed cell for every cell. Enter the total energy `energy_eV`, the valence band maximum `vbm_eV` and the conduction band minimum
`cbm_eV`. **The band edges must refer to the vacuum level or a core level** (for example, subtract the energy of the same deep level). Otherwise the deformation potential has no
meaning.

## 3. Fit and mobility

The demonstration table (`dp_demo/pentacene_strain_table.csv`, invented numbers of typical size, **not DFT results**) runs as it is:

```
..\..\Tools\MobilisCLI.bat dp dp_demo/pentacene_strain_table.csv --cif pentacene.cif --mass 1.5 --temp 300 --out dp_results.csv
```

For each direction it gives the elastic constant C (GPa), the deformation potential E₁ (eV) and three mobilities:

- `μ_BS`: Bardeen–Shockley formula with the effective mass of `--mass`. The value 1.5 only goes with the demonstration table. For a real crystal take the mass from the curvature of
  the DFT bands, or look at the next column.
- `μ_BS(TB m*)`: the same formula with the mass from the curvature of the EHT tight-binding band in that direction.
- `μ_Boltzmann`: Boltzmann transport on the full tight-binding band with relaxation times from deformation-potential scattering, without assuming a parabolic band.

For a single layer use `--dim 2` with a column `area_A2`; C is then in N/m.

## 4. Range of validity

The band width of organic crystals is often close to k_BT. The band picture itself may then fail (the program says so); compare with TLT (tutorial 02).

## Checkpoints

Demonstration table, version 2.26.1 (deterministic):

| Axis | Carrier | C / GPa | E₁ / eV | μ_BS (m* = 1.5) | μ_BS(TB m*) | μ_Boltzmann |
|---|---|---|---|---|---|---|
| a | hole | 11 | −1.100 | 201.6 | 0.2249 | 1.314 |
| a | electron | 11 | 1.400 | 124.4 | 0.4689 | 1.113 |
| b | hole | 16 | −1.900 | 98.28 | 3.614 | 1.008 |
| b | electron | 16 | 2.300 | 67.07 | 3.136 | 0.9477 |

The last lines give the tight-binding band widths (holes 108 meV, electrons 127 meV) and the warning about the band picture. μ_BS and μ_BS(TB m*) differ by one to three orders of
magnitude, so the result is set almost entirely by the assumed mass (1.5 m_e is far below the EHT masses). When the three columns differ this much in a real calculation, use
μ_Boltzmann and compare with TLT.
