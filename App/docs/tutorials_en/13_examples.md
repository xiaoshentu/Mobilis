# 13 General examples

Open a command prompt in the App folder. None of these exercises needs Gaussian, ADF or GROMACS. Look at the reference output first and repeat the calculation in a folder of your own. The teaching inputs are in examples/teaching. The values are synthetic and say nothing about real molecules.

## 1 Tell two sources of disorder apart

Double-click Tools/Film_Design.bat to open the [reference report](../../examples/teaching/film_reference/report.html). Drop [manifest.csv](../../examples/teaching/synthetic/manifest.csv) on the same file to repeat it, or run

    ..\Tools\MobilisCLI.bat film-design examples/teaching/synthetic/manifest.csv --out my_film

Each line of the manifest is a synthetic periodic network: 36, 64 and 100 sites with 3 independent random fields each. Four cases are computed on each network. A has the original site energies, B adds conformational offsets, C replaces the electrostatic site energies, D uses both. In the first line of summary.csv A is about 0.17463 and D about 0.13939 cm² V⁻¹ s⁻¹. η is about 0.568, so the two responses are of similar size. results.json holds the effective
sites, energy correlation and mobility tensor of every case.

## 2 What a summary table alone can tell

    ..\Tools\MobilisCLI.bat film-design examples/teaching/contrast.csv --summary --ip-stats examples/teaching/statistics.csv --out my_contrast

In Demo-1 the two terms are independent on a multiplicative scale: the interaction is about zero and η is 1/3. Demo-2 has no case C, and the program keeps the gap. The statistics table has three imaginary molecules. Corrected for the number of frames, the static widths are about 18.71 meV in the gas phase and 7.07 meV with embedding. Increase the standard deviation within the molecules in a copy of statistics.csv and watch the corrected static width.

## 3 Is the supercell large enough?

    ..\Tools\MobilisCLI.bat size-scan examples/teaching/network.json --carrier hole --sizes 3,4,5,6 --realizations 1 --out my_sizes

The [reference result for naphthalene](../../examples/teaching/size_reference/report.html) uses the static EHT network of tests/data/naphthalene_benchmark.cif. The largest principal mobility is about 5.46 at L=3 and 4.33 at L=6. The example samples very little on purpose: the plateau test fails and no extrapolated value is given. Increase --realizations to 4 and compare errors and trend.

## 4 Rules and complete chains

examples/test_run goes through structure, quantum chemistry inputs, couplings and mobility in five steps; its [description](../../examples/test_run/README.md) gives the criteria. For a complete film workflow see the [mCP case with 250 molecules](12_mcp_case.md).

## 5 Use your own data

Copy manifest and inputs to a separate project folder, keep relative paths, and check temperature, energy units, reorganization energies and whether couplings are already scaled. Do not write project results into the teaching references.

## Persistence in time

Choose film-time in the film menu, load the demonstration data and run it. In lags.csv check that uninterrupted + returned = endpoint at every lag. Compare the retention between neighbouring frames, 61.54%, with 62.82% expected after shuffling whole frames. Then look at the spatial correlation of the same material with the demonstration data of film-tail. The [user manual](../USER_MANUAL.md) explains what the two commands measure.

## Independent validation

Run Examples/Experiment_Demo.bat. Look at the 9 matched points, the 3 held-out materials and the separate TOF and SCLC records in by_protocol.csv. Copy the templates to a temporary folder, change the film thickness of one line in the prediction table, freeze and validate again. Expect 8 matched lines, 1 line in excluded.csv and the archive state partial. See the section on mobility validation in the [user manual](../USER_MANUAL.md).
