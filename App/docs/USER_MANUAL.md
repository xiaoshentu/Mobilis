# Mobilis user manual

## 2.30.1 · Research workspace and dockable panels · 2026-12-24

Extract to a new directory. Run Tools\Install.bat, verify [PASS] Mobilis 2.30.1 and launch Mobilis.bat. Qt is optional. Resize, float, dock and hide the Project, Tools and Log panels. Recover hidden panels from Layout. Some panels start collapsed on small screens. Double-click navigation items. Structure editing and 3D viewing share the tools area. The 2.30.0 mCP ensemble, DFT coupling benchmark and project command remain available.

Tools\Qt_Preview.bat runs a separate Chinese-language read-only comparison client. First launch requires internet for an isolated per-user environment. Open local CIF and XYZ files, rotate, zoom, switch example layers and export PNG. Drag dock titles to change sides. Use the main application for editing and calculations. Unsaved edits are not shared.

Compare both clients on the same screen using the pentacene network and formamide HOMO and LUMO examples. Check dock recovery, text legibility, rotation and phase colors.

## 2.30.0 · Four independent mCP morphologies, DFT couplings in the crystal benchmark · 2026-12-24

Commands: `case`, `film-ensemble`, `crystal-bench`. The calculation methods are unchanged, and crystal results are the same without the new option.

**Formal mCP case** It now averages 4 independent morphologies instead of using one, and the conclusion changes.

- At the 4 fields of the time-of-flight experiment the computed values are 0.76–0.84 of the measurement. The 95% range between morphologies is 0.2–3 and has not converged.
- The 4 morphologies taken singly give 0.34–2.5, with σh 115–126 meV. The earlier "6–9 times low" came from one quickly cooled box (σh 137 meV). With that box the mean of 5 morphologies is 0.52–0.60.
- Do not rely on one morphology for a material with a large σ/kT (about 5 for mCP). Combine several independent ones with `film-ensemble`.
- `case run mcp --track formal` has one more step, f_ens, which takes less than a minute. Interface: Home → mCP film vs experiment.

**Crystal benchmark** `crystal-bench --dft-j table.csv` (interface: Molecular-crystal mobility benchmark → table of DFT couplings) replaces fast couplings by DFT values.

- Columns: name, xyz or group, J_hole, J_electron (meV), the table that `eht-scale-fit` reads. Dimers missing from the table keep the fast coupling.
- The magnitude comes from DFT and the sign from the fast coupling, because the orbital phases of separate dimer jobs are arbitrary. The thermal fluctuation keeps its absolute size.
- The share of ΣJ²r² with a DFT value is printed, with the missing dimers when it is below 95%. The run stops when a dimer geometry does not belong to the crystal.
- 13 crystals with single-crystal measurements: the mean error factor changes from 2.39 to 2.26, within the statistical error. Single crystals change by up to six times: C8-BQQDI from 10.6 to 1.7 times too high, C8-BTBT from 8 to 17 times too low. Use it to check a crystal whose strongest couplings are uncertain; it does not make every crystal more accurate.

**Closing windows** Closing the program or changing the language or theme no longer prints `invalid command name … poll` or `… auto_queue` in the console. Timed refreshes now stop with their window. The messages never affected calculated results.

## 2.29.0 · Conclusion first, start from a question, complete dark theme · 2026-12-23

Command: `project`. The calculation methods are unchanged.

**Runs and results** The page starts with the conclusion of the selected run, followed by the files. Without a selection the latest finished run is shown.

- Main value: hole or electron mobility of a crystal, energetic disorder σ and outer reorganization energy of a film, HOMO and LUMO of a molecule.
- 95% error range: for mobilities the statistical error of the simulation only, without the errors of J and λ. For σ it follows from the number of molecules. Orbital energies have no statistical error, so no range is shown.
- Measured value: looked up in the built-in reference tables by file name. Crystals use the name of the CIF (pentacene.cif), films the residue name or the name of the molecule folder (mCP). Nothing is shown when there is no entry. Crystals are compared in the fastest direction, because single-crystal devices are usually measured along it.
- Your own measurement: click Measured value and write the value or range, then the source, for example `1.2 OFET 295 K`. It is kept in measured.json of the project and used before the built-in tables. An empty entry removes it.
- Remarks: unfinished run, missing parameter source, short trajectory, hopping assumption not suitable. With "Result available, read the remarks first" do not quote the value as it stands.

**Home** has a new part "Start from a question": mobility of a crystal, mobility of a film, energetic disorder, frontier orbitals, rates of an emitter, calculated against measured spectra. The previous entries are unchanged. When the goal changes, the previous project is kept and a new folder is asked for at the next run.

**Dark theme** now covers Home, the 3D view, the workflow and the flow canvas. Exported PNG files keep the light background. The canvas of the Structure page and result figures stay white.

## 2.28.0 · Combined release: new interface with job packages, error ranges and the formal mCP case · 2026-12-23

Commands: `project`, `case`, `job-pack`, `job-run`, `bulk-run`, `film-network`, `film-kmc`, `film-uq`, `film-ensemble`, and those listed in the sections marked "jobs and reliability line".

This release joins two development lines that both started from 2.26.1. The calculation methods are unchanged. Unpack to a new folder and run `Tools\Install.bat` first, as before.

- **Interface** as in 2.27.2: home page, 3D view, atom and cell editing, flow canvas, full screen.
- **Added** job packages and the MD speed test, error ranges of film mobilities, the formal mCP case, the English manual and 13 English tutorials.
- **New entries** Home has "mCP film vs experiment" and "Pack or run long jobs". The page Workflow → TADF / ORCA / GROMACS has three more groups: long jobs, film mobility and error range, complete example. The job window supports full screen (F11).
- **English interface** Home, 3D view, flow canvas, historical import and the full-screen buttons are in English, and error messages appear in the interface language only.
- **Fixed** The hint at the right of the 3D view no longer shows a literal `\n`.
- **Example data** Emitter examples in the manual, tutorials and tests use invented names and numbers. A check runs before a public package is written.

> Version numbers: 2.26.3 and 2.27.0 exist once in each development line, with different contents. Sections marked "jobs and reliability line" belong to the other line.

## 2.27.2 · Full screen and menu cleanup · 2026-12-23

Use the upper-right button or F11 to toggle full screen in task windows. Esc leaves full screen first. Search (Ctrl+K) supports horizontal and vertical scrolling. Tutorial commands keep their classification without a star prefix. The project command is unchanged.

## 2.27.1 · Guide typography · 2026-12-23

Guide headings and steps follow the body font scale. Use A− / A+ to change the application font. Long options wrap and both columns scroll independently. The project command and calculation parameters are unchanged.

## 2.27.0 · Atom dragging, periodic crystals and free wiring · 2026-12-23

Back up projects and the closed database. Extract to a new directory, run Tools\Install.bat and check for [PASS] Mobilis 2.30.1 and exit code 0. Launch Mobilis.bat. The project command, templates and TADF / ORCA / GROMACS tools remain available.

**Move atoms** In the structure layer select up to four atoms and enable Move atoms / group. Drag a selected atom to translate the group or an unselected one to move it alone. Drag in the screen plane or select X, Y or Z and drag horizontally. Release to commit. Undo restores the previous state. Drag empty space to rotate. Edits invalidate calculated layers on the copy. Save a molecule as XYZ and reopen for calculations. No valence checks or energy minimization are performed.

**Periodic editing** Choose Open periodic CIF. Check the expanded cell and disorder choices. Measurements use minimum images. Moves wrap across boundaries. Edit one fractional position or change cell parameters at fixed fractional coordinates. A 2×3×1 supercell should contain six times the atoms. Export a new CIF and reopen it. P1 output drops symmetry constraints, disorder groups and partial occupancies. Ordinary structure copies remain nonperiodic.

**Compare runs** From Home choose Flow canvas and add a saved work.json project. Drag the right port onto a downstream node. Connect a crystal project to screening, branch into two KMC nodes and join both at Summary. Double-click to set different seed values. Right-click a wire to disconnect. Validate, save as .flow.json and run. Compatible built-in nodes execute sequentially in dependency order. Stop takes effect after the current node. Inspect nodes.json and summary CSV in the new Flow- directory. Graphs reference local projects. Recheck inputs after changes or relocation.

## 2.26.3 · Home, interactive modeling and workflows · 2026-12-23

Back up the closed database. Unpack to a new folder, run Tools\Install.bat and confirm [PASS] Mobilis 2.30.1 and exit code 0. Launch Mobilis.bat. Existing project files and commands are supported.

**Home** offers structures, saved projects, workflows, historical results and examples. Open a file, adjust the structure in Structure and switch to 3D view. Use active structure refreshes edits to the same file. Workflow includes the TADF / ORCA / GROMACS tools.

**View** fits projected geometry to the window. Left drag rotates, right drag pans, scroll zooms and double-click or F refits. Native resolution returns after dragging. PNG 4K renders the current composition with 3840 pixels on the long edge, excluding selection markers. CPU fallback can be slower.

**Cartesian modeling** uses the Structure layer. Click one to four atoms for selection, distance, angle or torsion. Esc clears selections. Coordinates use Å without minimum-image correction. Add, delete or replace atoms and adjust coordinates. Set distance moves only the second atom. Undo retains 25 steps. Save a separate XYZ before closing and reopen it to use the edits. The fragment excludes periodic symmetry and previous computed properties. Bonds are inferred geometrically. No automatic optimization or valence check is performed.

**Workflow** shows prerequisites and product names for the selected node. Drag to reorder, double-click to toggle and use Outputs to locate the latest run with an output path. Check the run and parameters. Invalid dependency orders are blocked. Three built-in recipes are available.

## 2.26.2 · Integrated workspace and 3D studio · 2026-12-23

Back up the closed database and unpack to a fresh folder. Run `Tools\Install.bat` and confirm `[PASS] Mobilis 2.30.1` and exit code 0. Start `Mobilis.bat`. Leave active jobs in place. Both 2.26.1 branches are integrated. The project and mobilis-vault commands remain available.

**3D studio** opens in the main window. Select the pentacene network or formamide orbitals without recomputation. Drag to rotate, scroll to zoom, change layers and save a 4K PNG. Red and blue denote opposite phases. Green widths encode |J|. Scrub the orange zero-field example walk to see hop number and elapsed simulated time. The saved example uses unscaled EHT. New crystal studies use bench calibration. Older projects retain their original settings. The portable pages and figure panels under Examples/Studio3D also support offline viewing. Use the portable crystal page for plane and coordinate editing.

Open a structure, then select 3D. Structure returns to the original editor. Use a formatted checkpoint for a new surface, or configure a saved orbital project under Study. Double-click the 3D stage in Runs and results. Open 3D result reads numeric scene data from Mobilis network.html and orbitals.html without executing scripts.

**TADF / ORCA / GROMACS** groups existing commands for ORCA inputs and outputs, state matching, (D) contributions, SOC, triplet minima, kinetics, ranking, film generation and snapshots. Check settings, geometries and units in each dialog. External programs and licenses are separate. No automatic submission was added. Use orca-read and orca-soc for ORCA outputs.

Windows setup attempts optional graphics acceleration. The studio displays the active renderer and falls back to CPU if needed. Remote sessions may use software graphics. Reduce large structures in the editor before opening them.

### Standalone result import

**Research workspace → Materials & evidence → Scan folder or File or ZIP**. Inspect each preview row. Select with Ctrl or Shift, correct the suggested material IDs and import selected records. IDs derive from the top subfolder or source name. Separate different materials and polymorphs. Directory scans skip workspaces. ZIP members are standalone records. Nested archives are ignored.

Gaussian logs use final-step termination and SCF energies in Hartree. Failed or unconfirmed logs do not contribute energies. FCH and FCHK records include frontier energies and separations by spin in eV. ADF text requires explicit units on V for hole or electron transfer. Signed effective couplings are stored in meV. Mobilis JSON covers diagnosis, KMC, film statistics, outer reorganization energy and orbital panels. Site and pair CSV tables provide row and frame coverage.

Search by file, material, type or status. Double-click to verify. Restore / export writes result with the original extension and origin.json containing the source path and digest. Records retain the review or incomplete grade. Standalone files cannot reconstruct a full workflow. Deduplication uses material ID, relative path and content together. Store the database outside trusted source folders. Unsupported files are skipped. Binary checkpoints and encrypted ZIP files are excluded. Limits for candidate ZIP members are 50,000 files, 2 GiB each and 16 GiB total. JSON is limited to 128 MiB.

**CLI**　scan 只预览，import 批量导入全部已识别文件。--material 覆盖整批编号。 / Scan previews only. Import processes all recognized files. A material override applies to the whole batch.

    mobilis-vault materials.db scan OldJobs
    mobilis-vault materials.db import OldJobs
    mobilis-vault materials.db import OneMaterial.zip --material Material01
    mobilis-vault materials.db find --query G1_AB
    mobilis-vault materials.db export RECORD_ID ExportFolder

## 2.27.0 · Jobs and reliability line: English manual and tutorials, formal mCP case · 2026-12-23

Commands: `case`, `job-pack`, and the commands listed under 2.26.3 and 2.26.4.

This release adds job packages with a speed test (2.26.3), error ranges of film mobilities (2.26.4) and the formal mCP case to 2.26.1, and completes the English texts. Methods and numbers are unchanged.

**English interface, manual and tutorials**

- The 616 messages that still appeared in Chinese in the English interface are translated. HTML reports follow the language of the interface.
- The 13 tutorials, the benchmark page and the list of command requirements are available in English in `App/docs/tutorials_en`. `Manuals` has an English start page and all tutorials as web pages in both languages; open them with Help → Tutorials.
- Outdated checkpoint numbers in the Chinese tutorials were computed again with the current version.
- In Chinese output, parts of English words are no longer replaced.

**Formal version of the mCP case**

- `case --track formal` uses production inputs bundled with the case: 40 frames of equilibrium MD, DFT four-point λ, couplings calibrated on 20 dimers (k_h 2.28), site energies from distributed multipoles (σh 137 meV) and λ_out 0.034 eV.
- It is compared point by point with the time-of-flight experiment at its conditions (1.2 µm film, 4 fields). With the single morphology of that version the computed values are 6–9 times low; section 2.30.0 has the result of 4 independent morphologies. The built-in steps take about 10 minutes.
- The demo of about 20 minutes stays. Its zero-field value is close to experiment partly because errors cancel; tutorial 12 explains this. The example-case window has a track selector.

**Example data and packaging**

- Examples of emitters in the manual and the tutorials now use invented names and numbers (MolA, REF1, EMT1 and so on).
- `Tools/Pack_Public.bat` checks for registered confidential names before it writes a package, and stops with a list of files if it finds one. The beginning of `App/tools/check_private.py` explains how to register a name.
- `App/tools/build_manuals.py` generates the web manuals of a release.

## 2.26.4 · Jobs and reliability line: Film mobilities with an error range by default · 2026-12-23

Commands: `film-network`, `film-kmc`, `film-uq`, `film-ensemble`, `mobilis-vault`.

The calculation of the mobility and its values are unchanged. Every film mobility now comes with a numerical error range, and difficult systems are marked clearly.

**The numerical error range (95%)** is the statistical error of the calculation only. It combines:

- The statistical error of σ of the site energies. With 250 molecules σ has a standard error of about ±4.5%, a 95% interval of about ±9%. The site energies of the same random networks are stretched to both ends of the interval and solved again, which gives the effect on μ.
- The scatter between random networks. `film-kmc` has one film only and uses random films of the same size instead.
- The distance to the large-system value when the box size is not converged, on that side only.

Differences between independently prepared films are not included. Compare independent films with `film-ensemble`.

**The deviation from experiment** is stated separately and is not part of this range. It has been checked for holes of four molecules only, calculated/measured: TAPC 1.0–1.6, CBP 1.0–2.3, NPB 2.7–3.6, mCP 0.76–0.84 (mean of 4 independent morphologies; 95% range 0.2–3, single morphologies 0.12–2.5, so materials with a large σ/kT need several morphologies). These numbers were obtained with Marcus rates, multipole site energies and couplings calibrated with DFT. The method was tested on these molecules throughout its development, so they are not the accuracy for a new molecule. Electrons have not been checked systematically.

**Warnings**

- "Order of magnitude only": σ/kT ≥ 5, or the two ends of the range differ by more than a factor of 10. Do not use such a value for quantitative comparison or to rank similar materials.
- "Calculation not complete": box size not converged, fewer than 2 random networks, or a film that is too small. Use larger `--sizes`, more `--seeds` or `film-network` and run again. Until then the value is an order of magnitude.
- Both warnings correspond to grade C of `film-uq`. A single film whose range spans more than a factor of 10 is now graded C as well. In the material database, film records with σ/kT ≥ 5 are marked for review when they are archived. Existing records are unchanged.

**Where to find it**

- Interface: the range and the warnings are at the top of the results after a run. The tables have a column "numerical range (95%)", and the figure of `film-network` shows the range as a light band.
- Command line: the text after the mobility. In the JSON file the key is `error_range`, for `film-network` also `sigma_error`.
- Older results: `film-uq --network old_result.json` adds the range. The effect of σ is then estimated with the Gaussian-disorder formula, which is usually too large.
- `--no-error-range` switches it off. The extra solutions use networks of up to 2500 sites and usually take seconds; if the smallest size is larger than that, the smallest size is used.

**Known limits**: the zero-field factors are also applied to the mobility at a field. For 3×3×3 networks of NPB, CBP and mCP at 4–5×10⁵ V/cm the factor caused by σ is about 3–9% smaller than at zero field. With only 3 random networks the range is rather wide; more `--seeds` make it narrower.

## 2.26.3 · Jobs and reliability line: Job packages, MD speed test and continuation · 2026-12-23

Commands: `job-pack`, `job-run`, `bulk-run`, `film-run`, `site-disorder`, `md-setup`.

Methods and numbers are unchanged. This release deals with long calculations that ran extremely slowly without a message, started again from the beginning after an interruption, or reported success after an error.

**Job packages** (menu Jobs → Job packages)

1. Write one on your computer: `job-pack --md bulk_1 bulk_2 --out E:\MD\jobs --zip`. A folder of Gaussian inputs (`--gaussian FOLDER`) or any Mobilis command (`--command "site-disorder … --out npb"`) can be packed as well. The simplest way: fill in the window of a command and press "Pack as job" at the top right.
2. Copy the folder to the computer that does the work and start `1_check.bat`. It checks the version, inputs, programs, memory and disk, and tests the MD speed.
3. Start `2_run.bat`, or press "Run / continue" in the window "Job package: check, speed test and run". The window shows the state of every step and can stop the run at any time.
4. `NAME_upload.zip` is written only after every step has finished and its results have passed the check. If a step is missing, only the logs are packed and the reason is shown.

- **Finding Mobilis**: the start file looks for a Mobilis that is new enough and a Python that can load it. If there is none it stops and says so; an old version is never used.
- **Running again**: finished and verified steps are skipped. A step is repeated only when its inputs or options have changed.
- **Result checks**: density, frames and atoms for bulk MD; frames, sites and empty values for `site-disorder`; the outer reorganization energy for `film-lambda`; complete files for the other commands.
- **Gaussian**: jobs run in the order of their chk files and finished jobs are kept. If a chk has been deleted, the structure is taken from the output of the job that wrote it. An interrupted optimization continues from its last structure. `%nprocshared` above the limit of the computer is lowered. Your `.gjf` files are not changed, and old outputs are kept as `.previous_N.txt`.

**MD speed test** (`bulk-run`, `film-run`, on by default)

- The default of `--nt` changes from 8 to `auto`: a quarter, half and all usable threads run for about 10 s each, and the smallest count that is fast enough is used, at most 64 on Windows.
- The run stops with a message when the speed is far below that of a working machine, or when the time left exceeds `--max-hours` (default 168 h, 0 for no limit).
- If the speed falls below a tenth of the tested value during a run, it continues from the checkpoint with half the threads. If it is still very slow after two reductions, it stops with a message.
- `--nt 32` fixes the count. `--no-speed-test` switches off the test and the guard and needs a number in `--nt`.
- While the box shrinks quickly, GROMACS may end with "domain decomposition grid has shifted too much". The run now continues from its checkpoint with half the ranks and the same total threads, and later stages keep the rank count that worked.
- When mdrun fails, the reason given by GROMACS is shown. A gmx that reports a fatal error but does not exit is ended. On Windows gmx ends with the window, and output files held by a leftover gmx.exe are reported before the start.

**Continuation**: every stage of `bulk-run` and the final relaxation of `film-run` continue from the checkpoint, written every 5 minutes. This includes folders interrupted under an older version. If the inputs have changed, the old checkpoint is not used and its files move to `STAGE_old_N`. `run_md.bat` of `md-setup` continues in the same way.

**site-disorder**: before a parallel run one site is computed and the expected time is shown.

**Limits**: Gaussian jobs have no speed test; there is a reminder when an output has not grown for 6 hours. When GROMACS is stopped on Windows, the part after the last checkpoint is lost (about 5 minutes at most).


## 2.26.1 · Two development lines merged · 2026-12-23

Commands: `project`, `mobilis-vault`, and the commands listed under 2.24.2–2.25.2.

This release combines the material database of 2.26.0 with all improvements of 2.24.2–2.25.2. Later versions are built on it.

**Numbers that change when you upgrade from 2.26.0**

- New crystal projects of the research workspace use calibrated EHT couplings (bench). Version 2.26.0 still used unscaled couplings, with mobilities about 5 times (holes) or 7 times (electrons) too low. Existing projects keep their setting and show a warning.
- `--outer-auto` uses the temperature of the equilibrium MD for the outer reorganization energy, not the transport temperature.
- For the corrected reading of double-hybrid (D) tables see 2.25.0 and 2.25.2.

**Material database**

- Projects made by 2.24.1, 2.26.0 and 2.24.2–2.25.2 can be archived. Databases created by 2.26.0 open directly and their records are unchanged.
- Crystal results with unscaled couplings are marked for review, with a note that the mobility is too low. Records archived earlier show the same note when they are verified.
- For flexible molecules on MD coordinates, the note that the outer reorganization energy is an upper bound is part of the review.
- Restoring an old record keeps the unscaled setting, so a new run reproduces the archived result.
- `project workspace` keeps the source note when other settings change. Queue jobs that were released and run again can be archived.

## 2.26.0 · Materials and evidence · 2026-12-23

> Version numbers: 2.25.0–2.25.2 in this section are development stages of the material database. They differ from releases 2.25.0–2.25.2 below (MR-TADF, ORCA and GROMACS in the interface). Both lines are merged in 2.26.1.

Unpack to a new directory, run `Tools\Install.bat`, confirm `[PASS] Mobilis 2.30.1` and exit code 0, then open `Mobilis.bat`. Keep existing projects. The `project` command is still available.

**Try it**　Run the crystal example after preflight. Select Materials & evidence, archive the saved project under a stable material ID and search for that ID. Double-click to verify a record. Ctrl-select two rows and compare settings, input hashes, runtime and package versions.

- **2.25.0**　Archive individual crystal, film and orbital runs in a local database with deduplicated files stored in chunks. Inputs, declared outputs and metadata are included. Keep raw logs and extra files separately.
- **2.25.1**　Use one ID per material across scales. Distinguish polymorphs and film preparation conditions. All runs in one project share one ID. Separate mixed projects before import. Identity is user assigned. Search by material, date, run ID, goal or grade.
- **2.25.2**　Enter sources or assumptions in Study and update them when parameters change. Settings, seeds, environment, hashes and reuse paths are recorded. Source notes are user supplied. Restore into a parent folder and open work.json in the new Replay directory. Reference holds prior results outside the cache. Run again to recompute. Numerical agreement across environments is not guaranteed.
- **2.26.0**　Incomplete runs are unsuitable for conclusions. Review flags include missing sources, legacy records without full snapshot hashes, borderline hopping and films under 20 frames. Screen means no such flag. Visual means no scalar endpoint. The frame threshold is a reminder. Test convergence independently. No grade establishes experimental agreement.

**Storage**　Manually archive to MobilisData/materials.db under your home directory or select a trusted local file outside the project. Close the application before copying the database. It contains inputs, paths and environment information. Do not share a live database across hosts. Open completed queue projects individually. Version 2.24.1 workspace histories use the original stage signatures. Use historical import for standalone files. Check rejected records against original files. Search lists stored grades. Opening a record verifies archived bytes.

```text
mobilis-vault materials.db archive MyProject Material01
mobilis-vault materials.db find --query Material01 --goal film --metric λ_out_median --low 0 --high 0.2
mobilis-vault materials.db report RUN_ID
mobilis-vault materials.db diff RUN_ID_A RUN_ID_B
mobilis-vault materials.db restore RUN_ID NewProject
```

## 2.25.2 · (D) terms of ωB2GP-PLYP and ΔE_ST without the S0 geometry · 2026-12-23

Commands: `dh-decomp`, `dh-energies`.

- **(D) table**: functionals without spin scaling (ωB2GP-PLYP and others) number the triplets after the singlets (STATE 5–9). `dh-decomp` did not find them and stopped, and `dh-energies` reported missing corrections; the corrected energies themselves were read correctly. Fixed and checked with four original outputs of two molecules.
- **Unit**: v(ext), v(int), v(3) and u are printed in eV by ωB2GP-PLYP and in hartree by the SCS/SOS functionals, although both headers say eV. The unit is decided for the whole table by "sum of the terms = Total"; a warning is given when neither fits.
- **No S0 geometry**: `dh-energies --methods` gives ΔE_ST from the S1 and T1 geometries alone (the S0 energy cancels). S1 and T1 then count from the ground state at the S1 geometry, are marked with * and are not adiabatic excitation energies.
- **H→L triplet**: when no triplet has a leading H→L character (weight below 30%) no "H→L ΔE_ST" is given, only the weight. A value marked uncertain was given before and could be misread as an inversion.
- **Basis sets and tabulated values**: the methods table accepts `basis` and `dest_calc` (a known ΔE_ST in eV in place of output files, marked †). When the basis sets differ between methods or molecules, the report and the figure say so and list them. `--figure-note` adds a line under the figure.

## 2.25.1 · ORCA and GROMACS functions back in the interface · 2026-12-23

Commands: `orca-read`, `orca-soc`, `tadf-snap`, `ht-gen`, `film-run`, `bulk-run`, `film-workflow`, `cg-backmap`, `cg-lj`, `dep-scan`, `phosphor`.

Only the interface and the manuals change. Methods and numbers are the same.

**Back in the interface**

- The group "ORCA results and adiabatic levels" lists `orca-read` (excited states, (D) correction, spin–orbit coupling, .hess) and `orca-soc` (table for `tadf --soc-file`) again.
- Nine options are shown again: `--gmx` and `--mdrun-args` of `film-run` and `bulk-run`, `--gmx` of `cg-backmap`, `cg-lj` and `dep-scan`, `phosphor --orca-soc`, `film-workflow --python`.
- `tadf-snap` and `ht-gen` can write ORCA jobs. **The default program of `tadf-snap` in the interface is ORCA again instead of Gaussian**, as on the command line. Gaussian jobs give energies only, without spin–orbit coupling.
- Menus, file types and option descriptions name the programs they use.

**Using GROMACS**

1. Prepare the force field with `ff-build` or your own itp, then write the inputs with `film-setup` (deposited film), `bulk-setup` (bulk) or `md-setup` (crystal).
2. Start `film-run` or `bulk-run`. `--gmx` is `gmx` by default. If the command is not found, give the full path, for example `E:\gromacs2026\bin\gmx.exe`.
3. `--nt` is the total number of threads, chosen by a speed test by default, at most 64 on Windows. Put other run options in `--mdrun-args`, for example `--mdrun-args="-ntmpi 8"`.

**Using ORCA**

1. `hl-gen` writes STEOM-DLPNO-CCSD inputs; `tadf-snap` and `ht-gen --program orca` write TDA and spin–orbit inputs. Submit the jobs yourself.
2. Check the results with `orca-read output.out`. Add `--out energies.json` to save the vertical energies.
3. `dh-energies` combines the single points at the S0, S1 and T1 geometries into adiabatic levels, and `orca-soc output.out` writes the spin–orbit table. Both can be passed to `tadf`.
4. Check double-hybrid inputs with `dh-check` before submission. `dh-decomp` and `triplet-minima` read ORCA outputs to show where an inverted gap comes from and to compare the two triplet minima.

Tutorials 04, 07, 09, 10, 11 and 12 describe the ORCA and GROMACS steps again. Tutorial 11 has a new force-field section.

## 2.25.0 · MR-TADF series: functionals compared, (D) by terms, ranking tests · 2026-12-23

Commands: `dh-energies`, `dh-decomp`, `risc-rank`, `dh-check`, `triplet-minima`, `spin-frag`, `carrier-fig`, `eqe-series`, `state-track`.

**Fix that changes numbers**

- Correction tables headed "Contributions to the (D) correction(s)" (ωB2GP-PLYP and other functionals without spin scaling) were not recognised: the results were treated as uncorrected and the triplets were not reordered. They are now read like the SCS/SOS tables. Repeat results obtained with such functionals.

**New**

- **Functionals compared**: `dh-energies --methods table.csv --figure` gives the adiabatic ΔE_ST (definition B) of every molecule and functional, mean and standard deviation of the differences, mean error and MAE against experiment, and the molecules inverted with some functionals only. A folder of outputs named `molecule_S1geom_method` works in place of the table. `--reference` adds the deviations of the vertical energies from a high-level method. Basis sets are compared with the same table.
- **By character**: energies are given for the lowest triplet and for the H→L triplet, and the triplets are followed from the S1 to the T1 geometry. Uncertain assignments are marked. `--by-character` writes the followed levels to energies.json.
- **(D) by terms**: `dh-decomp` splits the correction into v(ext), v(int), v(3) and u, with the singlet − triplet difference and a stacked figure. All terms are given in eV.
- **Ranking tests**: `risc-rank --methods comparison.json --shift 0 0.3 0.05 --noise 0.02 --figure`. A common shift can never change the order by ΔE_ST, so only the order of k_RISC is a test; `--noise` gives the distribution of ρ when the errors differ between molecules. SOC values are assigned to the double-hybrid triplets by configuration overlap, not by number. `--exclude NAME=reason` marks molecules that are not counted.
- **Check before submission**: `dh-check FOLDER` checks functional names, `.inp.inp`, electrons and multiplicity, the size of the (ia|jb) file, leftover lock and scratch files, and estimates the time (within a factor of 2–3; `--ref-output` scales it to your computer). It reports and never deletes.
- **Triplet minima**: `triplet-minima` compares the UKS and TD geometries of T1: RMSD, character at every step, energy. The lower one is decided only from single points of one method.
- **Ion localization**: `spin-frag` gives the share of the unpaired electron on the core and on each substituent.
- **Figures**: `carrier-fig` (four carrier panels), `eqe-series --waterfall`, `state-track --color-overlap`. Every figure is written as PNG and PDF with a `_run.json` (command, all parameters, version, checksums of the inputs).

## 2.24.2 · Calibrated workspace couplings and resume fixes · 2026-12-23

Commands: `project`, `film-outer`, `film-network`, `film-kmc`, `site-disorder`.

**Fixes that change numbers**

- **Crystal goal of the research workspace**: screening, 3D network and KMC used unscaled EHT couplings, so mobilities were about 5 times (holes) or 7 times (electrons) too low and the regime leaned towards hopping. New projects use the bench factors calibrated on 19 crystals (2.27 for holes, 2.67 for electrons), with a new field "EHT scale". Pentacene holes (λ 0.10 eV, 300 K): mean mobility 1.19 → 6.13 cm²/(V·s); the electron regime changes from hopping to intermediate. Existing projects keep the unscaled setting and show a warning. Set bench and run again to update them.
- **`--outer-auto`**: the outer reorganization energy now uses the temperature of the equilibrium MD, new option `--outer-temperature`, default 300 K. The transport temperature was used before: λ_out was 1.2 times too large at 250 K and 0.75 times at 400 K. Results at 300 K are unchanged. Give the actual value if the MD was not run at 300 K.

**Other fixes**

- Site energy results record the geometry used for each molecule. For flexible molecules on MD coordinates, `film-outer`, `--outer-auto` and the workspace report that λ_out includes intramolecular vibrations (upper bound) and set the flag md_geometry. It was recorded as rigid before.
- Server queue: "Release lost jobs" (command `project release FOLDER`). A job whose worker was killed used to stay in the running state. After release, finished stages are reused. Running jobs are not touched. A job can be released about 75 seconds after its worker is lost.
- State files briefly held by another program are retried instead of failing the run.
- `project workspace` can change an existing project. Give only the settings to change.
- On Windows, molecular dynamics runs use at most 64 threads. MOBILIS_MD_THREADS sets another limit.
- The scripts in Tools, Examples and Check use the same interpreter as the main program and the installer.
- More than 50 option descriptions in the command windows had been reduced to the option name and are complete again. Missing version headings are back in the change log.

## 2.24.1 · Research workspace and worker queue · 2026-12-23

Unpack to a new writable folder. Run `Tools\Install.bat`, confirm `[PASS] Mobilis 2.30.1` and exit code 0, then double-click `Mobilis.bat`. Keep active jobs in their original folders. Use `project` for command access.

**First run**　Click Workflow → Example and choose a writable folder. Click Check, then Run / resume. Expand the run in Run and results and double-click 3D network. The example uses pentacene with teaching values of λ and short walks. For research import your own data and check the model and the statistical convergence.

### Projects, checks and recovery

1. Choose a parent folder for a new project. Every goal gets its own project; open one through its `work.json`. Old `.mobilis.json` and `.mflow` files keep their own entry points. Saving a snapshot, checking or running copies the inputs to Inputs. A molecule folder is copied as a whole, so select only the folder you need. History holds the settings, Runs the record and results of every run. Move the complete project folder and keep earlier runs.
2. Basic mode shows the common parameters. "Advanced settings" affects this workspace only, expert mode also the command windows opened later. Folding never clears a value.
3. The check covers the program version, dependencies, the place from which external jobs import Mobilis, usable cores, worker limits, free memory and disk space, write access and the inputs of the goal. Free memory is the present amount, not a forecast of the peak.
4. Stages run from left to right. Drag to change the order, double-click to switch a stage on or off. Arrows are built-in dependencies; a run is refused if a required stage is missing. "Pause after step" waits for the current stage. The workspace may be hidden during a run, but keep the main window open.
5. Every run writes its own `run.json` and logs. Resuming compares program and package versions, input contents, parameters, results of earlier stages and checksums of the output. Only finished and verified stages are reused; an interrupted stage starts again. If an external file has changed, select and save it again, because snapshots do not follow it.
6. "Fresh run" starts a new run without reusing anything. Batch files in the original job folders have their own rules for skipping work.

### Three goals

- **Crystal transport**　Input: a CIF, the reorganization energies of holes and electrons (eV), temperature and carrier. Screening, network and KMC share one EHT calibration, bench by default; 1 means unscaled. The screening leaves out phonons. Switch the KMC off to see the diagnosis alone. The KMC stage computes a hopping mobility because you asked for it; a finished run does not show that hopping applies. The network uses the same cutoff. Its walk is a separate illustration (zero field, equal site energies, Marcus hops) played by hop number; event times are in network.json and statistics in kmc.json.
- **Outer reorganization energy of a film**　Input: a periodic GRO file of one species, the molecule folder with its calculations, the residue name and the matching neighbour table. The last N frames correspond to frames 0 to N−1 of the table, and molecules are numbered from 0. The minimum number of frames counts, for each pair, the frames with site energies at both ends. Read the notes about default charges and polarizabilities. Two frames with a minimum of 2 only test the procedure.
- **Frontier orbitals and figures**　Input: an fchk or fch file with coefficients. Choose spin and isovalue. The 3D view shows the available orbitals from HOMO−1 to LUMO+1, positive red and negative blue. The printed pair uses a refined grid and writes single images, the pair and the parameters. The layout stage offers one or two columns, width in cm, resolution, PNG, PDF and a record of the layout.

### 3D views

The structure page and the File menu export the current ball-and-stick model. Network and orbital views are local HTML files that work offline with WebGL; use the desktop window and static figures if WebGL is not available. Drag to rotate, use the wheel to zoom, click an atom to change its coordinates, undo, or save an XYZ file. Bonds are kept when atoms move, and network and orbitals are switched off because they no longer match. The network view can also export a P1 cell without the original space group, occupancies and constraints. Check the structure and compute again after importing it. A lattice plane is given in fractional coordinates as h·u + k·v + l·w = d.

### Queue for several computers

Install the same version on all computers and choose one trusted shared folder that supports exclusive creation of folders, file locks and atomic renaming. Do not use folders that are synchronized in the background. On each computer that calculates, set the worker limit and press "Start worker". On the submitting side choose a complete project, give the minimum number of cores and free memory (GiB) and press "Queue project". The queue runs the built-in goals only and does not start external quantum chemistry programs on other computers. Each receiver runs one project at a time.

Each task in Jobs has its own snapshot and results; Nodes holds the heartbeats. Use "Drain worker" before closing a receiver. A lost computer is not replaced automatically, so that nothing runs twice. About 75 s after the contact is lost, "Release lost jobs" returns its task to the queue, and finished stages are reused. Do not give write access to people you do not trust.

### Command examples

Run from the outer folder with your own paths. The first command needs an empty target folder.

```
Tools\MobilisCLI.bat project workspace E:\Studies\P1 --goal crystal --set cif=E:\Data\model.cif --set lh=0.10 --set le=0.15 --nodes diagnose,network
Tools\MobilisCLI.bat project inspect E:\Studies\P1
Tools\MobilisCLI.bat project resume E:\Studies\P1
Tools\MobilisCLI.bat project fresh E:\Studies\P1
Tools\MobilisCLI.bat project history E:\Studies\P1
Tools\MobilisCLI.bat project enqueue E:\Studies\P1 --queue Z:\LabQueue --capacity 2 --ram 4
Tools\MobilisCLI.bat project worker Z:\LabQueue --capacity 8 --once
Tools\MobilisCLI.bat project queue Z:\LabQueue
Tools\MobilisCLI.bat project release Z:\LabQueue
```

## 2.21.6 · Crystal view, module navigation and worker limits · 2026-12-23

**Crystal view** uses smooth per-pixel shading and depth testing after rotation or zoom. Dragging, extra surfaces or cylinders and scenes above 3,000 visible atoms use the existing preview or layered path. Turn off Smooth shading on slower machines. Use Render crystal PNG for orthographic export. HOMO / LUMO and `orbital-fig --studio` remain available.

**Module overview** shows one category at a time. Search across categories by keyword or command ID. Double-click or press Enter to open an action. Ctrl+K still opens quick search.

**Navigation** groups editing under Structure, windows, language and font under View, and transport, emission, films and devices under Analysis. A dropdown switches sections in the structure panel. Static mode filters periodic neighbours in batches with the same cutoff and summation order.

On Windows, `site-disorder` caps a single process pool at 61 workers. Requests for 126 are reduced without changing frame count, molecule count, model or site order. Multipole integration, parallel EHT and size scans share the limit.

Run `Tools\Install.bat` and confirm `[PASS] Mobilis 2.30.1`. Reuse the original job script. Its initial count can still show the requested value. Check requested and effective limits in the calculation log or the workers field in the result JSON. Use `set MOBILIS_MAX_WORKERS=32` before launching from the same shell to reduce memory demand. Choose a new output prefix for validation to avoid cached site data.

![Mobilis](../../Manuals/Crystal_View.png)

## 2.21.5 · Installation checks, rotation and print rendering · 2026-12-22

Unpack to a new folder. Run `Tools\Install.bat` and wait for `[PASS] Mobilis 2.30.1` and exit code 0. Start `Mobilis.bat`. The installer now installs the bundled application and verifies the imported module path, version and distribution outside the source tree. Missing dependencies require network access. The installation target from the outer folder is `.\App`.

The installer, launcher and command interface prefer MOBILIS_RUNTIME, then the active virtual environment, the per-user 3.13 interpreter and finally the system default. Pass a job interpreter path as the first installer argument to override this selection. Check for stale search paths or local copies if a job loads an older release. Set MOBILIS_DIR to App for jobs requiring a source directory.

Rotation preserves cell edges and highlights. Releasing the mouse cancels pending preview frames. Use Render crystal PNG for an auto-fitted orthographic plate at the current angle. Use the original image export for overlays, annotations or perspective.

Open HOMO / LUMO and load a Gaussian fchk or fch with orbital coefficients. Select spin and a positive isovalue, then Render HOMO / LUMO. Choose transparent background or current view as needed. Each panel is 2200 pixels wide at 600 dpi. The left HOMO and right LUMO share the same scale, view and absolute isovalue. Red and blue denote positive and negative amplitudes. Two individual plates and a JSON record accompany the paired PNG. Choose a new output name.

`Tools\MobilisCLI.bat orbital-fig E:\data\sample.fchk --studio --iso 0.035 --spacing 0.16 --out E:\data\pair.png`

![HOMO / LUMO](../../Manuals/Orbitals.png)

Formamide example at ±0.064, HOMO left and LUMO right.

## 2.21.4 · Launch and folder layout

Extract the complete archive to a new writable directory. Start **Mobilis.bat** in the outer folder. Keep running jobs in their original locations.

| Folder | Use |
|---|---|
| Manuals | Open 09_Start_EN.html for the manual, the tutorials and the release notes |
| Check | 13 verification launchers. Exit code 0 indicates success |
| Examples | Five worked demos. Start with Examples/Reliability_Demo.bat |
| Tools | Dependency setup, command entry, analysis and archiving |
| App | Program, teaching data, tutorials and installation files |

Tools/Install.bat installs dependencies in an existing runtime. Configure Gaussian and ADF under Jobs → Program paths. Enter GROMACS in the `--gmx` field of the command. The built-in demo does not submit quantum chemistry jobs. Run Tools/MobilisCLI.bat from the root. Its working directory is App. Use absolute input paths. Public archives are created one level above the distribution directory.

### Choose a starting point by goal

- **Transport in crystals**　Open Structure & modelling, import the CIF, check cell and neighbours and create the dimers. After transfer integrals and inner reorganization energy, check connectivity and direction dependence under Charge transport. A CIF can also be dropped on Tools/Audit_Network.bat. See [tutorial 02](tutorials_en/02_crystal_mobility.md).
- **Amorphous films**　Prepare site energies and neighbour pairs under Films & morphology. Check frames, molecule numbers, temperature and the origin of the geometries. Use film-outer, film-network and film-uq in this order, and film-ensemble for several independent morphologies. See [Film reliability](RELIABILITY_221.md) and [tutorial 11](tutorials_en/11_film_mobility.md).
- **Photophysics and experiment**　Check structure, charge and state numbers under Emission & excited states. Keep fitted and measured data apart. Practise the database of experiments with Examples/Experiment_Demo.bat; real records need temperature, thickness, field and carrier. See tutorials [04](tutorials_en/04_excited_state_rates.md), [07](tutorials_en/07_mrtadf_workflow.md) and [10](tutorials_en/10_theta_eqe.md).
- **Tools and checks**　Check/Check_Experiment_GUI.bat and Check/Check_Time_GUI.bat need a desktop. Keep the error text, the inputs and the version number if something fails. To archive results, drop a project or run folder on Tools/Pack_Results.bat.

[All tutorials](tutorials_en/README.md) · [Worked examples](tutorials_en/13_examples.md) · [中文教程](tutorials/README.md)

(Developer: Yarui Shi, Anyang Normal University)

Mobilis computes charge-carrier mobilities of organic semiconductors from a crystal structure (CIF) or an MD
morphology. It prepares and reads Gaussian and ADF calculations, contains its own extended-Hückel (EHT), ZINDO/MOO and
polarizable site-energy models, and evaluates Marcus and Marcus–Levich–Jortner hopping (random-walk tensor, exact random
walk on the crystal graph, kinetic Monte Carlo) and transient localization theory. The graphical interface and the
command line call the same functions.

## 2.21.3 · Outer reorganization and provenance

film-outer estimates neat-film outer reorganization from contact frames. film-network and film-kmc support --outer-auto and record parameter origins.

## 2.21.2 · Independent morphologies

film-ensemble reads seeds.json, checks duplicates and protocols, and reports geometric means, intervals and field-resolved comparisons.

## 2.21.1 · Mobility uncertainty

film-uq separates stochastic variation, size drift and GDM sensitivity. Grades describe zero-field numerical stability only.

[Worked example](RELIABILITY_221.md) · 2026-12-22

Run Examples/Reliability_Demo.bat from the package root. The synthetic case uses three independent seeds. Use film-setup --seeds 3 for real runs. Compute each morphology separately and save film_network.json in each seed directory, with distinct random seeds. Pass --plan seeds.json to film-ensemble. Common temperature, chemistry, size grid and protocol are required. Exact duplicate site files are rejected. Verify trajectory independence manually.

Use film-outer --sites sites.csv --pairs pairs.csv --geometry qm --temperature 300 --out check with equilibrated rigid-reference energies. Provide --lam and --lambda-json check_lambda.json to the transport solver, or use --lam and --outer-auto for direct estimation. This asserts rigid equilibrium inputs. Each unique pair uses the variance of its energy gap over contact frames divided by 2kBT. At least five frames by default. Correlated frames may understate sampling error.

Use film-uq --network film_network.json --sigma-delta 5 for a ±5 meV GDM sensitivity scenario. The t interval assumes independent approximately normal log mobilities. At σ/kBT ≥ 5, unresolved size drift or fewer than two networks, grade C indicates order-of-magnitude use. A single morphology is at best B. Grade A requires at least three morphologies, no flags and stability within --tolerance (0.25 by default) for both the upper relative interval width and last two running changes. High-field observables are tabulated separately. Do not interpret grades as experimental validation.

## Version 2.21.0 · Mobility at the measuring conditions

Open **film-network**, choose tof or sclc as the experiment and enter the film thickness (nm) and the voltages (V, minus the built-in voltage) or the fields (V/cm).

    Tools\MobilisCLI.bat film-network --sites film_sites.csv --pairs film_pairs.csv --lambda-json film_lambda.json --rate marcus --sizes 1,2,3 --seeds 6 --experiment tof --thickness 1200 --voltages 20 30 40 50 --out film_network

- Carrier density: tof uses the upper bound εF/(eL) from the capacitor charge (the real density is lower), sclc the mean 1.5 εF/(eL) of the space-charge-limited profile. Give a known density with --density. In a TOF film of 1 µm it is about 1e-6 per site, where filling can usually be neglected.
- Photocurrent transients (tof): every random film has the full thickness and energies that do not repeat along it. The photocurrents of --tof-films films are averaged and the transit time is the intersection of the two tangents of the log–log plot. Compare this column with published TOF values. It takes about half a minute per film and field for 1 µm; 0 skips it. The film must be periodic along z.
- **film-workflow** adds this step at the end with --experiment, --thickness and --voltages.

**film-kmc** --sclc-thickness: the mobility at finite carrier density is corrected. With strong disorder and low field, older results can be more than 10 times too high; repeat them.

**site-conf** --conf-model combined (optional) splits the static conformational σ into the part explained by the orbital levels (slope between molecules times the spread of all molecules) and the rest (spread of the molecule means around the line, minus the part due to the finite number of frames). The direct σ of molecules selected along the level range is too large; this model removes that bias. Use at least 2 frames per molecule and preferably 12 or more molecules. If the bootstrap interval is wider than 20 meV, add molecules with --extend-molecules before using the term in a mobility. The interval is narrow for few molecules: it held the true value in about 55% of synthetic films with 16 molecules. When materials are compared, add the conformational term for all of them or for none. In a check on four common hole transporters the term moved one closer to experiment and another further away, and the overall error did not decrease, so it is off by default.

## Version 2.20.8 · Mobility at the measured field

In the film mobility menu, **film-network** has a new field box (--fields, in V/cm). It reports μ(F) of the largest networks, the ratio to zero field and the Poole–Frenkel slope. Enter the fields of your time-of-flight data and compare point by point. Use several seeds: for strong disorder (σ/kT above about 5) single networks scatter by a factor of 2 or more, and the printed ×/÷ value is the standard error over the seeds.

    Tools\MobilisCLI.bat film-network --sites film_sites.csv --pairs film_pairs.csv --lambda-json film_lambda.json --rate marcus --sizes 2,3,4 --seeds 6 --fields 1.66e5 2.5e5 3.33e5 4.13e5 --out film_net

**bench-ref** --dataset exp4 --detail lists the mCP hole mobility at 1.66e5, 2.50e5, 3.33e5 and 4.13e5 V/cm (columns log10_mu_h@1.66e5 and so on for --results). The column log10_mu_h is the zero-field value extrapolated from these points. **ref-pairs** is the new name of the pair-table comparison.

## Version 2.20.7 · Mobility validation

    Tools\MobilisCLI.bat exp-db measurements.csv
    Tools\MobilisCLI.bat exp-freeze registry.csv predictions.csv --model-id model-v1
    Tools\MobilisCLI.bat exp-validate FREEZE_DIR/frozen.json DB_DIR/mobility.sqlite

Use the actual run directories printed by the first two commands. Input tables are UTF-8 with exact header sets. Use one unique point_id per observation. Record temperature in K, field magnitude in V/cm, thickness in nm, controlled preparation codes, hole or electron, method, DOI, location and extraction (reported or digitized). Enter positive mobility in cm2/Vs or m2/Vs. A digitized point requires a positive absolute uncertainty. Missing conditions are retained for review. The prediction template omits measured values. The optional --base imports an earlier database into a new snapshot.

Register both development and holdout groups with unique material identities and no overlapping scaffold IDs. Use consistent structure identifiers. Predict only the holdout materials. Optional low/high intervals must bracket predictions. Set absolute tolerances before disclosure with --temp-tol, --field-tol and --thickness-tol. Matching defaults to exact conditions. Zero and finite fields are never pooled. Save the complete freeze directory. The hash detects changes against the manifest. An independent custodian must verify the split and timing of disclosure.

The error is log10(predicted/measured). Average absolute errors and squared errors within materials, then equally across materials, taking the square root last for RMSE. At least three matched materials enable a percentile bootstrap of the material-level MAE. Coverage counts measured points within supplied prediction intervals. Experimental errors are displayed but not propagated into the bootstrap. Review exclusions, unused points and protocol-specific scores. Partial runs describe only the matched subset. With no matches the program reports exclusions without drawing a plot.

## Version 2.20.6 · Temporal disorder and tail persistence

Open the film domain, choose the site-energy group and search for **film-time**. Load the demo, run it and use the output folder button to inspect the latest archive. The companion **film-tail** dialog under film mobility uses matching pair vectors and a total reorganization energy. [Full command reference](COMMANDS.md)

    Tools\MobilisCLI.bat film-time mobility_tool/cases/mcp/reference/mcp_sd_sites.csv --quantile 0.05 --draws 999 --seed 42

The demonstration has 250 molecules in four frames. Expect 38.59 meV dynamic RMS, 61.54% adjacent retention and 62.82% expected after frame permutation. See [example plot](../examples/film_time/persistence.png). Examples/Time_Demo.bat runs the example. Check/Check_Time.bat tests the calculation. Check/Check_Time_GUI.bat exercises both dialogs on a desktop.

Use a complete single-species CSV with consecutive integer frame, persistent integer mol, res and E_cation_eV or E_anion_eV. Set --carrier electron for anion energies. Only supply --dt-ps for verified uniform spacing between saved frames. --max-lag counts frames. The lower tail is strictly below the per-frame linear quantile. Ties that alter its expected size stop the calculation.

Frame centering removes common shifts. Squared total RMS splits into the mean-square site average and the mean-square temporal residual, using population denominators within the observed time window. The autocorrelation in lags.csv is the normalized inner product of lagged residual arrays. At each lag inspect origins, endpoint retention, uninterrupted membership at every sampled time and returns after an intervening absence. The latter two fractions add to the first. A run of m observations in episodes.csv spans m−1 recorded intervals. Boundary flags denote censoring. Site membership is distinct from carrier residence.

The shuffled reference preserves the membership count of every molecule. The one-sided p_upper uses a plus-one correction and tests excess adjacent retention under exchangeable frames. Inspect sites.csv, frames.csv, permutations.csv and summary.json together. Account for dependent frames, finite-window demeaning and multiple thresholds before drawing conclusions. Run independent morphologies separately.

## 2 Language

The command line prints help and messages in English. Chinese is selected with
`Tools\MobilisCLI.bat --lang zh <subcommand> ...` or the environment variable `MOBILIS_LANG=zh`; a user who has
switched the GUI to Chinese keeps that setting on the command line. The GUI language is changed in the interface
(`Tools\MobilisCLI.bat gui --lang en`).

## 3 Workflow: mobility tensor of a molecular crystal

| Step | Command | Result |
|---|---|---|
| Neighbour dimers | `crystal X.cif --cutoff 4.0 -o dimers --program gaussian` | `dimers/dimers.json` (groups, translations, point group) and Gaussian inputs `G*_A/B/AB.gjf` with `run_ti.bat/.sh` |
| Reorganization energy | `reorg-gen dimers/G1_A.gjf -o reorg --carrier both`, then `reorg-analyze reorg --json X_lambda.json` | four-point λ, IP, EA |
| Gaussian jobs | `run dimers` (or the batch files) | fchk files |
| Mobility | `mobility --dimers dimers --lam <λ> --carrier hole --dim 3 --cif X.cif --json X_mobility_hole.json` | couplings of each group, rates, random-walk D and μ, tensor symmetrized over the point group; the Deng–Goddard value for comparison |
| Angle-resolved mobility | GUI mobility window, or `mobility --table table.csv --model tensor` (2D for d, theta columns, 3D for x, y, z; the old commands `mobility2d` / `mobility3d` still work) | μ(φ) from the random-walk tensor; `--model wen` gives the formula of Wen et al. |
| Crystal-graph KMC | `kmc X.cif --lam <λ>` | KMC tensor (with field, energetic disorder) |
| Check against exact solutions | `kmc-validate --cif X.cif` | 12 cases with exact mobilities |
| Transient localization | `tlt X.cif --carrier hole` | TLT mobility and effective masses |
| Polarization energies | `polar --cif X.cif --gjf esp/X`, then `polar --cif X.cif --neutral ... --cation ... --anion ...` | P±, solid-state IE/EA, site-energy differences |

Semiempirical couplings (`eht-ti`, `zindo`) can be calibrated against about 20 DFT dimers chosen across the |J|
distribution (`morph --export-dimers --calib-pairs 20`, then `--calibrate`).

## 4 Angle-resolved mobility

For hops of rate W_i along r_i the carrier stays on a site for τ = 1/ΣW and takes hop i with probability P_i = W_i τ.
The diffusion tensor is D = ½ Σ W_i r_i r_iᵀ, and its projection gives μ(φ) = e/(2k_BT) Σ W_i r_i² cos²γ_i cos²(θ_i − φ)
(default). The formula of Wen et al. replaces W_i by W_i P_i; on a one-dimensional chain it gives half of the correct
mobility (`mobility --lam 0.2 --path 5.0,30,2` prints both). The closed formula is exact when every hop has a partner
of the same rate in the opposite direction (molecules on inversion centres); otherwise Mobilis solves the homogenized
rate equations on the crystal graph, the long-time limit of the KMC.

## 5 Output files

* `dimers.json` — dimers of the reference molecule: group, centroid vector, translation, symmetry fingerprint; groups; crystal point group.
* `*_lambda.json` — four-point energies, λ for holes and electrons, IP and EA.
* `*_mobility_hole/electron.json` — for each pathway r, J, rate k and P; D and μ from the random walk; `mobility_DG_cm2_Vs` (Deng–Goddard, for comparison); the tensor and its principal values.
* `kmc_validation.csv` — case, exact μ, KMC μ, statistical error, deviation, z.

## 6 Tests

`tests/run_all.py` runs all test scripts; `--only name.py,name.py` runs some of them. External programs are replaced by simulated executables (`fake_programs.py`,
`fake_adf.py`, `fake_fchk.py`) that write outputs in the formats of Gaussian 16, ADF 2016 and formchk, so every workflow,
including job submission, resumption and collection, runs without licensed software. `examples/test_run` computes transport benchmarks and compares them with stored output.

## 6a Orbital figures, hole–electron analysis, geometry change

`orbital-fig` interpolates the cube 2× (cubic spline), extracts the isosurface by marching cubes with gradient normals and
smooths it (Taubin); the default isovalue encloses 80 % of |ψ|² (`--iso-frac`), so all orbitals are drawn on the same
footing. The overlap ∫|φ_H||φ_L| and the centroid distance are printed: MR-TADF emitters typically give 0.5–0.7 and < 2 Å.
`hole-electron` needs the TD output with the configurations (add `iop(9/40=4)` to print all coefficients); t > 0 means
separated hole and electron (CT). `geom-diff` fits on heavy atoms by default (`--all-atoms-fit`).

## 6b The molecule in its crystal: Hirshfeld surface and crystal-field excitation energies

```
mobilis hirshfeld crystal.cif                         # d_norm map, fingerprints, contact percentages
mobilis embed-gen --cif crystal.cif --out emb         # step 1: H-only optimization + CHELPG (Gaussian)
mobilis embed-gen --out emb                           # step 2: TD in the crystal field and in the gas phase
mobilis embed-gen --out emb                           # step 3: shifts of the excitation energies, ΔEST
```

The Hirshfeld surface is the 0.5 isosurface of w = ρ_mol / Σρ built from spherical free-atom densities; d_norm < 0 (red)
marks contacts shorter than the sum of the van der Waals radii. A large C···C fraction with its fingerprint near
d_i ≈ d_e ≈ 1.8 Å indicates π–π stacking (aggregation, excimers), small C···C with C···H "wings" a herringbone packing.
In `embed-gen` the environment molecules within `--radius` are replaced by point charges at their nuclei; the central
molecule keeps an ordinary wavefunction, so its fchk can be analysed with hole-electron and orbital-fig. Geometry
optimization in the crystal (emission, rates) needs the van der Waals interaction as well: use oniom-gen for that.

## 6c ω tuning, solvent, variable temperature

Tuning is normally done in the gas phase; `--solvent` in omega-gen gives screened tuning, a different scheme.

## 6d Doped films: site energies and exciton hopping

```
mobilis site-charges-gen jobs                     # 17–21: CHELPG charges of S0, S1, T1, cation, anion (after 01)
mobilis film-sites --gro film.gro --species HOST=jobs/mCBP GST=jobs/EMT1 --guest GST \
        --gas GST:IP=6.0,EA=0.3,S1=2.60,T1=2.45 --radius 30
mobilis film-exciton --gro film.gro --species HOST=jobs/mCBP GST=jobs/EMT1 --guest GST \
        --sites film_sites.json --mu-s1 jobs/EMT1/EMT1_02_S1_optfreq.log
```

film-sites: energy change ΔE = film − gas of every sampled molecule (static charges + Thole induction, periodic in x, y);
σ of each state, solid-state IP / EA, trap depths of the emitter in the host and the inhomogeneous FWHM (2.355 σ, also
convolved with `--spectrum`). film-exciton: Förster (S1, point dipoles screened by 1/n²) and Dexter (T1, V = 2 t_H t_L /
ΔE_CT from EHT couplings) Marcus rates between emitters, KMC diffusion coefficient, diffusion length and k = 8πDa.
`polar` remains the tool for crystal polarization energies. For amorphous films use site-disorder → film-couplings → film-lambda → film-kmc (or film-workflow); the older `morph` workflow is superseded but still available.

## 6-0 The interface

The functions are grouped by the result you want, in seven domains, each with its own menu and colour:
**Structure & modelling** (crystal and dimers, intermolecular interactions, orbitals / charges / multipoles, force
fields and MD), **Charge transport** (energy levels and λ, transfer integrals, crystal mobility, transient localization
and bands, dynamic disorder and solid-state polarization), **Emission & excited states** (excited-state calculations,
excited-state character, TADF / phosphorescence rates, spectra, aggregates and energy transfer, chiral and nonlinear
spectra), **Films & morphology** (vapour-deposited and coarse-grained films, orientation, glass transition, site
energies and disorder, film mobility, exciton diffusion), **Devices & optics** (outcoupling and EQE, optical constants,
photoconductivity, stability), **Jobs** (Gaussian / ADF runners, batch jobs and scans, flowcharts, job manager,
program paths) and **Summary & comparison** (reading finished calculations, screening, benchmarks, comparison with
literature and experiment). The menus have three levels (domain → group → page or command); command names follow one
pattern ("Transfer integrals: generate Gaussian inputs", "Mobility: crystal KMC"). Analysis → Module overview
shows all domains as cards. Interactive pages open their own window; every command opens a calculation
window of its own (required parameters first, optional ones folded; Run, Copy command line). The command panel with
all commands (filter by domain) remains available; Help → Find a function (Ctrl+K) also finds old names.

Crystal view: right / left drag rotates, wheel zooms, middle drag pans; *Reset view* fits the structure to the
window. Display options: style, background (dark blue, dark grey, white, light grey, black), perspective, hydrogens,
atom numbers, **hide solvent molecules** and **short contacts** (dashed lines between atoms of different molecules
closer than the sum of their Bondi radii). The cell edges from the origin are coloured a (red), b (green), c (blue).
For figures, use *Hirshfeld surface and publication figures → Single column 8.5 cm / Double column 17.8 cm*
(300 dpi, white background, orthographic projection; the current view direction is kept).
Packing: *Along the π stack* finds the nearest neighbour whose mean plane (fitted to the core atoms) is parallel
within |n·n'| ≥ 0.85 at an interplanar distance of 3.0–4.2 Å and looks down the centroid vector, so the overlap of
the stacked molecules is visible; the log gives the centroid distance, interplanar distance and slip. *Extend along
a / b / c* shows three cells along one axis; *π stack column* shows seven molecules of the stack from the side.
In the neighbour cluster (after *Search dimers*) the dimers are linked to the reference molecule and labelled with
their group, centroid distance and, after *EHT → μ*, J_h and J_e. *Show Hirshfeld surface* draws the surface of the
selected molecule coloured by d_norm (red: contacts shorter than the vdW sum), d_e or d_i.

## 6e Job status and the emitter report

```
mobilis status jobs                                # every job: done / imag / error (reason) / running / stopped / pending
mobilis status jobs --merge-from D:\jobs_serverB   # first copy the finished outputs of the second server
mobilis emitter-report jobs\EMT1 --levels S1=2.60,T1=2.45 --soc S1T1=0.3,S1T2=1.5 \
        --exp k_r=5e7,k_ISC=1e8,k_RISC=1e5,tau_p_ns=5,tau_d_us=30,PLQY=0.95,peak_nm=480,fwhm_nm=30
```

## 6e″ Imaginary frequencies: reopt-gen

```
mobilis reopt-gen EMT3_03_T1_optfreq.out NPB_01_S0_optfreq.log --outdir reopt
```

For every Gaussian opt+freq output with imaginary frequencies, a re-optimization input `<mol>_NNb_<state>_reopt.gjf`
starts from the final structure displaced along the imaginary mode(s) (`--amp`, default 0.1 Å; `--reverse` for the
other direction) with `opt=(readfc,tight)` reading the force constants from the old chk (same folder; with only the
fchk run unfchk first; `--calcfc` if the chk is gone). Two cases: a **symmetric saddle** — the optimization kept a
point group (e.g. Ci for a molecule on a crystallographic inversion centre) and the imaginary mode breaks it —
gets `nosymm` (otherwise Gaussian symmetrizes the start back), and the jobs that use the structure must be redone;
a **flat mode** (C1) is a soft torsion not converged with the default criteria, and only that structure is
re-optimized. `batch1-gen` adds `nosymm` when the start structure itself is symmetric (`--keep-symmetry` to keep the
symmetry), which avoids the symmetric saddle from the beginning.

## 6e⁗ Inputs without a checkpoint: inline-geom

```
mobilis inline-geom MolA/MolA_06_S1geom_soc.gjf MolA/MolA_07_T1geom_soc.gjf
```

An input that continues from another job (%oldchk + geom=check, guess=read, opt=readfc) runs only where that job's
chk is. `inline-geom` writes `<name>_nochk.gjf` (or into `--outdir`, or over the input with `--in-place`) with the
geometry written out, taken from the output (.log / .out) or .fchk named like the %oldchk next to the input
(`--source` for another file). %oldchk, geom=check and guess=read are removed (the SCF then starts from the default
guess: for hard ions add `scf=(xqc)`); opt=readfc is dropped, or becomes calcfc with `--calcfc`; charge,
multiplicity, line endings (CRLF / LF) and anything after the molecule section are kept. A source that did not end
normally, or whose optimization has not converged, is reported. Use it when a job moves between machines — copying a
chk is not possible across platforms, and unfchk can fail between Gaussian revisions.

## 6e‴ Transport inputs and the harmonic check of film-lambda

`mobilis batch1-gen NPB.cif --name NPB --transport --nproc 48 --newline lf` writes the 11 inputs the transport
pipeline reads (01 S0; 04/05 ions from the S0 minimum; 08–11 four-point single points; 12 polarizability; 17/20/21
CHELPG charges). Jobs after 01 read their structure via %oldchk: submit them after the job they name, in the same
folder.

`film-lambda` reports the harmonic λ next to the four-point λ with their ratio (`harmonic_ratio`), the RMSD and the
largest displacement between the neutral and ion minima and the three largest mode contributions. More than 1.5×
apart is reported as a strong deviation, more than 2× as unreliable: aryl torsions of tens of degrees or a
conformational change between neutral and ion are not small harmonic displacements (NPB hole 0.88 vs 0.26 eV; TAPC
electron 13 vs 0.24 eV, RMSD 1.0 Å). λ is always the four-point value when 08–11 exist; the MLJ quantum / classical
split still comes from the harmonic modes and is then indicative. Before the projection, topologically equivalent
atoms of the ion (the H of a methyl group, the ortho atoms of a flipped ring) are relabelled when that lowers the
RMSD and keeps the bond graph.

`risc-rank` gives each Spearman ρ a one-sided permutation p-value (exact up to eight molecules; with four, even ρ = 1
gives p = 1/24), warns when the SOC file belongs to a calculation whose triplets do not correspond by number to the
levels file, and `--dest-exp NAME=ΔE_ST` adds the measured gap as a descriptor.

## 6e′ Ranking k_RISC of a series

```
mobilis risc-rank --mol MolA MolA_V.log MolA_soc.out --mol MolB MolB_V.log MolB_soc.out ... \
        --k-exp MolA=1e4 MolB=1e5 MolC=5e5 MolD=3e4 --ref MolA=A_lit.txt ... --set MolC:T2=2.80
```

## 6f Static disorder of the levels in a film

```
mobilis tadf --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk ... --disorder film_sites.json --disorder-res GST
mobilis tadf ... --disorder sigma:S1=0.05,T1=0.05,T2=0.03,rho=0.95 --disorder-center
mobilis emitter-report jobs\EMT1 ... --disorder film_sites.json
```

A measured transient is the sum over many molecules with different environments. Each site gets its own ΔE_ST and
S1–Tn gaps (k_r ∝ E_S1³); the ensemble transient is analysed like a measurement: τ_p from the prompt decay, the
delayed window starts when the prompt components are below 1% of the delayed intensity, τ_d from a
single-exponential fit over three decades, Φ_p / Φ_d from the time split. Because the delayed decay of a disordered
ensemble is not single-exponential, the intensity-weighted and the initial delayed lifetime are also given; the
resulting range of k_RISC shows how much the extracted value depends on the fit window.
film-sites has no T2 charges: `--t2-shift none` (default) treats T2 as a local MR state without charge
redistribution. Use `--disorder-center` when the levels already refer to the film (measured), so that only the
spread is applied; leave it off for gas-phase (STEOM) levels so that the mean film − gas shift is included.

## 6h Duschinsky rotation and emitters with soft aryl torsions

The default harmonic model maps the final-state modes onto the initial ones with the rectilinear Duschinsky matrix
J = L_fᵀL_i. When a molecule carries freely rotating aryl groups (diphenylamino, N-phenyl, mesityl), the lowest modes
of S0 and S1 are torsions that the rectilinear transformation mixes strongly (|J_kk| far below 1); the
correlation function then broadens the bands far beyond the measured width. Freezing the displacements of these modes
does not help (the width comes from the mixing, not the displacement).

`--duschinsky none` pairs each initial mode with the final mode it overlaps most (an assignment that maximizes
Σ J_kl²) and sets J to the identity; frequency changes and displacements are kept. Combined with `--curvilinear`
(displacements in internal coordinates, so a torsion stays a torsion) this is the recommended model for MR-TADF
emitters with peripheral aryl groups; `emitter-report --vib-model mr` sets both. Compare the resulting width with a
measured spectrum before choosing the model. `modes --duschinsky none
--curvilinear` gives the per-mode λ of the same model. Report which model was used; compare both in the SI.

Since 1.57 the internal coordinates include two linear-bend components for every near-linear unit (C–C≡N, alkynes);
without them the curvilinear displacement of cyano emitters was distorted and the
bands were too broad. Molecules without linear units are unchanged.

**Reading the width.** A vibronic sideband close to the 0-0 peak can sit near half height; the FWHM then jumps by a
factor of two when the sideband's top moves a few per cent (compare the widths at 0.55, 0.50 and
0.45 of the maximum). `spectrum` therefore also prints the main-peak width (the side that runs into a shoulder above
0.4 is replaced by the mirrored half-width of the other side), the widths at 0.55 / 0.45, the shoulders, and a note
when the FWHM is unstable; and the λ of the modes below 200 cm⁻¹ with the broadening they give each vibronic peak
(displaced-oscillator estimate) and the soft modes with S > 0.5. Compare spectra by shape, not by the FWHM alone.

## 6i Energetic disorder and its spatial correlation in a film

```
mobilis site-disorder --gro final_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --frames 10 --out film_sd
mobilis site-disorder --gro final_frames.gro --species HST=jobs/mCBP --mode static --static-corr   # fast screen
```

Every molecule (or `--res`, `--max-sites` per frame) gets the energy change ΔE of film-sites: Δq in the potential of
the permanent charges plus the induction energy of the Thole dipoles (cross and polarization terms), cluster radius
`--radius`, periodic in x, y. Deviations δE are taken from the mean of the same residue, so the offset between host
and guest (a trap) is not counted as disorder. Output per state:

- σ (all values), σ_static (σ of the frame-averaged energy of each molecule) and σ_dyn (fluctuation around the own
  average). Fast intramolecular and packing fluctuations average out during a hop, so the Gaussian disorder model and
  the KMC take σ_static; with few frames σ_static still contains σ_dyn²/N_frames.
- widths of the static, cross and pol terms (which part of the disorder comes from permanent multipoles and which from
  induction).
- C(r) = ⟨δE_i δE_j⟩/σ² by centroid distance; the first shell is cut at the first minimum of the pair distribution
  (`--r-nn` to set it); a correlation length ξ from an exponential fit of the continuous decay after the first shell.
  Dipolar hosts give long-range correlation (correlated disorder model); induction alone gives short-range.
- σ_ΔE of neighbouring sites, compared with √2σ: the hopping rates depend on energy differences, so correlation makes
  the effective disorder smaller than σ suggests.
- the zero-field GDM factor exp[−(2σ/3k_BT)²].

`<out>_sites.csv` lists frame, residue, molecule, centroid and site energies; it is the input for a KMC with the
computed (correlated) energies instead of random Gaussian ones. Use the polarizability and ESP charges of the batch
folders (12, 17–21); with built-in charges the result is only qualitative.

## 6i′ Speed and accuracy of the polarizable site energies

The induced dipoles of a cluster of radius R (≈ 2500 atoms at 20 Å in an organic film) are found by conjugate
gradients. `--r-dd` truncates the dipole–dipole tensor (sparse matrix; the field of the charges stays complete) and
`--r-pol` limits the self-consistent zone, beyond which each atom gets μ = αF from the charges and the inner dipoles,
scaled by (ε + 2)/3ε (Clausius–Mossotti ε from the polarizability density) for the missing mutual screening.

| setting | s per site* | rms deviation hole / electron (meV) |
|---|---|---|
| dense, R = 20 Å | 10.2 | 2.5 / 3.3 |
| r_dd = 10 Å, R = 20 Å (site-disorder default) | 1.05 | 2.8 / 3.2 |
| r_dd = 8 Å, R = 20 Å | 0.73 | 3.3 / 3.2 |
| r_dd = 10 Å, R = 25 Å | 3.2 | 1.6 / 1.4 |
| r_pol = 15 Å, R = 20 Å | 2.0 | 2.5 / 2.6 |
| r_pol = 12 Å, R = 20 Å | 0.67 | 6.7 / 2.7 |

*2 cores; heptacene film at 0.08 atoms Å⁻³, reference dense R = 25 Å, deviations after removing the mean offset
(σ of the reference 17 / 9 meV). The offsets (up to ~0.1 eV) are equal for all sites of one charge: use the dense
solver for absolute solid-state IP / EA (film-sites default), the sparse one for σ, C(r) and the KMC.

## 6j Transfer integrals of a film

```
mobilis film-couplings --gro final_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --frames 10 --out film_j \
        --export-dimers dimers --calib-pairs 20                  # Gaussian projection inputs of 20 pairs
mobilis film-couplings --gro final_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --frames 10 --out film_j \
        --pairs film_j_pairs.csv --calibrate dimers              # after the dimer jobs: J ← k·J_EHT
```

Neighbours: shortest heavy-atom distance below `--cutoff` (4 Å), periodic in x, y. J_eff from the built-in EHT
(overlap-corrected). `--geometry qm` superposes the reference geometry of each species onto every MD
molecule and rotates its orbitals, so J reflects the packing only — the usual choice with a classical force field,
whose intramolecular geometry is not reliable for couplings. `--geometry md` uses the MD coordinates (H atoms needed)
and includes intramolecular motion; J is sensitive to 0.01 Å changes where contributions cancel, so compare both.
`--geometry auto` (default since 1.64.2) uses qm for the species whose MD molecules match the rigid reference and md
for flexible ones (more than 10% of the molecules with a superposition RMSD > 0.5 Å). For flexible molecules such as
TAPC (RMSD 2.5–5.7 Å) the superposed reference overlaps with the neighbours, and qm gives couplings and site energies
that are wrong by up to eV. The RMSD and the geometry chosen are printed per species.

Reported per carrier: rms J and the median |J|; per pair type (host–host carries the transport in a doped film,
host–guest decides trapping and escape); ln|J| = a − β d over the shortest distance d; std(ln J²) over the neighbour
pairs and the GDM off-diagonal parameter Σ = std(ln J²)/√2 (depends on the cutoff: report it); neighbours per molecule
and the fraction of molecules without a pair above 1 meV (isolated sites limit percolation). With several frames,
pairs are followed by molecule indices and image (stable when a molecule crosses the boundary): σ_J/|⟨J⟩| and
⟨J⟩²/⟨J²⟩. Non-adiabatic hopping rates need ⟨J²⟩, which exceeds ⟨J⟩² when J fluctuates (Troisi & Orlandi 2006).

Calibration: EHT gets the shape of J right but not the scale. `--export-dimers` writes the dimers (same geometry as
the EHT) for 20 pairs spread over the |J| range; `--calibrate` fits |J_DFT| ≈ k|J_EHT| per carrier (R² and errors
printed) and replaces the reference pairs by their DFT values. `--scale-h/--scale-e` apply a known k.
Hosts with degenerate frontier orbitals (benzene, triphenylene-type cores) are flagged; use Σ|J|² over the degenerate
set from DFT for them.

`<out>_pairs.csv`: frame, i, j (molecule indices as in site-disorder with the same --species), residues, image,
centroid vector, shortest distance, J_hole, J_electron (meV) — with `<out>_sites.csv` of site-disorder the input of
the KMC step.

## 6k Mobility of a film from computed site energies and couplings

```
mobilis site-disorder  --gro film.gro --species HST=jobs/mCBP GST=jobs/EMT1 --frames 10 --out film
mobilis film-couplings --gro film.gro --species HST=jobs/mCBP GST=jobs/EMT1 --frames 10 --out film_cpl
mobilis film-kmc --sites film_sites.csv --pairs film_cpl_pairs.csv --lam HST=0.16 GST=0.12 --lam-out 0.10 \
        --gas HST:IP=6.1,EA=1.8 GST:IP=5.7,EA=2.6 --fields 1e4 1e5 3e5
```

Site energy of a carrier on molecule i: hole IP_gas + ΔE(cation), electron −EA_gas + ΔE(anion) (ΔE from
site-disorder). The gas-phase values are only needed when hosts and guests are mixed — they set the trap depth.
λ_int per species (pair: the mean), λ_out for the environment (step 4); with `--frame-mode average` (default) the
energies are averaged per molecule (static disorder) and J² per pair over the frames (absent in a frame = 0).

Rates: MLJ at finite temperature (default; one effective mode ħω, `--hw`), Marcus, Miller–Abrahams. The finite-T
form keeps detailed balance; the T = 0 MLJ formula found in many papers does not, and then the carriers do not reach
the Boltzmann occupation — trap release is underestimated by orders of magnitude.

Zero field: single carrier on the network, periodic in x and y. The walk is reversible, so the mobility tensor
follows exactly from the corrector χ of Σ_j π_i k_ij (r_ij + χ_j − χ_i) = 0 and D = ½ Σ π_i k_ij u u (homogenization).
This replaces KMC for the zero-field value: KMC needs very long runs when the occupation sits in a few deep sites
(trap excursions give an MSD offset that MSD/t dilutes only slowly). `--fields` gives μ(F) along x and y from the
exact stationary master equation; `--kmc` adds KMC checks (zero field from the MSD slope).

Diagnostics: equilibrium occupation per species (a guest with 95% of the occupation is a trap), the equilibrium
energy compared with −σ²/kT of a Gaussian DOS, the effective number of occupied sites 1/Σπ² (below ~20 the result
depends on a few sites: take a larger film or more frames), the occupation of the largest connected cluster
(percolation). Controls: μ with all energies of a species equal (effect of energetic disorder) and with the energies
shuffled within each species (effect of the spatial correlation; geometric mean of 5 shuffles).

Limits: in-plane mobility of one carrier, no Coulomb interaction between carriers, no z periodicity (the film is a
slab). Transport across the film and the extraction for TOF / SCLC are step 6.

## 6l Reorganization energies for film-kmc

```
mobilis site-disorder --gro eq_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --out eq
mobilis film-couplings --gro eq_frames.gro --species HST=jobs/mCBP GST=jobs/EMT1 --out eq_cpl
mobilis film-lambda --species HST=jobs/mCBP GST=jobs/EMT1 --sites eq_sites.csv --pairs eq_cpl_pairs.csv --out lam
mobilis film-kmc --sites film_sites.csv --pairs film_cpl_pairs.csv --lambda-json lam.json --fields 1e5
```

Internal λ: four-point λ = [E₊(R₀) − E₊(R₊)] + [E₀(R₊) − E₀(R₀)] from 01, 04, 08, 10 (electron: 01, 05, 09, 11);
without the single points the harmonic value from the normal modes of 01 and 04 / 05 (both shown when available —
a large difference means anharmonic soft modes). Unfinished outputs (no Normal termination) are ignored. MLJ split:
the normal-mode decomposition sorts λ by frequency; modes above `--cutoff-cm` (1000) form one quantum mode with
ħω_eff = Σλ_kω_k/Σλ_k, the rest (torsions, butterfly modes) is classical and added to λ_out in the rate. The
four-point total is split in the same proportions.

Outer λ: nuclear polarization of the film (reorientation, intermolecular vibrations) makes the energy gap of a pair
fluctuate; in linear response λ_out = ⟨δΔE_ij²⟩/2kT. Electronic polarization is instantaneous and already in the site
energies. Use equilibrium frames (e.g. 20–50 snapshots of the final relaxation at T); with 10 frames the variance has
a relative error of ~45%. `--geometry qm` (or `auto` for rigid molecules) in site-disorder keeps the intramolecular
vibrations of the force field (already in λ_int) out of the gap; for flexible molecules `auto` uses the MD coordinates,
and λ_out then contains part of these vibrations. λ_out above 1 eV or σ_dyn above 0.3 eV is flagged as unreasonable. The output also gives σ_dyn and the estimate for uncorrelated neighbours
2σ_dyn²/2kT: their ratio shows how strongly the fluctuations of neighbours are correlated.

Two ensembles (v1.70.1): with `--charged-sites` (site-disorder `_sites.csv` of MD frames in which molecule
`--charged-mol` carries the charge, same numbering as `--sites`) film-lambda also gives, for the neighbours within
`--shell` Å, λ_2ens = ⟨ΔE_ij⟩_charged − ⟨ΔE_ij⟩_neutral and compares it with the linear-response value from the neutral
MD, together with the change of the centroid distances of the first shell (charged − neutral). A difference of more
than 20 % means a nonlinear response of the environment, e.g. the first shell contracting around the ion (Landi et
al., J. Mater. Chem. C (2025), doi:10.1039/D5TC03115J), which the neutral MD alone misses; use λ_2ens or the range as
λ_out. The charged MD must be run by the user (force field of the ion).

Mean shift (v1.70.1): `site-disorder --reference ref.gro` computes the site energies of a reference structure (last
frame; e.g. the minimized crystal or a 0 K film) with the same model and reports Δ⟨E⟩ = ⟨E⟩_MD − ⟨E⟩_ref per residue.
A common shift of all sites leaves the mobility of a one-component film unchanged; it matters for host–guest offsets
(trap depths), injection barriers and the comparison with measured IP / EA.

## 6n One batch file for a film

```
mobilis film-workflow --gro eq_frames.gro --species HST=jobs\mCBP GST=jobs\EMT1 --z-period auto --trim-z 10 \
        --frames 20 --tof-thickness 100 1000 --tof-fields 1e5 5e5 1e6 --sclc-thickness 100 --outdir film_run
```

Writes `film_run\run_film.bat` (GBK, CRLF) with the four commands of 6i–6m: site-disorder (`--geometry auto`, used for
the KMC and for λ_out), film-couplings (prefix `<prefix>_cpl`), film-lambda, film-kmc. A step whose result file
exists is skipped (delete it to recompute); output goes to `film_workflow.log`. `--mobilis-dir` sets the module search path when
Mobilis is not installed; `--nopause` for queues; `--jobs N` runs site-disorder with N worker processes (about the
number of physical cores; identical results). The DFT calibration of the couplings needs the dimer jobs and is
not part of the batch file.

`--preset` (v1.70.1) fills experimental conditions that were not given explicitly: `tof-typical` (TOF at 1 and 3 μm,
1e5, 3e5, 1e6 V/cm; real TOF samples are 1–10 μm, the cost grows with the thickness), `sclc-oled` (SCLC at 100 and
200 nm, ε_r = 3.0, contact barrier 0.2 eV); both together are allowed, and `--z-period auto` is set if none was given.
The values are assumptions; adapt them to the experiment.

## 6o Temperature dependence μ(T)

```
mobilis film-kmc --sites f_sites.csv --pairs f_cpl_pairs.csv --lambda-json lam.json \
        --temperatures 200 225 250 275 300 325 350
```

The exact zero-field mobility at each temperature for the frozen film: site energies, ⟨J²⟩ and λ_out are those of the
MD temperature (λ_out = ⟨δΔE²⟩/2kT does not depend on T for classical fluctuations); the rates (including the Bose
occupation of the MLJ mode) and the Boltzmann occupation change. The result is fitted as experimental μ(T) is:
GDM ln μ = ln μ∞ − (2σ/3kT)², correlated disorder (3σ/5kT)², Arrhenius E_a, and ln μ = a − E_a/kT − (2σ/3kT)²
(three parameters; unstable over a narrow range). Compare the fitted σ with the computed DOS width printed next to
it, and with the σ reported from experimental μ(T): the GDM coefficient holds for Miller–Abrahams rates and
uncorrelated disorder, so with reorganization energy and correlation the fitted σ is not the DOS width. At low T the
carrier relaxes into few deep sites; points with fewer than 20 effective occupied sites (finite size) are left out of
the fits. Lattice checks (test_v89): Marcus without disorder gives E_a = λ/4 − 3/2 k T̄; Miller–Abrahams with
σ = 60 meV gives σ_GDM within 30% of σ; the ratio depends on the disorder realization of a finite lattice, so compare
several realizations. `--rate mlj0` (T = 0 Jortner) shows the effect of the missing detailed balance. Such rates have
no Boltzmann occupation, so the homogenization solution does not apply: since 1.71.2 the zero-field mobility of mlj0
is the linear response of the stationary master equation (central difference at ±10³ V/cm), the network may drift
without a field (|v₀| is printed), and μ(F) is computed from v(F) − v₀. On a 20³ lattice with σ = 60 meV, λ = 0.2 /
0.05 eV and ħω = 0.2 eV, mlj0 gives a 1.5–4.5 times lower mobility than mlj (four realizations).

## 6m Across the film: z periodicity, time of flight and SCLC

```
mobilis site-disorder  --gro film.gro --species HST=jobs/mCBP --z-period auto --trim-z 10 --out f
mobilis film-couplings --gro film.gro --species HST=jobs/mCBP --z-period auto --trim-z 10 --out f_cpl
mobilis film-kmc --sites f_sites.csv --pairs f_cpl_pairs.csv --lambda-json lam.json \
        --tof-thickness 100 1000 --tof-fields 1e5 2.5e5 5e5 1e6 --sclc-thickness 100
```

z periodicity. A deposited film is a slab; transport across it (the device direction) needs a periodic cell along z.
`--z-period box` uses the box of a 3D-periodic MD; `auto` removes the surface layers (`--trim-z`) and stacks the rest
with the largest period at which the top layer touches the shifted bottom layer as often as the molecules touch across
a plane inside the film (heavy-atom contacts < 4 Å) without distances below 2.8 Å (since 1.64.3; slabs thinner than two
spacings use t + d, d³ = A (t + d)/N). The stacking interface is artificial: both commands print the period, the
contacts across the interface against those inside and the shortest distance, and warn below 70%. Rough surfaces of
large, flexible molecules cannot be stacked without either clashes or a gap (TAPC: 1–3 contacts against 83–93); then
μ_zz and TOF measure the interface, and transport along z should come from a 3D-periodic bulk glass (`bulk-run`
frames with `--z-period box`). Use the same options in both commands (the molecule indices of the two CSV files must
match).

Time of flight. The device is the cell repeated to the thickness; carriers start in the bottom 1 nm (not thermalized,
as photogenerated carriers) and are collected at the top. The first-passage moments are exact (sparse linear
systems); the photocurrent comes from the Laplace transform of the master equation, inverted numerically (accurate
to ~10⁻¹² of the peak; the tail below is cut). μ from the mean transit time, from t½ and from the intersection of the
asymptotes (the usual experimental choice for dispersive transients). Thin devices give higher μ (carriers have not
relaxed in the DOS); compare several thicknesses with the experimental one. The same cell is repeated: its disorder
is periodic in z — use a cell thicker than the correlation length.

SCLC. μ(F, n) comes from the mean-field master equation with site exclusion (filling of the tail states raises μ at
high density, the effect behind the extended Gaussian disorder model). The single-carrier device is solved with
drift–diffusion + Poisson using that table and the generalized Einstein relation, ohmic contacts with the Fermi level
`--sclc-barrier` below the centre of the DOS. The J–V curve is then analysed as an experimentalist would: Mott–Gurney
where the slope is ≈ 2, Murgatroyd on the high-voltage part. Compare these extracted values, not the table, with the
measured SCLC mobility. ε_r (default 3.0) and the barrier are assumptions; report them.

## 6g Low-frequency modes in the environment

```
mobilis spectrum --s0 S0.fchk --s1 S1.fchk --t1 T1.fchk --env-cage 100 --env-below 70     # uniform cage (scan ω_env)
mobilis lowmode-env --s0 S0.fchk --traj film_md.gro --res GST --ref gas_md.xyz --below 200 --out env.json
mobilis tadf ... --env-modes env.json            # also spectrum / emitter-report --env-modes
```

The cage is a harmonic restraint ½ Σ κ_k [u_kᵀ(y − y_S0)]² along the S0 modes u_k below the cutoff, added to the
Hessian of every state; each minimum moves towards S0 by (H + K)⁺K(y − y_S0). For one displaced mode this gives
ω'² = ω² + κ and λ ∝ ω²/ω'². `--env-cage ω_env` uses κ = ω_env² for all modes below `--env-below` (one parameter
for sensitivity scans); `lowmode-env` takes κ per mode from the variance of the S0-mode coordinates in MD:
ω_eff² = k_B T/⟨δQ²⟩, and with `--ref` ω' = ω (⟨δQ²⟩_ref/⟨δQ²⟩_env)^½ so that the force field enters only as a
ratio. The trajectory atoms must follow the order of the fchk (film-setup / md-setup build it so).

## 6p Chiroptical spectra, resonance Raman, two-photon absorption, hyperfluorescence (1.67)

```
mobilis chiral --td S0_td.log --fwhm 0.25 --out ecd                          # ECD / UV, g_abs of every state
mobilis chiral --td S0_td.log --cpl-td S1_opt_td.log --s0 S0.fchk --s1 S1.fchk \
               --curvilinear --duschinsky none --out cpl                     # vibronic ECD (state 1) and CPL, g_lum
mobilis ht-read ht_S1                                                         # also writes ht_magnetic.csv
mobilis chiral ... --ht-dipole ht_S1/ht_dipole.csv --ht-magnetic ht_S1/ht_magnetic.csv   # g(E) varies over the band
mobilis rraman --s0 S0.fchk --s1 S1.fchk --gamma-cm 300 --exc 405,450 --out rr
mobilis tpa --dipoles transdipmom.txt --td S0_td.log --nstates 30 --gamma 0.1 --out tpa
mobilis fret --donor-em sens_300K.csv:fluorescence --acceptor-abs MR_abs.csv --acceptor-eps-max 6e4 --plqy 0.9
mobilis hyperfluor --donor-em sens_300K.csv:fluorescence --acceptor-abs MR_abs.csv --acceptor-eps-max 6e4 \
               --sens-json sens_tadf.json --emit-json MR_tadf.json --wt-sens 20 --wt-emit 0.5,1,2,3 \
               --M-host 484 --M-sens 640 --M-emit 590 --density 1.15 --dexter-k0 1e9 --excitation electrical
```

**chiral.** Gaussian prints μ, the magnetic moment m and R in both gauges for every TD state. The factor between μ·m
(a.u.) and the printed R(length) is read from the same output, so the vibronic R(E) keeps Gaussian's sign convention.
With constant moments (Franck–Condon) g(E) is the same over the band; Herzberg–Teller derivatives of μ and m (ht-gen
--kind dipole on the S1 fchk, then ht-read) make it vary, and the band value ∫ΔI/∫I is what a CPL spectrometer
reports. Use the same vibrational model as for `spectrum` (for emitters with soft aryl torsions `--curvilinear
--duschinsky none`).

**rraman.** Independent displaced oscillators of the ground-state modes (Huang–Rhys factors of the S1 → S0 pair),
T = 0, Franck–Condon (A-term) mechanism. Γ (Lorentzian half width) sets how far the excitation profiles extend; the
short-time column of the output (∝ ω²Δ²) is the pre-resonance limit. Frequency changes, Duschinsky mixing and
Herzberg–Teller (B-term) scattering are not included.

**tpa.** The table holds `i j μx μy μz` for all pairs i ≤ j (0 = ground state; i = j: state dipoles, needed for the
Δμ term) and, in the 0 → n rows, the excitation energy. Converge the result in `--nstates`; TD-DFT state dipoles are
the main source of error (Beerepoot et al., PCCP 17, 19306 (2015)). σ uses N = 4 (single beam) and a Lorentzian of
half width `--gamma`.

**fret / hyperfluor.** R0 is printed for the given Φ_D; the kinetics use the intrinsic form k_FRET = k_r,D κ² A/r⁶
(Φ_D = 1), so ISC and RISC of a TADF sensitizer are counted once, in the rate equations. κ² `static` samples the
orientations of both transition dipoles (rigid film); `--theta-d/--theta-a` impose the horizontal dipole ratios.
The Dexter rate is not determined by the spectra: scan `--dexter-k0`. Transient PL (τ_p, τ_d) is always for optical
excitation of the sensitizer; the yields follow `--excitation`. Exciton migration among sensitizers, back transfer
and annihilation are not included.

## 6q OLED: colour, energy levels, refractive indices, bond dissociation, evaporation, phosphorescence (1.68)

**color.** The spectrum must be a power spectrum per nm for colorimetry; `spectrum` writes photon counts per energy,
which `--quantity auto` converts. The angular spectra use the dipole model of outcouple at `--wl-points` wavelengths
of the band (Θ, emitter position and nk files as there); I(θ) is the radiant intensity per solid angle in air.

**device-diagram.** The built-in levels are typical literature values (they differ by 0.2–0.3 eV between
measurements); give your own table with `--levels` (CSV with columns name, homo, lumo, t1, s1, wf, role, cgl). Steps
from the electrodes assume vacuum-level alignment and are listed, not judged.

**refractive.** With `--film`, the geometry of the polar job is fitted onto every molecule (atom order of
film-setup), so the tensor needs the same frame as the geometry: use the Gaussian output (archive entry) or the fchk.
The static polarizability gives n in the long-wavelength limit.

**bde-gen / bde-read.** The fragments use the method of the parent jobs (opt+freq by default, so BDEs are enthalpies
at 298 K when every output has frequencies). Single-atom fragments get their atomic ground-state multiplicities; a
proton has E = 0. BDE(S1/T1) = BDE(S0) − E_ad (fragments in their ground states).

**phosphor.** The three lowest SOC states are taken as the T1 sublevels; k_i = n² · 0.667 ν̃² f. With measured τ(T)
the five-parameter fit needs at least six temperatures, including some below 20 K for ZFS of tens of cm⁻¹.

## 7 Command reference

[Command options](COMMANDS.md)

## Descriptors, screening and literature benchmarks (v1.71.0)

Commands added for reproducing five published studies (Scherer AEM 2024, Lin npj Comput.
Mater. 2021, Lin Front. Chem. 2021, Markina AEM 2021, Mondal Chem. Phys. Rev. 2021):

  (window a, default 200 K) and the Patrone hyperbola; bootstrap errors and a figure. With a bulk.json, the unbinned
  cooling curve `anneal_rho_T.xvg` in the same folder is read in 5 K bins; a window that leaves too few windows in the
  temperature range is reduced (printed), and a hyperbola whose T0 sits at the end of the data is rejected with the
  reason (the melt or glass branch is still curved: extend the range with bulk-setup --T-melt). `tg-calib` fits
  Tg_exp = a + b·Tg_sim over several molecules with leave-one-out error (simulated Tg is ~50–100 K too high at MD
  cooling rates).
- `order` — orientation order parameters S = ½⟨3cos²θ − 1⟩ of the long axis, short axis and plane normal along z
  (depth profile, trimmed surfaces). `order-model` fits S(T_sub) = [S_f + ηS_u]/(1 + η), η = A·exp(−ΔU/kT) and
  predicts S at another deposition rate (`--rate-factor`).
- `multipole` — dipole and Buckingham quadrupole (centre of mass, principal axes, Qπ = Θ_normal) from a Gaussian log
  (density) or from charges; `film-dipoles` — net dipole per molecule in a film and the orientation of the dipoles.
- `ct-number` — Löwdin CT number and participation ratio for donor / acceptor fragments from fchk + TD
  log, ΔE_ST and the near-triplet (T_n within ±0.2 eV of S1 with a different CT character) rule. `fmo-ratio` —
  R = (LUMO_A − HOMO_A)/(LUMO_A − HOMO_D) style frontier-orbital ratios (`--donor=-5.5,-1.0` for negative values).
- `omega-gen --eps --eps-inf` — screened ω tuning with a generic PCM; `omega-read --j-form l1` uses |J_IP| + |J_EA|.
- `screen` — rule-based screening of JSON / CSV results (`IE<=6.2 EA>=2.0 dEST<0.1 ...`, presets
  `tadf-single-layer`, `trap-free-film`), ranking, CSV and figure; unknown quantities fail only with `--strict`.
- `bench-ref` — literature reference data (Mondal 2021 Tables I–III, Scherer 2024 Table 1, Lin 2021 CzDBA): writes
  the table and compares your results with experiment and with the published simulation.
  `--dataset exp4` (v1.93.0): measured values of TAPC, NPB, CBP and mCP (μh, μe, σh, film IE, T1, ΔE_ST, Tg, order
  parameter S, surface-potential slope), each with method, conditions and source; `--detail` lists them,
  `--detail --write DIR` writes `ref_exp4_sources.csv`. Where sources disagree the comparison also reports whether
  your value lies inside the measured range (log scale for mobilities). Empty entries mean no checkable source.
- `site-disorder --gas RES:IP=…,EA=… --onset-k 2` — solid-state level table as in Mondal 2021 Table II: electrostatic
  and induction shifts, mean level, σ and the onset IE − kσ / EA + kσ for comparison with UPS / PESA / IPES.

Not in the GUI yet; use the command line.

### tg-fit

### tg-calib

```text
usage: mobility_tool tg-calib [-h] [--ref [REF ...]] [--table TABLE] [--predict [PREDICT ...]] [--out OUT]

options:
  -h, --help            show this help message and exit
  --ref [REF ...]       reference compounds: name=Tg_MD:Tg_exp, Tg_MD=Tg_exp or tg-fit.json=Tg_exp (K; suffix C for
                        °C)
  --table TABLE         csv with name, Tg_sim, Tg_exp (K) or Tg_sim_C, Tg_exp_C (°C)
  --predict [PREDICT ...]
                        computed Tg of new compounds (K, or suffix C)
  --out OUT             prefix of the JSON and figure
```

### order

```text
usage: mobility_tool order [-h] [--resname RESNAME] [--atoms ATOMS] [--frames FRAMES] [--trim-bottom TRIM_BOTTOM]
                           [--trim-top TRIM_TOP] [--slabs SLABS] [--T T] [--out OUT]
                           film

positional arguments:
  film                  film structure (.gro / .pdb, several frames allowed)

options:
  -h, --help            show this help message and exit
  --resname RESNAME     residue name (default: the most common one)
  --atoms ATOMS         atom numbers within the residue for the axes, e.g. the conjugated core 1-24 (default: heavy
                        atoms)
  --frames FRAMES       frame numbers (0-based), e.g. 0,5,10 (default: all)
  --trim-bottom TRIM_BOTTOM
                        leave out this many nm above the lowest centroid
  --trim-top TRIM_TOP   leave out this many nm below the highest centroid
  --slabs SLABS         slabs of the depth profile
  --T T                 deposition temperature / K (stored for order-model)
  --out OUT             prefix of the JSON
```

### order-model

```text
usage: mobility_tool order-model [-h] [--Sf SF] [--Su SU] [--T-pred T_PRED] [--rate-factor RATE_FACTOR] [--out OUT]
                                 table

positional arguments:
  table                 table T / K, S (two columns)

options:
  -h, --help            show this help message and exit
  --Sf SF               fix the order parameter of flat-lying molecules
  --Su SU               fix the order parameter of standing molecules
  --T-pred T_PRED       temperatures / K for predictions, e.g. 300,320
  --rate-factor RATE_FACTOR
                        deposition rate changed by these factors, e.g. 1e-3,1e-6
  --out OUT             prefix of the JSON and figure
```

### multipole

```text
usage: mobility_tool multipole [-h] [--source {density,charges}] [--out OUT] logs [logs ...]

positional arguments:
  logs                  Gaussian outputs (single point or optimization)

options:
  -h, --help            show this help message and exit
  --source {density,charges}
                        moments printed by Gaussian (electron density) or from the atomic charges of the output
  --out OUT             JSON (one file) or csv prefix (several files)
```

### film-dipoles

```text
usage: mobility_tool film-dipoles [-h] --charges CHARGES [--resname RESNAME] [--frames FRAMES] [--gas GAS] [--out OUT]
                                  film

positional arguments:
  film               film or bulk structure (.gro / .pdb)

options:
  -h, --help         show this help message and exit
  --charges CHARGES  Gaussian output with ESP charges, or a list of charges in the atom order of the residue
  --resname RESNAME  residue name (default: the most common one)
  --frames FRAMES    frame numbers (0-based) (default: all)
  --gas GAS          Gaussian output of the isolated molecule for the gas-phase dipole
  --out OUT          prefix of the JSON and figure
```

### ct-number

```text
usage: mobility_tool ct-number [-h] --frag FRAG [FRAG ...] [--states STATES] [--tn-window TN_WINDOW] [--tn-dct TN_DCT]
                               [--out OUT]
                               fchk log

positional arguments:
  fchk                  fchk of the ground state of the TD calculation
  log                   Gaussian TD output (singlets, triplets or 50-50)

options:
  -h, --help            show this help message and exit
  --frag FRAG [FRAG ...]
                        fragments NAME=atoms, e.g. core=1-24 arms=25-80 (atoms not listed form the fragment 'rest')
  --states STATES       state numbers, e.g. 1-6 (default: all)
  --tn-window TN_WINDOW
                        |E(S1) − E(Tn)| window / eV
  --tn-dct TN_DCT       minimum |CT(S1) − CT(Tn)| of the rule
  --out OUT             prefix of the JSON
```

### fmo-ratio

```text
usage: mobility_tool fmo-ratio [-h] --donor DONOR --acceptor ACCEPTOR [--out OUT]

options:
  -h, --help           show this help message and exit
  --donor DONOR        fchk / Gaussian output of the donor fragment, or HOMO,LUMO in eV (negative numbers:
                       --donor=-5.5,-1.0)
  --acceptor ACCEPTOR  fchk / Gaussian output of the acceptor fragment, or HOMO,LUMO
  --out OUT            JSON file
```

### screen

```text
usage: mobility_tool screen [-h] [--table [TABLE ...]] [--collect [COLLECT ...]] [--name-regex NAME_REGEX]
                            [--preset [PRESET ...]] [--rule [RULE ...]] [--el-shift EL_SHIFT] [--tn-window TN_WINDOW]
                            [--tn-dct TN_DCT] [--strict] [--sort SORT] [--descending] [--top TOP] [--out OUT]

options:
  -h, --help            show this help message and exit
  --table [TABLE ...]   csv with name and the quantities (IE, EA, S1, T1, CT_S1 …)
  --collect [COLLECT ...]
                        folders (or files) with ct-number, multipole and omega-read JSON outputs
  --name-regex NAME_REGEX
                        regular expression for the molecule name in file names
  --preset [PRESET ...]
                        rule sets: tadf-single-layer, trap-free-film
  --rule [RULE ...]     rules, e.g. 'IE<=6.2' 'dEST<0.1' 'dipole<2'
  --el-shift EL_SHIFT   EL maximum = S1 − shift (eV; 0.266 in Lin 2021)
  --tn-window TN_WINDOW
                        near-triplet window / eV
  --tn-dct TN_DCT       near-triplet minimum |ΔCT|
  --strict              a quantity that is not known fails the rule
  --sort SORT           rank the molecules by this quantity, e.g. dest
  --descending          largest value first
  --top TOP             rows printed
  --out OUT             prefix of the csv and figure
```

### bench-ref

```text
usage: mobility_tool bench-ref [-h] [--dataset {mondal2021,scherer2024,lin2021tadf}] [--results RESULTS] [--list]
                               [--write WRITE] [--out OUT]

options:
  -h, --help            show this help message and exit
  --dataset {mondal2021,scherer2024,lin2021tadf}
                        reference data set
  --results RESULTS     csv with name and quantities (see --list)
  --list                list the data sets and their quantities
  --write WRITE         with --list: write the data sets as csv into this folder
  --out OUT             prefix of the JSON and figure
```

## CT pairs and correlated IP / EA (v1.72.0)

- `polar --pair` (or `--pair-only`, which skips the site energies): binding energy of an electron–hole pair on two
  molecules of the crystal vs their centroid distance, E_bind(d) = E_coul + E_ind. The static and cross terms of the
  two carriers cancel in linear response, so only the direct Coulomb term of the two charge distributions and the
  mutual screening by the induced dipoles remain. The induction beyond the cluster radius, +(1 − 1/ε)e²/R with ε from
  Lorentz–Lorenz, is added (the raw cluster value is kept in the CSV column `E_ind_cluster_eV`). Prints an effective
  ε of the screened-Coulomb fit; with `--ip-gas` and `--ea-gas` also E_CT(d) = IE_solid − EA_solid + E_bind(d).
  Outputs `<out>_pairs.csv` and `<out>_pairs.png`. Typical settings: `--pair-r 18–22 --pair-dmax 10–12`.
  (lowest root; `--eom-ea-sign attach` takes EA = −root, `affinity` takes the root itself: check once against a
  ΔSCF EA). `--compare B3LYP=dir1 wB97XD=dir2 …` puts finished reorg-gen folders of several functionals in one table
  with the EOM values and the deviations from the reference; `--out` writes the CSV.

## Interface (v1.75.0)

- Ctrl+K (Help → Find function) searches pages and commands by name, command, option or keyword; Enter opens it.
- Help → What's new lists the features of recent versions with an Open button for each.
- In a command window the required arguments come first, then the main options of that command; other options are
  folded. Options added in recent versions are marked "(new)". Values are remembered per command ("Restore defaults"
  clears them). After a run the new files are listed and "Open output folder" opens the folder.
- IP/EA page: EOM-CCSD reference (ipea --eom-ip/--eom-ea) and multi-level comparison (ipea --compare).
- Polarization page: electron–hole pair binding energy (polar --pair) with the crystal and charges of the page.

## Excited-state tracking, diabatic couplings, large networks (v1.76.0)

The complete list of commands and options is generated from the program in [COMMANDS.md](COMMANDS.md)
(Chinese: [COMMANDS_zh.md](COMMANDS_zh.md)).

- `state-track opt.log [--write-restart fix.gjf]`: checks an excited-state optimization for root flipping. Each set
  of excited states is matched to the previous one by the overlap of the excitation vectors (only the printed
  configurations; add `IOp(9/40=3)` to print more when the note about the printed weight appears). A flip is reported
  with the step and the root that continues the original state; the restart input uses the geometry before the flip
  and the same route with `root=m`. Several outputs (`state-track f1.log f2.log …`) are treated as consecutive steps.
  `--select bright --mult Singlet`, `--select match --ref fc.log:2`, `--select ct --fchk x.fchk --frag D=1-20 A=21-40`
  pick a state in the last set.
- `diabat x.fchk td.log --states 1-3 --frag D=1-20 A=21-40 [--method fcd|gmh|both] [--ground]`: diabatic energies and
  LE / CT couplings. Δq = q(D) − q(A) of each diabat tells local (≈ 0) from charge-transfer (≈ ±2) states. Closed-shell
  ground states; the excitation vectors are used in the Tamm–Dancoff form. `--dipoles table.txt` (rows `i j μx μy μz`
  in e bohr, 0 = ground state) replaces the point-charge dipoles of GMH; `--axis x,y,z` sets the transfer direction.
- `film-network --sites F_sites.csv --pairs F_pairs.csv --lam 0.2 --lam-out 0.1 [--sizes 1,2,3,4 --seeds 3]`: μ of
  tiled networks with regenerated disorder; the figure shows μ(L) with the range over the random networks, the
  uncorrelated control and the fitted C(r). Use the μ∞ line when the change between the two largest sizes is below
  10 %; otherwise add a larger size. `--couplings keep` copies the couplings with the tiles; `--corr a,ξ` imposes a
  correlation instead of the fit.

## Distributed multipoles in the polarizable site energies (v1.77.0)

`polar --multipoles mol.punch` (crystal) and `morph --site-energy polar --multipoles mol.punch` (MD morphology) read
atom-centred multipoles of the neutral molecule from a multipole punch file (charge, dipole and quadrupole are used; higher
ranks are ignored; positions in bohr unless the file says `Units angstrom`). The atoms are matched to the monomer, the
multipoles are rotated onto every molecule by the best fit, and they replace the neutral charges in the permanent
field and in the potential at the carrier (static and cross terms). The carriers keep their Δq charges, and the Thole
induction is unchanged. Use it when the molecule has no dipole and the site-energy spread comes from quadrupoles.
The run prints the total charge and dipole of the multipoles and the RMSD of the atom match (check it is small).
In films on MD coordinates (flexible molecules, `--geometry md`), each atom's dipole and quadrupole is rotated with
its own local frame (the atom and its bonded neighbours) from v1.98.4, so the multipoles follow the torsions; for a
rigid molecule this is the same as rotating the whole molecule.

## Unlike-molecule hopping rates (v1.78.0)

- `film-kmc ... --rate mlj2 --lam-split HST=0.071,0.083 GST=0.102,0.088`: λ1 (neutral relaxation) and λ2 (ion
  relaxation) of each species are the two halves printed by `reorg-analyze` / `ipea`; `--lam` keeps giving the total
  quantum part (λ1 + λ2, or the film-lambda JSON with its quantum / classical split) and `--hw` the effective mode.
  Species without `--lam-split` take λ1 = λ2 (then mlj2 equals mlj). Use it for host–guest films, where the donor and
  acceptor of a hop are different molecules; for a single species the forward and backward rates are the same as with
  mlj. `--lam-out` must be finite (as with mlj).

Films (v1.79.0): `site-disorder` and `film-sites` take `--multipoles RES=file.punch` per residue (e.g.
`--multipoles TMBT=tmbt.punch`). The multipole charges replace the neutral charges of that species; dipoles and
quadrupoles are rotated onto every molecule and added to the permanent field and to the potential at the carrier, in
both `--mode static` and `--mode full`. Compare σ with and without `--multipoles`: for quadrupolar hosts the
difference is the quadrupole contribution to the energetic disorder.

## Many carriers with Coulomb repulsion (v1.80.0)

`film-kmc` follows one carrier; its `--sclc-fracs` option gives μ(n) in mean field, where carriers interact only
through the average occupation of each site. `film-kmc-mc` puts the carriers in explicitly:

```
mobilis film-kmc-mc --sites film_sites.csv --pairs film_pairs.csv --lam 0.25 --lam-out 0.1 \
        --carrier hole --fractions 0.001,0.003,0.01,0.03 --field 1e5 --eps-r 3
```

A hop of carrier c from i to an empty site j has the driving force ΔG = ε_j − ε_i − qF·r_ij + ΔE_C, where ΔE_C is the
change of its Coulomb energy with all other carriers, (e²/4πε₀ε_r)(1/r − 1/r_c) per pair within the cut-off r_c
(minimum image in the periodic directions). Rates are those of film-kmc for the chosen `--rate` (tabulated against ΔG
for each pair of species, so the shifted driving force of every hop is exact). Each density is run twice, with and
without the Coulomb term, and compared with the mean-field μ(n); the single-carrier value at the same field is the
reference line of the figure.

| Option | Meaning |
|---|---|
| `--fractions` | carriers per site; 10⁻³–10⁻² is typical of OLED transport layers |
| `--field`, `--direction` | drift field (V/cm) along a periodic direction of the film box (default x) |
| `--eps-r`, `--r-cut` | screening of the repulsion; cut-off (default 30 Å or half the box) |
| `--steps` | hops per run; the first half is relaxation into the deep states |
| `--tile` | supercell of the film (default: at least 8 carriers at the lowest density) |

Output: `<prefix>.json` (all rows, errors, mean site energy of the carriers) and `<prefix>.png` (μ against n/N). When
the explicit exclusion-only curve and the mean-field curve agree, the mean-field μ(n) used for SCLC fits is adequate;
the gap between the Coulomb and exclusion-only curves is the effect of carrier repulsion. Opposite charges
(recombination, bipolar transport) are not included.

## Refractive-index dispersion and depth profile (v1.81.0)

- `refractive ... --e0 4.2 --lam 380:800:20` gives n̄, n_o, n_e and Δn at each wavelength from
  α(ω) = α(0)/(1 − (ħω/E0)²). E0 is the effective oscillator energy, close to the first strong absorption band (e.g.
  the brightest low-lying TD-DFT state); the model holds only below the absorption edge, and wavelengths at or above
  E0 are refused. Compare with ellipsometry n(λ). With `--e0`, `--write-nk` writes n_o(λ) and `--write-nk-e` writes
  n_e(λ) for outcouple.
- `refractive ... --film film.gro --profile 10` splits the film into 10 Å slices along the normal and gives the local
  number density, n_o, n_e and Δn of each slice (`<out>_profile.csv`); slices with fewer than 3 molecules per frame
  (the surfaces) are skipped. Use it to see whether the orientation and density of the top layers differ from the
  bulk of a deposited film.

## Holes and electrons with recombination (v1.82.0)

```
mobilis film-kmc-mc --sites film_sites.csv --pairs film_pairs.csv --gas HST:IP=5.9,EA=2.4 EML:IP=5.4,EA=2.9 \
        --lam HST=0.20 EML=0.15 --lam-out 0.1 --carrier both --fractions 0.001,0.003,0.01 --eps-r 3
```

Holes and electrons hop on their own networks (cation and anion site energies, hole and electron couplings) and feel
each other through the screened Coulomb energy (attraction between opposite charges). An electron and a hole on
neighbouring molecules recombine immediately (`--k-rec 0`, the default) or with the rate `--k-rec` (s⁻¹); the pair is
then put back at random free sites, so the densities stay fixed as in a device under steady injection.

| Output | Meaning |
|---|---|
| `mu_hole_cm2_Vs`, `mu_electron_cm2_Vs` | drift mobilities in the presence of the other carrier |
| `gamma_cm3_s` | recombination coefficient γ = R / (n_h n_e) |
| `gamma_ratio` | γ / γ_L with γ_L = e(μ_h + μ_e)/(ε₀ε_r); below 1 means reduced (non-Langevin) recombination |
| `exciton_sites` | fraction of recombinations by molecule of the hole / molecule of the electron, e.g. `EML/EML`, `EML/HST` |

The Coulomb capture radius e²/(4πε₀ε_r kT) is about 190 Å for ε_r = 3 at 300 K. When it exceeds the cut-off (half the
box) the program says so: use a larger `--tile`. Densities are per sign (holes per site = electrons per site).

`film-workflow --rate mlj2` writes `film-kmc --rate mlj2` into the batch file; film-kmc then takes λ2/λ1 per species
from the four-point λ1, λ2 of film-lambda (`--lambda-json`), unless `--lam-split RES=λ1,λ2` is given.

## Torsion scans and force-field fitting (v1.83.0)

1. `torsion-gen opt.log --atoms 5,6,11,12` writes a Gaussian relaxed scan of that dihedral (36 points every 10°,
   `--step` to change; B3LYP-D3BJ/6-31G(d) by default).
2. `torsion-fit --qm scan.log --atoms 5,6,11,12 --out tors` reads the optimized points (dihedral from each geometry),
   fits `--terms 4` cosine terms and writes `tors.itp` with the `[ dihedrals ]` line (Ryckaert–Bellemans, function 3;
   with `--asym` sine terms are added and function-9 terms are written instead), `tors.json` and `tors.png`.
   For a force field that already has other terms on this rotation, compute the MM profile with this torsion switched
   off (same scan geometries, kJ/mol) and pass it with `--mm`: the fit is then QM − MM.
3. The output lists the barrier, the minima and their Boltzmann populations at `--temp`. A low barrier means a floppy
   torsion and conformational disorder in the film (wider site-energy distribution, broader spectra); check that the
   MD film reproduces these populations.
Tables (φ, E) from other programs are accepted with `--unit hartree|kj|kcal`.

## Force-field charges and coarse-grained models (v1.85.0)

**ff-charges.** `ff-charges --itp mol.itp --charges esp.log --out mol_esp.itp` puts the QM charges into the itp.
The atoms are matched by the bond graph, so the QM job may use any atom order. Equivalent atoms (e.g. the three H of
a methyl group) are averaged, `--scale` multiplies all charges, and the total is made integer (`--total` for ions).
The printed dipole of the new charges at the QM geometry should be close to the QM dipole. Charges from a
partitioning program are read from lines `element x y z q`.

**Coarse-grained models.**
1. `cg-map mol.xyz --gro aa_md.gro --out mol_cg` maps the molecule onto beads (one per ring by default,
   `--ring-beads 2|3` for finer models, `--mapping file` for your own beads) and the all-atom frames onto CG frames.
2. `cg-bonded --mapping mol_cg_mapping.json --gro mol_cg.gro` gives harmonic bonds and angles by Boltzmann inversion
   and writes `mol_cg.itp`. Bimodal distributions are flagged; `--k-max` caps very stiff bonds.
3. `cg-ibi --mapping mol_cg_mapping.json --target mol_cg.gro --out ibi` writes start potentials (−kT ln g) as
   tables. Run the CG MD with them, then `cg-ibi --state ibi/ibi_state.json --current cg_md.gro --pressure P`
   updates the potentials; repeat until the RDF deviation stops falling and the density is right. `nonbond_params.itp`
   holds 12-6 fits for runs without tables.
The CG model runs much faster than the all-atom one, which makes slow processes (vapour deposition, Tg) reachable;
the CG dynamics is faster than the real one, so time and cooling rates need a scaling factor.

## Coarse-grained deposition, back-mapping and absorption-aware indices (v1.87.0)

**From the CG model to a film.** After cg-map, cg-bonded and cg-ibi:
1. `cg-speedup --aa mapped_aa.gro --cg cg_md.gro --mapping mol_mapping.json` gives the time-scale factor s.
2. `film-setup --cg --guest-itp mol_cg.itp --guest-geom mol_mapping.json --nonbond cg_ibi/nonbond_params.itp
   --speedup s --T-sub 300 --tg-exp 400 --tg-model 430 --outdir cgfilm`, then `film-run cgfilm`.
   With `--tg-exp` and `--tg-model` the temperatures are scaled to the same T/Tg in the model.
3. `cg-backmap cgfilm/final_frames.gro --species NAME=mol_mapping.json,mol.itp --library aa_md.gro --out bm --run`
   puts the best-fitting all-atom conformer on every CG molecule, minimises and relaxes; then
   `theta --film bm/relax.gro`, `refractive --film bm/relax.gro`, `film-sites`.
Check that the CG density and RDFs match the all-atom ones (cg-ibi) before trusting orientations; the bead-fit RMSD
reported by cg-backmap should stay below about 1 Å.

**n and k from excited states.** `refractive --polar polar.log --td td.log --film film.gro --density 1.1
--lam 350:800:5 --write-nk n_o.nk --write-nk-e n_e.nk` adds the absorption bands of the TD states (Lorentz width
`--gamma`, default 0.15 eV) to the static polarizability. The part of α(0) not covered by the computed states is one
oscillator at `--e-bg` (default 1.5 × the highest state); compute enough states (e.g. 20–30) so that the covered
fraction printed is large. In-plane (o) and out-of-plane (e) k show the orientation of the transition dipoles; the
tables carry k for outcouple.

**Surface potential of a deposited film.** `gsp --film-dir film --eps 2.9 --thickness 100` reads final_frames.gro
and the charges of the film directory and prints the spontaneous orientation polarization P_z, the dipole order
⟨μ_z⟩/⟨|μ|⟩ (0 for random orientation), the slope of the surface potential in mV/nm and the potential of the
simulated film. The MD charges are not polarizable: the bare potential is divided by the electronic permittivity
`--eps` (≈ n̄² from refractive). V > 0 means the dipoles point on average away from the substrate. Kelvin-probe
data of vapour-deposited films (typically tens of mV/nm for polar molecules) can be compared directly; the value
depends on the deposition temperature and rate, so compare films made under matched conditions (film-setup
--tg-exp --tg-model).

**TSL glow curves.** `tsl --energies sites.csv --column E_h_eV --flip --density 1.1 --mw 600 --exp measured.txt`
turns computed site energies into a density of states and simulates a TSL experiment: excitation at `--t0` (5 K),
a dwell (`--dwell`), heating at `--beta` K/s. Released carriers recombine with probability `--p-rec` or are
retrapped below the transport energy, so the population keeps relaxing while the film warms up. The output gives the
peak temperature, the half width, the apparent initial-rise energy and, with `--exp`, the Gaussian σ that puts the
peak at the measured temperature. Deep states must have low energies: for hole energies taken as IE use `--flip`.
The localization length `--alpha` and `--nu0` shift the peak; keep them fixed within a series of materials and
compare peak shifts rather than absolute temperatures first.

## Thermal motion from experiment, band anisotropy and experimental checks (v1.94.0)

**Dynamic disorder from measured displacement parameters.** Most single-crystal CIFs contain anisotropic
displacement parameters U_ij, the measured thermal motion of every atom. `adp-disorder` fits the rigid-body
translations and librations (TLS) of each molecule, scales them to the target temperature and samples them with
the built-in EHT couplings:

    Tools\MobilisCLI.bat adp-disorder pentacene_RT.cif --temp 300 --tlt

The output gives σ_J of every pair between two bounds (librations only: neighbours translate together; independent
molecules: out-of-phase motion), the motions that dominate (long-axis sliding, normal translation …) and σ/J̄ for
`tlt --sigma`. Use a room-temperature CIF when possible; at 100 K the zero-point motion makes the scaled amplitudes
too large. Molecules with flexible side chains give a large TLS residual (a warning is printed).

**Band anisotropy map.** `tlt-map crystal.cif --plane ab` finds the strongest triangle of couplings in the transport
layer and reports J̄, Θ, φ and whether the triangle is frustrated (one bond antibonding at the band edge). The
transient-localization mobility of the same J̄ and σ/J is computed for the actual, the unfrustrated and the isotropic
ideal structure; a large gain means that packing anisotropy, not dynamic disorder, limits the mobility. Literature
values of 20 materials are shown with `--ref` (e.g. `--ref rubrene`); `--adp-json` takes σ/J from adp-disorder.

**Optical conductivity.** `tlt ... --optcond` computes μ(ω) from the same Hamiltonians. A maximum at finite frequency
(displaced Drude peak, usually 1–10 THz) is the signature of transient localization measured by terahertz and
infrared spectroscopy.

**Deformation potential.** With `--dim 2` and strain rows for both a and b, `dp` prints the anisotropic 2D mobilities
in which phonons of both directions scatter the carrier, next to the single-direction formula. With `--cif`, the
Boltzmann rows include the Hall factor r_H (μ_Hall = r_H μ) and the Seebeck coefficient at `--density`. Warnings
flag too few or too large strains and E₁ values that suggest band edges without a vacuum reference.

**Experimental data before comparison.** `fet-check transfer.csv --length 50 --width 1000 --ci 11.5` evaluates a
measured transfer curve: μ(V_G), threshold, reliability factor r and μ_eff = r·μ (compare calculations with μ_eff),
and a warning when μ(V_G) peaks and then falls (contact kink). `--tlm lengths.csv` gives the contact resistance and
the intrinsic mobility from devices of several channel lengths. `mu-t --calc tlt=calc.csv --exp device=exp.csv`
fits μ ∝ T^−n and Arrhenius laws to calculated and measured temperature series and tells whether both are band-like
or activated.

## Non-dispersive extrapolation of film mobilities (v1.98.4)

`film-kmc --nondispersive` estimates the mobility of the large-system limit when only a few sites of the film are
effectively occupied at the target temperature (σ above about 3 k_BT in a 400-molecule cell). The frozen film is
solved at 300–1000 K (`--nd-temps`); the lowest five temperatures with at least `--nd-neff` (20) effectively occupied
sites are fitted with ln μ = a − (2σ/3kT)² and the fit is extrapolated to `--temperature` and `--temperatures`, as in
Lukyanov and Andrienko, Phys. Rev. B 82, 193202 (2010), and Mondal et al., Chem. Phys. Rev. 2, 031304 (2021). The
report lists the extrapolated and the direct values; a long extrapolation (e.g. from 550 K to 300 K) depends on the
1/T² form and is an estimate of the finite-size effect, not a replacement for a larger cell. JSON key `nondispersive`.

## Mobilis 2.0: mobility ranges and the conformational term in the environment (v2.0.0)

**Mobility to report.** A cell of a few hundred molecules holds only one or two effectively occupied sites when σ is
above about 4 k_BT, and a single computed mobility is then not converged. `film-kmc` therefore runs the non-dispersive
extrapolation by itself when fewer than 20 sites are effectively occupied and ends with a conclusion line: the mobility
lies between the direct solution and the extrapolated value (JSON `mu_report`: `mu`, `low`, `high`, `extrapolated`,
`n_eff_sites`, `sigma_kT`, `converged`; `low_zz`, `high_zz` for z-periodic cells). Compare this range with experiment.
`--no-auto-range` keeps the old behaviour.

**Large networks.** `film-network --lambda-json F_lambda.json` takes λ, λ_out and the gas-phase levels from film-lambda
as film-kmc does (without it, λ_out defaults to 0.1 eV, usually too large, and a note is printed).
`--temperatures 250 275 300 325 350` computes μ(T) on the largest random networks and fits it like experimental data
(GDM σ, Arrhenius E_a) without the finite-size error of the film. Compare a measured σ from μ(T) with the fitted σ, and
a σ from thermally stimulated luminescence with the width of the density of states.

**Conformational term in the environment.** Gas-phase single points overestimate the static conformational width of
flexible molecules (TAPC: 66 meV in the gas phase, 27 meV in embedded single points). With conformer jobs exported
with `--embed 15`, `site-conf --calibrate DIR --conf-source env --sites F_sites.csv` takes for every conformer
IP_env = IP_emb − E_cation (EA_env = EA_emb + E_anion), E from site-disorder on the same molecule and frame: the part
of the embedded energy that the additive model does not contain. Its static width (corrected for the finite number of
frames) replaces the gas-phase width in the map or Gaussian model; both widths are printed and stored under
`screening`. The embedding uses fixed point charges, so the environment term still contains a small induction error;
treat `gas` as an upper and `env` as the closer estimate.

## Hopping units inside molecules, ion multipoles, calibration check (v2.1.0)

**film-units.** When a molecule consists of weakly coupled units, a carrier may sit on one unit: the TAPC hole lies on
one triarylamine half in most DFT cation conformers. `film-units --gro F.gro --species TAPC=DIR --units TAPC=auto
--sites F_sites.csv --pairs F_pairs.csv --z-period box --out F_units` splits the molecules (automatically at sp³
carbons, or `TAPC=1-47;48-94`), rotates the n frontier orbitals of each molecule (EHT, MD coordinates) onto the units
by a Pipek–Mezey localization with unit populations, and reads the unit energies ε_u and the intramolecular coupling
from the Hamiltonian in these orbitals. Couplings between units of neighbouring molecules use the same orbitals
(Löwdin-orthogonalized). The unit site energy is the molecular site energy of site-disorder plus ∓(ε_u − ε̄)
(`--eps-scale`) plus the electrostatic change when the charge change of the ion is confined to unit u (`--no-loc`
omits it; the induction difference is not included). The output (F_units_sites.csv, F_units_pairs.csv) is read by
film-kmc as any film; λ per species as before. The report gives the population of the unit orbitals on their unit,
the rms intramolecular coupling, the median unit gap and the fraction of molecules with |ε_0 − ε_1| > 2|J_intra|.
Below 50 % the carrier is shared by the units and the molecule as one site remains the better model.

**Ion multipoles.** `site-disorder … --multipoles TAPC=TAPC.punch --ion-multipoles TAPC:cation=TAPC_cation.punch`
takes the charge change of the cation as the difference of the two punch files (one charge model for both states) and
adds the energy of the dipole and quadrupole changes in the permanent field of the environment, −Δμ·F − ⅓ΔΘ:∇F, with
the local frames of each atom. The induction terms keep the charge change.

**Calibration check.** After `film-couplings --calibrate DIR`, each carrier gets a quality (good R² ≥ 0.6, fair ≥ 0.3,
poor), the median ratio |J_DFT|/|J_EHT| next to the least-squares k, the dimers that remain off by more than a factor
of three, k and R² without them, and advice: check those dimers, use `--orbitals 2`, export more dimers, or report
the mobility for both values of k.

## Conformational term: partial relaxation, conformer-specific polarization, sample size (v2.2.0)

**Partial relaxation.** `site-conf … --export DIR --relax` also writes `neutral_rlx.gjf` (optimization with the
torsions of the rotatable bonds frozen at the MD values: single bonds between two heavy atoms that both have another
heavy neighbour and are not in a ring) and `cation_rlx.gjf` / `anion_rlx.gjf` at the relaxed geometry. Bond lengths
and angles of a force-field geometry scatter more than in DFT, and this noise enters the vertical IP / EA as a fast,
non-conformational contribution; `--calibrate DIR --conf-source relax` uses the relaxed values and prints the static
and dynamic σ at both geometries.

**Conformer-specific polarization.** The additive model uses one charge change Δq per species. With
`--conf-polarize`, each conformer's own Δq (ion minus neutral charges of its outputs) is placed on the same molecule
in the same frame and the site energy is recomputed with the Thole induction of site-disorder; the difference to the
reference Δq (`--pol-ref mean`: conformer mean, same charge model; `species`: Δq of site-disorder) is added to IP
(subtracted from EA). For `--conf-source env` only the induction part is added, since the embedded single point
already contains the electrostatics of the conformer's own charge distribution. Because the polarization energy is
quadratic in Δq, a localized charge is stabilized more than the mean distribution: the mean correction is negative
for holes that localize on part of the molecule. `--pol-inner` (default 14 Å) limits the self-consistent zone.

**Sample size.** The report ends with a bootstrap over molecules: the 68 % interval and standard error of the static
σ, the interval of the R² of the EHT map, and the number of molecules a standard error of `--sampling-target` meV
needs (se ∝ 1/√n). `--export DIR --extend-molecules N` then adds N new molecules where the frame-averaged EHT HOMO
distribution has its largest gaps, each in `--repeat-frames` frames, without touching finished jobs.

## Reorganization and induction energy of hopping units (v2.3.0)

**Unit λ.** A carrier localized on one unit distorts that unit only, and more strongly than a carrier spread over
the molecule. `film-units … --unit-lambda TAPC=TAPC_01_S0_optfreq.log,TAPC_04_cation_optfreq.log --lambda-json
F_lambda.json` decomposes the harmonic λ of the molecule into atoms (both states), sums it over each unit (share_u)
and reads the fraction p_u of the ion charge on each unit from the two outputs. Because the harmonic response is
proportional to the square of the charge, the λ of unit u with the whole charge is λ_mol · (share_u / λ_harm) / p_u²
(a charge spread evenly over two units gives a factor 2). Units with less than 30 % of the charge take the factor of
an equivalent unit (same composition). The factors multiply the λ of film-lambda (quantum and classical parts), so
anharmonicity and the functional of the four-point calculation are kept. `TAPC=0.20,0.21` gives the values directly,
e.g. from a four-point calculation of the capped fragments written by `--export-fragments DIR`. The output
`F_units_lambda.json` is read by film-kmc; units of one species with different λ are relabelled RES_u1, RES_u2.

**Induction of the localized charge.** With `--induction`, the localization term of each unit is the energy of the
unit charge minus that of the spread charge in the polarizable environment (static + induction, Thole model of
site-disorder; `--induction-inner` self-consistent zone, default 10 Å). The polarization energy is quadratic in the
charge, so a localized charge is stabilized more (mean term negative); its variation adds to the unit disorder. One
cluster calculation per molecule and frame (TAPC, 400 molecules: about 10 minutes per frame).

## Measured optical data against the predictions (v2.4.0)

`exp-compare` reads what a film or solution measurement gives and compares it with the calculated quantities.
Every input is optional; give what was measured.

```
Tools\MobilisCLI.bat exp-compare --pl PL.csv --abs UV.txt --calc-spectrum spec_300K.csv \
    --decay TRPL.dat --irf IRF.dat --plqy 0.85 --calc-rates tadf.json --nk SE_nk.txt --calc-nk refractive.json
```

**Files.** Text exports are read as they come: the longest block of numeric rows is the table, the text line above
it with the same number of cells gives the column names, delimiters and decimal commas are recognised. The first
column is the abscissa (nm, eV or cm⁻¹, from the header or the values; for decays the time, with the unit in the
header or `--time-unit`); `FILE@N` or `FILE@name` picks the intensity column. Emission spectra recorded per nm are
converted to per eV (×λ²); absorbance is not converted; transmittance columns (%T) become absorbance.

**Bands.** For each band the peak, the FWHM (when a neighbouring band prevents the curve from falling to half height
on one side, twice the free half width is used and marked), and the 10 % onset are given. In absorption the lowest
band with at least 10 % of the maximum is compared (the S0→S1 band of a film is often weaker than the UV bands;
`--abs-band max` takes the strongest). Differences of peak and width, the shape overlap ∫I_c I_x/√(∫I_c²∫I_x²) and
the RMS error of the curves normalized to the band peak are given as calculated and after aligning the peaks, so
that the energy error and the shape error are judged separately. With absorption (or PLE) and PL the Stokes shift and
the 0-0 energy from the crossing of the normalized curves follow. A peak error of 80 meV or more prints the shift
that aligns the calculation (`spectrum --e-s1`, `refractive --td-shift`); a measured band wider than the calculated
one prints the inhomogeneous width √(FWHM_exp² − FWHM_calc²) for `spectrum --broaden`.

**Decays.** One and two exponentials plus background are fitted, as a tail fit from the maximum or, with `--irf`,
by reconvolution with the instrument response (free time shift); counts get Poisson weights. The preferred model is
chosen by BIC (two exponentials only with positive amplitudes, a lifetime ratio above 1.5 and a minor fraction above
1 %). With `--plqy`: single exponential k_r = Φ/τ, k_nr = (1−Φ)/τ; prompt and delayed fluorescence Φ_p, Φ_d from
the intensity fractions (or `--phi-prompt` when the two parts were measured separately), k_r = Φ_p/τ_p,
k_ISC ≤ (1−Φ_p)/τ_p (internal conversion of S1 neglected), k_RISC = k_p k_d Φ_d/(k_ISC Φ_p). With `--calc-rates` the
calculated lifetimes and rates (temperature closest to `--temp`) are compared as log10(calc/exp).

**n, k.** On the common wavelength range: mean and RMS Δn (all, and the transparent part k_exp < 0.01), n at 550 and
633 nm, position and height of the k maximum, birefringence when both have two components. A measured table with
one component is compared with the in-plane n_o, which near-normal ellipsometry of an anisotropic film mostly sees.

Outputs: `<out>.json`, `<out>_metrics.csv` (group, quantity, calc, exp, calc − exp, unit), `<out>_spectra.png`,
`<out>_decay.png`, `<out>_decay_fit.csv`, `<out>_nk.png`.

## Solvent and host polarity, fluorescence anisotropy (v2.5.0)

`solvato` predicts how the absorption and emission of an emitter move with the polarity of a solvent or of a rigid
host, and fits a measured solvent series.

```
Tools\MobilisCLI.bat solvato --s0 S0_opt.log --s1 S1_opt.log --td-s0 S0_td.log --td-s1 S1_td.log \
    --t1-mode le --host zeonex,ps,pmma --exp solvents.csv
```

**Model.** A point dipole in a spherical cavity of radius a (default: sphere of the molar volume at 1 g/cm³,
`--radius` to set it). With R(x) = 2(x − 1)/[(2x + 1)a³] and R_or = R(ε) − R(n²) = 2Δf/a³:
E_abs = E_abs⁰ − (μ_g·Δμ)R_or, E_em = E_em⁰ − (μ_e·Δμ)R_or, Stokes = |Δμ|²R_or. The excited-state dipole must come
from the relaxed S1 density (TD optimization); it is rotated into the ground-state frame by superposing the heavy
atoms. The electronic term ½(|μ_e|² − |μ_g|²)R(n²) is overestimated by a point dipole without polarizability and is
left in the constant offset unless `--electronic`. T1: `--t1-mode le` (dipole of the ground state), `ct` (dipole of
S1) or `--mu-t`; ΔE_ST then follows the polarity. `--relax f` scales the excited-state relaxation (rigid films).

**Measured series.** CSV with the columns solvent, abs, pl (nm or eV; eps and n optional, otherwise the built-in
table). The Stokes shifts are fitted against Δf; the slope gives |Δμ| = √(slope·a³/(2·5034 cm⁻¹ D⁻² Å³)) for the same
a, so the ratio calculated/measured does not depend on the choice of a. Per medium, calc − exp is split into a
constant offset (functional error) and the RMS of the trend.

`pl-aniso` gives the fundamental anisotropy and its depolarization.

```
Tools\MobilisCLI.bat pl-aniso --abs-log S0_td.log --em-log S1_td.log --tau 5 --solvents toluene,glycerol \
    --wt 0.1,1,5,10,20 --r0-homo 2.5 --exp-r aniso.csv
```

r₀ = (3cos²β − 1)/5 from the angle β between the absorbing transition dipole (`--abs-state`) and the emitting one.
In solution r = r₀/(1 + τ/θ), θ = ηV/k_BT. In a doped film, energy migration between identical molecules (Förster
radius `--r0-homo`, e.g. from `fret`) is simulated on random sites at the density of each weight fraction; the
emission keeps r₀⟨P2⟩ of the angle between the first and the emitting dipole (zero after a hop in an isotropic film,
partly kept for in-plane dipoles, `--theta`). Measured values (`--exp-r`: sample, r, wt_percent) give r₀ and β from
the most dilute rigid sample and the homo-transfer radius from the concentration series.

## Isostructural substitution: crystal structures of new members of a series (v2.6.0)

`cif-substitute` builds the crystal structure of a molecule that has not been made (or not solved) from the measured
crystal of the closest member of its series, assuming the same packing.

```
Tools\MobilisCLI.bat cif-substitute parent.cif --list
Tools\MobilisCLI.bat cif-substitute parent.cif --cut auto --group C8,PhC3,Cy6,4-Hep --out series
```

`--list` prints the side groups that can be cut (`A-B`: A stays, B and everything beyond it are replaced) and the
hydrogen positions (a group can also be put on a C–H). `--cut auto` takes the side groups on the largest ring
system; groups related by a symmetry element of the molecule are replaced together. Group names: `Cn`, `sec:a,b`,
`br:a,b`, `tBu`, `Ph`, `PhCn`, `Cy6`, `ChxCn`, the aliases listed by `--groups`, or an `.xyz` fragment whose dummy
atom `X` sits on the parent atom.

For every group the program searches the conformers of the group in the periodic crystal, relaxes group torsions,
the molecule and the cell (only parameters allowed by the space group) with a Lennard-Jones force field, and removes
the cell error that the same model makes on the parent. The table at the end gives the volume change, density,
lattice energy, the shortest contact and a confidence (high / medium / low); the reasons for a lower confidence are
printed as `[check]` lines. Use the corrected `<stem>_<group>.cif` for `crystal`, transfer integrals and mobility,
and compute the parent the same way so that errors cancel in the comparison.

Interface: Structure and models → Crystal structure and dimers → Isostructural substitution.

## Molecular-crystal mobility benchmark (v2.8.0)

`crystal-bench` computes a set of molecular crystals in one go and compares them with measured mobilities.

```
Tools\MobilisCLI.bat crystal-bench --list --checklist structures.csv
Tools\MobilisCLI.bat crystal-bench cifs/ --lambda-dir lambdas/ --out bench
```

Put one `<name>.cif` per crystal in a folder (names as printed by `--list`; case, hyphens and underscores are
ignored). Per crystal: built-in EHT couplings scaled to the B3LYP benchmark (`--eht-scale`), dynamic disorder of
every dimer group from the anisotropic displacement parameters of the CIF, transient-localization mobility in the
transport plane (`--planes name=ab` or automatic), and, when a reorganization energy is known (`--lambda-dir`,
`--lambda-table`, `--lam`), the zero-field hopping mobility and 2|J|/λ. The run prints the error factor of TLT,
hopping and the regime-weighted consensus, writes `<out>_all.csv`, `<out>_calib.csv` and `<out>.json`, and passes
the level-A averages to ml-calib. `--exp` adds or replaces measured values; `--include-b` and `--include-max` let
quoted and best-device values into the calibration.

Since v2.9.0 every reference row has a role: core rows (13 crystals) enter the calibration; cross-check rows
(rubrene, C8-BTBT, DNTT, pentacene, with harmonized literature ranges) are computed and summarized separately and
enter the calibration only with `--include-crosscheck`; excluded rows (naphthalene) are only computed. A range of
measured values is used as its geometric mean with half the log range as spread.

`--dft-j table.csv` replaces the fast couplings by DFT values where the table has them (columns name, xyz or group,
J_hole, J_electron in meV: the table that eht-scale-fit reads). The magnitude comes from DFT and the sign from the fast
coupling, because orbital phases of separate dimer jobs are arbitrary; the thermal fluctuation of these dimers keeps its
absolute size. The run prints which share of ΣJ²r² has a DFT value (aim at 95% or more) and stops when a dimer geometry does
not belong to the crystal. Use it for a crystal whose strongest couplings are uncertain: for the 13 benchmark values the
mean error factor changes little (2.39 to 2.26), but single crystals change by up to six times.

Interface: Results and experiment → Benchmarks and literature → Molecular-crystal mobility benchmark.

Since v2.14.0 two checks run by default. `--frontier auto`: when the built-in HOMO (LUMO) of a molecule is not a π
orbital (typically a lone-pair σ orbital of the N/O atoms of aza-acenes and diimides such as BQQDI), the highest
occupied (lowest empty) π orbital is used instead, and near-degenerate π orbitals (within 0.1 eV) give the
effective coupling √(Σ J_ij² / n²). `--disorder auto`: a disordered CIF is no longer reduced to its main component;
every molecule takes each variant of its disorder assembly with the refined occupancy, each dimer group is computed
for every pair of variants, hopping uses √⟨J²⟩ and transient localization uses ⟨J⟩ with the static spread added to
the thermal one (minor components below `--min-minor`, default 0.10, are ignored). `--frontier plain --disorder
major` reproduces earlier versions. The tables gain `D_eff` (effective number of coupled neighbours, (ΣJ²)²/ΣJ⁴:
2 for a one-dimensional stack, 4–6 for a two-dimensional layer) and `group` (core family: BQQDI, ADT, BTBT, acene …),
and the ml-calib step leaves whole families out (`--cv group`, default).

## Crystal structure check (v2.14.0)

`cif-audit` checks a CIF (or a folder of CIFs) before a mobility calculation:

```
Tools\MobilisCLI.bat cif-audit cifs/
Tools\MobilisCLI.bat cif-audit cifs/ --export-calib calib --n-top 4
```

Per crystal it prints the disorder assemblies and their variants with the dimer-ensemble couplings (main, ⟨J⟩,
√⟨J²⟩, static spread σ_st), the frontier-orbital check for holes and electrons (π character, lone-pair flag, π
orbital used, number of near-degenerate orbitals, energy gap to the next π orbital, element weights), D_eff and
advice. The orbital signs of the variants are aligned with the main component before averaging. Outputs:
`<name>_audit.csv` / `.json` (one file `cif_audit.*` for a folder). `--export-calib` writes Gaussian
dimer-projection jobs of the strongest dimers of each crystal (one subfolder with `calib.json` and `run_ti.sh`) for
the adaptive coupling scale below.

Interface: Structure and models → Crystal structure and dimers → Crystal structure check.

## Adaptive EHT coupling scale (v2.14.0)

`--eht-scale bench` multiplies all built-in EHT couplings by one factor per carrier, fitted to four fused
hydrocarbons. For crystals with S, Si, N, O or F the frontier orbitals have a different make-up, so `eht-scale-fit`
fits one factor per dimer:

    ln(J_DFT / J_EHT) = a0 + Σ_E a_E ρ_E + b (d_min − 3.6 Å)

ρ_E is the weight of element E in the frontier π orbital, d_min the shortest heavy-atom contact. The fit is weighted
by J_DFT² (large couplings dominate the mobility), the element coefficients are pulled towards 0 (`--ridge`) so that
elements without data keep the hydrocarbon value, and the error is cross-validated by leaving whole crystals out and
compared with one constant factor.

```
Tools\MobilisCLI.bat eht-scale-fit calib --builtin --out my_scale.json
Tools\MobilisCLI.bat crystal-bench cifs/ --eht-scale my_scale.json
```

Input: the folder of `cif-audit --export-calib` with finished Gaussian jobs (fchk files), a table (`--table`: name,
xyz, n_a, J_hole, J_electron) and/or the built-in hydrocarbon benchmark (`--builtin`). `--eht-scale adaptive` uses
the built-in model, which until heteroatom dimers are added equals `bench`.

Interface: Results and experiment → Calibration centre → Adaptive EHT coupling scale.

## Calibration against experiment with cross-validation (v2.7.0)

`ml-calib` puts computed and measured mobilities side by side, learns the systematic error and gives prediction
intervals for new materials.

```
Tools\MobilisCLI.bat ml-calib crystals.csv
Tools\MobilisCLI.bat ml-calib new.csv --apply crystals_mlcalib.json
```

The table needs `name`, `mu_exp` (empty for materials to predict) and `mu_calc`, or `mu_tlt` and `mu_hop` with the
TLT-regime probability `p_tlt` (from `diagnose --uq`) or `j_over_lambda` = 2|J|/λ; the latter two give the
regime-weighted consensus log μ = p·log μ_TLT + (1 − p)·log μ_hop. Optional: `mu_exp_sd` and any descriptor columns.

v2.14.0: `--cv group` judges and selects the models by leaving whole families out (column `group`, `family` or
`scaffold`), so that close relatives in the training set do not make the error look smaller than it is for a new
family; leave-one-out numbers are still printed. `--monotone 'D_eff:+,sigma_over_J:-'` fixes the sign of ridge
coefficients. A linear model with slope ≤ 0 (it would invert the ranking of the physics model) is never selected.
Models: raw, scale (offset), linear, ridge (descriptors) and gp (Gaussian process on the residual). All are scored
by leave-one-out cross-validation; the simplest model within one standard error of the best is kept. New materials
get jackknife+ intervals at `--coverage` (default 0.8); the run reports how often the intervals held the left-out
materials. Report the leave-one-out numbers, not the training fit, in a paper.

Interface: Results and experiment → Benchmarks and literature → Machine-learning calibration.

## Deposition protocol, per-molecule polarizable Δn and substrate-temperature scan (v2.10.0)

Deposition (`film-setup`, all-atom or `--cg`):

```
Tools\MobilisCLI.bat film-setup ... --cg --insert grid --grid 4 --thermostats 2 --T-mol 450 --new-cool-ps 50 --seeds 3
```

`--insert grid` places each new molecule above the least-filled cell of a grid over the substrate. `--thermostats 2`
couples the already deposited molecules (group OLD) to T_sub and cools the new molecules (group NEW) linearly from
`--T-mol` to T_sub within `--new-cool-ps`; the first cycle, with nothing deposited yet, anneals the whole system.
`--seeds N` writes seed_01 … seed_N with independent random insertions and run_seeds.sh/.bat. `order` and `gsp`
accept the seeds folder (or several films) and report mean ± sample standard deviation over the seeds.

Refractive index from per-molecule polarizability tensors:

```
Tools\MobilisCLI.bat refractive --polar s0_polar.log --film relax.gro --thole --td s1_td.log --wavelength 620
```

Atomic polarizabilities are coupled inside each molecule with Thole-damped dipole interactions and calibrated to the
DFT static polarizability of the `--polar` output (`--thole-fit full` fits scale and damping to the three principal
values, `iso` only the scale). The molecular tensors of the film interior (surface layers of `--trim` removed) give
n_o, n_e and Δn through the tensor Clausius–Mossotti relation; the Vuks result is printed for comparison. `--td` or
`--e0` moves the static values to `--wavelength`. Several films give mean ± standard deviation. The dispersion
factor is a scalar: the anisotropy of the dispersion is not included.

Substrate-temperature scan:

```
Tools\MobilisCLI.bat dep-scan setup scan --cg-itp cg.itp --mapping map.json --nonbond nb.itp --aa-itp mol.itp \
       --aa-geom mol.gro --tg-exp 351 --seeds 3 --polar s0_polar.log
Tools\MobilisCLI.bat dep-scan run scan          # resumable; or: dep-scan scripts scan → jobs/, submit_slurm.sh
Tools\MobilisCLI.bat dep-scan report scan --exp measured.csv
```

The default temperatures are 0.75–0.95 Tg (`--T-sub 0.8Tg,300,...` also works). Each temperature and seed is
deposited, backmapped and relaxed, then analysed (S_z, Thole Δn, GSP slope, Θ with `--td`). `status` shows the
progress; `report` writes a one-page figure, CSV and JSON, fits the orientation rate model and compares with a
measured CSV (columns T_sub_K or T_sub_C and any of S_z, dn, gsp_mV_nm, theta).

Interface: Film → Coarse-grained deposition → Substrate-temperature scan.

## Film disorder and delayed fluorescence; photophysics reference set (v2.13.0)

k_RISC depends exponentially on ΔE_ST, so the rate at the mean gap is not the mean rate of the molecules of a film.

Frames of the same molecule are averaged (fluctuations on the ps–ns scale are fast compared with RISC); differences
between molecules form the static ensemble. Outputs: the rate at the mean gap, the mean / median / geometric mean of the
molecular rates, their ratio, the analytic Gaussian average, the ensemble transient (CSV), the prompt and delayed
lifetimes and the rates extracted with the two-state formulas used in experiments, and the stretched exponent β of
the delayed part. `--nominal tadf.json` scales the full vibronic rates of `tadf` per configuration instead of the
Marcus expression. `tadf --disorder` accepts a `soc` column per site.

```
Tools\MobilisCLI.bat photo-bench --list                       # measured values, sources, grades
Tools\MobilisCLI.bat photo-bench --calc calc.csv --calibrate --predict new.csv --out pb
```

The reference set (mobility_tool/assets/photobench_ref.csv) holds peak, FWHM, PLQY, ΔE_ST, lifetimes, k_r, k_ISC and
k_RISC of MR-TADF and inverted-gap emitters with DOI, medium, host, concentration, temperature, grade and role.
`calc.csv`: name[,host],k_risc[,k_r,tau_d_us,peak_nm,fwhm_nm,dEST_eV] from tadf / tadf-ens. Without `--calc` the
calibration uses a semi-empirical Marcus baseline from the measured ΔE_ST (to test the procedure).
