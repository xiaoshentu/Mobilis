# Mobilis 2.30.1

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

**First run**  Choose Research workspace → Example, pick a parent folder, check and run. Expand the run in Run and results and double-click 3D network. The pentacene example uses illustrative reorganization energies and short trajectories. Check model suitability and convergence separately for research.

| 版本 / Release | 更新 | Changes |
|---|---|---|
|2.21.7|环境与提交体检|Preflight|
|2.21.8|输入快照与工作空间|Workspace snapshots|
|2.21.9|按节点核验和续算|Checked stage resume|
|2.22.0|目标导向研究工作台|Research workspace|
|2.22.1|基础与专业模式|Progressive controls|
|2.23.0|独立离线三维视图|Offline 3D viewer|
|2.23.1|原子坐标编辑和晶面|Coordinate editing and planes|
|2.23.2|前线轨道切换和相位显示|Signed orbital surfaces|
|2.23.3|输运网络和示例轨迹|Network and sample walk|
|2.23.4|论文排版与参数记录|Figure layout and metadata|
|2.24.0|预设依赖的拖动节点|Draggable recipe stages|
|2.24.1|共享目录按资源领取项目|Resource-aware shared queue|

## 2.21.6 · Crystal view, module navigation and worker limits · 2026-12-23

**Crystal view** uses smooth per-pixel shading and depth testing after rotation or zoom. Dragging, extra surfaces or cylinders and scenes above 3,000 visible atoms use the existing preview or layered path. Turn off Smooth shading on slower machines. Use Render crystal PNG for orthographic export. HOMO / LUMO and `orbital-fig --studio` remain available.

**Module overview** shows one category at a time. Search across categories by keyword or command ID. Double-click or press Enter to open an action. Ctrl+K still opens quick search.

**Navigation** groups editing under Structure, windows, language and font under View, and transport, emission, films and devices under Analysis. A dropdown switches sections in the structure panel. Static mode filters periodic neighbours in batches with the same cutoff and summation order.

On Windows, `site-disorder` caps a single process pool at 61 workers. Requests for 126 are reduced without changing frame count, molecule count, model or site order. Multipole integration, parallel EHT and size scans share the limit.

Run `Tools\Install.bat` and confirm `[PASS] Mobilis 2.30.1`. Reuse the original job script. Its initial count can still show the requested value. Check requested and effective limits in the calculation log or the workers field in the result JSON. Use `set MOBILIS_MAX_WORKERS=32` before launching from the same shell to reduce memory demand. Choose a new output prefix for validation to avoid cached site data.

## 2.21.5 · Installation checks, rotation and print rendering · 2026-12-22

Unpack to a new folder. Run `Tools\Install.bat` and wait for `[PASS] Mobilis 2.30.1` and exit code 0. Start `Mobilis.bat`. The installer now installs the bundled application and verifies the imported module path, version and distribution outside the source tree. Missing dependencies require network access. The installation target from the outer folder is `.\App`.

The installer, launcher and command interface prefer MOBILIS_RUNTIME, then the active virtual environment, the per-user 3.13 interpreter and finally the system default. Pass a job interpreter path as the first installer argument to override this selection. Check for stale search paths or local copies if a job loads an older release. Set MOBILIS_DIR to App for jobs requiring a source directory.

Rotation preserves cell edges and highlights. Releasing the mouse cancels pending preview frames. Use Render crystal PNG for an auto-fitted orthographic plate at the current angle. Use the original image export for overlays, annotations or perspective.

Open HOMO / LUMO and load a Gaussian fchk or fch with orbital coefficients. Select spin and a positive isovalue, then Render HOMO / LUMO. Choose transparent background or current view as needed. Each panel is 2200 pixels wide at 600 dpi. The left HOMO and right LUMO share the same scale, view and absolute isovalue. Red and blue denote positive and negative amplitudes. Two individual plates and a JSON record accompany the paired PNG. Choose a new output name.

`Tools\MobilisCLI.bat orbital-fig E:\data\sample.fchk --studio --iso 0.035 --spacing 0.16 --out E:\data\pair.png`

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

Use film-uq to review zero-field uncertainty. See [User manual](docs/USER_MANUAL.md) and [Changes](CHANGELOG.md).
