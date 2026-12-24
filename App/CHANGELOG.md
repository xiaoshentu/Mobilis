# Mobilis changelog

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

Back up projects and the closed database. Extract to a new directory, run Tools\Install.bat and check for [PASS] Mobilis 2.27.0 and exit code 0. Launch Mobilis.bat. The project command, templates and TADF / ORCA / GROMACS tools remain available.

**Move atoms** In the structure layer select up to four atoms and enable Move atoms / group. Drag a selected atom to translate the group or an unselected one to move it alone. Drag in the screen plane or select X, Y or Z and drag horizontally. Release to commit. Undo restores the previous state. Drag empty space to rotate. Edits invalidate calculated layers on the copy. Save a molecule as XYZ and reopen for calculations. No valence checks or energy minimization are performed.

**Periodic editing** Choose Open periodic CIF. Check the expanded cell and disorder choices. Measurements use minimum images. Moves wrap across boundaries. Edit one fractional position or change cell parameters at fixed fractional coordinates. A 2×3×1 supercell should contain six times the atoms. Export a new CIF and reopen it. P1 output drops symmetry constraints, disorder groups and partial occupancies. Ordinary structure copies remain nonperiodic.

**Compare runs** From Home choose Flow canvas and add a saved work.json project. Drag the right port onto a downstream node. Connect a crystal project to screening, branch into two KMC nodes and join both at Summary. Double-click to set different seed values. Right-click a wire to disconnect. Validate, save as .flow.json and run. Compatible built-in nodes execute sequentially in dependency order. Stop takes effect after the current node. Inspect nodes.json and summary CSV in the new Flow- directory. Graphs reference local projects. Recheck inputs after changes or relocation.

## 2.26.3 · Home, interactive modeling and workflows · 2026-12-23

Back up the closed database. Unpack to a new folder, run Tools\Install.bat and confirm [PASS] Mobilis 2.26.3 and exit code 0. Launch Mobilis.bat. Existing project files and commands are supported.

**Home** offers structures, saved projects, workflows, historical results and examples. Open a file, adjust the structure in Structure and switch to 3D view. Use active structure refreshes edits to the same file. Workflow includes the TADF / ORCA / GROMACS tools.

**View** fits projected geometry to the window. Left drag rotates, right drag pans, scroll zooms and double-click or F refits. Native resolution returns after dragging. PNG 4K renders the current composition with 3840 pixels on the long edge, excluding selection markers. CPU fallback can be slower.

**Cartesian modeling** uses the Structure layer. Click one to four atoms for selection, distance, angle or torsion. Esc clears selections. Coordinates use Å without minimum-image correction. Add, delete or replace atoms and adjust coordinates. Set distance moves only the second atom. Undo retains 25 steps. Save a separate XYZ before closing and reopen it to use the edits. The fragment excludes periodic symmetry and previous computed properties. Bonds are inferred geometrically. No automatic optimization or valence check is performed.

**Workflow** shows prerequisites and product names for the selected node. Drag to reorder, double-click to toggle and use Outputs to locate the latest run with an output path. Check the run and parameters. Invalid dependency orders are blocked. Three built-in recipes are available.

## 2.26.2 · Integrated workspace and 3D studio · 2026-12-23

Back up the closed database and unpack to a fresh folder. Run `Tools\Install.bat` and confirm `[PASS] Mobilis 2.26.2` and exit code 0. Start `Mobilis.bat`. Leave active jobs in place. Both 2.26.1 branches are integrated. The project and mobilis-vault commands remain available.

**3D studio** opens in the main window. Select the pentacene network or formamide orbitals without recomputation. Drag to rotate, scroll to zoom, change layers and save a viewport PNG. Red and blue denote opposite phases. Green widths encode |J|. Scrub the orange zero-field example walk to see hop number and elapsed simulated time. The saved example uses unscaled EHT. New crystal studies use bench calibration. Older projects retain their original settings. The portable pages and figure panels under Examples/Studio3D also support offline viewing. Use the portable crystal page for plane and coordinate editing.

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
- It is compared point by point with the time-of-flight experiment at its conditions (1.2 µm film, 4 fields). The computed values are 6–9 times low. The built-in steps take about 10 minutes.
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

**The deviation from experiment** is stated separately and is not part of this range. It has been checked for holes of four molecules only, calculated/measured: TAPC 1.0–1.6, CBP 1.0–2.3, NPB 2.7–3.6, mCP about 0.15 (6–7 times low). These numbers were obtained with Marcus rates, multipole site energies and couplings calibrated with DFT. The method was tested on these molecules throughout its development, so they are not the accuracy for a new molecule. Electrons have not been checked systematically.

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

Unpack to a new directory, run `Tools\Install.bat`, confirm `[PASS] Mobilis 2.27.0` and exit code 0, then open `Mobilis.bat`. Keep existing projects. The `project` command is still available.

**Try it**　Run the crystal example after preflight. Select Materials & evidence, archive the saved project under a stable material ID and search for that ID. Double-click to verify a record. Ctrl-select two rows and compare settings, input hashes, runtime and package versions.

- **2.25.0**　Archive individual crystal, film and orbital runs in a local database with deduplicated files stored in chunks. Inputs, declared outputs and metadata are included. Keep raw logs and extra files separately.
- **2.25.1**　Use one ID per material across scales. Distinguish polymorphs and film preparation conditions. All runs in one project share one ID. Separate mixed projects before import. Identity is user assigned. Search by material, date, run ID, goal or grade.
- **2.25.2**　Enter sources or assumptions in Study and update them when parameters change. Settings, seeds, environment, hashes and reuse paths are recorded. Source notes are user supplied. Restore into a parent folder and open work.json in the new Replay directory. Reference holds prior results outside the cache. Run again to recompute. Numerical agreement across environments is not guaranteed.
- **2.26.0**　Incomplete runs are unsuitable for conclusions. Review flags include missing sources, legacy records without full snapshot hashes, borderline hopping and films under 20 frames. Screen means no such flag. Visual means no scalar endpoint. The frame threshold is a reminder. Test convergence independently. No grade establishes experimental agreement.

**Storage**　Manually archive to MobilisData/materials.db under your home directory or select a trusted local file outside the project. Close the application before copying the database. It contains inputs, paths and environment information. Do not share a live database across hosts. Open completed queue projects individually. Version 2.24.1 workspace histories use the original stage signatures. Standalone job folders are unsupported. Check rejected records against original files. Search lists stored grades. Opening a record verifies archived bytes.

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

Unpack to a new writable folder. Run `Tools\Install.bat`, confirm `[PASS] Mobilis 2.27.0` and exit code 0, then double-click `Mobilis.bat`. Keep active jobs in their original folders. Use `project` for command access.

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

## 2.21.5 · Installation checks, rotation and print rendering · 2026-12-22

Install the bundled package and check its version and path outside the source tree. Refresh the welcome view and toolbar. Cancel stale rotation callbacks. Add orthographic structure rendering and paired frontier plates (`orbital-fig --studio`).

## 2.21.4 · 2026-12-22

One launcher, separate checks, examples and tools. Updated paths, archive manifests, visible interface entries and manuals. Added a standalone check for the film-uq workflow. The 2.21.3 numerical engines are unchanged.

## 2.21.3 · Outer reorganization and provenance

film-outer estimates neat-film outer reorganization from contact frames. film-network and film-kmc support --outer-auto and record parameter origins.

## 2.21.2 · Independent morphologies

film-ensemble reads seeds.json, checks duplicates and protocols, and reports geometric means, intervals and field-resolved comparisons.

## 2.21.1 · Mobility uncertainty

film-uq separates stochastic variation, size drift and GDM sensitivity. Grades describe zero-field numerical stability only.

[Worked example](docs/RELIABILITY_221.md) · 2026-12-22

## 2.21.0 · 2026-12-22

film-network --experiment: enter the film thickness and voltages (or fields) to get the mobility at the conditions of a time-of-flight (tof) or space-charge-limited current (sclc) measurement. The carrier density is set automatically, or given with --density. tof also computes photocurrent transients through random films of the full thickness, with disorder that does not repeat along the thickness, and reads the transit time from the tangents of the log–log plot as in the experiment. film-workflow can add this step (--experiment, --thickness, --voltages).

Fixed film-kmc --sclc-thickness: the mobility at finite carrier density was too high at low field and in films with deep traps, by about 10 to 700 times for σ near 130 meV at 1e5 V/cm and 1e-5 to 1e-3 carriers per site, and by less than 10% for σ near 75 meV. Repeat SCLC results of older versions. Time-of-flight transients now use implicit time stepping and no longer diverge for thick films and high fields; earlier t½ values of such cases may be invalid.

site-conf has an optional combined model (--conf-model combined) with a bootstrap interval for the static conformational σ. It is never switched on automatically, and default results do not change.

## 2.20.8 · 2026-12-22

film-network --fields gives μ(F) of the large networks and the Poole–Frenkel slope for comparison with time-of-flight data at the same fields, and networks of tens of thousands of sites are now solved in seconds. Fixed: film-network dropped the energy correlation when the first C(r) bin exceeded 1. bench-ref exp4 now lists the mCP hole mobility at the four fields of Wu 2007 with the extrapolated zero-field value (1.0e-4) instead of one value without a field. The pair-table comparison command is now called ref-pairs, and the old name still works. pl-aniso --help and tadf-ens --help no longer stop with an error. The wheel in dist matches this version.

## 2.20.7 · 2026-12-22

[Mobility validation](docs/USER_MANUAL.md) · exp-db, exp-freeze and exp-validate add SQLite snapshots, scaffold checks, condition matching, material-level uncertainty and three graphical dialogs. · Examples/Experiment_Demo.bat

## 2.20.6 · 2026-12-21

[film-time temporal disorder](docs/USER_MANUAL.md) adds variance decomposition, continuous and returning tail membership, and whole-frame controls. Eight existing commands join the film menus. Both film-time and film-tail offer demo inputs and open the actual run archive. Public builds now check manuals, change logs and menu coverage.

[2.20.5 · Spatial energy correlations and deep-tail transport · 使用说明与测试](docs/FILM_TAIL_zh.md) · Examples/Tail_Demo.bat · Check/Check_Tail.bat

[2.20.4 · Sampling, reference pair comparison, embedding and dimer projection · 研究版案例与测试](docs/REFERENCE_2204.md)

## 2.20.0

v2.20.0 adds film-design, film-ip-export and film-ip for matched amorphous transport and paired vertical ionization energies. See docs/DESIGN_2200_zh.md.

## 2.19.0

v2.19.0 adds CSR Chebyshev transport, stochastic trace uncertainty and sparse size scans.

## 2.18.1

v2.18.1 adds size-scan for multi-seed 3D TLT, tensor convergence and empirical extrapolation. Run Tools\MobilisCLI.bat size-scan --help.

## 2.18.0

v2.18.0 adds periodic-tlt for 3D transport, rank screening and paired layer comparisons.

## 2.17.2

v2.17.2 adds network-audit for periodic rank, old and current layer selection, image shifts and optional CEDS MD replay. Run `Tools\MobilisCLI.bat network-audit --help`.

## 2.17.0

v2.17.0 adds site-resolved coupling moments, periodic connectivity, shared-scale sensitivity and offline HTML reports to diagnose. Use Tools\MobilisCLI.bat.network_review --help for optional geometry-matched DFT substitutions. These exploratory flags leave model selection unchanged.

Newest first. The complete history (all versions, in Chinese) is in [CHANGELOG_zh.md](CHANGELOG_zh.md).

## Changes in 2.16.0 (mobility benchmarking and uncertainty)

- validate-uq compares common observations with family-block bootstrap intervals and held-family log calibration. Export the crystal reference catalog and parity plot.
- Propagate shared coupling, reorganization-energy and temperature factors through Marcus and optional Marcus-LZ. Report log elasticities and percentiles.

## Changes in 2.15.0 (scientific quality control)

- Inspect mobility configurations and supported result JSON files with qc. Use --strict for batch acceptance.
- Export offline HTML and machine-readable records with --qc-out. Crystal KMC now accepts --seed and --json.
- Check inputs and export findings from the mobility panel. Run tests/test_v179.py for regression checks.

## Changes in 2.14.3 (scientific reliability)

- Align the last film KMC sample with the endpoint and reject incomplete fixed-time runs. Report actual events. Stabilize low-temperature MLJ and closed-cycle TADF yields.
- Separate the GUI dimer view from complete periodic graphs. Validate counts and honor explicit mobility configuration overrides. Reject negative SCLC voltages and unconverged grid points.
- Exclude failed reorganization steps. Stabilize mixed-film sampling. Impute descriptors within validation folds and retain the raw comparison for restricted candidate lists.
- Run tests/test_v178.py for the targeted regression suite. See docs/RELEASE_2.14.3_zh.md for migration notes.

## Changes in 2.14.2 (crystal graph: dimers of symmetry-inequivalent molecules)

- Fix: `kmc.graph_from_crystal` matched every dimer of the cell to the coupling groups of molecule 0 and dropped dimers
  that matched none without notice. In crystals with symmetry-inequivalent molecules this removed pathways: pentacene
  (CCDC 114447, two molecules) kept 18 of 24 dimers, the B–B chain along a was missing. Affected: kmc, tlt, the
  dispersion / FGR / isotope commands with --cif, crystal-bench, the ADP-TLT lattice command, the flow editor and the GUI.
  Crystals with one kind of molecule (naphthalene, anthracene, α-perylene, phenanthrene, rubrene, C8-BTBT) are unchanged.
- `workflow.eht_couplings_for_crystal(all_refs=True)` (new) also computes the dimer groups of the other molecules that
  match no group of the reference molecule, from their own geometry, under keys `m<molecule>-<group>` with their
  fingerprint; the graph then equals one built dimer by dimer from the geometry, signs included (monomer orbitals are
  cached per geometry, so all periodic images of a molecule share one phase). kmc, tlt and the other commands above use it.
  crystal-bench warnings); the flow editor no longer uses an incomplete graph for the exact tensor.
- Pentacene (CCDC 114447, k_h 2.27, σ_J/|J| 0.3, ħ/τ 5 meV): exact hopping 12.0 / 8.1 cm² V⁻¹ s⁻¹ (before 11.3 / 7.2 with
  tlt / kmc graphs), TLT 7.7 / 2.9 (before 11.0 / 3.4), ZINDO TLT 7.5 / 3.7 (before 10.9 / 3.6).
- crystal-bench: groups of other molecules enter with their main-component coupling (no disorder ensemble, default σ for
  ADP); a warning gives their number. Bond-to-group maps accept string group ids; D_eff counts the reference molecule only.
- Tests: test_v177.

## Changes in 2.14.1 (one EHT coupling scale for all commands, recalibrated on 19 crystals)

- New default EHT scale factors k_h = 2.27, k_e = 2.67 (before 2.87 / 2.14). Fit through the origin, weighted by
  J_DFT², of B3LYP/6-31G(d) dimer projection against the built-in EHT couplings over 19 crystals: the 45 calibration
  dimers of the 15-crystal benchmark and the 26 dimer groups of naphthalene, anthracene, α-perylene and phenanthrene.
  Leave-one-crystal-out error factor for |J_DFT| ≥ 20 meV: holes 2.10 → 2.11 (84 % within ×2), electrons 2.38 → 2.18;
  the old factors overestimated hole couplings of sulfur-containing crystals and underestimated electron couplings by
  about ×0.64 (hopping mobility ∝ J²).
- One source (ehtscale.K_EHT_DEFAULT) for diagnose, crystal-bench, cif-audit, the tlt --lam regime check and
  `--eht-scale bench` of tlt, kmc and ceds. `--eht-scale hc4` reproduces the factors of 2.14.0 and earlier.
- `diagnose --eht-scale` (new): bench (default), hc4, one number, 'k_h,k_e' or a model JSON / adaptive (its
  hydrocarbon factor exp(a0)). The recommended kmc and tlt commands carry the same --eht-scale. The --uq error model of
  J_max is re-estimated on the 19 crystals (ln error +0.14 ± 0.32 for holes, +0.14 ± 0.29 for electrons; before
  −0.06 ± 0.09 and −0.06 ± 0.30 on four hydrocarbons) and shifted by ln(k / k_bench) for another k. Holes are therefore
  assigned with less confidence near 2|J|/λ = 1 than before.
- `--eht-scale adaptive` uses a model fitted on the same 19 crystals (element and distance terms; not better than the
  constants in leave-one-crystal-out validation, so the constants stay the default).
- tlt: with --lam the regime check uses the k of the run (the default k for an unscaled run).
- Interface: coupling scale field in the diagnosis window (bench / hc4 / adaptive / own values), --eht-scale in the
  diagnose command window (marked new) with field hint, news entries; English for all new texts.
- Tests: test_v176, test_gui_v2141; updated for the new factors: test_v38, test_v112, test_v113, test_v123, test_v175.

## Changes in 2.14.0 (crystal benchmark: frontier-orbital check, disorder ensemble, adaptive coupling scale, family cross-validation)

- Frontier-orbital check: a built-in HOMO/LUMO that is not a π orbital (N/O lone-pair σ orbitals of aza-acenes and
  diimides such as BQQDI) is replaced by the π orbital and flagged; near-degenerate π orbitals (0.1 eV) give the
  effective coupling √(Σ J_ij² / n²). In the 15 benchmark crystals the HOMO of all five BQQDIs is a lone-pair σ
  orbital (π orbital HOMO−2), PDIF-CN2 HOMO−1; all LUMOs are π orbitals.
- CIF disorder ensemble (cifdisorder.py): disordered CIFs are no longer reduced to the main component; each molecule
  takes every variant with its refined occupancy, each dimer group is computed for all pairs of variants (⟨J⟩,
  √⟨J²⟩, static spread σ_st), orbital signs aligned with the main component; minor components below 0.10 ignored.
- `crystal-bench`: `--frontier auto` and `--disorder auto` by default (hopping √⟨J²⟩, transient localization ⟨J⟩
  with σ_st added to the thermal spread); `--frontier plain --disorder major` reproduces earlier versions. New
  columns `D_eff` ((ΣJ²)²/ΣJ⁴: 2 for a 1D stack, 4–6 for a layer) and `group` (core family); ml-calib step with
  `--cv group` by default.
- `ml-calib`: `--cv group` (leave whole families out for model judgement and choice), `--monotone` sign constraints
  of ridge coefficients; a linear model with slope ≤ 0 is not selected.
- `cif-audit` (new): structure check before a mobility calculation (disorder variants and ensemble couplings,
  frontier orbitals of both carriers, D_eff, advice); `--export-calib` writes Gaussian jobs of the strongest dimers.
- `eht-scale-fit` (new) and the adaptive coupling scale ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å),
  cross-validated by leaving whole crystals out against one constant; `--eht-scale adaptive` or a model JSON in
  every command (the built-in model equals bench until heteroatom dimers are added).
- Interface: both commands in the menus (cif-audit main path ★), new options, result tables; English for all texts.
- 15 benchmark crystals (defaults, ADP disorder, transient localization only): core set error factor 4.5 (2.6
  without BTBT, whose measured value is probably a thin-film value), 60 % within ×3; cross-check crystals 2.0. With
  families left out no correction beats the uncorrected model; the core-set ranking needs reorganization energies
  and a DFT calibration of the heteroatom couplings.
- Tests: test_v175, test_gui_v2140.

## Changes in 2.13.1 (command tiers and merges)

- `mobility2d` and `mobility3d` merged into `mobility --table` (2D for d, theta columns, 3D for x, y, z; same options,
  300 K default without --temp; identical numbers). The old names still run and print the replacement.
- `morph` is superseded by site-disorder → film-couplings → film-lambda → film-kmc (or film-workflow); it still runs.
- hl-gen / hl-energies grouped with dh-energies; 45 main-path commands marked ★ in the menus and the module overview;
  superseded commands hidden by default (View → Show superseded commands). Full list (Chinese): docs/命令分层总表.md.

## Changes in 2.13.0 (rates averaged over the ΔE_ST distribution of a film; MR-TADF / inverted-gap reference set and k_RISC calibration)

- `tadf-snap` (new): emitter molecules of a host–guest MD film (the same molecules in several frames) with the neutral ESP
  charges (conformational vs environment part); `--read` collects S1, T1, T2, ⟨S1|H_SO|T1⟩, ⟨S1|H_SO|T2⟩ and f(S1).
- `tadf-ens` (new): k_RISC averaged over the ΔE_ST / SOC distribution instead of the rate at the mean gap. Frames of one
  molecule are averaged (fast exchange), molecules form a static ensemble; ensemble transient PL analysed as in
  experiments, stretched exponent β of the delayed part, analytic Gaussian average, Marcus or `--nominal` (scaled tadf
  rates), `--gap-mean`, electrical excitation, and `--exp-trpl` for measured TRPL (β, ⟨τ⟩, rms log error).
- `tadf --disorder`: optional SOC column per site; stretched exponent of the delayed part; transient curve written.
- `photo-bench` (new): 43 measured rows for MR-TADF and inverted-gap emitters (33 molecules, 15 articles, 32 k_RISC):
  peak, FWHM, PLQY, ΔE_ST, lifetimes, k_r, k_ISC, k_RISC with DOI, medium, host, concentration, temperature, grade and
  role; computed-vs-measured statistics; leave-one-out calibration of log10 k_RISC with jackknife+ intervals for new
  emitters (semi-empirical Marcus baseline when no calculations exist: error factor 12.8 → 3.9 on 27 values).
- Interface: optics group "Film disorder and delayed fluorescence" (tadf-snap, tadf-ens); photo-bench in the calibration centre (calib recognises its outputs); result views. Tests: test_v173, test_gui_v2121.

## Changes in 2.12.0 (calibration phase: calibration centre)

- New command `calib`: calibration map of 14 predicted properties (crystal / film mobility, σ, solid-state IE/EA, Tg,
  orientation, Δn, GSP, S1/T1/ΔE_ST, rates, spectra, PLQY, devices) with the commands that predict and calibrate each,
  the measured values already built in, the error target and the missing data. With a project folder all JSON results
  of crystal-bench, ml-calib, theta-calib, tg-calib, bench-ref, bench-run, risc-rank and exp-compare are collected
  into a status per property and the next command; calib_status.json / .csv / .md are written.
- Interface: new compare group "Calibration centre" (calib, crystal-bench, ml-calib, bench-ref) with a status view.
- Document (Chinese): docs/Mobilis_校准路线图与整合方案_2026-12-13.md.

## Changes in 2.11.1 (fixes from real external program 6.1 outputs)

  already holds corrected energies in TDA-root order, states are relabelled by corrected energy with a note.
- Ground-state energy: FINAL SINGLE POINT ENERGY of a TD-DFT run is the energy of root 1; DE(CIS) is now removed, and
  for double hybrids MP2 TOTAL ENERGY is used. DOSOC runs keep FINAL. dh-energies now combines the right ΔE_SCF.
- SOC values near the two-decimal print resolution of the SOCME table are flagged (upper bound when printed as 0).

## Changes in 2.11.0 (external program as a full data source, inverted singlet–triplet gaps, cross-geometry state matching)

  (D) correction (each row verified as TDA + correction = corrected, eV or Eh), ground-state energy (excitation of the
  followed root removed), SOC, Hessian modes / imaginary frequencies / ZPE. `--out` writes the vertical energies as
  energies.json. Clear warning when no (D) correction is recognised.
- tadf: detailed balance for inverted gaps (RISC from the correlation function, ISC from k_ISC·P_S = k_RISC·P_T with
  vibrational partition functions); `--balance auto|on|off`; triplet manifold ordered by energy with detailed balance
  between neighbours; new inverted-gap delayed-fluorescence diagnostics (regime, K_eq, yields after optical and
  electrical excitation, triplet harvesting, pre-equilibrium, Marcus activation energies, level-of-theory note).
- `dh-energies` (new): adiabatic energies by definition B (minimum over the S1/T1 geometries of ΔE_SCF + excitation
  energy) with the three-geometry comparison, optional ZPE → E00, writes energies.json.
- `state-match` (new): matches excited states between geometries by CIS determinant overlaps (default), transition
  the second-order coupling via T2 is split into parts parallel and perpendicular to ⟨S1|H_SO|T1⟩ and tadf gives a
  definite value instead of a random-sign range.

## Changes in 2.10.0 (deposition protocol, per-molecule polarizable refractive index, substrate-temperature scan)

- film-setup (all-atom and `--cg`): `--insert grid` places new molecules above the least-filled cells of a
  `--grid`×`--grid` grid; `--thermostats 2` keeps deposited molecules at T_sub and cools new molecules from `--T-mol`
  to T_sub within `--new-cool-ps` (first cycle uses deposit_first.mdp; OLD/NEW index groups); `--seeds N` writes N
  independent seeds plus run_seeds.sh/.bat. CG insertion minimum distance is now 5 Å.
- order and gsp accept a seeds folder or several films and report mean ± sample standard deviation.
- refractive `--thole`: Thole-damped atomic polarizabilities per molecule, calibrated to DFT static polarizability
  (`--thole-fit full|iso`), tensor Clausius–Mossotti over the film interior (`--trim`), n_o, n_e, Δn (Vuks for
  comparison), dispersion to `--wavelength` (620 nm) from `--td` or `--e0`, depth profile, several films.
- dep-scan (new): substrate-temperature scan from Tg (default 0.75–0.95 Tg) with multi-seed CG deposition,
  backmapping, order, Thole Δn, GSP and optional Θ; resumable, job scripts (per job, run_all, SLURM array, PBS),
  one-page report with rate-model fit and optional comparison with experimental CSV.
- Interface: "substrate-temperature scan" in the film domain, result views for dep-scan, refractive --thole and
  multi-seed order/gsp; fixed the gsp/tsl/cg-speedup result views.

## Changes in 2.9.0 (crystal-bench reference set grouped by role)

- crystal-bench reference set (19 rows): 13 core crystals for the calibration (TES-ADT, diF-TES-ADT, TIPS-pentacene,
  BTBT, Ph-BTBT-C10, C10-DNTT, C10-DNBDT-NW, PDIF-CN2 electrons, five BQQDI electron transporters; new: Ph-BTBT-C10,
  C10-DNTT, PDIF-CN2); four cross-check crystals of earlier Mobilis papers (rubrene, C8-BTBT, DNTT, pentacene) with
  harmonized literature ranges, computed and summarized separately and kept out of the calibration unless
  `--include-crosscheck`; naphthalene computed only. New value kind "range" (geometric mean, half the log range as
  spread); user tables may give lo, hi and role. Interface: role column, cross-check banner, new option.

## Changes in 2.8.0 (molecular-crystal mobility benchmark)

- crystal-bench (new command): a folder of `<name>.cif` files → per crystal built-in EHT couplings (benchmark scale),
  dynamic disorder σ_J/J of every dimer group from the measured atomic displacement parameters (geometric mean of the
  independent-molecule and libration-only bounds; 0.3 with a warning when the CIF has none), transient-localization
  mobility in the transport plane, and with a reorganization energy the zero-field hopping mobility (exact
  homogenization formula) and 2|J|/λ. The plane is the pair of lattice axes with the largest projected Σ J² r∥²
  (or `--planes name=ab`). λ from `--lambda-dir` (`<name>_lambda.json`), `--lambda-table` or `--lam`.
  Built-in measured mobilities (15 rows: rubrene, C8-BTBT, diF-TES-ADT, TES-ADT, TIPS-pentacene, BTBT, naphthalene
  hole/electron, DNTT, C10-DNBDT-NW, five BQQDI electron transporters) with method, direction, temperature, source
  and check level; `--list`, `--checklist` (structure download list), `--exp` (own values). Error factor, bias and
  share within ×3 for TLT, hopping and the regime-weighted consensus; level-A averages go to ml-calib automatically
  (`--include-b`, `--include-max` add quoted and best-device values). Example examples/crystal_bench_demo.
- Interface: Results and experiment → Benchmarks and literature → Molecular-crystal mobility benchmark, with folder
  choosers, a per-crystal result table and the calibration summary. Tests test_v168, test_gui_v280.

## Changes in 2.7.0 (machine-learning calibration of computed mobilities against experiment)

- ml-calib (new command): physics baseline from mu_calc or a regime-weighted consensus of transient-localization
  and hopping mobilities (weight = TLT regime probability from diagnose --uq or a logistic in 2|J|/λ). Δ-learning on
  log10 μ with raw, offset, linear, ridge (descriptors, penalty chosen inside each fold) and Gaussian-process (ARD,
  measured scatter as noise) models; models with too many parameters for the data are skipped. Leave-one-out
  cross-validation of everything incl. hyperparameters (MAE, RMSE, Spearman, within ×2/×3/×10), simplest model within
  one standard error kept, worst materials listed. Jackknife+ prediction intervals for new materials with their LOO
  coverage, GP σ with its coverage. JSON with the saved model (--apply for new tables), CSV, parity figure. Example in
  examples/ml_calib_demo. Interface entry in compare → benchmarks. Tests test_v167, test_gui_v270.

## Changes in 2.6.0 (isostructural substitution: crystal structures of new members of a series)

- cif-substitute (new command): side groups of a measured parent crystal are replaced by new groups to obtain the
  crystal structure of a molecule of the same series that has not been made or solved yet, assuming the same packing;
  the result goes straight into crystal, transfer integrals and mobility. Cuts by atom numbers (`--cut A-B`, listed by
  `--list` together with the hydrogen positions) or `auto` (side groups on the largest ring system); symmetry-equivalent
  groups of a molecule on a symmetry element are replaced by symmetry. Group library: n-alkyl Cn, sec:a,b, br:a,b
  (2EH, 2BO, 2HD, 2OD), tBu, Ph, PhCn, Cy6, ChxCn or an xyz fragment with a dummy atom X. Conformer search over the
  attachment rotation and every rotatable bond, then relaxation of group torsions, small bending of the new bond, rigid
  molecule and the cell parameters allowed by the space group, with a Lennard-Jones force field (UFF parameters) and an
  alkane torsion term. The force-field cell error found on the parent is removed from the new cell; X-ray hydrogens
  are moved to neutron bond lengths first. Checks (volume against the additive estimate, axis changes, contacts,
  crowding, group growth, Z' > 1, close second conformer) give a confidence high / medium / low. Outputs: corrected and
  uncorrected CIFs, alternative conformers, JSON and CSV summary. Round trip on rubrene (phenyl → phenyl): volume
  +2.0 %, cell lengths within ±2.4 %.
- Interface: new entry in structure → crystal structure and dimers, with hints, CIF filter and a result table with
  confidence and baseline banners. Missing Chinese texts of some 2.5 messages added. Tests test_v166, test_gui_v260.

## Changes in 2.5.0 (solvatochromism, host polarity and fluorescence anisotropy)

- solvato (new command): absorption and emission peaks, Stokes shift and ΔE_ST in solvents and rigid hosts from the
  ground- and excited-state dipoles (point dipole in a spherical cavity; dipoles read from Gaussian outputs and
  superposed on the heavy atoms, so non-parallel dipoles are handled). Stokes shift = 2|Δμ|²/a³·Δf; the electronic
  term goes into the constant gas → solution offset unless `--electronic`. T1 as locally excited (`--t1-mode le`),
  charge transfer (`ct`) or with its own dipole (`--mu-t`) gives ΔE_ST against polarity. 22 solvents and three
  polymer hosts built in, any medium as name:eps:n; `--relax` for incomplete relaxation in rigid films. A measured
  series (`--exp`) is fitted (Lippert–Mataga) to |Δμ| with its standard error and compared with the calculation;
  per-medium errors are given after removing the constant offset.
- pl-aniso (new command): fundamental anisotropy r₀ = (3cos²β − 1)/5 from the absorbing (S0 geometry, any state) and
  emitting (S1 geometry) transition dipoles; Perrin depolarization in solvents (viscosity table); energy-migration
  depolarization in doped films against the weight fraction (random walk with Förster rates, static orientations,
  optional Θ); measured r gives r₀, β and the homo-transfer Förster radius.
- Interface: new group "solvent effects and polarized fluorescence" in the emission domain with hints, file filters,
  result tables and banners. Tests test_v165, test_gui_v250.

## Changes in 2.4.0 (measured spectra, lifetimes and n,k against the predictions)

- exp-compare (new command): measured optical data against the predictions in one run. Reads PL, absorption
  (absorbance or transmittance), PLE and phosphorescence spectra, decay curves (optionally with the instrument
  response) and ellipsometry n,k directly from instrument text exports (any delimiter, decimal comma, header lines,
  several columns chosen with FILE@N or FILE@name; x in nm, eV or cm⁻¹ and time units recognised). Calculated side:
  the spectrum CSV, Gaussian excited-state outputs broadened into absorption, any two-column table, tadf /
  tvcf / emitter-report JSON, refractive JSON or n k table. Metrics: peak, FWHM (mirrored half width at a
  neighbouring band), 10 % onset, lowest absorption band, peak and width differences, shape overlap and RMS error
  (as calculated and aligned), Stokes shift, 0-0 crossing; suggested excitation-energy shift and inhomogeneous
  broadening. Decays: one / two exponentials, tail fit or reconvolution, Poisson weights, BIC choice; with the PLQY
  k_r, k_ISC (upper bound), k_RISC compared with the calculated rates (log10 ratio). n,k: mean / RMS Δn (all and
  transparent range), n at 550 / 633 nm, k maximum, birefringence. Outputs JSON, metrics CSV and overlay figures.
- Interface: new group in the emission domain, main options, hints, file filters, result table and banners, news.
- Tests tests/test_v164.py, tests/test_gui_v240.py.

## Changes in 2.3.0 (reorganization and induction energy of hopping units)

- film-units --unit-lambda (new): λ per hopping unit, given directly (RES=λ or RES=λ1,λ2) or from the atom
  decomposition of the molecular λ (neutral and ion frequency outputs): λ_u = λ_mol · (share_u / λ_harm) / p_u²,
  p_u the ion-charge fraction on unit u in that calculation (harmonic response ∝ charge²). The factors scale the
  film-lambda λ (quantum and classical parts); `<out>_lambda.json` is written for film-kmc; units of one species
  with different λ get labels RES_u1, RES_u2 (gas-phase levels copied). Needs `--lambda-json`.
- film-units --export-fragments (new): capped unit fragments (H on the cut bonds) for a four-point λ per unit.
- film-units --induction (new): the localization term of the unit site energies is the full energy difference of the
  unit charge and the spread charge in the polarizable environment (Thole, as site-disorder), one cluster
  calculation per molecule and frame (`--induction-inner`, default 10 Å).
- TAPC, 400-molecule glass, one frame (default charges, demonstration): induction part −122 meV on average, σ 32 meV;
  B3LYP cation 54 % / 46 % on the two units → unit λ 0.228 / 0.211 eV (2.05 / 1.90 × 0.111 eV); unit-network μ
  2.1–2.4e-4 → 1.8–2.4e-4 (induction) → 0.95–1.2e-4 cm²/Vs (unit λ), far below experiment (8.5e-3).
- Interface: new main options, hints, induction / unit-λ banners; the unit λ file is filled in for film-kmc.
- Fix: intramolecular hop count shown as 0 after relabelling.
- Tests: tests/test_v163.py, tests/test_gui_v230.py.

## Changes in 2.2.0 (conformational term: partial relaxation, conformer-specific polarization, sample size)

- site-conf --relax (new): the conformer export also writes a partial relaxation: the neutral molecule is optimized
  with the torsions of the rotatable bonds frozen at the MD values (opt=modredundant), the ions are computed at that
  geometry (geom=check). Read with `--conf-source relax`; static / dynamic σ at the MD and relaxed geometries
  (JSON key `relax`).
- site-conf --conf-polarize (new): each conformer uses its own charge change of the ion (ESP charges, else Mulliken)
  instead of the species mean, recomputed in the polarizable environment of the same molecule and frame (Thole, as
  site-disorder); gas and relax sources add electrostatics + induction, env adds the induction part only. Reference
  `--pol-ref mean|species`, `--pol-radius`, `--pol-inner` (default 14 Å, within 10 meV of the fully self-consistent
  result, 8× faster). JSON key `polarize`. All new single points request `pop=chelpg`.
- Sample-size check (new): bootstrap over molecules of the static conformational σ (68 % interval, standard error),
  interval of the map R², and the number of molecules a standard error of `--sampling-target` (10 meV) needs
  (JSON key `sampling`).
- site-conf --extend-molecules N (new): adds N new molecules per species to an existing export where the
  frame-averaged EHT HOMO distribution has its largest gaps.
- TAPC (48 ωB97X-D conformers, 12 molecules × 4 frames): static σ 66 meV, 68 % interval 31–81 meV, standard error
  26 meV, about 80 molecules needed for 10 meV; the conformer-specific polarization correction varies by 55 meV
  between conformers (mostly dynamic), static σ after it 50 meV.
- Interface: new main options of site-conf, hints, sample-size / polarization / relaxation banners, three news items.
- Tests: tests/test_v162.py, tests/test_gui_v220.py.

## Changes in 2.1.0 (hopping units inside molecules, ion multipoles, calibration check)

- film-units (new): molecules built from weakly coupled units (e.g. the two triarylamine halves of TAPC) are split into
  hopping units (`--units RES=auto` at sp³ carbons, or atom ranges). The frontier orbitals of every molecule are
  rotated among themselves onto the units (Pipek–Mezey with unit populations), which gives the unit energies and the
  intramolecular coupling; intermolecular unit couplings from the same unit orbitals. Unit site energies = molecular
  site energy + unit energy deviation (`--eps-scale`) + electrostatic localization term (`--no-loc`). Sites and pairs
  CSV for film-kmc (intramolecular hops included) and a diagnosis (localized fraction; unit network recommended at ≥ 50%).
- site-disorder / film-sites --ion-multipoles (new): distributed multipoles of the ions; Δq from the two punch files
  (same charge model as the neutral multipoles, required), Δμ and ΔΘ in the permanent field (−Δμ·F − ⅓ΔΘ:∇F).
- film-couplings: quality of the calibration (good / fair / poor), median-ratio k, dimers off by more than 3×, k and R²
  without them, and advice (JSON `calibration.advice`).
- Large films: C(r) of site-disorder uses a periodic k-d tree above 1500 sites per frame (linear memory; same result).
- Interface: film-units in the film mobility group with a result view; --ion-multipoles among the main options;
  calibration table after film-couplings; news entries.
- Tests tests/test_v160.py, tests/test_v161.py, tests/test_gui_v210.py.

## Changes in 2.0.0 (Mobilis 2: mobility ranges, conformational term in the environment)

2.0 is a major version: the amorphous-film workflow built up in 1.69–1.98 (molecule, force field, bulk glass, site
energies, couplings, reorganization energies, mobility and extraction as in experiments) is now the main line. New in
this release:

- site-conf --conf-source env (new): the conformational term from the embedded single points minus the electrostatic
  and induction shift that site-disorder computes for the same molecule and frame, i.e. the conformational variation as
  it acts inside the film (screened by the neighbours), without counting the electrostatics twice. Static / dynamic σ
  in the gas phase and in the film are reported (JSON key `screening`). Needs `--embed` jobs and `--sites`; the default
  stays `gas`.
- film-kmc mobility to report (new): with fewer than 20 effectively occupied sites the non-dispersive extrapolation is
  run automatically and the result is a range, direct solution – extrapolation (also for μ_zz); JSON key `mu_report`.
  `--no-auto-range` turns this off.
- film-network --lambda-json (new): λ, λ_out and gas-phase levels per carrier from film-lambda, as in film-kmc; `--lam`
  is no longer required; the 0.1 eV default of λ_out is now reported as a note.
- film-network --temperatures (new): μ(T) of the largest random networks with GDM σ and Arrhenius E_a, free of the
  finite-size error of the film; effectively occupied sites per size.
- Fixes: site-conf --sites with cation-only (or anion-only) single points failed; film-kmc --lambda-json with a file
  that is not a film-lambda result gives a message instead of a traceback.
- Interface: the new options among the main options with hints; result views for film-kmc (mobility range),
  film-network (μ(T) fit) and site-conf (gas → film σ); news entries for 2.0 and 1.98.
- Tests tests/test_v159.py, tests/test_gui_v200.py.

## Changes in 1.98.5 (more frames for the conformer single points)

- site-conf --extend-frames N (new): with --export of an existing conformer folder, adds N frames per molecule (the
  same molecules, unused frames farthest from those already taken) as new conf_xxx folders appended to
  conformers.csv; finished jobs are kept. More frames per molecule separate the static and dynamic parts of the DFT
  conformational disorder more reliably.
- tools/flat_jobs.py: --unfinished flattens only the jobs without normal termination (job numbers still count all
  jobs, so they stay unique); DIMERS '-' for no dimers.
- Test tests/test_v158.py.

## Changes in 1.98.4 (dma, non-dispersive extrapolation, multipoles on flexible molecules)

- film-kmc --nondispersive (new): when few sites are effectively occupied at room temperature, the frozen film is
  solved at 300–1000 K, the lowest five temperatures with at least 20 (--nd-neff) effectively occupied sites are
  fitted with ln μ = a − (2σ/3kT)², and the fit is extrapolated to --temperature and --temperatures: the mobility of
  the large-system (non-dispersive) limit (Lukyanov and Andrienko 2010; Mondal et al. 2021). The direct values are
  listed as well; a long extrapolation is flagged. JSON key `nondispersive`.
  Limit 4, Limit 1 for H, radii 0.65 / 0.325 Å); the grid part runs in --jobs processes. s, p, sp, Cartesian d and
  Cartesian d and spherical d, f) to 1e-10. Cite A. J. Stone, J. Chem. Theory Comput. 1, 1128 (2005).
  dipole and quadrupole is rotated with its own local frame (the atom and its bonded neighbours) and follows the
  torsions; before, one rotation was used for the whole molecule. Unchanged for rigid molecules.
- tools/add_xqc.py (new): for jobs run in place (run_all_conf.bat / run_all_dimers.bat), adds scf=xqc to the
  jobs that did not terminate normally (--all: every job, before the first run); line endings kept, an existing
  scf= merged. The batch files skip finished jobs, so running them again recomputes only these.
- docs/COMMANDS*.md regenerated (now including batch1-gen --xqc of v1.98.3); tutorial 11 section 5 and the user
  manual updated.

## Changes in 1.98.3 (residue names, SCF of the ion jobs, job flattening)

  (CBP_01_S0_optfreq), and bulk-setup / film-setup took the first 5 characters (CBP_0), which did not match
  --species CBP=…. The suffix (_01_S0_optfreq) is now removed first: CBP, mCP, MTDAT; names without a suffix are
  unchanged (NPB, TAPC). bulk-setup prints the residue names. Existing bulk glasses and films are not affected.
- site-disorder, film-couplings and the other film commands: when none of the --species names occurs in the frames,
  the error lists the residue names that the frames contain.
- batch1-gen --transport --xqc (new): scf=xqc in the ion jobs (04, 05, 08, 09, 20, 21), for molecules with
  near-degenerate frontier orbitals whose ion SCF oscillates (mCP, LUMO spacing 4 meV; MTDATA).
- tools/flat_jobs.py --xqc (new): scf=xqc in the conformer jobs, merged with an scf= option already in the route
  (scf=(tight,xqc)); dimer jobs are not changed.
- Tutorial 11, section 10: residue names in --species, the two --xqc options, and four new rows in the table of
- Test tests/test_v155.py.

## Changes in 1.98.2 (hands-on checklist in tutorial 11)

- Tutorial 11, section 10 (new): the full sequence for one material in the order it is done (CBP, 400-molecule bulk
  glass; the workflow of TAPC, NPB, mCP, CBP and MTDATA in the paper): folders and paths; submission order of the
  batch1-gen jobs, which fchk and log files to keep, checks of job 01 (imaginary modes; frontier-orbital spacing decides
  (mSeminario bonds and angles, prebuilt torsions, total charge) and the papers to cite; the bulk glass and the 21
  frames; site energies, couplings with both orbital counts, reorganization energies; export, flattening and restoring
  of the calibration dimers and conformer single points; calibration, conformational term and mobility; measured
  timings; errors met in practice.
- Tutorial 11, section 2: --geometry now recommends the default auto and warns against forcing qm for flexible
  molecules (the example used --geometry qm).
- tools/flat_jobs.py, tools/restore_jobs.py (new): flatten the jobs written by film-couplings --export-dimers and
  site-conf --export into D###.gjf / C###.gjf (own %chk names, LF line endings, job_map.csv) for a cluster, and copy the
  log / fchk files back afterwards, listing missing jobs and jobs without normal termination.
- Test tests/test_v154.py.

## Changes in 1.98.1 (fixes of the example case)

- Chinese command-line interface: the fragment translation no longer renames options. Fragments such as "only " and
  "carriers" turned --only, --sigma-only, --pair-only and --embed-carriers into --只有 and --embed-载流子 in the help and
  usage lines of case, project, ceds, polar and site-conf (since v1.94); fragments are no longer replaced inside option
  names.
- case: the tutorial path and the path of the copied folder are printed untranslated (the English interface showed a
  non-existent 12_mCPExample cases: … file). case run / case compare inside a copy of the case no longer need --dir .
  (the current folder is used when it holds that case's case.json).
- Tutorial 12: section 1 states that the case is a simplified quick demonstration and lists the differences from the
  full workflow (MLJ, film-lambda, 100 K/ns, 21 frames, ESP force-field charges, DFT calibration, conformational term);
  section 9 no longer predicts that the calibration closes the gap (TAPC and NPB are too high after calibration) and
  adds the conformational term and the rate model.
- Note: "μh 2.3e-4 (TOF 5e-4)" of 1.98.0 is the 250-molecule box; case compare reports the size-extrapolated
  μ∞ = 8.8e-5, about 6 times below the measurement.
- Test tests/test_v153.py.

## Changes in 1.98.0 (built-in example case mCP, tutorial 12)

- case (new): built-in worked examples of real molecules. list / info / open (copy inputs and reference results into a
  working folder) / run (all built-in steps, --only to choose) / compare (results of the folder, or the bundled
  reference, next to the measured values of bench-ref exp4; --out writes a csv for bench-ref).
- mCP case (mobility_tool/cases/mcp): hand-drawn start structure, optimized neutral / ion structures, B3LYP/6-31G(d)
  ESP charges, λ and IP / EA estimates, ff-build force field, 250-molecule amorphous bulk MD (1.107 g/cm³ at 300 K),
  reference outputs of couplings, site energies and mobility. σh 117 meV (TSL 140), film IE onset 5.72 eV (UPS 5.9),
  μh(300 K) 2.3e-4 cm²/Vs in the 250-molecule box (TOF 5e-4), about 1e-4 after size extrapolation.
- Interface: File → Open example case… (also toolbar and Help): copy the case, open every step with its fields filled
  in, run all built-in steps, compare with experiment, open the tutorial.
- Tutorial 12 (Chinese): the mCP case step by step, with checkpoints and the sources of the remaining deviation.
- Tests tests/test_v152.py, tests/test_gui_v1980.py.

## Changes in 1.97.1 (interface)

- site-conf --conf-model / --seed among the main options (with --calibrate); calibration table with the model of the
  conformational term (map / gauss / none, none as a warning).
- Test tests/test_gui_v1971.py.

## Changes in 1.97.0 (conformational disorder from DFT conformers)

- site-conf --calibrate: the IP fit uses every conformer with neutral and cation energies (hole-only sets have no
  anion jobs; before, only conformers with all three states were used); the EA term is left out when no anion
  results exist.
- --conf-model auto (default) / map / gauss, --seed: when the EHT levels do not follow the DFT ionization energies
  (R² < 0.5), each molecule gets one static offset drawn from a Gaussian of the static σ of the DFT conformers (the
  same molecule in several frames), constant over the frames; without such a σ and with a weak map, no term is
  added. Example: TAPC (47 ωB97X-D conformers, R² 0.35) → static σ 66 meV.
- Test tests/test_v151.py.

## Changes in 1.96.1 (interface)

- ff-build first in Structure & modelling → Force fields & MD; result view with a summary, "bulk-setup with this force
  field" and one torsion-gen button per soft torsion (i,j,k,l from the itp).
- Test tests/test_gui_v1961.py.

## Changes in 1.95.1 (interface for 1.94.0 and 1.95.0)

- adp-disorder: .cif filter; σ table per dimer group with main motions; σ/J̄ bounds on top; "Run tlt with σ/J̄"
  fills tlt; advice when the CIF has no U_ij.
- tlt-map: --adp-json filled from the CIF folder; anisotropy table with frustrated loops in red.
- tlt --optcond / --omega-max / --out (μ(ω) plot with the displaced Drude peak); dp --density marked new.
- fet-check and mu-t result views (r factor, effective mobility, TLM; fits and calculation–experiment comparison).
- site-disorder / film-sites --multipoles file chooser lists multipole punch and itp files.
- Test tests/test_gui_v1941.py.

## Changes in 1.95.0 (MD force-field charges for site energies)

- site-disorder / film-sites --multipoles RES=mol.itp: the force-field charges of the MD (e.g. RESP) replace the
  neutral charges, consistent with the film; the state charge changes Δq are kept. The atom order is checked.
- Charges of open-shell Gaussian outputs ("Mulliken charges and spin densities", e.g. a cation opt+freq) are read;
  before, the ion fell back to frontier-orbital Δq.
- Test tests/test_v150.py.

## Changes in 1.94.0 (lattice dynamics, band anisotropy and checks of experimental data)

- adp-disorder (new): dynamic disorder of the transfer integrals from the measured anisotropic displacement
  parameters of a single-crystal CIF: symmetry-expanded U_ij, rigid-body TLS fit, scaling to the target temperature,
  sampled rigid motions with EHT couplings; upper (independent molecules) and lower (librations only) bounds of σ_J,
  linear shares by motion, σ/J̄ for tlt --sigma; --tlt runs TLT with the σ of every bond.
- tlt-map (new): band anisotropy map of the transport layer (J̄, Θ, φ, gauge-invariant loop sign), TLT gain of the
  unfrustrated and of the isotropic ideal structure on a model lattice, literature values of 20 materials.
- tlt --optcond (new): optical conductivity μ(ω) from the TLT Hamiltonians (Kubo), displaced Drude peak in THz.
- dp: anisotropic 2D deformation-potential mobilities (Lang 2016) next to the single-direction formula; Hall factor,
  Hall mobility and Seebeck coefficient (--density) on the tight-binding band; checks of common misuses.
- fet-check (new): reliability of measured transistor mobilities (μ(V_G), threshold, reliability factor r,
  μ_eff, kink warning, transfer-length method for R_c W and intrinsic mobility).
- mu-t (new): power-law exponent and activation energy of calculated and measured μ(T), signature and comparison.
- Tests tests/test_adp_disorder.py, tests/test_tlt_map.py, tests/test_exp_checks.py.

## Changes in 1.93.1 (interface)

- bench-ref: --dataset (exp4) and --detail marked new with hints; comparison table with values outside the measured
  range in red and a summary on top; the sources table of --detail --write shown.
- Help → Experimental reference table (TAPC / NPB / CBP / mCP) opens the bundled document.
- Test tests/test_gui_v1931.py.

## Changes in 1.93.0 (measured reference values of four materials)

- bench-ref --dataset exp4: measured values of TAPC, NPB (α-NPD), CBP and mCP from several papers (μh, μe, σh, film
  IE, T1, ΔE_ST, Tg, order parameter S, surface-potential slope), each with method, conditions, source and check
  level; ranges where sources disagree; no guessed values.
- bench-ref --detail (with --write: ref_exp4_sources.csv); comparisons report whether a value lies inside the
  measured range (log scale for mobilities).
- Test tests/test_v146.py.

## Changes in 1.92.1 (interface)

- refractive --lineshape / --td-shift among the main options (with --td); line shape and shift in the dispersion plot title.
- Test tests/test_gui_v1921.py.

## Changes in 1.92.0 (absorption bands without Lorentz tails)

- refractive --td --lineshape gauss (new default): each excited state is a Gaussian band of FWHM --gamma with its
  Kramers–Kronig partner (Dawson function). The absorption k now vanishes in the transparent range instead of the
  Lorentz tail (k ≈ 0.008 at 550 nm for a band at 330 nm), which matters when the n k table goes to outcouple --nk.
  --lineshape lorentz keeps the former behaviour.
- refractive --td-shift: shift all excited-state energies (e.g. measured minus computed absorption peak).
- Test tests/test_v145.py (numerical Kramers–Kronig check, sum rule, transparent-range k).

## Changes in 1.90.1 (interface)

- cg-backmap --ff-top / --expand among the main options; topol.top next to the film frames filled in; .top filter.
- gsp --charges file chooser filters itp / Gaussian outputs.
- theta / refractive --fit-atoms / --max-rmsd among the main options; a failed superposition gets advice with a jump
  to --fit-atoms in the error panel.
- Warning lines of every command window in red; reorg-decomp warns on top when the neutral and ionic minima differ.
- Test tests/test_gui_v1901.py.

## Changes in 1.90.0 (back-mapping with real force-field files; flexible molecules)

- cg-backmap --ff-top: [ defaults ] / [ atomtypes ] taken from an all-atom topol.top (without its #include lines)
  when the molecule itp carries no atom types; undefined atom types are reported before any run. --expand F scales
  the CG film laterally and above the substrate (e.g. (ρ_CG/ρ_AA)^(1/3)) so that the atoms fit.
- Back-mapping run: a soft-core minimisation first (neighbours see each other through soft-core LJ, no charges, so
  overlapping atoms give no infinite forces), then the full minimisation and the relaxation. The relaxation removes
  the centre-of-mass motion of the film (index group FILM): before, the push of the frozen substrate could send the
  whole film off at ~2 Å/ps.
- gsp: --charges RES=file.itp; film thickness and interior taken frame by frame (a film that moves between frames is
  no longer read as one thick film).
- refractive / theta --film: --fit-atoms (rigid core, e.g. 1-24, used to orient flexible molecules) and --max-rmsd.
- reorg-decomp warns when the ion is a different conformer (RMSD > 0.5 Å or λ > 2 eV): the harmonic analysis is then
  invalid; re-optimise the ion from the neutral geometry or use four-point energies.
- Test tests/test_v139.py.

## Changes in 1.89.1 (interface: new grouping and consistent names)

- Menus grouped by the result you want, in seven domains with one menu and one colour each: Structure & modelling,
  Charge transport, Emission & excited states, Films & morphology (new: deposition, orientation, Tg, site energies,
  film mobility), Devices & optics, Jobs (program runners, batch jobs and scans, flowcharts, job manager, program
  paths) and Summary & comparison (reading finished calculations, screening, benchmarks, literature comparison).
  The former Build, Compute, Analysis and Tasks menus are merged into these; shortcuts unchanged.
- Groups named by purpose; every command in exactly one group. Command names follow one pattern ("X: generate inputs"
  / "X: read results", "Mobility: …", "Transfer integrals: …") and never repeat a page name. Pages show readable
  titles; project files and settings are unchanged; Ctrl+K still finds the old names. English for every new name.
- Menu paths in messages and the interface section of the user manual updated.
- CG hooks of 1.89.0: cg-lj in the coarse-grained film group (recommended, before cg-ibi) with files filled from
  cg-map / cg-bonded, a result view (all-atom vs CG RDF of the best iteration, density per iteration) and the fitted
  itp / nonbond_params.itp filled into film-setup --cg; cg-speedup refuses the factor when the all-atom MSD exponent
  is below 0.7 (glassy run); cg-backmap --max-conf / --k-best among the main options, first / final overlap counts.
- Tests tests/test_gui_menus.py, tests/test_gui_v1891.py.

## Changes in 1.87.1 (interface release)

- cg-speedup, cg-backmap, gsp and tsl in the menus with result views (time scale; back-mapping table and next steps;
  surface-potential slope; TSL peak vs measurement with the inferred σ); k(λ) axis on the refractive plot.
- CG files filled into film-setup when --cg is ticked; relax.gro of the back-mapping filled into theta / refractive.
  Test tests/test_gui_v1871.py.

## Changes in 1.87.0

- **Coarse-grained vapour deposition** (`film-setup --cg`): CG itps (cg-bonded) and `_mapping.json` (cg-map) in
  place of the all-atom files, `--nonbond` adds the `[ nonbond_params ]` of cg-ibi, charge-free mdp with a 10 fs step;
  film-run unchanged. The faster CG surface relaxation reduces the face-on bias of all-atom deposition.
- **Tg-matched temperatures** (`film-setup --tg-exp --tg-model`): substrate and final temperatures at the
  experimental T/Tg in the model.
- **CG time scale** (`cg-speedup`): s = D_CG / D_AA from centre-of-mass diffusion; `film-setup --cg --speedup`.
- **Back-mapping** (`cg-backmap`): best-fitting all-atom conformer per CG molecule from a library of MD frames,
  substrate kept, topology, minimisation / relaxation inputs, optional `--run`.
- **n(λ) and absorption k(λ) from excited states** (`refractive --td`): Lorentz oscillators of the TD states (dipoles
  rotated into the polarizability frame) plus a background oscillator, in-plane and out-of-plane n and k for the film
  orientation; n k tables with absorption for outcouple.
- **Spontaneous orientation polarization and surface potential** (`gsp`): P_z, dipole order, slope in mV/nm
  (screened by ε_r ≈ n²) and the surface potential of the film from the interior dipoles and from the charge
  profile, with the depth profile of P_z; charges read from a film-setup directory.
- **Thermally stimulated luminescence** (`tsl`): glow curves from computed site energies (smoothed histogram,
  non-Gaussian tails kept) or a Gaussian σ, transport-energy model with multiple trapping and recombination; peak
  temperature, width, initial-rise energy; `--exp` overlays a measured curve and gives the equivalent Gaussian σ.
- cg-bonded itps use nrexcl 3. Tests test_v134–test_v137.

## Changes in 1.85.2 (interface release)

- **Multi-panel figures** (File → Multi-panel figure…, new module figpanel.py): result figures in order with (a)(b)(c)
  labels at single / 1.5 / double column width, preview, export 300–1200 dpi PNG, TIFF or PDF; "Add to multi-panel
  figure" in command windows.
- **FAQ** (Help → FAQ…): 13 searchable questions with one action button each, focused on comparing results with
  experiment. Tests tests/test_gui_figpanel.py, tests/test_gui_guide.py.

## Changes in 1.85.1 (interface release)

- **Guided workflows** (Help → Guided workflows, toolbar "Guide"): one guide per experimental quantity (single-crystal
  mobility, film TOF / SCLC mobility, TADF, OLED out-coupling / EQE, Tg, IP / EA levels) with ordered steps, an Open
  button per step, steps found from output files or ticked by hand, the next step marked, and how to compare with
  the measurement.
- Coarse graining: ff-charges, cg-map (bead table), cg-bonded (parameter table, bimodal warning), cg-ibi (target
  g(r), U(r), RDF deviation per iteration); files chained from cg-map to cg-bonded / cg-ibi and between IBI
  iterations. Tests tests/test_gui_guide.py, tests/test_gui_cg.py.

## Changes in 1.85.0

- **Force-field charges into an itp** (`ff-charges`): Gaussian ESP / CM5 / Mulliken or "element x y z q" files, bond-graph
  test_v131.
- **Coarse-grained models, first part** (`cg-map`, `cg-bonded`, `cg-ibi`): automatic or file mapping and mapped
  frames; bonded parameters by Boltzmann inversion with a CG itp; iterative Boltzmann inversion of the bead RDFs with

## Changes in 1.83.1 (interface release)

- **What to do on errors** (new module errorhelp.py): errors and failed command output are turned into cause + next
  step with one-click actions (go to the option to fill in, open the page named in the message, program paths,
- One-line hints beside some fields; film-kmc-mc --carrier both result view (μ of both carriers, γ/γ_L, where
  excitons form, --tile warning); torsion-gen / torsion-fit in a new group, minima / barrier table and copyable itp
  lines. Test tests/test_gui_v1831.py.

## Changes in 1.83.0

- **Torsion scans and force-field fitting** (`torsion-gen`, `torsion-fit`): relaxed-scan input; reading of the scan
  (dihedral from each optimized geometry), Fourier / Ryckaert–Bellemans fit of QM or QM − MM(without this torsion),
  `[ dihedrals ]` itp lines, barrier and conformer populations. Test test_v130.

## Changes in 1.82.0

- **Holes and electrons together, with recombination** (`film-kmc-mc --carrier both`): equal numbers of holes and
  electrons on the computed film, opposite charges attracting and like charges repelling (minimum image; cut-off half
  the box by default). An electron and a hole on neighbouring molecules recombine at once (or at the rate `--k-rec`);
  each recombined pair is replaced at random free sites (steady injection). Reported: μ of each carrier, the
  recombination coefficient γ = R/(n_h n_e) and its ratio to the Langevin value e(μ_h + μ_e)/(ε₀ε_r), and where
  excitons form (molecule of the hole / of the electron), so a host–guest film shows whether recombination happens on
  the emitter or on the host. `--lam-electron` gives a separate electron reorganization energy.
- **mlj2 in film-workflow** (`--rate mlj2`, optional `--lam-split`): `film-kmc --rate mlj2` takes the four-point
  λ1, λ2 of `--lambda-json` for species without `--lam-split` and prints the λ2/λ1 used.
- Test test_film_kmc_bipolar.

## Changes in 1.81.1 (interface release)

- refractive window: new options first and marked; result area plots the n_o / n_e dispersion and depth profile, with
  n_o, n_e and Δn near 550 nm on top. Test tests/test_gui_v1811.py.

## Changes in 1.81.0

- **Refractive-index dispersion and depth profile** (`refractive --e0 --lam`, `--write-nk-e`, `--profile`):
  n̄, n_o, n_e, Δn vs wavelength from a one-oscillator polarizability (below the absorption edge), n(λ) tables for
  outcouple, and n_o / n_e / density in slices along the normal of an MD film (`_profile.csv`). Test test_v129.

## Changes in 1.80.1 (interface release)

- film-kmc-mc: table of carriers, μ (Coulomb ± error), μ (exclusion only) and mean-field μ per density; single-carrier
  μ and the Coulomb / exclusion ratio at the highest density on top (highlighted when it differs from 1 by > 20%).
- After film-lambda, --lambda-json of film-kmc and --lam-split (four-point λ1, λ2 per species, following the chosen
  carrier, never over a typed value) of film-kmc, film-network and film-kmc-mc are filled in. Test tests/test_gui_v1801.py.

## Changes in 1.80.0

- **Many-carrier Coulomb KMC** (`film-kmc-mc`): many carriers on the computed film network at once, each hopping
  explicitly with site exclusion and Coulomb repulsion (minimum image, cut-off, screened by ε_r), with the film-kmc
  rate models (Marcus, Miller–Abrahams, MLJ, mlj2). For a set of densities n/N (default 10⁻³–3×10⁻², the range of OLED
  transport layers and SCLC devices) it reports explicit carriers with Coulomb, explicit carriers with exclusion only,
  and the mean-field μ(n), with the exact single-carrier value at the same field: where mean field holds and how much
  repulsion lowers μ. The drift velocity is the time average of the expected velocity Σk·Δx of each configuration
  (same mean as the realized displacement, far less noise at device fields), with errors from time blocks; small
  films are tiled so that the lowest density has at least 8 carriers. Like charges only (no bipolar recombination).
- Test test_film_kmc_mc. Interface: menu entry under film transport, main options --fractions, --field, --eps-r.

## Changes in 1.79.1 (interface release)

- film-kmc and film-network windows: --rate and --lam-split among the main options (--lam-split marked new).
- site-disorder and film-sites windows: per-residue --multipoles (several RES=FILE on one line) among the main options.
- What's new lists 1.78 and 1.79. Test tests/test_gui_v1791.py.

## Changes in 1.79.0

- **Distributed multipoles in the film site energies** (`site-disorder`, `film-sites` with `--multipoles RES=file`):
  charges, dipoles and quadrupoles of the neutral molecule per residue in the permanent field and potential, static
  and full mode (the first-order outer zone of the full mode still uses charges). Test test_v128.

## Changes in 1.78.0

- **Unlike-molecule hopping with separate neutral / ion frequencies** (`film-kmc --rate mlj2 --lam-split RES=λ1,λ2`,
  also `film-network`): one effective mode per species with ħω_N = ħω (λ1/λ2)^¼ and ħω_C = ħω (λ2/λ1)^¼; exact
  Franck–Condon factors of the displaced–distorted oscillators for the discharge of the donor and the charge of the
  acceptor, convolved with the classical part. Forward and backward reorganization (λ1_i + λ2_j vs λ1_j + λ2_i) differ
  for unlike molecules; the vibrational partition-function ratio is divided out symmetrically, so the rates obey
  detailed balance with the site energies. Equal to finite-temperature MLJ for λ1 = λ2. Test: test_rate_mlj2.

## Changes in 1.77.1 (interface release)

- state-track: banner on top of the output telling whether a root flip happened, with the step and the restart input.
- diabat: table of diabatic energies, Δq and character, and couplings |V| per method.
- film-network: table of μ per box length and μ∞, warning when not converged; _sites.csv / _pairs.csv written by
  film-workflow, site-disorder, site-conf and film-couplings are filled into film-network and film-kmc.
- Polarization page: distributed multipoles file (multipole punch) used for the site energies and solid-state levels of the crystal and MD
  snapshots (not for the e–h binding energy, where the permanent field cancels);
  --multipoles marked as new and shown first in the polar and morph windows. Test tests/test_gui_v1771.py.

## Changes in 1.77.0

- **Distributed multipoles** (`polar --multipoles`, `morph --site-energy polar --multipoles`, also the MD snapshots):
  atom-centred charge, dipole and quadrupole of the neutral molecule from a multipole punch file, rotated onto every
  molecule, replace the neutral charges in the permanent field and the environment potential (static and cross
  terms); the carriers keep their Δq charges. For molecules whose site-energy disorder comes from the quadrupole.
  Test test_v127.

## Changes in 1.76.0

- **Excited-state tracking** (`state-track`): follows the states of an excited-state optimization (or of several
  outputs in order) by the overlap of their excitation vectors with an optimal matching, so state labels stay
  continuous through crossings; reports root flips (the step and the root that continues the original state) and
  writes a `TD(root=m)` restart input from the step before the flip (`--write-restart`). `--select` picks the lowest,
  lowest bright, brightest, best-matching (`--ref FILE:N`) or largest / smallest CT-number (`--fchk --frag`) state.
- **Diabatic LE / CT couplings** (`diabat`): fragment charge difference (FCD) and generalized Mulliken–Hush (GMH)
  diabatization from one TD output and its fchk (state and transition densities built from the excitation vectors,
  Löwdin populations; or a full dipole table). Diabats with the same Δq are separated by diagonalizing H in their
  subspace. `--ground` adds the couplings to the ground state.
- **Large random networks** (`film-network`): the film network is tiled N × N (× N), site energies are redrawn as a
  correlated Gaussian field with the measured means, widths and correlation a·exp(−r/ξ), couplings by species pair,
  hop length and orientation; exact zero-field μ versus box size, μ∞ and a convergence check, compared with
  uncorrelated energies and the original film.
- **Tests of the affected parts only**: `tests/run_all.py --changed FILES`, `--since OLD_RELEASE`, `--only`,
  `--list` (selection from the import graph and the command → module map); `tests/golden.py` reference data;
  `pytest tests` runs the scripts. New tests are named by feature.
- **Generated command reference**: `docs/COMMANDS.md`, `docs/COMMANDS_zh.md` from `tools/gen_cli_docs.py`.

## Changes in 1.75.0 (interface release)

Every calculation added in 1.69–1.72 can now be found, filled in and inspected from the GUI.
- **Menus**: 16 new commands placed in their domains, including the new groups "Orientation and morphology" (order,
  order-model, film-density, film-dipoles) and "Bulk and glass transition" (bulk-setup, bulk-run, tg-fit, tg-calib);
  multipole, ct-number, fmo-ratio, theta-calib, inline-geom, bench-ref and screen.
- **Command windows**: required arguments first, then "Main options", the rest folded under "Other options"; recently
  added options marked "(new)"; last values remembered per command with "Restore defaults"; after a run the written
  files are listed, "Open output folder" is enabled and several figures can be switched.
- **Find function (Ctrl+K)** by Chinese or English name, command, option or keyword; **What's new** window (Help menu).
- **IP/EA page**: EOM-CCSD reference and multi-level IP/EA comparison sections. **Polarization page**: electron–hole
  pair binding energy section using the page's crystal and charges.
- Form fixes: list defaults, numeric options no longer treated as files, browse button for untyped positionals.
- Test tests/test_gui_v175.py.

## Changes in 1.72.1

- ct-number help: other program name removed.

## Changes in 1.72.0

- **Electron–hole pair binding energy** (`polar --pair`, `--pair-only`): E_bind(d) = E_coul + E_ind vs the e–h
  centroid distance in the crystal, with the induction beyond the cluster added as +(1 − 1/ε)e²/R; effective ε of the
  screened-Coulomb fit, E_CT(d) with gas-phase IP / EA; `<out>_pairs.csv` / `.png`. Test test_v125.
- **Correlated IP / EA and level comparison** (`ipea --eom-ip --eom-ea --compare --ref --out`): vertical IP / EA
- Wording of the changelog, manual and command help cleaned up: only external programs that Mobilis runs or reads are
  named.

## Changes in 1.71.2

Fixes found while checking the program against the Mobilis 2 manuscript:
- **film-kmc `--rate mlj0`**: the T = 0 Jortner rates violate detailed balance, but the zero-field solution
  symmetrized them as if they obeyed it and returned nearly the finite-temperature MLJ mobility. `exact_mobility` now
  refuses rates without detailed balance; for mlj0 the zero-field mobility tensor (also the two controls and μ(T)) is
  the linear response of the stationary master equation (`linear_response_mobility`), the drift of the network
  without a field is printed, and μ(F) is computed from v(F) − v(0). On a 20³ lattice (σ = 60 meV, λ = 0.2 / 0.05 eV,
  ħω = 0.2 eV) mlj0 gives a 1.5–4.5 times lower mobility than mlj, not the same value. mlj, Marcus and
  Miller–Abrahams results are unchanged.
- **film-density**: void clusters that touch across the periodic x / y faces are joined with union–find. Before, a
  void touching two others across a face was joined to only one of them, so the largest void could be too small.
- **tg-fit** on bulk-run output: reads the unbinned cooling curve next to bulk.json (5 K bins) instead of the 25 K
  table; an R²–T window that leaves too few windows in the temperature range is reduced to range/2.5 (whole point
  spacings) and reported; the hyperbola fit is bounded and, when T0 sits at the end of the data, says why. For the
  TAPC table of bulk-run the R²–T method now gives 459 K (window 100 K) instead of no fit. Test test_v124.

## Changes in 1.71.0

Descriptor, screening and benchmark layer from the comparison with five papers (details at the end of
docs/USER_MANUAL.md):
- **Tg** (`tg-fit`): two-line, R²–T hill-top and Patrone hyperbola fits of ρ(T) with bootstrap errors; `tg-calib`
  linear calibration against experiment with leave-one-out error.
- **Orientation** (`order`, `order-model`): order parameters of three molecular axes with depth profile; Scherer rate
  model fit and prediction at another deposition rate.
- **Multipoles** (`multipole`, `film-dipoles`): dipole and Buckingham quadrupole (Qπ) from Gaussian density or charges;
  dipoles and their orientation in a film.
- **CT character** (`ct-number`, `fmo-ratio`): Löwdin CT number and participation ratio, ΔE_ST, near-triplet rule;
  frontier-orbital ratios.
- **Screened ω tuning** (`omega-gen --eps --eps-inf`, `omega-read --j-form l1`).
- **Screening** (`screen`) with rules and presets; **literature data** (`bench-ref`: Mondal 2021, Scherer 2024,
  Lin 2021).
- **Solid-state levels** (`site-disorder --gas --onset-k`): electrostatic / induction shifts, mean, σ and onset as in
  Mondal 2021 Table II. Tests test_v117–test_v122. Not in the GUI yet.

## Changes in 1.70.1

- **Thermal shift of the mean site energy** (`site-disorder --reference ref.gro`): site energies of a reference structure
  (minimized crystal, 0 K film) with the same model; Δ⟨E⟩ = ⟨E⟩_MD − ⟨E⟩_ref per residue with both widths.
- **Two-ensemble outer reorganization energy** (`film-lambda --charged-sites --charged-mol`): λ_2ens = ⟨ΔE⟩_charged −
  ⟨ΔE⟩_neutral for the neighbours of the charged molecule, compared with linear response, and the change of the
  first-shell distances; > 20 % difference flagged as nonlinear (Landi et al., J. Mater. Chem. C 2025).
- **Experimental-condition presets** (`film-workflow --preset tof-typical sclc-oled`); explicit options take precedence.
- **Hopping–delocalized interval** in the method comparison (`compare.py`): range between the hopping and the
  delocalized limit and, with diagnose `--uq` probabilities, the probability-weighted log-mean as a decision aid (no
  empirical interpolation). Test test_v116.

## Changes in 1.70.0

Observables closer to experiment:

- **Isotope effect** (new command `isotope`, module `isotope.py`): reads the freq calculations of the neutral molecule
  (Born–Oppenheimer), changes only the masses, re-diagonalizes the mass-weighted Hessians and projects Δx on the new
  modes; all modes mix again, no hand-picked "C–H modes". Reports k(iso)/k(natural) of the quantum-nuclear-tunneling
  (FGR) rate, μ(natural)/μ(iso) and the isotope effect in % versus temperature; the Marcus ratio is 1 (λ is mass
  independent); `--cif` adds the crystal mobility. Substitutions `--sub`: `D`, `T`, `13C`, `15N`, `18O`, `34S`, `37Cl`,
  sites `D@aromatic` / `D@alkyl` / `D@N` / `D@O` / `D@S`, atom numbers `13C@1,3,7-12`, explicit masses `X@5=2.5`,
  combined with `+`; several are compared (full against partial deuteration). Mode-by-mode table: each mode of the
  natural molecule replaced by its partner of largest overlap (Δln k, strongly mixed modes flagged, sum compared with
  the full ratio). `--write-modes` writes the mode files of the isotopologues for `tunneling --modes` and
  `kmc --rate fgr`. Not included: frequency changes and Duschinsky rotation between the surfaces, zero-point effects
  on the lattice and the couplings, anharmonicity. Test test_v114.
- **Mobility versus carrier density** (`film-kmc`, module `filmsclc.py`): the μ(F, n) table of the SCLC calculation is
  written to `<out>_mu_n.csv` (n/N, n / cm⁻³, F, μ, Einstein enhancement g(n)) and the device profiles n(x), F(x), μ(x) at
  the highest voltage to `<out>_mu_n_profile.csv`; `--sclc-fracs` sets the density grid. Mean field with site exclusion,
  no Coulomb interaction between carriers or extra disorder from dopant ions: above n/N ≈ 0.05 for trends only.
- **Singlet fraction** (`outcouple --singlet-fraction`, comma-separated values for a scan): enters the exciton kinetics
  with `--tadf`; without `--tadf` the emitter is treated as fluorescent (χ = singlet fraction). Rates and fraction are
  stored in the JSON; `eqe-series --singlet-fraction` recomputes η_exc for a series. Default 0.25 (unchanged results).
  Test test_v115.

## Changes in 1.69.0

Credibility of the results and choice of method:

- **Diagnosis as the first step; unsuitable mobility methods greyed out** (modules `methodgate.py`, `gui_bench.py`):
  a "Diagnose transport regime" toolbar button, highlighted as the first step once a CIF is open. After the diagnosis
  (diagnose, optionally with thermal σ_J and the `--uq` regime probabilities) every entry of Charge transport →
  Mobility models is marked ✓ suitable / ⚠ borderline / ✗ unsuitable, and unsuitable ones are greyed out; the
  diagnosis window lists the reason of every method. Rules: with `--uq` the probability of the valid regime (≥ 0.9
  suitable, ≥ 0.1 borderline), otherwise the thresholds of diagnose (2|J|/λ < 0.6 hopping, 0.6–1.5 undecided, ≥ 1.5
  TLT / band); J_max > 2k_BT, weak interlayer coupling (3D tensor) and σ_J/|J| > 1 (rates from one J) lower "suitable"
  to "borderline". Carriers: both / holes / electrons; a method is greyed out only when it is unsuitable for all of
  them. Opening an unsuitable command from the command panel or the module overview asks first, with the reason;
  "Still allow unsuitable methods" lifts the gate. The Marcus mobility page shows the verdict and disables "Compute
  mobility" and "Run KMC" when hopping is unsuitable. Opening another structure clears the diagnosis.
- **Benchmark / diagnostics page** (module `benchpanel.py`; command `bench-summary`): collects the diagnose JSON,
  `compare-ti --csv` tables, `ceds al` state files and `kmc-validate` CSV files of a folder into one 2×2 figure:
  (a) EHT×k against DFT couplings (Pearson r, scale factor k, mean relative error after scaling), (b) 95 % posterior
  of σ_V of the GP surfaces, (c) KMC against the exact random walk, (d) regime probabilities and the 90 % interval of
  2|J|/λ; without a kind of data the built-in four-crystal benchmark and the ±15 % of harmonic phonons are shown as
  reference. Export as PNG / PDF / SVG and an error-table CSV; the pentacene / rubrene back-tests are listed on the
  page. compare-ti and the KMC self-check can be run from the page.
- The mobility-method comparison page now uses the thresholds of diagnose (2J/λ < 0.6 hopping valid, 0.6–1.5
  borderline, ≥ 1.5 hopping invalid; TLT borderline within 0.6–1.5) instead of 0.3 / 1.0.
- `compare-ti --csv` writes the EHT / Gaussian / ADF table. Test test_v112.
- Closing the diagnosis window only hides it; closing it while a diagnosis runs no longer raises TclError.
- **Θ calibration** (`theta-calib`; module `thetacalib.py`): calibrates the MD orientation Θ of a series against emitters with
  measured Θ through the order parameter S = 1 − 3Θ/2 (S_exp = k·S_calc, or linear with ≥ 4 references), leave-one-out
  error as uncertainty; `--write-dir` writes `<name>_theta_cal.json` for `outcouple --theta-json`.
- **Common EHT coupling scale** (`--eht-scale 1|bench|k|k_h,k_e`; module `ehtscale.py`) for `tlt`, `kmc` and `ceds`; default 1
  keeps the earlier results, `bench` applies the four-crystal B3LYP factors used by `diagnose` (2.87 / 2.14).
- Missing help texts fixed (hyperfluor, color, device-diagram); `examples/test_run/expected_output` regenerated; tutorials
  reorganized by task with dependency levels and checkpoints (see docs/tutorials). Test test_v113.

## Changes in 1.68.0

OLED-oriented additions:

- **Colour** (`color`; module `colorimetry.py`): CIE 1931 (x, y) and 1976 (u', v'), dominant wavelength and excitation
  purity, luminous efficacy of radiation, nearest primary of BT.2020 / DCI-P3 / sRGB / NTSC, from a measured spectrum
  or a `spectrum` column (photon counts per energy converted to power per nm). With `--stack` (outcouple syntax) the
  angle-resolved emission of the device from the plane-wave expansion: x, y, Δu'v'(θ), luminous intensity relative
  to 0° and to a Lambertian source. Checked: ∫I dΩ equals the air channel of outcouple.
- **Bond dissociation energies** (`bde-gen`, `bde-read`; module `bde.py`): acyclic single bonds (X–H with `--with-h`),
  topologically equivalent bonds grouped, radical / cation / anion fragments as independent gjf files with
  run_bde.bat; BDE in S0, S1, T1, M⁺, M⁻ (electronic energies or enthalpies, chosen consistently for all outputs)
  and the margins BDE(S0) − 2E(T1) and BDE(M±) − E(T1).
- **Film refractive indices** (`refractive`; module `refractive.py`): Lorentz–Lorenz / Vuks n̄, n_o, n_e from the
  average over the fitted molecules), or the order parameter of the long polarizability axis; `--write-nk` for
  outcouple.
- **Vacuum evaporation** (`evap`; module `evaporation.py`): cohesive energy, ΔH_sub, CED and Hildebrand δ from the
  potential energies of a bulk and a gas-phase MD; sublimation temperature against the source vapour pressure when
  ΔS_sub or one measured sublimation point is given; temperature of homolysis of the weakest bond (bde-read).
- **Energy-level diagram** (`device-diagram`; module `devicestack.py`): stack 'ITO | … | EML(host:emitter) | … |
  cathode' with a table of typical levels (or your own via `--levels`), steps for holes and electrons (charge-generation
  layers through their LUMO, electrode steps listed with vacuum-level alignment), traps on the emitter, triplet
  confinement; figure.
- **Phosphorescence sublevels** (`phosphor`; module `phosphor.py`): zero-field splitting and sublevel radiative rates
  ZFS and the three sublevel decay rates to measured τ(T).
- `outcoupling.dipole_power` also returns the air channel per in-plane wavevector (`P_air`). Tests: test_v111.

## Changes in 1.67.0

Photophysics additions:

- **Förster transfer and hyperfluorescence** (`fret`, `hyperfluor`; module `fret.py`). `fret`: spectral overlap J of a
  donor emission (measured, or the fluorescence column of `spectrum`) and an acceptor absorption (measured ε, a band
  shape scaled to f or ε_max, or the vertical singlets of a Gaussian TD output) and the Förster radius R0.
  `hyperfluor`: host : sensitizer : terminal-emitter film on a lattice at the given wt%, molar masses and density;
  FRET to every emitter within r_c (continuum beyond), κ² of each pair from sampled dipole orientations (isotropic or
  with the horizontal dipole ratios Θ of `theta`), Dexter transfer k0 exp[−β(r − a)] as a parameter to scan;
  four-state kinetics (S/T of sensitizer and emitter, rates typed in or taken from `tadf` JSON) solved exactly for
  each sampled sensitizer: η_FRET, Dexter triplet transfer, emission from emitter and sensitizer, PLQY, colour purity
  and the transient (τ_p, τ_d) versus emitter concentration, optical or electrical (25/75) excitation. Checked against
  Förster's continuum solution for random acceptors. Not included: migration among sensitizers, back transfer,
  annihilation.
- **ECD and CPL** (`chiral`; module `chiroptic.py`): rotatory strengths, g_abs and g_lum from Gaussian TD outputs
  (the sign and size of R(μ·m) are taken from the printed R(length)); broadened electronic ECD / UV spectra (length or
  velocity gauge); vibronic ECD and CPL bands with TVCF (Duschinsky, `--curvilinear`, `--duschinsky none`) and
  Herzberg–Teller terms of both moments, giving g(E) across the band and the band-averaged g_lum. `ht-read` now also
  writes `ht_magnetic.csv` (derivatives of the transition magnetic dipole, phase fixed by the electric dipole).
- **Resonance Raman** (`rraman`; module `raman.py`): time-dependent IMDHO (ground-state modes, T = 0) with
  homogeneous Γ and inhomogeneous σ: absorption, resonance Raman spectra (fundamentals and overtones) at chosen
  excitation wavelengths and excitation profiles; from S0 / S1 freq fchk files or a mode table. Checked against the
  Kramers–Heisenberg–Dirac sum over vibronic states.
- **Two-photon absorption** (`tpa`; module `tpa.py`): sum-over-states tensors from the transition dipoles between all
  and the spectrum. Checked against the analytic two-state model and rotational invariance.
- GUI: groups "Chiroptical and nonlinear spectra" (photophysics) and "Energy transfer and hyperfluorescence" (films and
  devices). Tests: test_v110.

## Changes in 1.66.2

- `film-density`: largest connected void (grid points more than 0.6 nm from any atom, periodic in x and y), its
  height, and the fraction of empty columns through the interior; a warning when the film/bulk density ratio is below
  0.9 or the largest void exceeds 1 nm³ (such films should be annealed further or deposited more slowly before
  transport calculations). Tests: test_v100.

## Changes in 1.66.1

- `site-conf --embed R`: embedded single points as well (`<state>_emb.gjf`): the neutral ESP charges of every molecule
  and periodic image with an atom within R Å of the molecule (closest-atom criterion; `--z-period box` for a bulk
  glass) as point charges (Gaussian `charge`; electrostatic embedding, no polarization), for the states of
  `--embed-carriers`. `--calibrate` gives the static / dynamic σ of the embedded IP / EA and, with `--sites`, their
  correlation with the additive model of Mobilis (gas-phase DFT IP + site-disorder E_cation) on the same molecules
  and frames: a check of the decomposition against a directly computed total site energy. Tests: test_v109.

## Changes in 1.66.0

- **Conformational site-energy disorder** (`site-conf`, module `filmconf.py`). site-disorder gives the electrostatic
  and induction part of the site energies with one gas-phase IP / EA per species; for flexible molecules the gas-phase
  levels also change with the conformation. `site-conf` computes the EHT HOMO / LUMO of every molecule in every
  frame (MD coordinates), writes Gaussian single points (neutral, cation, anion; independent jobs at the MD geometry;
  `--n-conf` molecules spread over the EHT range, each in `--repeat-frames` frames) and, with `--calibrate`, fits the
  vertical IP / EA against −ε_HOMO / −ε_LUMO, maps all molecules and frames, and writes a copy of the site-disorder
  CSV with E_cation += ΔIP and E_anion −= ΔEA (`--sites`). Frame averaging in film-kmc keeps the static (torsional)
  part; the fast bond vibrations of the force-field geometries are reported as the dynamic part. With several frames
  per molecule the static and dynamic DFT disorder is also given directly, without the EHT map. film-lambda keeps the
  original sites CSV, so intramolecular vibrations are not counted in λ_out.
- `film-workflow`: `--orbitals n` (film-couplings), `--calib-dir` (calibrated couplings in step 2) and `--conf-dir`
  (a site-conf step before film-kmc, which then reads `<prefix>_conf_sites.csv`); the steps are numbered 1/n … n/n.
- Graphical interface: the command forms are built from the command-line parser, so site-conf (domain “薄膜输运”) and
  the new options of film-couplings (`--orbitals`, `--engine`, `--adf-style`, `--nproc`, `--mem`) and film-workflow
  appear there. Tests: test_v109.

## Changes in 1.65.0

- **Multi-orbital couplings for films** (`film-couplings --orbitals n`): J = √(Σ_ij J_eff,ij² / n²) over HOMO …
  HOMO−(n−1) (holes) or LUMO … LUMO+(n−1) (electrons) of both molecules. For molecules made of weakly coupled
  chromophores (TAPC: two triarylamine halves, HOMO/HOMO−1 and LUMO/LUMO+1 within 10–250 meV) the single-orbital J
  depends on which half the frontier orbital sits on, and EHT and DFT often choose different halves; the sum over the
  orbital group does not depend on how the group is mixed (exactly for J, to O(S²) for J_eff). The Gaussian reference
  of `--export-dimers` / `--calibrate` uses the same definition (`ti_analysis.block_coupling`); the ADF reference
  (TRANSFERINTEGRALS: HOMO and LUMO only) is refused for n > 1. The pairs CSV records n (`n_orb`), and export or
  calibration with a CSV of another n stops. With n > 1, J ≥ 0, so ⟨J⟩²/⟨J²⟩ is not comparable with single-orbital
  results; the rates use ⟨J²⟩ only. Tests: test_v108.

## Changes in 1.64.8

- `film-couplings`: the summary says "periodic in x, y, z" when pairs cross the z period (before always "x, y"), also
  for pairs read with `--pairs`; `--pairs` + `--export-dimers` with a `--z-period` that does not match the CSV stops
  with a message. Tests: test_v107.

## Changes in 1.64.7

- Fix: `film-couplings --pairs ... --export-dimers` failed for z-periodic films (`--z-period box|auto|<Å>`) because the
  cells were not rebuilt from the frames; it also used the MD coordinates for every residue. The cells and the
  `--geometry` choice are now rebuilt as in the run that wrote the CSV. Tests: test_v107.

## Changes in 1.64.6

- `film-couplings --export-dimers --engine adf`: the reference couplings of the EHT calibration can come from the ADF
  `--calibrate` reads the effective V of the finished pairs (Gaussian .fchk folders are still read). Tests: test_v107.

## Changes in 1.64.5

- `film-couplings --export-dimers`: `--nproc` and `--mem` set `%nprocshared` and `%mem` of the dimer inputs (before
  fixed at 8 and 8GB), and `run_all_dimers.bat` runs g16 and formchk for all pair folders, skipping finished ones.
  Tests: test_v107.

## Changes in 1.64.4

- Film site energies: a batch folder with ESP charges of the ions (20/21) but none of the neutral molecule (17) is
  refused. Before, the neutral molecule fell back to force-field charges and the charge changes of the ions contained
  the difference between the two charge models (TAPC glass: σ 55 instead of 41 meV, λ_out 42 instead of 17 meV,
  hole mobility 2.2 times too low). Tests: test_v106.

## Changes in 1.64.3

- **`--z-period auto` from interface contacts** (site-disorder, film-couplings): the stacking period is the largest
  one at which the top layer touches the (shifted) bottom layer as often as the molecules touch across a plane inside
  the film, without heavy-atom distances below 2.8 Å; before, the period came from the density and could put atoms
  0.9 Å apart. Both commands print the period, the contacts across the interface against those inside, and the
  shortest distance, and warn when the interface has fewer than 70% of the contacts. For a TAPC film (100 molecules)
  the rough surfaces give only 1–3 contacts across a clash-free interface against 83–93 inside, so μ_zz and TOF of a
  stacked slab are limited by the interface: use a 3D-periodic bulk glass (`--z-period box`) for transport along z.
  Tests: test_v105.

## Changes in 1.64.2

- **Films: `--geometry auto` (new default of `site-disorder` and `film-couplings`; `film-workflow` uses it).** The
  rigid reference geometry is superposed only onto residues whose MD molecules match it (at most 10% of the molecules
  with RMSD > 0.5 Å); flexible molecules keep their MD coordinates. For TAPC the superposition RMSD is 2.5–5.7 Å, and
  `--geometry qm` put overlapping atoms next to the neighbours: site energies off by several eV, σ_dyn ≈ 1.3 eV and
  λ_out ≈ 27 eV, after which the TOF matrix was singular. Both commands now print the RMSD and the geometry chosen
  per residue; `--export-dimers` writes the same geometry as the EHT.
- `film-lambda` and `film-kmc` warn when λ_out > 1 eV or σ_dyn > 0.3 eV; a failed TOF stops with the reason instead of a
  traceback. Tests: test_v105.

## Changes in 1.64.1

- **Local modes: the default split is now `npj`** (ħω_split = max(J_max, 2k_BT)); `--split-cm kT` gives the 1.63–1.64.0
  behaviour. With npj, TLT hole mobilities of rubrene (300 K) and DNTT (250 K) drop from 88 and 17.3 to 16.2 and 9.1
  cm²/Vs, and pentacene stays at 6.6 cm²/Vs; with kT the DNTT slow-mode σ_E is ≈ 0 and its μ is unchanged.
- Fix: with local modes and no coupling surface (μ = 0), `ceds` / `tlt` stopped with ZeroDivisionError; they now
  print a hint instead of the ratio. Tests test_v102, test_v103.

## Changes in 1.64.0

- **Local modes: `--split-cm npj` and `--min-cm`** (`tlt`, `ceds run / md / traj`). `--split-cm` takes a value in
  cm⁻¹, `kT` (k_BT/hc; default in 1.64.0) or `npj`: ħω_split = max(J_max, 2k_BT), the criterion of npj Comput. Mater. (2022),
  doi:10.1038/s41524-022-00915-3, with J_max the largest |⟨J⟩| of the coupling network of the carrier. `--min-cm` leaves out modes softer than
  the given frequency (default 0: all kept) and reports how much λ they carried; for gas-phase torsions of a few tens
  of cm⁻¹ (e.g. the phenyl torsions of rubrene), which are hindered in the crystal and dominate σ_E in the harmonic
  model. Imaginary frequencies in the mode files are ignored as before and now reported with a warning. Defaults and
  results without the new options are unchanged. Test test_v103.

## Changes in 1.63.0

- **Local intramolecular modes in transient-localization theory** (`localmodes.py`; `tlt --local-modes`,
  `ceds run / md / traj --local-modes-hole / --local-modes-electron`, `--split-cm`). From the reorg-decomp mode files
  of the neutral and the charged state (g_m² = S_m/2 summed over both files, Σ 2 g² ħω = λ) the modes are split at
  ω_split (default since 1.64.1: max(J_max, 2k_BT), `--split-cm npj`): the fast modes narrow every transfer integral, mean and fluctuation, by the polaron factor
  f = exp[−Σ g_m² coth(ħω_m/2k_BT)]; the slow modes give independent static site-energy disorder σ_E² =
  Σ g_m² (ħω_m)² coth(ħω_m/2k_BT) (classical limit λ_slow k_BT). The TLT is computed with and without them
  (frame-TLT: kind `frames_local`, the other kinds unchanged). Intermolecular electrostatic site-energy fluctuations
  are not included.
- **Extrinsic traps and contact resistance, as analysis options of `film-kmc`**: `--trap-fraction` makes trap sites
  (impurities at ⟨ε⟩ − `--trap-depth`, width `--trap-width`) and solves the network with them; `--trap-conc` (cm⁻³)
  treats dilute traps in equilibrium with the network (multiple trapping: μ_eff = μ Z_host/(Z_host + Z_trap) from
  the computed site energies) and adds their charge to Poisson's equation in the SCLC device (with continuation in the
  trap density at V = 0; Lampert V_TFL reported for orientation); `--rc` (Ω cm²) adds a series contact resistance and
  repeats the Mott–Gurney / Murgatroyd extraction on V + J·R_c. On an ordered network one explicit trap site and the
  dilute-trap formula agree within 1 % (depth 0.1–0.2 eV). Test test_v102 (and test_v40 for frame-TLT).

## Changes in 1.62.1

- **`bulk-run` gives the glass transition of the force field**: continuous two-line fit of ρ(T) during cooling
  (`Tg_K`, `Tg_range_K` leaving out an end point, slopes) in bulk.json, and suggests `film-setup --T-sub 0.85 Tg
  --T-final T`. Running bulk-run again on a finished directory repeats only the analysis. TAPC (GAFF, 100 K/ns):
  ρ(300 K) = 1.009 g/cm³, Tg = 458 K (453–466 K).
- **`film-setup --T-final` (and `--cool-ps`, default 1000 ps)**: deposit at `--T-sub`, cool linearly to `--T-final`,
  then relax `--final-ps` at `--T-final`; final_frames.gro holds only the frames after the cooling. A 100-molecule
  TAPC film deposited at 300 K (100 ps per 4 molecules) reached only 0.66 of the bulk density; MD vapour deposition is
  usually run near 0.85 Tg of the force field, because of the short MD time per molecule.
- film-density: wording of the frame and the void lines. Test test_v101.

## Changes in 1.62.0

- **Amorphous bulk reference `bulk-setup` / `bulk-run`**: n molecules (one or more kinds) packed at random into a
  periodic box at 0.3 g/cm³, then EM → NVT at T_melt (600 K) → NPT 1000 bar compression → NPT 1 bar melt → linear
  cooling to T (3 ns) → NPT at T (2 ns); C-rescale barostat, DispCorr = EnerPres. bulk-run is resumable (a stage is
  done when its .gro exists) and writes to bulk.json the density at T (second half of prod, error from 5 blocks) and
  ρ(T) during cooling. The density of the deposited film is compared with this glass of the same force field.
- **`film-density`**: density profile above the substrate, density of the film interior (1.5 nm from the substrate
  and from the top) and the fraction of the interior farther than 0.4 / 0.6 nm from any atom; with `--bulk bulk.json`
  the ratio film/bulk.
  ("There is no domain decomposition for N ranks …") or a box that shrank under pressure coupling are run again with
  -ntmpi halved down to 1 (from the checkpoint when there is one); the rank count that worked is kept for the next runs.
- `film-setup --box 5` = `--box 5,5`. Test test_v100.

## Changes in 1.61.1

  width as the positions (%8.3f / %8.4f); 1.58–1.61 expected one character more and read every velocity as zero. Each
  deposition cycle therefore started the whole film from rest, molecules not yet landed stopped in mid-air and drifted
  only thermally, the final relaxation started from 0 K, and molecules moving up were never recognised as bounced off.
  Films made with 1.58–1.61 should be deposited again (TAPC, 400 molecules, 8 × 8 nm: 0.66 g/cm³, 14 % of the film
  volume farther than 0.6 nm from any atom). Test test_v99.

## Changes in 1.61.0

- **Non-adiabatic–adiabatic unified hopping rate `--rate marcus-lz`** (`mobility`, `kmc`; `mobility.lz_rate`,
  `compute_mobility(rate=...)`, `mobility_3d`, `angular_mobility_2d`, `run_kmc(method="marcus-lz")`).
  k = κ_el ν_n exp(−ΔE‡/kT) with the Landau–Zener transmission κ_el = 2P/(1+P), P = 1 − exp(−2πγ),
  2πγ = π^(3/2) J²/(hν_n√(λkT)) (Brunschwig, Logan, Newton, Sutin 1980; Oberhofer, Blumberger 2012), and the exact
  adiabatic barrier of the two-state model (ΔG = 0: (λ − 2J)²/4λ; ΔG ≠ 0 solved numerically). For J → 0 it is the
  Marcus rate; for 2J/λ → 1 κ_el → 1 and the rate no longer grows as J². The literature form E²/4λ − Δ places the
  barrier top at the crossing point and removes the barrier already at 2J/λ ≈ 0.8 (exact value λ/20); with ΔG ≠ 0 it
  also overestimates the first-order lowering (J instead of J√(1 − ΔG²/λ²)). ν_n is given with `--omega-eff` (cm⁻¹) or
  taken as the λ-weighted rms frequency of the reorg-decomp mode files (`--modes`). Uphill rates follow detailed
  balance. The output lists 2J/λ, κ_el, the barrier and k/k_Marcus per pathway and the Marcus mobility for comparison;
  pathways without a barrier (charge delocalized) are flagged, use `tlt` / `frame-tlt` for those. Test test_v98.

## Changes in 1.60.0

- **`film-run`: the film top follows the landed molecules only.** 1.58/1.59 took the highest atom of all molecules,
  so a molecule still falling or bouncing off the substrate lifted the insertion height of the next batch and the box
  (TAPC: film top jumping 10.6 → 2.6 → 10.9 nm); that batch did not reach the film within 100 ps and was removed as
  "bounced off" at the start of the next cycle (4 of the first 32 molecules), and the box only grew (a large, mostly
  empty PME grid). Now the molecule centroids are sorted from the substrate up and the film ends at the first gap
  > 1.5 nm; molecules above it that are still falling are kept, only those moving up (bounced off) or more than 6 nm
  above the film are removed, and they are added again at the end of the deposition sequence, so the film still has
  `--n` molecules (at most 1.5 × as many insertions); the box height follows the film up and down. The screen output
  now gives the molecules in the film, the film thickness above the substrate and the molecules above it.
  Directories made by 1.58/1.59 can be continued; for a neat film the molecules removed before are deposited again.
  Test test_v97.
  compete for the same cores (without pinning, the time per cycle of the same system varied 30-fold).

## Changes in 1.59.0

- **Fix: `film-run` failed in the second cycle with “No such moleculetype MOL”.** Mobilis identifies the molecules of
  so from the second cycle on `[ molecules ]` listed MOL. `film-setup` now sets the residue names of the itp copy in the
  film directory to the molecule name (first 5 characters of the moleculetype; your own itp is not changed) and prints
  repairs directories made by 1.58 (itp copy and the molecules already deposited, identified by atom names), so they
  can simply be continued. Test test_v96.

## Changes in 1.58.0

- `film-setup` without `--host-itp` / `--host-geom` sets up a neat film of the `--guest-itp` molecule (transport
  materials such as NPB, TAPC, TPBi); `--wt` is then not used. Test test_v95.

## Changes in 1.57.0

- **Linear-bend internal coordinates.** Near-linear units (C–C≡N, alkynes) now get two bend components; before, their
  bends were dropped and the B matrix missed two internal motions per unit. This distorted the per-coordinate
  reorganization-energy split (cyano emitters: the sum over internal coordinates exceeded the sum over the normal
  modes, with a spurious torsion share) and the curvilinear (`--curvilinear`) spectra (fluorescence bands
  far too broad). Molecules without linear units are unchanged. `reorg-decomp` reports the rank of the B matrix and warns
  when the two sums differ by more than 5%.
- `spectrum` reports the band shape of each emission band: main-peak width (a side running into a shoulder is
  replaced by the mirrored half-width of the other side), widths at 0.55 / 0.45 of the maximum, the first shoulder
  on each side, and a note when the FWHM depends on where the half-height line crosses a shoulder; plus the λ of
  the modes below 200 cm⁻¹, the broadening they give each vibronic peak, and the soft modes with S > 0.5.
- `inline-geom`: rewrites inputs that read a checkpoint (%oldchk + geom=check, guess=read, opt=readfc) with the
  geometry written out, taken from the output or fchk of the job %oldchk points to; line endings and charge /
  multiplicity kept; `--calcfc` turns readfc into calcfc. The job then runs on any machine without moving a chk
  (unfchk can fail between Gaussian revisions).
- Fixed: `film-setup`, `rolloff` and `outcouple` stopped with an error on `-h` (unescaped % in the help). A test now
  opens the help of every command in both languages.

## Changes in 1.56.0

- `film-lambda` checks the harmonic (normal-mode) λ against the four-point λ: ratio, RMSD and largest displacement
  between the neutral and ion structures, the three largest mode contributions; > 1.5× apart it is reported as
  deviating, > 2× as unreliable (large-amplitude torsions or a conformational change, beyond the harmonic
  approximation: NPB hole 0.88 vs 0.26 eV, TAPC electron 13 vs 0.24 eV). λ is the four-point value; the MLJ
  quantum / classical split, taken from the harmonic modes, is then indicative only.
- The reorganization-energy decomposition relabels topologically equivalent atoms (methyl H, flipped rings) of the
  ion structure before the projection when that lowers the RMSD and keeps the bond graph.
- `risc-rank`: one-sided permutation p-value of every Spearman ρ (exact up to 8 molecules; with 4, even ρ = 1 gives
  only p = 1/24); a warning when the SOC comes from another calculation whose triplets do not match by number
  (count below S1, T2/T3 spacing); `--dest-exp` ranks the measured ΔE_ST as a further descriptor.
- `batch1-gen --transport`: the 11 inputs of the transport pipeline (01; 04/05 ions from the S0 minimum; 08–11
  four-point; 12 polarizability; 17/20/21 CHELPG), later jobs reading the structure via %oldchk; `--newline lf` for
  Linux clusters; nosymm for symmetric start structures.

## Changes in 1.55.0

- `reopt-gen`: re-optimization input for a Gaussian opt+freq output with imaginary frequencies — the final structure
  displaced along the imaginary mode(s) (largest atomic displacement `--amp`, default 0.1 Å), `opt=(readfc,tight)`
  (or `--calcfc` when the old chk is gone), the original route, charge, multiplicity, %nprocshared and %mem otherwise
  kept, CRLF for Windows outputs. A symmetric saddle (the optimization kept a point group that the imaginary mode
  breaks, e.g. a molecule on a crystallographic inversion centre) gets `nosymm` and a reminder that the jobs using
  that structure must be redone; a flat mode (C1) only needs this structure re-optimized.
- `batch1-gen` checks the start structure for symmetry (inversion, C2, mirror through the centre of mass) and adds
  `nosymm` to every route (`--keep-symmetry` to keep it).

## Changes in 1.54.0

- `risc-rank`: does a set of computed levels and S1–Tn SOC rank the measured k_RISC of a series correctly? Marcus
  rate per triplet channel with pre-equilibrated triplets, λ scanned, channel shares, Spearman ρ against experiment
  and against simple descriptors (−ΔE_ST, −|E(T2) − E(S1)|, SOC(S1–T2)); literature values as a reference set
  (also in job_status.csv, new column `version`) and warns when a molecule mixes Gaussian revisions;
  `emitter-report` lists the version of every result used and warns when S0 / S1 / T1 differ.

## Changes in 1.53.0

- `film-kmc --temperatures`: μ(T) of the frozen film (exact zero-field solution at each temperature; site energies,
  ⟨J²⟩ and λ_out of the MD temperature), analysed like experimental data — GDM σ, correlated-disorder σ, Arrhenius
  E_a, three-parameter polaron + disorder fit — next to the computed DOS width. Points where a few deep sites hold
  the carrier (effective occupied sites < 20, finite size) are left out of the fits. Plot `<out>_muT.png`.
- `--rate mlj0`: the T = 0 Jortner form common in the literature (violates detailed balance), for comparison only.
- `site-disorder --jobs N`: worker processes over the molecules of all frames (identical results; 2 processes on
  2 cores: 2.1× faster). `film-workflow --jobs N` passes it on.

## Changes in 1.52.0

- `film-workflow`: writes `run_film.bat` (GBK, CRLF) with site-disorder → film-couplings → film-lambda → film-kmc
  (optionally TOF and SCLC) for one film; finished steps are skipped, a log is written.
- GUI: new group "薄膜输运" (film transport) under 薄膜与器件 with film-workflow, site-disorder, film-couplings,
  film-lambda and film-kmc (forms generated from the command options).
- Tutorial 11: amorphous film mobility from the deposited film to TOF and SCLC.
- Fix of the documented examples: film-couplings needs its own `--out` prefix — with the same prefix as
  site-disorder its `<out>.json` replaced the site-disorder JSON that SCLC reads the cell from (film-kmc now says so).

## Changes in 1.51.0

- **Transport across the film.** `--z-period none|box|auto|<Å>` and `--trim-z` in site-disorder and film-couplings:
  a 3D-periodic MD box, or the deposited slab with rough surfaces removed and stacked along z (the contact distance
  across the stacking interface is reported). film-kmc recognizes z-periodic networks and reports μ_zz.
- **Time of flight** (`film-kmc --tof-thickness ... --tof-fields ...`): the z-periodic cell repeated to the device
  thickness, injection at the bottom, collection at the top. Exact first-passage moments (mean transit time,
  dispersion σ_t/t̄) and the photocurrent transient by Laplace inversion (fixed Talbot); transit times as in
  experiments (t½ and the intersection of the log–log asymptotes); Poole–Frenkel γ from several fields; figure.
  Checked: μ_TOF of a thick device = stationary drift mobility (1%).
- **SCLC** (`film-kmc --sclc-thickness ...`): μ(F, n) from the mean-field master equation with site exclusion
  (exact (1 − n/N) on a lattice; density dependence of the Gaussian disorder model); single-carrier device with
  drift–diffusion + Poisson (Newton, Scharfetter–Gummel, generalized Einstein relation from the same site
  energies), ohmic contacts; Mott–Gurney and Murgatroyd extraction as in experiments, with their known biases
  (diffusion of injected carriers: Mott–Gurney μ 10–30% high for a constant μ). ε_r and the contact barrier are
  input assumptions (defaults 3.0 and 0.2 eV).
- Stationary master equation solved per connected part (isolated stacks), weighted by the equilibrium occupation.

## Changes in 1.50.0

- **Reorganization energies for film transport** (`film-lambda`): internal λ per species from the batch folders —
  four-point with the single points 08–11, otherwise harmonic from the normal modes of 01 and 04 / 05 — split into one
  effective quantum mode (modes above 1000 cm⁻¹, ħω_eff = Σλω/Σλ) and a classical part for MLJ; gas-phase adiabatic
  IP / EA from the same energies. Outer λ from the frame-to-frame fluctuation of the energy gap of neighbouring
  molecules, λ_out = ⟨δΔE²⟩/2kT (linear response; equilibrium MD frames). `film-kmc --lambda-json` takes all of it
  (per-species quantum and classical λ, λ_out, gas-phase levels); command-line values still win.
- `site-disorder --geometry qm`: site energies on the reference geometry superposed onto each molecule (no
  force-field vibrations; for λ_out).
- **Faster polarizable site energies.** Sparse solver with the dipole–dipole interaction truncated at `--r-dd`
  (the charge field stays complete; default 10 Å in site-disorder, dense in film-sites) and an optional two-zone
  model `--r-pol` (self-consistent inside, first-order induction screened by Clausius–Mossotti outside). Benchmark on
  a dense film (10 sites, reference dense R = 25 Å, σ 17 / 9 meV): dense R = 20 Å 10.2 s per site, rms deviation
  2.5 / 3.3 meV (hole / electron); r_dd = 10 Å 1.05 s, 2.8 / 3.2 meV; r_dd = 10 Å with R = 25 Å 3.2 s, 1.6 / 1.4 meV;
  r_pol = 15 Å 2.0 s, 2.5 / 2.6 meV. The truncations shift all sites of one charge by the same amount (absolute
  solid-state level, up to ~0.1 eV), not the differences that set σ and the hopping.

## Changes in 1.49.0

- **Transfer integrals of a film** (`film-couplings`): all neighbour pairs (shortest heavy-atom distance < cutoff,
  periodic in x, y) of every frame, hosts and guests together, with the built-in EHT on the superposed reference
  geometry (`qm`, packing only) or on the MD coordinates (`md`, also intramolecular motion). Reports the log|J|
  distribution and ⟨J²⟩ per pair type (host–host, host–guest), the decay of ln|J| with distance, the off-diagonal
  disorder std(ln J²) and the GDM Σ, coordination numbers, and — with several frames, pairs followed through the
  trajectory — the dynamic disorder σ_J/|⟨J⟩| and ⟨J⟩²/⟨J²⟩. Representative dimers can be written for Gaussian
  (`--export-dimers`) and read back to fit J_DFT ≈ k·J_EHT (`--calibrate`, with `--pairs` no recomputation).
  Writes a pair CSV with the molecule indices of site-disorder, the input of a KMC with computed energies and couplings.
  Near-degenerate frontier orbitals (benzene-like hosts) are reported: J of a single orbital is not defined there.
- **Mobility of a film from computed energies and couplings** (`film-kmc`): reads `_sites.csv` (site-disorder) and
  `_pairs.csv` (film-couplings); per-species λ_int, λ_out, gas-phase IP / EA offsets of hosts and guests; ⟨E⟩ per
  molecule and ⟨J²⟩ per pair over the frames (or every frame separately). Rates: Marcus–Levich–Jortner, Marcus,
  Miller–Abrahams. The zero-field mobility tensor of the periodic network is solved exactly (homogenization of the
  reversible random walk; checked against Derrida's 1D ring and the stationary master equation) — no KMC noise and no
  slow equilibration in traps; field dependence from the exact stationary master equation; KMC (MSD slope, drift)
  as an optional check. Controls: no energetic disorder, and energies shuffled within each species (same σ, no
  spatial correlation). Reports the equilibrium occupation per species (trapping on guests), the equilibrium energy
  against −σ²/kT and the effective number of occupied sites (finite-size warning).
- **MLJ rate at finite temperature** (also `kmc --method jortner` and the hopping models): the quantum mode can
  absorb as well as emit (Bose occupation), so the rates obey detailed balance. The previous T = 0 form missed the
  uphill channels that absorb a thermal quantum; uphill rates with ΔE ≫ λ_out were orders of magnitude too small
  (unchanged downhill and at low temperature; results without energetic disorder change by < 0.1%).

## Changes in 1.48.0

- **Energetic disorder of films** (`site-disorder`): site energies of every molecule of a film (or of selected
  residues) with charges + Thole induction (`--mode static`: permanent charges only, fast), for cation / anion
  (and S1 / T1). Several frames split σ into a static part (σ of the frame-averaged site energies, what a hopping
  carrier sees) and a dynamic part; the widths of the electrostatic and induction terms are reported. Spatial
  correlation C(r) = ⟨δE_i δE_j⟩/σ² (minimum image in x, y), its value in the first shell, a correlation length, and the
  width of the energy difference of neighbouring sites (√2σ without correlation). Writes the per-site energies with
  positions (CSV) for a correlated-disorder KMC, a JSON and a figure.

## Changes in 1.47.0

- **Duschinsky rotation optional** (`--duschinsky full|none` in spectrum, tadf and modes; `--vib-model full|mr` in
  emitter-report). `none` pairs every initial mode with the final mode it overlaps most (maximum Σ J² assignment)
  and keeps the frequency changes and displacements without mixing. With soft aryl torsions the rectilinear rotation
  mixes the lowest modes and broadens the bands artificially; curvilinear
  displacements without rotation (`mr`) avoid this. `modes` accepts `--curvilinear` and `--duschinsky` too.

## Changes in 1.46.1

- Axis indicator: equal arrow lengths on wide windows; an axis along the line of sight is drawn as ⊙ / ⊗ with its
  label beside the origin (the b and c labels no longer overlap).
- Structure bar: formulas with subscripts (C₁₄H₁₀, CH₂Cl₂). Surface panel renamed *Surfaces & figures*, compact
  buttons.

## Changes in 1.46.0

- **Packing views**: look along the π stack (centroid vector to the nearest parallel neighbour at 3.0–4.2 Å; centroid
  distance, interplanar distance and slip are reported, herringbone crystals fall back to the plane normal), onto the
  molecular plane, or along the long axis; extend three cells along a, b or c (whole molecules); a π-stack column of
  seven molecules seen from the side.
- **Dimers and J on the picture**: in the neighbour cluster each dimer (the selected ones, otherwise one per group) is
  linked to the reference molecule and labelled with its group, centroid distance and, after EHT, J_h / J_e.
- **Hirshfeld surface in the 3D view** (d_norm, d_e or d_i) of the selected molecule with every molecule within 6 Å
  as environment (solvent included); area, volume, shortest contact and contact percentages in the log.
- **Publication export**: single column (8.5 cm) or double column (17.8 cm), 300 dpi PNG / TIFF / PDF, white
  background, orthographic projection, light depth cue, text scaled to the width; the screen view is not changed.

## Changes in 1.45.0

- Menus in three levels: *Charge transport*, *Photophysics*, *Films and devices* list
  their groups (e.g. Levels and reorganization, Transfer integrals, Mobility models, Disorder and morphology), each
  group a sub-menu with its interactive pages and commands; short names in the menu bar.
- **Every command opens its own calculation window** (label – field rows, required parameters first, optional ones
  in a block that folds, Run / Copy command line / Close, output and the newest figure), coloured by its domain;
  the command panel with all commands stays under Window.
- The toolbar no longer repeats the domain menus (it was cut off on smaller screens); Module overview stays.

## Changes in 1.43.0

- **Interface by property**: menus *Charge transport
  (mobility)*, *Photophysics (emission / TADF)*, *Films and devices* and *Jobs*, each with its interactive pages and
  its commands by group; coloured domain buttons in the toolbar; a **module overview** (cards per domain, shown at
  the first start, toolbar → Module overview); the command panel filters by domain and shows the domain of every
  command; the function windows carry the colour band of their domain.
- **Low-frequency modes held by the environment** (`--env-cage`, `--env-modes` in tadf / spectrum /
  emitter-report; `lowmode-env`): a harmonic cage along the low S0 modes, centred at the S0 minimum and the same
  for every state — the caged modes stiffen and the displacements between the states shrink (λ, FWHM, Stokes
  shift); the restraint per mode from MD of the molecule in its film (equipartition), relative to a run of the free
  molecule with the same force field so that force-field errors cancel.

## Changes in 1.42.0

- **`status`**: state of every Gaussian job of a job folder — done, imaginary frequencies, error with the reason
  (memory, scratch disk, SCF, optimization steps, internal coordinates, input format, missing chk, MPI …), running,
  stopped, not started; missing fchk; next steps (formchk, batch2-gen, resubmission); `--merge-from` copies the
  finished outputs (and fchk) of a second computer's copy of the folder; table `job_status.csv`.
- **`emitter-report`**: one emitter from its batch folder to a summary — tadf (TVCF rates, multistate kinetics,
  Monte-Carlo intervals) and spectrum with the best energies available (STEOM-corrected TD-DFT, else measured
  measured k_r, k_ISC, k_RISC, τ_p, τ_d, PLQY, peak and FWHM; figure of log10(calc/exp) with 68% intervals.
- **Static disorder in films** (`tadf --disorder`, `emitter-report --disorder`): site-by-site shifts of S1, T1, T2
  (film-sites JSON, a table e.g. from TD energies of MD snapshots, or `sigma:` with the S1–T1 correlation); every
  site gets its own gaps; the ensemble transient is analysed as in experiments (prompt and delayed windows,
  single-exponential fits, time-split yields) → apparent k_ISC, k_RISC with the range set by the non-exponential
  delayed decay; the spectrum gets the inhomogeneous broadening.
  the uncertainty of tadf also reports k_ISC (as extracted in experiments) and τ_prompt; no crash when no state
  decays to S0.

## Changes in 1.41.0

- **ω tuning** (`omega-gen`, `omega-read`): neutral / cation / anion single points over a grid of ω (IOp 3/107, 3/108),
  J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²], optimal ω* (parabola) and the `--method` string for the
- **Variable-temperature comparison** (`tadf --exp-temp`): rates computed at the measured temperatures, Arrhenius
  activation energies calc. vs exp., rms log10 deviation and a figure.
- **Doped films** (`site-charges-gen`, `film-sites`, `film-exciton`): CHELPG charges of S0, S1, T1, cation and anion;
  site energies of every molecule of an MD film with Thole induction for several species (energetic disorder σ,
  solid-state IP / EA, trap depths of the emitter, inhomogeneous broadening of the emission); Förster (S1) and Dexter
  (T1, superexchange of EHT couplings) hopping between emitters, KMC diffusion, diffusion lengths and the
  diffusion-limited annihilation constants for `rolloff`.

## Changes in 1.40.3

- `batch1-gen --method`: b3lyp (default, B3LYP-D3BJ), pbe0, wb97xd, cam-b3lyp, m062x or any Gaussian method; the second
- hole-electron labels states by Gaussian's excited-state number (singlets and triplets mixed in 50-50 jobs).

## Changes in 1.40.2

- **Publication Hirshfeld figures** (default output of `hirshfeld`): the surface among its first shell of neighbours
  (thin sticks, molecules in front cut away); bar chart of the contact percentages; dense fingerprint plots from
  400 000 area-uniform surface points (viridis, `--fp-cmap`); decomposed fingerprints; every panel as its own file, bar
  charts and fingerprints also as PDF / SVG with editable text. Several CIFs give a multi-row figure
  (surface | bars | fingerprint per molecule).

## Changes in 1.40.1

- Drop-down menus in the same size as the menu bar and the body text.
- Hirshfeld: solvent molecules of solvates are part of the environment (their share of the contacts is reported);
  view fitted to the surface; d_norm colour scale up to 1.5.

## Changes in 1.40.0

- **Hirshfeld surface** (`hirshfeld`) straight from the CIF with spherical free-atom densities (no quantum-chemistry job):
  d_norm map (red = contacts shorter than the vdW sum) from both sides, 2D fingerprint plots and their decomposition
  (C···H, H···H, C···C π–π ... as % of the area), area, volume; PLY mesh and per-vertex CSV.
- **Excitation energies in the crystal field** (`embed-gen`): the environment as CHELPG background charges (Gaussian
  `charge`) against the gas phase at the same geometry: shifts of S and T states and ΔEST in the crystal; step 1
  optimizes H only and fits CHELPG once (all environment molecules are symmetry images of the monomer). Unlike ONIOM the
  wavefunction is an ordinary one, ready for hole-electron / orbital-fig.
- **No results in the program folder**: the GUI works in the folder chosen under File → Set working folder (default
  `Documents\Mobilis_results`); command-panel results go next to the first input file, and the output shows where.
  Developer scripts moved to `tools/`; a test that leaves files in the program folder fails.
- Drop-down menus 1 pt larger than the body text (was 2 pt).

## Changes in 1.39.0

- **Publication figure of frontier orbitals** (`orbital-fig`; GUI: Wavefunction tab, "Publication figure"): isosurfaces on a
  cubic-refined grid with gradient normals and Taubin smoothing, specular lighting, isovalue enclosing 80 % of |ψ|²,
  a common view with the molecular plane facing the viewer, energy levels and gap, |φ_H||φ_L| overlap and centroid
- **Hole–electron analysis** (`hole-electron`): Sr, D, H, t, Δσ from a Gaussian TD output and its fchk (LE / short-range CT / CT)
  and a figure of the hole and electron densities (Liu, Lu, Chen, Carbon 2020).
- **Geometry change** (`geom-diff`): RMSD after the fit, per-atom displacement map, largest bond-length changes.
- Orbital isosurfaces in the GUI are smooth as well.

## Changes in 1.38.1

- The test suite also passes on Chinese Windows: child output read and written as UTF-8, tests independent of the
- Multistate PLQY strictly ≤ 1 (round-off).

## Changes in 1.38.0

- **Benchmark set of the rates** (`bench-gen`, `bench-run`): anthracene (k_r, k_ISC), azulene (k_IC), benzophenone
  (k_ISC), 4CzIPN and DABNA-type MR-TADF at the level of the paper; reference values with sources next to published TVCF
  results; `bench-run` reports log10(calc/exp).
- **First batch of jobs** (`batch1-gen`) from a CIF (host molecule), xyz, gjf or an output: S0, S1, T1, cation, anion
  can also come from the S1 output.

## Changes in 1.37.1

- Everything that reads a freq fchk (tvcf, tadf, spectrum, reorg-decomp, ht-gen …) now also accepts **Gaussian freq
  On a real output the frequencies agree with Gaussian's to < 0.01 cm⁻¹.
- Fix: with rates spanning many decades (k_TT ~ 10¹¹ next to RISC ~ 10⁰) the eigen-expansion could give a PLQY slightly
  above 1; the total yield now comes from the linear solve and delayed = total − prompt.

## Changes in 1.37.0

- **Ablation** (`tadf --ablate`, optionally `--exp k_RISC=…`): Duschinsky mixing, HT, spin-vibronic coupling, T2/T3
  and the energy correction switched off in turn; change of the rates and log deviation from experiment.
- **Roll-off** (`rolloff`): steady-state exciton kinetics with TTA and STA — EQE(J), J90, J50, steady-state triplet
  lifetime; k_TT can be fitted to measured points.
- **EQE decomposition** (`eqe-series`): Θ, η_out, η_exc, calculated and measured EQE and the implied γ·χ per emitter.
- **Shape descriptors** (`shape`): extents, aspect ratio, planarity, transition-dipole direction and Θ of a flat-lying
  molecule.

## Changes in 1.36.0

- **Outcoupling and EQE** (`outcouple`): dipole emission in the device stack by plane-wave expansion — air, substrate,
  waveguide + absorption and surface-plasmon channels, Purcell factor, spectral and positional averaging, η_out(Θ)
  scan; EQE = γ·η_exc·η_out with η_exc from the TADF kinetics (25 % singlets / 75 % triplets, Purcell-modified k_r).
- **Horizontal dipole ratio Θ** (`theta`): transition dipole from the Gaussian TD output; orientations from a
  deposited-film MD (with depth profile), a crystal facet (hkl) or an order parameter.
- **Vapour-deposition MD** (`film-setup`, `film-run`): host(s) and emitter in the doping ratio deposited batch by
  merged into topol.top (also in `md-setup`).

## Changes in 1.35.0

- **Hopping mobility with dynamic disorder** (`hopping`): for weakly coupled crystals (2|V|/λ ≪ 1, typical of
  MR-TADF emitters) the rates use ⟨V²⟩ = ⟨V⟩² + σ_V² (fast-fluctuation, non-Condon limit) with ⟨V⟩ and σ_V from
  `ceds mc / md / traj`; Marcus, MLJ or FGR; exact zero-field tensor on the crystal graph; static and dynamic mobility
  side by side, optional KMC check.
- **Solvates** (`cif-clean`): host and solvent molecules, SQUEEZE / solvent-mask voids (solvent per host), solvent-
  accessible void of the host lattice, desolvated P1 CIF.
  box, topol.top, EM/NVT/NPT/production mdp per temperature, run_md.bat / run_md.sh; the trajectory goes straight to
  `ceds traj` and then to `hopping`.
- **Series** (`series`): table, four-panel figure and rank correlation with measured values across crystals.
- **GUI**: a command panel with generated forms for every command-line feature; larger menu and drop-down fonts.

## Changes in 1.34.0

- **Spin-vibronic RISC via T2** (`ht-read` → `ht_sv.csv`, `tadf --ht-sv`): T1–T2 linear vibronic couplings from the
  triplet gaps of the HT jobs (LVC model), second-order coupling V(S1,T2)λ/ΔE added to the S1–T1 operator, mean and
  range over random relative signs.
- **Solid state**: `oniom-gen` (ONIOM QM:UFF clusters from the CIF, UFF types, optional embedding charges) and
  `--qm-atoms` (QM block of the cluster Hessian, environment fixed) in `tadf` / `spectrum`; `aggregate` (Holstein
  exciton spectra of the crystal in the one-particle approximation: Davydov splitting, H/J character, 0–0/0–1
  ratio, coherence number, FWHM, dilution for doped films, static and MD disorder; Clark–Spano ratio reproduced).
- **Low-frequency modes** (`modes`, `--curvilinear`, `--freeze-below`): mode-resolved λ, large-amplitude modes,
  leave-one-out rates; internal-coordinate displacements remove the rectilinear artefact of large torsions.
- **Uncertainty** (`tadf --unc-gap/--unc-soc/--unc-tn/--unc-ktt`): Monte Carlo intervals of k_ISC, k_RISC, the
  extracted k_RISC, τ_delayed and PLQY with the correlation functions computed once.
- **One run for transport and photophysics** (`optoel`, project template `optoelectronic`): hole/electron Marcus
  mobilities and regime, λ from fchk files, TADF rates, emission FWHM, Davydov splitting and aggregate emission.

## Changes in 1.33.0

- **Higher triplets in the TADF kinetics** (`tadf --e-t2/--e-t3`, optional `--t2/--t3` fchk files, `--k-tt`): S1 ⇄ Tn
  ISC/RISC by TVCF, T–T internal conversion with detailed balance, eigen-lifetimes and quantum yields, the share of
  each triplet in the RISC flux, the pre-equilibrium k_RISC, and the rates extracted as in experiments (two-state
  τ/Φ model), which reproduce the published k_r and k_RISC of N[B-N-B]N-2B/4B from their τ and Φ.
- **Herzberg–Teller derivatives** (`ht-gen`, `ht-read`, `htderiv.py`): Gaussian inputs at ±δ along selected normal
  (dipole) or from |V|² (SOC); `tadf --ht-soc/--ht-dipole` with the SOC derivative transformed to the T1 modes for
  RISC (detailed balance kept).
- **Vibronic spectra** (`spectrum`, `spectra.py`): absorption, fluorescence and phosphorescence with peak, FWHM (nm,
  meV), Stokes shift, Gaussian broadening and comparison with measured spectra (CSV, PNG, JSON).
- **TVCF speed**: one Bunch–Kaufman factorization per matrix and time step, time step from the spectral content,
  stop on the damped integrand: 10–30× faster for large molecules (480 modes: 2 min per correlation function on 2
  cores, 0.5 GB), rates unchanged to 10⁻⁵ (`tests/bench_tvcf.py`).

## Changes in 1.32.0

  the lattice sites of the crystal supercell from the centroid and orientation of their conjugated core, the core atoms
  are matched to the reference monomer, and the reference core is fitted in every frame; the fit RMSD (core
  deformation) is reported. In NPT runs the box fluctuation is left out of the pair coordinates. Same analysis and
  output as `ceds md` (σ_V, τ_c, TLT μ, lattice-stability check, `--frame-tlt`). Pair coordinates recovered from
  (`tests/test_v55.py`).

## Changes in 1.31.0

- **Excited-state rates from thermal vibration correlation functions** (`tvcf.py`): harmonic states with frequency
  changes and full Duschinsky rotation built from two freq fchk files; radiative rate and emission spectrum (FC and
  Herzberg–Teller), internal conversion (promoting modes, non-adiabatic coupling vector), intersystem and reverse
  intersystem crossing (spin–orbit coupling, FC and spin-vibronic). Commands `tvcf` (one process) and `tadf`
  (S0/S1/T1: k_r, k_IC, k_ISC, k_RISC, T1 decay, then the S1/T1 kinetics with prompt/delayed lifetimes and quantum
  yields); GUI section on the excited-state page. Checked against exact sums over vibrational states (1D and 2D,
  frequency change, Duschinsky rotation, HT, promoting modes; deviations 1e-13 to 3e-5), against the displaced-
  oscillator FGR rate and against detailed balance (`tests/test_v52.py`). 174 modes take about 2 minutes.
- **Deformation-potential band mobility** (`dp.py`): `dp-gen` writes strained cells (CIF or POSCAR) and the strain
  table, `dp` fits the elastic constant C and the deformation potential E₁, and gives the Bardeen–Shockley mobility
  (3D and 2D) and Boltzmann transport on the tight-binding band of the crystal with the DP relaxation time (no
  parabolic-band assumption). The Boltzmann code reproduces Bardeen–Shockley for parabolic bands (`tests/test_v53.py`).
- **Project files** (`*.mobilis.json`, `project.py`): `project new` (templates crystal / emitter / deformation),
  `project check` (every step parsed by the real argument parser), `project run` (logs and status per step,
  `--only`, `--start`, `--set`), `project show`. GUI: File → Save project / Open project keeps every setting of every
  page.
- **Tutorials**: six step-by-step tutorials in `docs/tutorials` with demo files in `examples/` (`tests/test_v54.py`
  parses every tutorial command and runs the ones that use the demo files).

## Changes in 1.30.0

- **Quantum nuclear tunneling (Fermi golden rule over all modes).** New module `tunneling.py`: the hopping rate
  k = |V|²/ħ² ∫ dt exp[iΔG t/ħ − G(t)] with the Huang–Rhys factors of every intramolecular mode of both charge
  states (the two `*_modes.csv` files of `reorg-decomp`) and an optional classical part (outer sphere, or modes below
  `--classical-below`). It reduces to Marcus when all modes are classical and to Marcus–Levich–Jortner for one
  high-frequency mode (both within 0.2 %, `tests/test_v51.py`).
- New command `tunneling --modes X_neutral_modes.csv X_ion_modes.csv --cif X.cif --temps 100,200,300`: k_FGR/k_Marcus,
  k_MLJ/k_Marcus and the zero-field mobility (analytic tensor, optionally KMC with `--kmc`) at each temperature, written
  to CSV. `kmc --rate fgr --modes …` uses the same rates in the crystal-graph KMC (field, energetic disorder).
- The comparison page of the GUI and `compare_methods` can add the rows "FGR tensor" and "KMC (FGR)" (check box
  "quantum nuclear tunneling"), with the modes of the decomposition page.

## Changes in 1.29.1

- One language per run: with the Chinese interface, messages and help texts written in English are now shown in
  Chinese, and with the English interface the remaining Chinese messages are translated (≈ 400 new entries,
  `_cli_i18n_more.py`, including argparse's own texts and the reports of `diagnose` and frame-resolved TLT).
  `tests/test_v50.py` checks every message and help text of the code in both languages and runs `diagnose` and two
  help pages end to end, so a new message without a translation fails the tests.
- The EHT worker processes are closed at exit (no "Exception ignored ... weakref_cb" on Windows).

## Changes in 1.29.0

  aligned to the reference monomer through its p coefficients, so the signs of V are consistent over a scan as with
  the frozen ADF fragments. Batch files for bash and Windows; precheck, collect, surfaces and `ceds al` work as for
  basis once per surface.

## Changes in 1.28.3

  threads and the parallel EHT could become slower than one process (rubrene MD couplings: hours instead of minutes).
  Batches of 50 000 or more configurations report progress. Numbers are unchanged.

## Changes in 1.28.2

- `ceds md`: the coupling statistics after the MD report every pair and, for pairs with 20 000 or more
  configurations, progress and remaining time (with a Δ-GP surface every configuration needs the EHT baseline:
  rubrene 1×12×8 has 1.4×10^5 configurations per pair). Numbers are unchanged.
- `ceds md`: trajectories are saved by default to `md_traj_<cif>_<supercell>` in the working folder together with
  their settings (temperature, supercell, MD settings, force field, charges, lattice) and reused when the same run is
  started again, so an interrupted or repeated analysis does not rerun the MD. `--rerun-md` forces a new MD,
  `--no-save-traj` keeps nothing, `--save-traj DIR` chooses the folder.

## Changes in 1.28.1

- `ceds md --frame-tlt`: the coupling statistics (Gaussian and marginal draws, shape, correlations) use about 300 MD
  frames (`--frame-stride K` sets every K-th frame; 30 ps at 20 fs gives K = 5); the frame-resolved Hamiltonians are
  the same N frames as before. Progress per bond with the remaining time.
- EHT baseline of Δ-GP surfaces: large batches (MD couplings, frame-resolved TLT) run in worker processes
  (`--jobs N`, default all CPU cores). Rubrene with a 1×12×8 supercell: the frame-TLT step falls from about 13 h to
  well under 1 h on 8 cores.

## Changes in 1.28.0

- `exciton`: singlet-exciton transport. Transition charges from a built-in INDO/S–CIS calculation or read from a
  Gaussian TD-DFT log (`--charges log`, input written with `--write-gjf`), TrESP couplings of all neighbour pairs
  of the crystal (optical screening f = 1/n²), the k = 0 Davydov splitting, Marcus exciton hopping rates
  (`--lambda`), the diffusion tensor, the diffusion length L = (2Dτ)^1/2 (`--tau`) and a kinetic Monte Carlo check
  (`--kmc`). `--md-ps` adds rigid-body MD of the crystal and the thermal statistics ⟨V⟩, σ_V of the exciton couplings.
- `ceds al --al-calib-report`: report-only check of the interval calibration. For every pair: c_LOO of each carrier,
  the fraction of standardized leave-one-out residuals within ±1.96, and the 95% half-width of σ_V for c = 1.5, 2.0,
  2.5 and c_LOO. Writes `<name>_calib_report.json`; no new round is written.
- `ceds md`: lattice-stability check at every temperature — U_eq against the crystallographic value of the CIF
  (warning above 2×), growth of U_eq between the two halves of the production run (above 1.3×), displacement of the
  molecular centres between the first and last quarter (above 0.5 Å) and, over a temperature series, U_eq/T against
  the lowest temperature (above 1.5×; a harmonic lattice has U_eq ∝ T). Flagged temperatures are marked in the
  summary and in the CSV (`U_eq_growth`, `drift_max_A`, `lattice_stable`).

## Changes in 1.27.0

- `photocond`: photogenerated carriers and photoconductivity under illumination. Input: excitation wavelength,
  absorption coefficient, film thickness and reflectance, intensity (one or several values, W cm⁻²) or pulse energy
  density, electric field, temperature, the electron and hole mobilities (given, or read from a `ceds md` result at the
  temperature), the permittivity, the exciton binding energy (`--eb`, or `--et` and `--eopt`) and the singlet-exciton
  lifetime. Output per intensity and field: exciton generation rate, free-carrier yield η (Onsager–Braun dissociation
  in competition with exciton decay, e.g. singlet fission), free-carrier generation G = η g, steady density n from
  Langevin recombination (reduction factor `--zeta`) and optional trap recombination (`--tau-trap`), carrier
  lifetime, Δσ = e n (μe + μh) and the photocurrent density. With several intensities the local exponent k of
  Δσ ∝ I^k is printed (0.5: bimolecular Langevin recombination, 1: monomolecular). `--fluence` adds the decay of Δσ
  after a short pulse. The same calculation is a new GUI page, Photoconductivity (Mobility menu): mobilities typed in
  or read from a `ceds md` result, ε from the Polarization page, a results table with the exponent k, plots of Δσ
  against intensity, η against field and Δσ(t) after a pulse, and CSV/PNG export.
- `ceds al --al-calib loo`: the calibration factor of the posterior intervals is taken for each pair from the
  standardized leave-one-out residuals of its DFT points (all symmetry images of a point are left out together;
  closed form with fixed hyperparameters and re-estimated baseline coefficients). The default remains the fixed
  factor c = 2.0; the report now lists c_LOO for every pair in both modes.
- `ceds md`: progress of the MD of each temperature every 5% of the steps, with elapsed and estimated remaining time.

## Changes in 1.26.0

- `ceds md --frame-tlt [N]`: transient localization with the Hamiltonians of N MD frames (default 24) on the MD
  supercell. On the same lattice the mobility is also computed with independent Gaussian draws N(⟨V⟩, σ_V) per bond
  (standard TLT) and with independent draws from the MD distribution of each bond type; the differences separate the
  effect of the non-Gaussian shape of the coupling distribution from that of correlations between bonds. The report
  gives skewness and excess kurtosis of every bond type and the correlation of the couplings of bonds that share a
  molecule; `<out>_frames.csv` holds the tables. The supercell needs at least 8 cells along both transport directions
  (12–16 recommended, e.g. `--supercell 12,12,2`). Not available for crystals with enantiomeric molecules.
- `db add / list / export`: coupling-surface database, one folder per crystal with the finished DFT dimers
  (`dimers.csv`, the same columns as `all_results.csv`, energy decomposition included), their coordinates
  (`structures.xyz`) and `record.json` (formula, point group, cell, space group, CCDC number, levels of theory,
  active-learning rounds and DFT points per pair, reorganization energies, MD pair statistics, μ(T), snapshot
  validation). `--no-cif` stores the cell and the deposition number without the structure file. `db export` merges the
  dimers of all crystals into one table for model training.
- Rigid-body MD: the neighbour list is built from molecular centroid distances first (same pair list, much faster for
  large supercells).

## Changes in 1.25.0

- `diagnose --uq`: the transport regime as a probability. The largest scaled EHT coupling is drawn from its error
  against B3LYP dimer projection in the four-crystal benchmark, λ and the phonon σ_J/|J| from log-normal distributions;
  the report gives P(hopping), P(transient localization), P(band-like), the 90 % interval of 2|J|/λ and the input that
  dominates the uncertainty (`--lam-rel`, `--uq-samples`, `--seed`).
- Scan projects: a scan folder deleted by hand is skipped with a warning instead of stopping `ceds`.

## Changes in 1.24.0

- Command-line help and messages in English (Chinese with `--lang zh` or `MOBILIS_LANG=zh`).
- `kmc-validate --cif`: adds the crystal-graph case (KMC against the homogenized exact solution) for any crystal.
- `examples/test_run`: complete test run with expected output; `docs/USER_MANUAL.md`: user manual and command reference.
- `diagnose`: transport regime from a CIF and the two reorganization energies in a few seconds (built-in EHT couplings and harmonic rigid-body phonons): 2|J|/λ, σ_J/|J|, interlayer/in-plane coupling ratio and π character of the frontier orbitals, with the recommended model and command.
- CIF reader accepts blank lines inside loop headers.
- Molecular frames: when the monomer (for example a gas-phase optimized structure) fits a crystal molecule poorly on its principal axes (pseudo-symmetric molecules such as mer-Alq3, whose principal moments are nearly degenerate), the frame is refined by a least-squares fit of the heavy atoms. Before, such molecules could be placed rotated by tens of degrees in the crystal (positive MD lattice energy).
- ZINDO couplings of molecules that coincide with the reference only after an improper operation (inversion/mirror images of non-planar molecules) fall back to a full dimer INDO/S projection instead of stopping.
