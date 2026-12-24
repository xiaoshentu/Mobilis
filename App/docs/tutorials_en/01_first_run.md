# 01 Installation and first run

## Start the program

1. Extract the complete archive to a new writable folder with an English name and no spaces. Do not move the start files alone.
2. Double-click `Tools\Install.bat` and wait for `[PASS]` with the version number and exit code 0. Missing dependencies are
   downloaded, so the first installation needs a network connection.
3. Double-click **Mobilis.bat** in the outer folder. The menu View → Language switches between Chinese and English.

Open old projects from the interface. Jobs that are still running should stay in their old folder.

| Folder | Use |
|---|---|
| Manuals | Open 09_Start_EN.html for the manual, the tutorials and the release notes |
| Check | 13 check scripts, run one by one. Exit code 0 means success, for example Check_Reliability.bat |
| Examples | Five general demonstrations. Begin with Examples/Reliability_Demo.bat |
| Tools | Installation, command line, calculation tools and archiving. Tools/Pack_Public.bat writes a clean public package to the folder above |
| App | Program, built-in data, all tutorials and installation files |

Gaussian and ADF are set under Jobs → Program paths, GROMACS in the field `--gmx` of the commands that use it. The built-in
demonstrations need none of them.

**Command line**　Tools/MobilisCLI.bat works in the folder App by default, so give absolute paths for your own files. The command line
prints English unless Chinese is selected with `--lang zh`, with `MOBILIS_LANG=zh`, or in the interface. `-h` after a command lists its
options.

## First calculation

1. Click Workflow → Example and choose a writable folder. Click Check, then Run / resume. When it has finished,
   open Run and results and double-click 3D network. The example uses pentacene with teaching values of λ and short walks.
2. Or open a structure: File → Open structure reads a CIF. Click Diagnose transport at the right of the Structure page. The methods that suit the
   crystal are then marked ✓ in the mobility menu.
3. Or run the five commands of section 0 in the [tutorial overview](README.md).

Ctrl+K finds a function by name. The module overview lists all functions by domain.

## Choose a starting point by goal

### Transport in crystals
Open Structure & modelling, import the CIF and check cell and neighbours. Create the dimers, compute transfer integrals and the inner
reorganization energy, then check connectivity and direction dependence under Charge transport. A CIF can also be dropped on
Tools/Audit_Network.bat. Continue with [tutorial 02](02_crystal_mobility.md).

### Amorphous films
Prepare site energies and neighbour pairs under Films & morphology. Check frame numbers, molecule numbers, temperature and the origin of the
geometries. Use film-outer, film-network and film-uq in this order, and film-ensemble when there are several independent morphologies. See
[Film reliability](../RELIABILITY_221.md) and [tutorial 11](11_film_mobility.md).

### Photophysics and experiment
Check structure, charge and state numbers under Emission & excited states. Keep fitted and measured data apart. Practise the database of
experiments with Examples/Experiment_Demo.bat. Real records need temperature, thickness, field and carrier.

### Tools and checks
Check/Check_Experiment_GUI.bat and Check/Check_Time_GUI.bat need a desktop. If something fails, keep the error text, the inputs and the
version number. To archive results, drop a project or run folder on Tools/Pack_Results.bat.

## If the installation fails

| Symptom | What to do |
|---|---|
| `[FAIL]` and another version number | An older copy is found first. Check the search path and copies of the package in the job folder |
| Jobs use another interpreter | Pass the full path of the interpreter that the job log shows as the first argument of Tools\Install.bat |
| Job scripts ask for a source folder | Set MOBILIS_DIR to the App folder of this version |
| Manual installation | The target seen from the outer folder is `.\App`, not `.` |
