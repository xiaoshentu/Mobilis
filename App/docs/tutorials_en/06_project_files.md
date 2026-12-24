# 06 Project files

> **Before you start**: tutorial 01; the steps of the template `crystal` are the commands of tutorial 02. **Other programs**: none for the template `crystal` (🟢). The templates
> `emitter`, `deformation` and `optoelectronic` need what their steps need (tutorials 04, 05, 08).

A project file (`*.mobilis.json`) keeps all settings of a study: variables (file names, temperature, λ …), the calculation steps in order, and the values of all pages of the
interface. It is plain text. Put it in the supporting information of a paper or under version control, and others can repeat your results from it. The research workspace
(`work.json`, user manual section 2.24.1) is a separate, newer format with its own history of runs.

## 1. Create from a template

```
..\..\Tools\MobilisCLI.bat project new pentacene.mobilis.json --template crystal --set cif=pentacene.cif
```

Templates: `crystal` (transport with EHT couplings), `emitter` (S1/T1 kinetics), `deformation` (deformation potential), `optoelectronic` (tutorial 08). Edit `variables` in a text
editor, or add and remove `steps`. Each step is one command with its arguments; `${name}` refers to a variable.

## 2. Check and show

```
..\..\Tools\MobilisCLI.bat project check pentacene.mobilis.json
..\..\Tools\MobilisCLI.bat project show pentacene.mobilis.json
```

`check` parses every step with the real argument parser without running it. `show` lists the variables and the state of every step.

## 3. Run

```
..\..\Tools\MobilisCLI.bat project run pentacene.mobilis.json
..\..\Tools\MobilisCLI.bat project run pentacene.mobilis.json --only tlt_hole,kmc_hole
..\..\Tools\MobilisCLI.bat project run pentacene.mobilis.json --start kmc_hole --set T=250
```

The output of each step goes to `logs/<step>.log`, its state (return code, time) to `pentacene.status.json`. `--set` changes a variable for this run, `--keep-going` continues after a
failed step.

## 4. In the interface

File → Save project writes the current structure and the settings of all pages to the project file and keeps its calculation steps. File → Open project restores them.

## Checkpoints

Template `crystal` in `examples`:

| Command | What you should see |
|---|---|
| `project new` | the project file pentacene.mobilis.json is written; variables cif, T = 300, lam_h = 0.10, lam_e = 0.15 |
| `project check` | all steps have valid arguments |
| `project show` | five steps diagnose, tlt_hole, tlt_electron, kmc_hole, kmc_electron, none run yet |
| `project run` | every step ends with ok (about 15 s in total); five logs in `logs/` and the states in `pentacene.status.json` |

The step tlt_hole gives the values of tutorial 02 (6.633 and 3.272 cm² V⁻¹ s⁻¹). The template uses λ = 0.10 / 0.15 eV, so the numbers of diagnose and KMC differ a little from
tutorial 02 (0.098 / 0.132 eV).
