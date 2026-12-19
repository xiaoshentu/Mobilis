# crystal-bench demo

Runs the molecular-crystal benchmark on the structures and B3LYP reorganization energies shipped with the test run
(naphthalene has measured TOF mobilities in the built-in reference set; the other crystals are listed as
predictions). About half a minute on one core.

```bash
cd examples/crystal_bench_demo
python -m mobility_tool crystal-bench "../test_run/benchmark/1 structure" \
       --lambda-dir "../test_run/benchmark/2 reorganization energies" \
       --carrier both --planes naphthalene=ab --include-b --out demo
```

To build the full benchmark: `python -m mobility_tool crystal-bench --list --checklist structures.csv`, save each
structure as `<name>.cif` in one folder (room-temperature structures with anisotropic displacement parameters are
best) and run the command on that folder.
