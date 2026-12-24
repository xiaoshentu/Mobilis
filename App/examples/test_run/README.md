# Offline transport practice

1. Check kinetic Monte Carlo against exact solutions.
2. Compare a one-dimensional chain with the analytical expression.
3. Generate Gaussian input files from anthracene.
4. Evaluate built-in couplings, KMC and transient localization.
5. Compare 26 dimer groups and 108 transport tensor combinations across four hydrocarbons.

Look for "all results agree" at the end. The numerical comparison uses a relative tolerance of 1e-6. For log_err near zero the absolute tolerance is 1e-7 dex, to allow for floating-point variation. Move output/ aside before repeating. Use --keep only if you want to reuse that directory.
