# Command reference

Run Tools\MobilisCLI.bat from the distribution root. Prefer absolute paths. Options cover the public workflows.

## Commands

| | |
|---|---|
| [`validate-uq`](#cmd-validate-uq) | Benchmark validation and uncertainty quantification |
| [`qc`](#cmd-qc) | Scientific quality checks and run records |
| [`reorg-gen`](#cmd-reorg-gen) | Generate Gaussian inputs for four-point reorganization energies |
| [`reorg-analyze`](#cmd-reorg-analyze) | Read Gaussian outputs and compute the reorganization energy |
| [`ti-gen`](#cmd-ti-gen) | Generate Gaussian inputs for transfer integrals (A, B, AB) |
| [`ti-calc`](#cmd-ti-calc) | Transfer integrals from fchk files |
| [`mobility`](#cmd-mobility) | Mobility from Marcus theory |
| [`reorg-decomp`](#cmd-reorg-decomp) | Reorganization-energy decomposition: normal modes (Huang-Rhys) / internal coordinates / atoms |
| [`adf-gen`](#cmd-adf-gen) | Generate ADF fragment-orbital inputs for transfer integrals |
| [`adf-read`](#cmd-adf-read) | Read ADF transfer integrals (adf.rkf / TAPE21 / dmpkf text) |
| [`crystal`](#cmd-crystal) | Find neighbour dimers in a CIF and write the inputs |
| [`ipea`](#cmd-ipea) | Compute IP/EA/HEP/EEP/reorganization energies |
| [`orbitals`](#cmd-orbitals) | Read HOMO/LUMO from fchk/log |
| [`hirshfeld`](#cmd-hirshfeld) | Hirshfeld surface of the molecule in its crystal from free-atom densities: d_norm map (red = contacts shorter than the vdW sum), 2D fingerprint plots, contact percentages (C···H, H···H, C···C π–π ...), area, volume |
| [`embed-gen`](#cmd-embed-gen) | Excitation energies in the crystal field: the central molecule with the environment as CHELPG point charges (Gaussian `charge`), against the gas phase at the same geometry; three steps, run again with --out after each Gaussian job |
| [`orbital-fig`](#cmd-orbital-fig) | Publication figure of frontier orbitals: smooth isosurfaces (refined grid, gradient normals), common view with the molecular plane facing the viewer, energy levels, HOMO/LUMO overlap and centroid distance; cubes, external program scripts |
| [`hole-electron`](#cmd-hole-electron) | Hole–electron analysis of an excited state from a Gaussian TD output and its fchk: Sr, D, H, t, Δσ (LE / short-range CT / CT) and a figure |
| [`geom-diff`](#cmd-geom-diff) | Geometry change between states (S0/S1/T1, cation/anion): RMSD after the fit, per-atom displacement, largest bond-length changes; figure |
| [`fcht-gen`](#cmd-fcht-gen) | Generate Gaussian FCHT inputs (Huang-Rhys / Duschinsky) in a reorganization folder |
| [`fcht-read`](#cmd-fcht-read) | Parse FCHT outputs: reorganization decomposition / Huang-Rhys factors / Duschinsky matrix |
| [`mobility2d`](#cmd-mobility2d) | 2D angle-resolved mobility: reads a CSV table (name,d,theta,Ve,Vh) |
| [`mobility3d`](#cmd-mobility3d) | 3D anisotropic mobility: reads a CSV table (name,x,y,z,Ve,Vh,count) |
| [`excited-gen`](#cmd-excited-gen) | Generate S0/S1/T1 optimization and TD single-point inputs |
| [`excited-read`](#cmd-excited-read) | Read absorption/fluorescence/phosphorescence, Stokes shift, RMSD |
| [`rmsd`](#cmd-rmsd) | RMSD of two structures after superposition |
| [`orbcomp`](#cmd-orbcomp) | Orbital composition by fragments (SCPA/Mulliken) |
| [`run`](#cmd-run) | Run the Gaussian jobs of a folder one after another on this computer, with formchk |
| [`eht-ti`](#cmd-eht-ti) | Transfer integrals with the built-in EHT (no external program) |
| [`compare-ti`](#cmd-compare-ti) | Compare transfer integrals from EHT / Gaussian / ADF |
| [`bench-summary`](#cmd-bench-summary) | Benchmark / diagnostics summary: EHT vs DFT, σ_V posterior, KMC vs exact, transport regime (2×2 figure + error table) |
| [`kmc`](#cmd-kmc) | CIF → EHT transfer integrals → crystal-graph KMC |
| [`tunneling`](#cmd-tunneling) | Hopping with quantum nuclear tunneling over all intramolecular modes (Fermi golden rule): rate against Marcus and MLJ versus temperature, and with --cif the mobility tensor and KMC |
| [`isotope`](#cmd-isotope) | Isotope effect on hopping with quantum nuclear tunneling: masses changed (D, 13C, 15N, ... or chosen atoms), Hessians re-diagonalized, k_FGR and mobility ratios versus temperature and the contribution of each mode |
| [`tvcf`](#cmd-tvcf) | Excited-state decay rates from thermal vibration correlation functions (harmonic, frequency changes and Duschinsky rotation): radiative rate and emission spectrum (FC and Herzberg–Teller), internal conversion (non-adiabatic coupling) and intersystem crossing (spin–orbit coupling) |
| [`tadf`](#cmd-tadf) | S1/T1 kinetics of an emitter (TADF or conventional) from three freq fchk files: k_r, k_IC, k_ISC, k_RISC and the T1 decay by TVCF, then lifetimes and quantum yields |
| [`spectrum`](#cmd-spectrum) | Vibronic absorption, fluorescence and phosphorescence spectra from freq fchk files (TVCF, Duschinsky, optional Herzberg–Teller): peak, FWHM, Stokes shift and comparison with measured spectra |
| [`ht-gen`](#cmd-ht-gen) | Gaussian inputs displaced along normal modes for Herzberg–Teller derivatives of the transition dipole or of the SOC |
| [`ht-read`](#cmd-ht-read) | Herzberg–Teller derivatives from the finished jobs of ht-gen → table for tadf / tvcf / spectrum |
| [`hl-gen`](#cmd-hl-gen) | ORCA input for STEOM-DLPNO-CCSD singlet and triplet excitation energies at one geometry (energies for the mixed-level scheme of hl-energies) |
| [`hl-energies`](#cmd-hl-energies) | Adiabatic S1, T1, T2, T3 energies: DFT adiabatic energies corrected by the difference of high-level and DFT vertical energies at one geometry |
| [`aggregate`](#cmd-aggregate) | Vibronic exciton spectra of the crystal (Holstein model, one-particle approximation): Davydov splitting, H/J character, 0–0/0–1 ratio, FWHM, dilution and disorder |
| [`oniom-gen`](#cmd-oniom-gen) | ONIOM (QM:UFF) clusters from the CIF: the molecule in its crystal environment for S0/S1/T1 optimizations and frequencies (rates and spectra in the solid with --qm-atoms) |
| [`modes`](#cmd-modes) | Mode-resolved diagnostics of one transition: λ per mode, large-amplitude low-frequency modes, Duschinsky purity, leave-one-out rates, Cartesian vs curvilinear λ |
| [`optoel`](#cmd-optoel) | Charge transport and photophysics of one crystal in one run: hole/electron mobilities, exciton coupling and aggregate emission, TADF rates and emission FWHM |
| [`hopping`](#cmd-hopping) | Hopping mobility with dynamic coupling disorder: rates with <V²> = <V>² + σ_V² from ceds mc / md / traj (Marcus, MLJ or FGR), zero-field tensor on the crystal graph, static vs dynamic, optional KMC check |
| [`cif-clean`](#cmd-cif-clean) | Solvates: split the cell into host and solvent molecules, report SQUEEZE / solvent-mask voids (solvent molecules per host), solvent-accessible void of the host lattice, write the desolvated P1 CIF |
| [`md-setup`](#cmd-md-setup) | GROMACS crystal MD from the CIF and external program itp/top: atom order matched by bond graph, supercell, triclinic box, topol.top, EM/NVT/NPT/production mdp per temperature, run_md.bat / run_md.sh; frames for ceds traj |
| [`batch2-gen`](#cmd-batch2-gen) | Second batch of Gaussian / ORCA jobs from the first (per molecule folder): external program TD at the S1 and T1 minima, four-point single points, polarizability, ORCA S1–S0 NACME; run_external program.bat |
| [`lowmode-env`](#cmd-lowmode-env) | Low-frequency modes in the environment from MD: variance of the S0 mode coordinates of the molecule in a film (and in a reference run of the free molecule) → stiffer caged modes for tadf / spectrum (--env-modes) |
| [`risc-rank`](#cmd-risc-rank) | Does a set of computed levels and S1–Tn spin–orbit couplings rank the measured k_RISC of a series correctly? Marcus rate per triplet channel (pre-equilibrated triplets), λ scanned, Spearman ρ against experiment and against simple descriptors |
| [`emitter-report`](#cmd-emitter-report) | One emitter from its batch folder: tadf (rates, multistate kinetics, uncertainty) and spectrum with the best energies found (STEOM-corrected, else measured S1/T1, else TD-DFT), SOC from ORCA job 15 or given, NAC from job 13; table against experiment, figure |
| [`status`](#cmd-status) | State of all Gaussian / ORCA jobs of a folder: done, imaginary frequencies, error (with the reason), running, stopped, not started; missing fchk; next steps; merging the outputs of a second computer |
| [`site-charges-gen`](#cmd-site-charges-gen) | Gaussian inputs 17–21: CHELPG charges of S0, S1, T1 (relaxed densities), cation and anion at the S0 minimum for the site energies of film-sites |
| [`film-sites`](#cmd-film-sites) | Doped film (MD .gro): energy of every molecule in its environment (charges + Thole induction): S1, T1, cation, anion; energetic disorder σ, solid-state levels, trap depths of the emitter, inhomogeneous broadening of the emission |
| [`dma`](#cmd-dma) | Distributed multipole analysis of a Gaussian fchk (the algorithm of Stone's external program 2.3, validated against its reference outputs): atom-centred charges, dipoles, quadrupoles … written as a multipole punch file for site-disorder / film-sites / polar --multipoles |
| [`site-disorder`](#cmd-site-disorder) | Energetic disorder of a film (MD .gro): site energies of every molecule with charges + Thole induction, σ split into static and dynamic parts, spatial correlation C(r), width of neighbour energy differences; per-site CSV for KMC |
| [`site-conf`](#cmd-site-conf) | Conformational site-energy disorder of a film: EHT HOMO / LUMO of every molecule, DFT IP / EA of a few MD conformers (Gaussian single points), linear map, added to the site energies of site-disorder |
| [`film-couplings`](#cmd-film-couplings) | Transfer integrals of all neighbouring molecules of a film (MD .gro, hosts and guests): EHT on every frame, J distribution per pair type, distance decay, off-diagonal disorder Σ, dynamic disorder of J (σ_J/⟨J⟩, ⟨J⟩²/⟨J²⟩), DFT calibration; pair CSV for KMC |
| [`film-kmc`](#cmd-film-kmc) | Mobility of a film from computed site energies (site-disorder) and couplings (film-couplings): MLJ / Marcus / Miller–Abrahams rates, exact zero-field solution of the periodic network, ablations (no energetic disorder, no spatial correlation), KMC with field |
| [`film-lambda`](#cmd-film-lambda) | Reorganization energies for film-kmc: internal λ per species from the batch folders (four-point with 08–11, else harmonic from 01 and 04 / 05), split into a quantum mode and a classical part for MLJ, gas-phase IP / EA; outer λ from the fluctuation of the energy gap of neighbouring molecules over MD frames |
| [`film-workflow`](#cmd-film-workflow) | Write run_film.bat (Windows, GBK): site-disorder → film-couplings → film-lambda → film-kmc for one film; finished steps are skipped |
| [`film-exciton`](#cmd-film-exciton) | Exciton hopping between the emitters of a doped film: Förster (S1) and Dexter (T1, superexchange of EHT couplings) rates, KMC diffusion, diffusion lengths and the diffusion-limited annihilation constants for rolloff |
| [`omega-gen`](#cmd-omega-gen) | Optimal tuning of the range separation ω (IP tuning): Gaussian single points of the neutral molecule, cation and anion over a grid of ω (IOp 3/107, 3/108) |
| [`omega-read`](#cmd-omega-read) | Read the ω-tuning outputs: J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²], optimal ω, figure and the IOp for the following jobs |
| [`reopt-gen`](#cmd-reopt-gen) | Re-optimization input for a Gaussian opt+freq output with imaginary frequencies: start displaced along the imaginary mode(s), opt=(readfc,tight); nosymm when the optimization kept a symmetry that the imaginary mode breaks (symmetric saddle) |
| [`inline-geom`](#cmd-inline-geom) | Rewrite Gaussian inputs that read a checkpoint (%oldchk + geom=check, guess=read, opt=readfc) with the geometry written out, taken from the output (.log / .out) or .fchk of the job %oldchk points to: the job no longer needs the chk and can run on any machine |
| [`batch1-gen`](#cmd-batch1-gen) | First batch of Gaussian jobs for one molecule (S0, S1, T1, cation, anion opt+freq) from a CIF (first host molecule), xyz, gjf or output; GBK Windows scripts |
| [`bench-gen`](#cmd-bench-gen) | Benchmark set of the rates (anthracene k_r/k_ISC, azulene k_IC, benzophenone k_ISC, 4CzIPN and DABNA-type TADF): job folders, reference values with sources, scripts |
| [`bench-run`](#cmd-bench-run) | Evaluate the benchmark: tadf for every finished molecule, table of calculated vs measured rates (log10 ratio) and published TVCF values |
| [`series`](#cmd-series) | Multi-crystal summary from optoel JSON files: table (csv, markdown), four-panel figure, Spearman correlation with measured values |
| [`outcouple`](#cmd-outcouple) | OLED outcoupling and EQE: dipole emission in the device stack (plane-wave expansion), air / substrate / waveguide / SPP channels, Purcell factor, η_out(Θ), EQE = γ η_exc η_out with the TADF kinetics or the PLQY |
| [`theta`](#cmd-theta) | Horizontal dipole ratio Θ of the S1→S0 transition dipole: in a film (MD structure / frames, e.g. film-run), on a crystal facet (hkl) or from an order parameter |
| [`film-setup`](#cmd-film-setup) | Vapour-deposition MD of a doped film (GROMACS): host(s) and emitter in the doping ratio deposited batch by batch on a frozen substrate; writes the force field, mdp, recipe and run_film.bat |
| [`film-run`](#cmd-film-run) | Run (or continue) the deposition prepared by film-setup with GROMACS |
| [`bulk-setup`](#cmd-bulk-setup) | Amorphous bulk reference of a force field (GROMACS): n molecules packed loosely, melted, compressed, cooled; the glass density to compare films with (film-density --bulk) |
| [`bulk-run`](#cmd-bulk-run) | Run (or continue) the bulk reference prepared by bulk-setup with GROMACS |
| [`job-pack`](#cmd-job-pack) | Pack calculations that run for hours on another computer into one folder: MD (bulk-setup / film-setup folders), Gaussian inputs or any Mobilis command, with checks, speed test and continuation |
| [`job-run`](#cmd-job-run) | Check, speed-test and run a job package; finished steps are skipped, the result package is written only when every step passed its check |
| [`film-density`](#cmd-film-density) | Density profile, interior density and voids of a deposited film (.gro); with --bulk the ratio to the bulk reference |
| [`rolloff`](#cmd-rolloff) | Efficiency roll-off of a TADF OLED: steady-state singlet / triplet densities with TTA and STA, EQE(J)/EQE(0), J90 and J50; fit of k_TT to measured points |
| [`eqe-series`](#cmd-eqe-series) | EQE decomposition across emitters from outcouple JSON files: Θ, η_out, η_exc, calculated and measured EQE, implied γ·χ; table and figure |
| [`shape`](#cmd-shape) | Molecular shape descriptors for orientation and linewidth: extents, aspect ratio, planarity; with a TD log the direction of the transition dipole and the Θ of a flat-lying molecule |
| [`dp-gen`](#cmd-dp-gen) | Strained cells for deformation-potential theory (periodic DFT inputs) and the strain table to fill in |
| [`dp`](#cmd-dp) | Band mobility limited by acoustic phonons (deformation-potential theory): C and E1 from the strain table, Bardeen–Shockley, and Boltzmann transport on the tight-binding band of the crystal |
| [`project`](#cmd-project) | Project files (*.mobilis.json) that keep all settings of a study and run it again: new (from a template), show, check (arguments of every step, nothing is run), run |
| [`strain-scan`](#cmd-strain-scan) | Cell scaling (strain) scan: EHT transfer integrals → mobility |
| [`db`](#cmd-db) | Coupling-surface database: store the DFT dimers and transport results of a crystal (add), list the records (list), merge all dimers into one table (export) |
| [`photocond`](#cmd-photocond) | Photoconductivity under illumination: exciton generation, Onsager–Braun free-carrier yield, Langevin/trap recombination, steady Δσ or pulse decay |
| [`exciton`](#cmd-exciton) | Singlet-exciton transport: transition charges (INDO/S–CIS or Gaussian), TrESP couplings, Davydov splitting, Marcus rates, diffusion tensor and length, KMC, thermal fluctuations of the couplings from rigid-body MD |
| [`network-audit`](#cmd-network-audit) | Periodic layer audit of CIF files, CEDS history or exported graphs |
| [`periodic-tlt`](#cmd-periodic-tlt) | Periodic network dimension and matched 3D vs layer TLT |
| [`size-scan`](#cmd-size-scan) | Full 3D TLT finite-size and extrapolation diagnostics |
| [`sampling-audit`](#cmd-sampling-audit) | Audit molecule selection against matched MD frames |
| [`sampling-read`](#cmd-sampling-read) | Estimate a width from a sealed probability sample |
| [`ref-pairs`](#cmd-ref-pairs) | Match an exported neighbour-pair SQLite table to the Mobilis pair table |
| [`transport-compare`](#cmd-transport-compare) | Join two normalized CSV files on explicit keys |
| [`embedding-scan`](#cmd-embedding-scan) | 3D permanent Ewald field with a finite self-consistent Thole region |
| [`dipro-audit`](#cmd-dipro-audit) | Deduplicate and check existing G405-v1 reports |
| [`film-dft-read`](#cmd-film-dft-read) | Collect all projected Gaussian dimers from a sealed full export |
| [`film-tail`](#cmd-film-tail) | Spatial disorder and tail transport controls on one orthorhombic bulk graph |
| [`film-time`](#cmd-film-time) | Dynamic disorder and low-energy site persistence in a molecular trajectory |
| [`exp-db`](#cmd-exp-db) | Import long-form TOF/SCLC observations into a new SQLite snapshot |
| [`exp-freeze`](#cmd-exp-freeze) | Freeze a scaffold-separated mobility prediction plan before evaluation |
| [`exp-validate`](#cmd-exp-validate) | Compare frozen predictions with matched experimental observations |
| [`film-ip-export`](#cmd-film-ip-export) | Sample an MD trajectory and prepare four vertical-IP jobs per conformer |
| [`film-ip`](#cmd-film-ip) | Read matched gas and embedded IP. Pass --g16 to execute missing input jobs. |
| [`film-design`](#cmd-film-design) | Factorial hole transport, IP statistics and morphology size checks |
| [`diagnose`](#cmd-diagnose) | Transport regime from a CIF: 2\|J\|/λ, phonon σ_J/\|J\|, interlayer coupling, π frontier orbitals -> recommended model and command (a few seconds) |
| [`tlt`](#cmd-tlt) | CIF → EHT transfer integrals → transient-localization (TLT) mobility and effective mass |
| [`vibronic`](#cmd-vibronic) | Vibronically resolved phosphorescence spectrum and energy-gap law from FCHT Huang-Rhys factors |
| [`kmc-validate`](#cmd-kmc-validate) | KMC self-check: comparison with exact solutions case by case (optionally writes a CSV and a comparison figure) |
| [`scan`](#cmd-scan) | Batch scan workflow: project / level / grid / validation set / symmetry check / results / report / archive |
| [`ceds`](#cmd-ceds) | CEDS dynamic disorder and mobility vs temperature (crystal local-potential MC + coupling surfaces + TLT) |
| [`polar`](#cmd-polar) | Polarizable site energies (atomic charges + Thole induced dipoles): P±, solid-state IE/EA, site-energy differences and σ_E |
| [`morph`](#cmd-morph) | Amorphous / MD morphology: GROMACS morphology → molecule mapping → neighbours → transfer integrals → site energies → KMC |
| [`zindo`](#cmd-zindo) | ZINDO/MOO transfer integrals (orbital projection): single dimer, test set against Gaussian |
| [`cif2gro`](#cmd-cif2gro) | Write a crystal supercell as a GROMACS .gro file (starting structure / morphology workflow test) |
| [`fret`](#cmd-fret) | Förster transfer: spectral overlap J and Förster radius R0 from the donor emission and the acceptor absorption (measured, or computed with spectrum / TD) |
| [`hyperfluor`](#cmd-hyperfluor) | Hyperfluorescence film host : sensitizer : terminal emitter: FRET and Dexter transfer, PLQY, colour purity and transient vs emitter concentration |
| [`chiral`](#cmd-chiral) | ECD and CPL: rotatory strengths, dissymmetry factors g_abs / g_lum, electronic and vibronic (TVCF, Duschinsky, Herzberg–Teller) spectra from Gaussian TD outputs |
| [`rraman`](#cmd-rraman) | Resonance Raman spectra and excitation profiles (time-dependent, displaced oscillators of the S0 modes, T = 0) |
| [`tpa`](#cmd-tpa) | Two-photon absorption: δ and σ (GM) by sum over states from transition dipoles between all states, two-state model, spectrum |
| [`color`](#cmd-color) | CIE 1931 / 1976 colour coordinates, dominant wavelength, purity and luminous efficacy of an emission spectrum; with --stack the angle-resolved colour shift of the OLED |
| [`bde-gen`](#cmd-bde-gen) | Bond dissociation energies: Gaussian inputs of the radical (and ion) fragments of every acyclic single bond, equivalent bonds grouped |
| [`bde-read`](#cmd-bde-read) | Bond dissociation energies in S0, S1, T1, cation and anion from the fragment jobs and the parent outputs; margins against TTA and triplet–polaron annihilation |
| [`refractive`](#cmd-refractive) | Refractive indices n_o (in-plane) and n_e (film normal) of an amorphous film from the polarizability, density and orientation (Lorentz–Lorenz / Vuks, or per-molecule Thole with the tensor Clausius–Mossotti relation) |
| [`evap`](#cmd-evap) | Vacuum evaporation: cohesive energy and sublimation enthalpy from MD, sublimation temperature vs vapour pressure, homolysis temperature of the weakest bond |
| [`device-diagram`](#cmd-device-diagram) | OLED energy-level diagram; injection steps, traps on the emitter and triplet confinement |
| [`phosphor`](#cmd-phosphor) | Phosphorescence from the three T1 sublevels: zero-field splitting, radiative rates, τ(T) and PLQY(T); fit to measured lifetimes |
| [`theta-calib`](#cmd-theta-calib) | Calibrate computed horizontal dipole ratios Θ (vapour-deposition MD, which is biased towards face-on) on emitters of the same series with measured Θ: S = 1 − 3Θ/2, S_exp = k·S_calc, leave-one-out errors, calibrated Θ for outcouple --theta-json |
| [`tg-fit`](#cmd-tg-fit) | Glass transition temperature from ρ(T) on cooling: two-line fit, R²–T hill-top method (Lin 2021) and hyperbola (Patrone 2016), with bootstrap errors |
| [`tg-calib`](#cmd-tg-calib) | Calibrate computed Tg on measured ones (linear fit, leave-one-out error) |
| [`order`](#cmd-order) | Order parameters of the molecular axes in a film (long axis, plane normal S_z, depth profile), as in Scherer 2024 |
| [`order-model`](#cmd-order-model) | Fit the rate model of molecular orientation during deposition, S(T) = [S_f + η S_u]/(1 + η), and predict S for other temperatures and deposition rates |
| [`multipole`](#cmd-multipole) | Dipole and quadrupole moments in the molecular frame (Θ along the long axis and the π-plane normal, Qπ) from Gaussian outputs |
| [`film-dipoles`](#cmd-film-dipoles) | Distribution of molecular dipoles in an MD film (conformational spread), from the MD coordinates and the charges of the molecule |
| [`ct-number`](#cmd-ct-number) | Charge-transfer number of excited states between fragments (Löwdin Ω analysis of the transition density), ΔE_ST and the near-triplet rule of Lin 2021 |
| [`fmo-ratio`](#cmd-fmo-ratio) | Frontier-orbital ratios R_A, R_D of donor and acceptor fragments (CT versus local excitation) |
| [`screen`](#cmd-screen) | Rule-based screening and ranking of molecules (IE/EA window, ΔE_ST, near-triplet rule, dipole, Qπ, EL estimate) |
| [`bench-ref`](#cmd-bench-ref) | Literature reference data of amorphous OLED materials (Mondal 2021, Scherer 2024, Lin 2021) and the comparison of your results with them |
| [`torsion-gen`](#cmd-torsion-gen) | Gaussian relaxed scan input of a dihedral (for torsion-fit) |
| [`torsion-fit`](#cmd-torsion-fit) | Fit a torsion profile (relaxed scan, optionally minus the force field without this torsion) to Fourier / RB terms: itp lines, barrier, conformer populations |
| [`ff-charges`](#cmd-ff-charges) | Force-field charges from a QM calculation written into an itp: graph matching, symmetry averaging, scaling, integer total, dipole check |
| [`ff-build`](#cmd-ff-build) | Force field of one molecule from its optimized structure, no external topology program: bonds and angles from the geometry, external program-type atom types, torsions by bond class, fast charges or ESP charges; writes itp + gro for bulk-setup / film-setup / md-setup |
| [`cg-map`](#cmd-cg-map) | Coarse-grained mapping of a molecule (rings and groups of heavy atoms → beads) and of all-atom MD frames onto CG frames |
| [`cg-bonded`](#cmd-cg-bonded) | Bonded CG parameters by Boltzmann inversion of the mapped all-atom distributions: CG itp, tables, figure |
| [`cg-ibi`](#cmd-cg-ibi) | Non-bonded CG potentials by iterative Boltzmann inversion of the bead RDFs (with an optional pressure correction): GROMACS tables per bead-type pair |
| [`cg-speedup`](#cmd-cg-speedup) | Time-scale factor of a CG model: centre-of-mass diffusion of the CG run against the mapped all-atom run at the same temperature |
| [`cg-backmap`](#cmd-cg-backmap) | CG film → all-atom film: best-fitting all-atom conformer per molecule superposed on the beads; topology, energy minimisation and relaxation inputs |
| [`gsp`](#cmd-gsp) | Spontaneous orientation polarization and surface potential (mV/nm) of a deposited film from the MD charges |
| [`tsl`](#cmd-tsl) | Thermally stimulated luminescence glow curve from a computed DOS (site energies or σ), compared with a measured curve |
| [`cg-lj`](#cmd-cg-lj) | 12-6 pair parameters of a CG model fitted to the all-atom bead RDFs and density by short NPT runs (GROMACS); the analytic alternative to the IBI tables for current GROMACS |
| [`state-track`](#cmd-state-track) | Follow excited states along an optimization, scan or frames by the overlap of their excitation vectors: root flips, continuous state labels, selection of the state of interest and a restart input on the right state |
| [`diabat`](#cmd-diabat) | Diabatic states and couplings between local and charge-transfer excitations (generalized Mulliken–Hush and fragment charge difference) from one TD output and its fchk |
| [`film-network`](#cmd-film-network) | Mobility of large networks with the disorder statistics of a computed film: the film network is tiled, site energies are redrawn as a correlated random field and couplings by hop length; μ versus box size and its limit μ∞ |
| [`film-units`](#cmd-film-units) | Hopping units inside molecules: split molecules of weakly coupled units (e.g. two triarylamine halves) into units with unit energies, intramolecular and intermolecular unit couplings; sites and pairs CSV for film-kmc |
| [`film-kmc-mc`](#cmd-film-kmc-mc) | Many carriers at once on the computed film: explicit carriers with site exclusion and Coulomb repulsion, μ versus carrier density compared with the mean-field result and the single carrier |
| [`adp-disorder`](#cmd-adp-disorder) | Dynamic disorder of the transfer integrals from the measured atomic displacement parameters of the CIF: rigid-body TLS fit, sampling at the target temperature, EHT couplings; bounds of σ_J and its shares by motion |
| [`tlt-map`](#cmd-tlt-map) | Band anisotropy map of the transport layer: J̄, Θ, φ, loop sign (frustrated or not), transient-localization gain of the isotropic ideal and literature values |
| [`fet-check`](#cmd-fet-check) | Reliability of a measured transistor mobility before comparing it with calculations: μ(V_G), reliability factor r and μ_eff, threshold, kink warning; contact resistance and intrinsic mobility from several channel lengths |
| [`mu-t`](#cmd-mu-t) | Temperature dependence of calculated and measured mobilities: power-law exponent n (μ ∝ T^−n), activation energy, band-like or activated, comparison |
| [`case`](#cmd-case) | Built-in example cases with real molecules: copy the input files, run the built-in steps, compare the results with measured values |
| [`exp-compare`](#cmd-exp-compare) | Measured optical data against the predictions: PL / absorption / PLE / phosphorescence spectra (peak, FWHM, onset, Stokes shift, shape overlap), decay curves (one or two exponentials, rates with the PLQY) and ellipsometry n, k; text exports of the instruments are read directly |
| [`film-uq`](#cmd-film-uq) | Zero-field mobility uncertainty and evidence grade |
| [`film-ensemble`](#cmd-film-ensemble) | Independent morphology convergence |
| [`film-outer`](#cmd-film-outer) | Outer reorganization energy from equilibrium contacts |
| [`solvato`](#cmd-solvato) | Solvatochromism and host polarity: absorption and emission peaks, Stokes shift and ΔE_ST in solvents or rigid hosts from the ground- and excited-state dipoles (reaction field in a spherical cavity); fit of a measured solvent series (Lippert–Mataga) |
| [`pl-aniso`](#cmd-pl-aniso) | Fluorescence anisotropy: r₀ from the angle between the absorbing and emitting transition dipoles, Perrin depolarization in solvents and energy-migration depolarization in doped films against the concentration; comparison with measured r |
| [`cif-substitute`](#cmd-cif-substitute) | Isostructural substitution: replace side groups of a measured crystal by new groups (alkyl, branched alkyl, phenyl, cyclohexyl, phenylalkyl … or an xyz fragment), conformer search and relaxation of the groups, the molecule and the cell with a van der Waals force field, baseline correction from the parent; structures of not-yet-made molecules of a series for transfer integrals and mobility |
| [`ml-calib`](#cmd-ml-calib) | Calibrate computed mobilities against measured ones (Δ-learning on log μ: offset, linear, ridge on descriptors, Gaussian process), judged by leave-one-out cross-validation, with jackknife+ prediction intervals for new materials; regime-weighted consensus of TLT and hopping results as the physics baseline |
| [`crystal-bench`](#cmd-crystal-bench) | Molecular-crystal mobility benchmark: a folder of CIF files → built-in EHT couplings, dynamic disorder from the measured displacement parameters, transient-localization and hopping mobilities → table against the built-in measured values → ml-calib |
| [`dep-scan`](#cmd-dep-scan) | Substrate-temperature scan of vapour-deposited films in one directory: coarse-grained deposition at the same T/Tg for several T_sub and seeds → back-mapping → S_z, Δn, Θ, surface potential (mean ± standard deviation) → rate model and one report figure |
| [`orca-read`](#cmd-orca-read) | Check ORCA files: excited states (TDA, double hybrid with the (D) correction), ground-state energy, spin–orbit couplings, and .hess files for spectrum / tadf |
| [`orca-soc`](#cmd-orca-soc) | ORCA DOSOC output → SOC table for tadf --soc-file (root-sum-square of the components, components kept) |
| [`dh-energies`](#cmd-dh-energies) | Adiabatic S1, T1, T2, T3 energies from single points at the S0, S1 and T1 geometries (double hybrid TDA with (D), or any excited-state method) → energies.json |
| [`state-match`](#cmd-state-match) | Match excited states between two calculations (other geometry, program or method) by wavefunction overlaps with signs: CIS-type determinant overlap, transition-density overlap or NTO overlap |
| [`calib`](#cmd-calib) | Calibration centre: map of every predicted property against measurement (commands, built-in measured values, error targets, missing data) and, for a project folder, the calibration status found in the outputs of crystal-bench, ml-calib, theta-calib, tg-calib, bench-ref, bench-run, risc-rank and exp-compare |
| [`tadf-snap`](#cmd-tadf-snap) | Excited states of the emitters on MD snapshots of a host–guest film: embedded TDA + SOC jobs (point charges of the environment) per molecule and frame, then the table of S1, T1, T2, SOC for tadf-ens |
| [`tadf-ens`](#cmd-tadf-ens) | Rates of an emitter in a disordered film: k_RISC averaged over the distribution of ΔE_ST and SOC (not the rate at the mean gap), ensemble transient PL, stretched exponential of the delayed fluorescence, comparison with measured TRPL |
| [`photo-bench`](#cmd-photo-bench) | Measured photophysics of MR-TADF and inverted-gap emitters (peak, FWHM, k_r, k_RISC, delayed lifetime with article, host, temperature and grade); computed vs measured, and k_RISC calibration with intervals for new emitters |
| [`dh-decomp`](#cmd-dh-decomp) | Double-hybrid (D) correction split into v(ext), v(int), v(3) and u for singlets and triplets, with the singlet − triplet difference: where an inverted gap comes from |
| [`dh-check`](#cmd-dh-check) | Check double-hybrid excited-state inputs before submission: functional names, electrons and multiplicity, size of the (ia\|jb) file against the free disk, time estimate, doubled extensions, lock and scratch files of earlier runs |
| [`triplet-minima`](#cmd-triplet-minima) | Compare two triplet minima (UKS optimization of T1 and TD optimization of a triplet root): RMSD, character at every step, and the lower one from single points of one method |
| [`spin-frag`](#cmd-spin-frag) | Share of the unpaired electron of an anion or cation on the core and on each substituent (Löwdin and Mulliken spin populations): is the ion localized on one side? |
| [`carrier-fig`](#cmd-carrier-fig) | Four-panel figure of the carrier properties of a series: reorganization energies, IP and EA, one-sidedness of the ions, polarizability |
| [`cif-audit`](#cmd-cif-audit) | Crystal structure check before a mobility calculation: disorder variants as a dimer ensemble (⟨J⟩, √⟨J²⟩, static spread), frontier orbitals (lone-pair σ HOMO/LUMO, near-degenerate π orbitals, element weights), effective number of coupled neighbours D_eff, advice; optional Gaussian jobs of the strongest dimers for eht-scale-fit |
| [`eht-scale-fit`](#cmd-eht-scale-fit) | Fit the adaptive EHT scale ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å) to DFT dimer couplings (element weights ρ_E of the frontier π orbital, shortest contact d_min), leave-one-crystal-out error against one constant factor |
| [`gui`](#cmd-gui) | Start the graphical interface |

<a id="cmd-validate-uq"></a>

### `validate-uq`

Benchmark validation and uncertainty quantification

Usage: `mobility_tool validate-uq [-h] [--table TABLE] [--config CONFIG] [--omega-eff OMEGA_EFF] [--j-cv J_CV] [--lam-cv LAM_CV] [--temp-cv TEMP_CV] [--samples SAMPLES] [--seed SEED] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--table` |  |  | CSV of measured and predicted mobilities |
| `--config` |  |  | Mobility JSON for input propagation |
| `--omega-eff` |  |  | Effective frequency for additional Marcus-LZ calculation (cm⁻¹) |
| `--j-cv` |  |  | Relative SD of coupling (default 0.1) |
| `--lam-cv` |  |  | Relative SD of reorganization energy (default 0.1) |
| `--temp-cv` |  |  | Relative SD of temperature (default 0) |
| `--samples` | 2000 |  | Draws per bootstrap or propagation |
| `--seed` | 11 |  | Validation random seed |
| `--out` | validation |  | Output prefix for validation |

<a id="cmd-qc"></a>

### `qc`

Scientific quality checks and run records

Usage: `mobility_tool qc [-h] [--strict] [--qc-out QC_OUT] input`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `input` (required) |  |  | Mobility configuration or result JSON file |
| `--strict` |  |  | Exit with a nonzero status for review findings too |
| `--qc-out` |  |  | QC output prefix (.qc.json and .qc.html) |

<a id="cmd-reorg-gen"></a>

### `reorg-gen`

Generate Gaussian inputs for four-point reorganization energies

Usage: `mobility_tool reorg-gen [-h] [-o OUTDIR] [--name NAME] [--carrier {hole,electron,both}] [--charge CHARGE] [--mult MULT] [--ion-mult ION_MULT] [--no-freq] [--sp-method SP_METHOD] [--sp-basis SP_BASIS] [--solvent SOLVENT] [--ecp-basis ECP_BASIS] [--method METHOD] [--basis BASIS] [--nproc NPROC] [--mem MEM] [--extra EXTRA] [--program PROGRAM] geom`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `geom` (required) |  |  | Structure file (xyz / gjf / log / pdb) |
| `-o`, `--outdir` | reorg |  | Output folder |
| `--name` |  |  | Job name (prefix of the generated files) |
| `--carrier` | both | hole, electron, both | Charge carrier |
| `--charge` |  |  | Molecular charge (default 0) |
| `--mult` | 1 |  | Spin multiplicity of the neutral molecule (default 1) |
| `--ion-mult` |  |  | Multiplicity of the ions (default 2) |
| `--no-freq` |  |  | No frequency calculation in the optimizations |
| `--sp-method` |  |  | Functional for the single points (default: same as the optimization) |
| `--sp-basis` |  |  | Basis set for the single points, e.g. 6-311G(2d,2p) |
| `--solvent` |  |  | PCM solvent, e.g. dichloromethane |
| `--ecp-basis` | SDD |  | ECP basis for heavy atoms (automatic GenECP for Pople basis + Ir etc.) |
| `--method` | B3LYP |  | Functional/method (default B3LYP) |
| `--basis` | 6-31G(d) |  | Basis set (default 6-31G(d)) |
| `--nproc` | 8 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 8GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--extra` |  |  | Extra keywords, e.g. "em=gd3bj" |
| `--program` | g16 |  | Gaussian command in the run scripts (g16/g09) |

<a id="cmd-reorg-analyze"></a>

### `reorg-analyze`

Read Gaussian outputs and compute the reorganization energy

Usage: `mobility_tool reorg-analyze [-h] [--json JSON] [--qc-out QC_OUT] dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | Folder written by reorg-gen (with the log files) |
| `--json` |  |  | Save the results as json |
| `--qc-out` |  |  | QC output prefix (.qc.json and .qc.html) |

<a id="cmd-ti-gen"></a>

### `ti-gen`

Generate Gaussian inputs for transfer integrals (A, B, AB)

Usage: `mobility_tool ti-gen [-h] [--dimer DIMER] [--na NA] [--mono-a MONO_A] [--mono-b MONO_B] [-o OUTDIR] [--name NAME] [--charge CHARGE] [--mult MULT] [--method METHOD] [--basis BASIS] [--nproc NPROC] [--mem MEM] [--extra EXTRA] [--program PROGRAM]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--dimer` |  |  | Dimer structure file; the first na atoms are monomer A |
| `--na` |  |  | Number of atoms of monomer A |
| `--mono-a` |  |  | Structure file of monomer A (use with --mono-b) |
| `--mono-b` |  |  | Structure file of monomer B |
| `-o`, `--outdir` | ti |  | Output folder |
| `--name` | dimer |  | Job name (prefix of the generated files) |
| `--charge` |  |  | Molecular charge (default 0) |
| `--mult` | 1 |  | Spin multiplicity of the neutral molecule (default 1) |
| `--method` | B3LYP |  | Functional/method (default B3LYP) |
| `--basis` | 6-31G(d) |  | Basis set (default 6-31G(d)) |
| `--nproc` | 8 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 8GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--extra` |  |  | Extra keywords, e.g. "em=gd3bj" |
| `--program` | g16 |  | Gaussian command in the run scripts (g16/g09) |

<a id="cmd-ti-calc"></a>

### `ti-calc`

Transfer integrals from fchk files

Usage: `mobility_tool ti-calc [-h] [--prefix PREFIX] [-a A] [-b B] [-ab AB] [--orbitals ORBITALS] [--json JSON]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--prefix` |  |  | e.g. ti/dimer → reads ti/dimer_A/B/AB.fchk |
| `-a` |  |  | fchk of monomer A |
| `-b` |  |  | fchk of monomer B |
| `-ab` |  |  | fchk of the dimer |
| `--orbitals` | HOMO,LUMO |  | e.g. HOMO-1,HOMO,LUMO,LUMO+1 |
| `--json` |  |  | Write the results to this json file |

<a id="cmd-mobility"></a>

### `mobility`

Mobility from Marcus theory

Usage: `mobility_tool mobility [-h] [--config CONFIG] [--lam LAM] [--path PATH] [--temp TEMP] [--dim DIM] [--dimers DIMERS] [--table TABLE] [--lam-e LAM_E] [--lam-h LAM_H] [--scale SCALE] [--model {tensor,wen}] [--plane PLANE] [--plot PLOT] [--label LABEL] [--program {gaussian,adf}] [--carrier {hole,electron}] [--cif CIF] [--rate {marcus,marcus-lz}] [--omega-eff OMEGA_EFF] [--modes MODES [MODES ...]] [--json JSON] [--qc-out QC_OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--config` |  |  | json configuration file (see examples/mobility_config.json) |
| `--lam` |  |  | Reorganization energy / eV |
| `--path` |  |  | Hopping pathway 'r(Å),J(meV)[,count]', repeatable |
| `--temp` |  |  | temperature / K (default 298.15; 300 with --table) |
| `--dim` |  |  | Dimensionality n in D = Σ k r² / 2n (default 3) |
| `--dimers` |  |  | Folder exported by the crystal subcommand (reads J of each group) |
| `--table` |  |  | angle-resolved mobility from a CSV table: columns name, d, theta, Ve, Vh → 2D; name, x, y, z, Ve, Vh, count → 3D (replaces mobility2d / mobility3d) |
| `--lam-e` |  |  | --table: electron reorganization energy / eV |
| `--lam-h` |  |  | --table: hole reorganization energy / eV |
| `--scale` | 1.0 |  | Divisor converting V of the table to eV (1000 for meV) |
| `--model` |  | tensor, wen | --table: tensor (random-walk tensor, default) or wen (published formula, for comparison) |
| `--plane` | xy |  | Transport plane of the cross-section (xy / xz / yz) |
| `--plot` |  |  | --table: figure file (2D polar plot or 3D surface with an .html of the same name) |
| `--label` |  |  | Label of the curve in the plot |
| `--program` | gaussian | gaussian, adf | Program of the dimer results read with --dimers |
| `--carrier` | hole | hole, electron | Charge carrier |
| `--cif` |  |  | --dimers: take the crystal point group from this CIF to symmetrize the tensor (when an old dimers.json has no point group) |
| `--rate` |  | marcus, marcus-lz | hopping rate: marcus (non-adiabatic) or marcus-lz (Landau–Zener transmission with the adiabatic barrier; non-adiabatic to adiabatic) |
| `--omega-eff` |  |  | --rate marcus-lz: effective frequency of the reaction coordinate / cm⁻¹ |
| `--modes` |  |  | --rate marcus-lz: reorg-decomp mode files; ω_eff = λ-weighted rms frequency |
| `--json` |  |  | Write the results to this json file |
| `--qc-out` |  |  | QC output prefix (.qc.json and .qc.html) |

<a id="cmd-reorg-decomp"></a>

### `reorg-decomp`

Reorganization-energy decomposition: normal modes (Huang-Rhys) / internal coordinates / atoms

Usage: `mobility_tool reorg-decomp [-h] [--bond-scale BOND_SCALE] [--top TOP] [--csv CSV] neutral ion`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `neutral` (required) |  |  | fchk of the frequency calculation of the neutral molecule |
| `ion` (required) |  |  | fchk of the frequency calculation of the ion |
| `--bond-scale` | 1.2 |  | Bond detection scale factor for the internal coordinates |
| `--top` | 10 |  | Number of largest contributions to list |
| `--csv` |  |  | Folder for the exported CSV files |

<a id="cmd-adf-gen"></a>

### `adf-gen`

Generate ADF fragment-orbital inputs for transfer integrals

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--dimer` |  |  | Dimer structure file (the first --na atoms are monomer A) |
| `--na` |  |  | Number of atoms of monomer A in the dimer file |
| `--mono-a` |  |  | Structure file of monomer A |
| `--mono-b` |  |  | Structure file of monomer B |
| `-o`, `--outdir` | adf_ti |  | Output folder |
| `--name` | dimer |  | Job name (prefix of the generated files) |
| `--functional` | PW91 |  | ADF functional |
| `--basis` | TZP |  | Basis set |
| `--quality` | Good |  | ADF numerical quality |

<a id="cmd-adf-read"></a>

### `adf-read`

Read ADF transfer integrals (adf.rkf / TAPE21 / dmpkf text)

Usage: `mobility_tool adf-read [-h] file`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `file` (required) |  |  | ADF output: adf.rkf, TAPE21 or a dmpkf text dump |

<a id="cmd-crystal"></a>

### `crystal`

Find neighbour dimers in a CIF and write the inputs

Usage: `mobility_tool crystal [-h] [--ref REF] [--cutoff CUTOFF] [--centroid] [-o OUTDIR] [--program {gaussian,adf}] [--method METHOD] [--basis BASIS] [--nproc NPROC] [--mem MEM] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | Crystal structure (CIF) |
| `--ref` | 1 |  | Index of the reference molecule (from 1) |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--centroid` |  |  | Use the centroid-distance criterion (default: shortest atom-atom distance) |
| `-o`, `--outdir` |  |  | Output folder |
| `--program` | gaussian | gaussian, adf | Write Gaussian or ADF inputs |
| `--method` | B3LYP |  | Gaussian method or ADF functional |
| `--basis` | 6-31G(d) |  | Basis set |
| `--nproc` | 8 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 8GB |  | Memory per Gaussian job (%mem), e.g. 16GB |

<a id="cmd-ipea"></a>

### `ipea`

Compute IP/EA/HEP/EEP/reorganization energies

Usage: `mobility_tool ipea [-h] [--dir DIR] [--energies E E E E E E E] [--orbitals ORBITALS] [--compare [LABEL=DIR ...]] [--eom-ip EOM_IP] [--eom-ea EOM_EA] [--eom-ea-sign {attach,affinity}] [--ref REF] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--dir` |  |  | Finished folder written by reorg-gen |
| `--energies` |  |  | Give the 7 energies manually (Hartree): E0(N) E+(C) E-(A) E+(N) E-(N) E0(C) E0(A) |
| `--orbitals` |  |  | fchk or log to read HOMO/LUMO from |
| `--compare` |  |  | compare several levels: finished reorg-gen folders, e.g. B3LYP=ip_b3lyp wB97XD=ip_wb97xd |
| `--eom-ip` |  |  | ORCA IP-EOM-CCSD output (lowest root = vertical IP) |
| `--eom-ea` |  |  | ORCA EA-EOM-CCSD output |
| `--eom-ea-sign` | attach | attach, affinity | attach: the EA-EOM root is E(N+1) − E(N), EA = −root; affinity: the root is the EA itself |
| `--ref` |  |  | reference values for the deviations, e.g. IP=7.10,EA=0.45 (experiment or EOM) |
| `--out` |  |  | CSV of the comparison table |

<a id="cmd-orbitals"></a>

### `orbitals`

Read HOMO/LUMO from fchk/log

Usage: `mobility_tool orbitals [-h] file`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `file` (required) |  |  | Gaussian fchk or log |

<a id="cmd-hirshfeld"></a>

### `hirshfeld`

Hirshfeld surface of the molecule in its crystal from free-atom densities: d_norm map (red = contacts shorter than the vdW sum), 2D fingerprint plots, contact percentages (C···H, H···H, C···C π–π ...), area, volume

Usage: `mobility_tool hirshfeld [-h] [--radius RADIUS] [--spacing SPACING] [--color {dnorm,rho}] [--fp-cmap FP_CMAP] [--no-neighbours] [--dpi DPI] [--panel PANEL] [--out OUT] cif [cif ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | crystal structures (CIF); several give a multi-row figure as well |
| `--radius` | 6.0 |  | environment: molecules with an atom within this distance of the central molecule / Å |
| `--spacing` | 0.2 |  | grid spacing / Å |
| `--color` | dnorm | dnorm, rho | surface colouring: d_norm or promolecular density |
| `--fp-cmap` | viridis |  | colour map of the fingerprint plots (viridis, rainbow, turbo, jet ...) |
| `--no-neighbours` |  |  | surface without the surrounding molecules |
| `--dpi` | 600 |  | resolution |
| `--panel` |  |  | file of the multi-molecule figure (default: hirshfeld_panel.png) |
| `--out` |  |  | prefix of the output files (default: <cif>_hirshfeld) |

<a id="cmd-embed-gen"></a>

### `embed-gen`

Excitation energies in the crystal field: the central molecule with the environment as CHELPG point charges (Gaussian `charge`), against the gas phase at the same geometry; three steps, run again with --out after each Gaussian job

Usage: `mobility_tool embed-gen [-h] [--cif CIF] --out OUT [--radius RADIUS] [--charges CHARGES] [--level-opt LEVEL_OPT] [--level LEVEL] [--nstates NSTATES] [--nproc NPROC] [--mem MEM] [--restart]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` |  |  | Crystal structure (first step) |
| `--out` (required) |  |  | folder for the inputs and outputs |
| `--radius` | 6.0 |  | environment: molecules with an atom within this distance of the central molecule / Å |
| `--charges` |  |  | per-atom charges of the monomer (external program .chg or one value per line, crystal atom order) instead of the CHELPG step |
| `--level-opt` | B3LYP/6-31G(d) em=GD3BJ |  | method for the H optimization and CHELPG |
| `--level` | B3LYP/6-31G(d) |  | method of the TD calculations |
| `--nstates` | 10 |  | singlets and triplets (td=50-50) |
| `--nproc` | 16 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 16GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--restart` |  |  | write the inputs of the current step again |

<a id="cmd-orbital-fig"></a>

### `orbital-fig`

Publication figure of frontier orbitals: smooth isosurfaces (refined grid, gradient normals), common view with the molecular plane facing the viewer, energy levels, HOMO/LUMO overlap and centroid distance; cubes, external program scripts

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `fchk` (required) |  |  | formatted checkpoint (S0, S1 or T1) |
| `--orbitals` | HOMO,LUMO |  | e.g. HOMO-1,HOMO,LUMO,LUMO+1 or orbital numbers |
| `--iso` |  |  | isovalue (default: encloses --iso-frac of \|ψ\|²) |
| `--iso-frac` | 0.8 |  | fraction of \|ψ\|² inside the isosurface |
| `--spacing` | 0.2 |  | grid spacing / Å before the 2× cubic refinement |
| `--style` | stick | stick, ballstick, wireframe | molecule style |
| `--no-levels` |  |  | without the energy-level panel |
| `--cubes` |  |  | also write the cubes and external program scripts |
| `--dpi` | 300 |  | resolution |
| `--out` |  |  | PNG / PDF / SVG (default: <fchk>_orbitals.png) |
| `--studio` |  |  | Matched red/blue HOMO and LUMO plates, PNG only, fixed 600 dpi. Uses iso, spacing, width, transparent and spin. |
| `--width` | 2200 |  | Studio panel width in pixels |
| `--transparent` |  |  | Studio transparent background |
| `--spin` | alpha | alpha, beta | Studio spin channel |

<a id="cmd-hole-electron"></a>

### `hole-electron`

Hole–electron analysis of an excited state from a Gaussian TD output and its fchk: Sr, D, H, t, Δσ (LE / short-range CT / CT) and a figure

Usage: `mobility_tool hole-electron [-h] [--state STATE] [--spacing SPACING] [--out OUT] [--cubes] fchk log`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `fchk` (required) |  |  | fchk of the job (same geometry and orbitals as the TD output) |
| `log` (required) |  |  | Gaussian TD output |
| `--state` | 1 |  | excited state |
| `--spacing` | 0.25 |  | grid spacing / Å |
| `--out` |  |  | PNG of the hole (blue) and electron (green) densities |
| `--cubes` |  |  | also write hole / electron cubes |

<a id="cmd-geom-diff"></a>

### `geom-diff`

Geometry change between states (S0/S1/T1, cation/anion): RMSD after the fit, per-atom displacement, largest bond-length changes; figure

Usage: `mobility_tool geom-diff [-h] [--all-atoms-fit] [--top TOP] [--out OUT] ref others [others ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `ref` (required) |  |  | reference structure (fchk / log / xyz / gjf), e.g. S0 |
| `others` (required) |  |  | structures to compare, e.g. S1 T1 |
| `--all-atoms-fit` |  |  | fit on all atoms (default: heavy atoms) |
| `--top` | 8 |  | largest bond-length changes to list |
| `--out` |  |  | prefix of the PNG figures |

<a id="cmd-fcht-gen"></a>

### `fcht-gen`

Generate Gaussian FCHT inputs (Huang-Rhys / Duschinsky) in a reorganization folder

Usage: `mobility_tool fcht-gen [-h] [--nproc NPROC] [--mem MEM] [--clear-low-freq CLEAR_LOW_FREQ] dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | Folder with the calculations |
| `--nproc` | 8 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 8GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--clear-low-freq` |  |  | Value of RedDim=ClearLowFreq, e.g. 100 |

<a id="cmd-fcht-read"></a>

### `fcht-read`

Parse FCHT outputs: reorganization decomposition / Huang-Rhys factors / Duschinsky matrix

Usage: `mobility_tool fcht-read [-h] [--freq-block FREQ_BLOCK] [-o OUT] log`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `log` (required) |  |  | Gaussian output (log) |
| `--freq-block` |  |  | Frequency group paired with the Huang-Rhys factors (default 0) |
| `-o`, `--out` |  |  | Folder for csv / Origin data and figures |

<a id="cmd-mobility2d"></a>

### `mobility2d`

2D angle-resolved mobility: reads a CSV table (name,d,theta,Ve,Vh)

Usage: `mobility_tool mobility2d [-h] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--scale SCALE] [--plot PLOT] [--model {tensor,wen}] [--label LABEL] table`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `table` (required) |  |  | CSV table of the hopping pathways |
| `--lam-e` |  |  | Electron reorganization energy / eV |
| `--lam-h` |  |  | Hole reorganization energy / eV |
| `--temp` | 300 |  | Temperature / K |
| `--scale` | 1.0 |  | Divisor converting V of the table to eV (1000 for meV) |
| `--plot` |  |  | File name of the polar plot |
| `--model` | tensor | tensor, wen | tensor: corrected formula (projection of the random-walk tensor, default); wen: original formula of Wen et al. (contains the hopping probability P, systematically too low; for comparison with published values only) |
| `--label` |  |  | Label of the curve in the plot |

<a id="cmd-mobility3d"></a>

### `mobility3d`

3D anisotropic mobility: reads a CSV table (name,x,y,z,Ve,Vh,count)

Usage: `mobility_tool mobility3d [-h] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--scale SCALE] [--model {wen,tensor}] [--cif CIF] [--plane PLANE] [--plot PLOT] [--label LABEL] table`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `table` (required) |  |  | CSV table of the hopping pathways |
| `--lam-e` |  |  | Electron reorganization energy / eV |
| `--lam-h` |  |  | Hole reorganization energy / eV |
| `--temp` | 300 |  | Temperature / K |
| `--scale` | 1.0 |  | Divisor converting V of the table to eV (1000 for meV) |
| `--model` | tensor | wen, tensor | wen: 3D extension of the formula of Wen et al. (consistent with the 2D plot); tensor: random-walk mobility tensor |
| `--cif` |  |  | Crystal (draws the axes a, b, c and gives the crystallographic directions of the principal axes) |
| `--plane` | xy |  | Transport plane of the cross-section (xy / xz / yz) |
| `--plot` |  |  | File name of the 3D figure (an .html of the same name is also written) |
| `--label` |  |  | Label of the curve in the plot |

<a id="cmd-excited-gen"></a>

### `excited-gen`

Generate S0/S1/T1 optimization and TD single-point inputs

Usage: `mobility_tool excited-gen [-h] [-o OUTDIR] [--name NAME] [--method METHOD] [--basis BASIS] [--sp-basis SP_BASIS] [--solvent SOLVENT] [--nstates NSTATES] [--charge CHARGE] [--mult MULT] [--nproc NPROC] [--mem MEM] geom`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `geom` (required) |  |  | Structure file (xyz / gjf / log) |
| `-o`, `--outdir` | excited |  | Output folder |
| `--name` |  |  | Job name (prefix of the generated files) |
| `--method` | B3LYP |  | Method (functional) |
| `--basis` | 6-311G(d,p) |  | Basis set |
| `--sp-basis` | def2-TZVP |  | Basis set of the single points |
| `--solvent` |  |  | PCM solvent |
| `--nstates` | 10 |  | Number of excited states |
| `--charge` |  |  | Molecular charge (default 0) |
| `--mult` | 1 |  | Spin multiplicity of the neutral molecule (default 1) |
| `--nproc` | 8 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 8GB |  | Memory per Gaussian job (%mem), e.g. 16GB |

<a id="cmd-excited-read"></a>

### `excited-read`

Read absorption/fluorescence/phosphorescence, Stokes shift, RMSD

Usage: `mobility_tool excited-read [-h] dir name`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | Folder with the calculations |
| `name` (required) |  |  | Job name used by excited-gen |

<a id="cmd-rmsd"></a>

### `rmsd`

RMSD of two structures after superposition

Usage: `mobility_tool rmsd [-h] [--heavy] a b`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `a` (required) |  |  | First structure |
| `b` (required) |  |  | Second structure |
| `--heavy` |  |  | Use heavy atoms only |

<a id="cmd-orbcomp"></a>

### `orbcomp`

Orbital composition by fragments (SCPA/Mulliken)

Usage: `mobility_tool orbcomp [-h] [--frag FRAG] [--orbitals ORBITALS] [--method {scpa,mulliken}] fchk`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `fchk` (required) |  |  | Gaussian formatted checkpoint file |
| `--frag` |  |  | e.g. "Ir:1" or "L1:2-30", repeatable; automatic partition if not given |
| `--orbitals` | HOMO-1,HOMO,LUMO,LUMO+1 |  | Orbitals to analyse, e.g. HOMO,LUMO |
| `--method` | scpa | scpa, mulliken | Partition method: scpa or mulliken |

<a id="cmd-run"></a>

### `run`

Run the Gaussian jobs of a folder one after another on this computer, with formchk

Usage: `mobility_tool run [-h] [--gaussian GAUSSIAN] [--scratch SCRATCH] [--pattern PATTERN] dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | Folder with the calculations |
| `--gaussian` |  |  | Path of g16.exe or its folder |
| `--scratch` |  |  | Gaussian scratch folder |
| `--pattern` | *.gjf |  | Glob pattern of the input files (default *.gjf) |

<a id="cmd-eht-ti"></a>

### `eht-ti`

Transfer integrals with the built-in EHT (no external program)

Usage: `mobility_tool eht-ti [-h] [--dimer DIMER] [--na NA] [--mono-a MONO_A] [--mono-b MONO_B] [--orbitals ORBITALS] [--pi]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--dimer` |  |  | Dimer structure file (the first --na atoms are monomer A) |
| `--na` |  |  | Number of atoms of monomer A in the dimer file |
| `--mono-a` |  |  | Structure file of monomer A |
| `--mono-b` |  |  | Structure file of monomer B |
| `--orbitals` | HOMO,LUMO |  | Orbitals to analyse, e.g. HOMO,LUMO |
| `--pi` |  |  | Use the highest occupied / lowest unoccupied π orbital instead of HOMO/LUMO (for aza-aromatics and other molecules with lone-pair σ orbitals near the HOMO) |

<a id="cmd-compare-ti"></a>

### `compare-ti`

Compare transfer integrals from EHT / Gaussian / ADF

Usage: `mobility_tool compare-ti [-h] [--csv CSV] dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | Dimer folder containing dimers.json |
| `--csv` |  |  | write the comparison table as CSV (read by the benchmark / diagnostics page) |

<a id="cmd-bench-summary"></a>

### `bench-summary`

Benchmark / diagnostics summary: EHT vs DFT, σ_V posterior, KMC vs exact, transport regime (2×2 figure + error table)

Usage: `mobility_tool bench-summary [-h] [--files [FILES ...]] [--out OUT] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | project or results folder (diagnose JSON, compare-ti CSV, ceds al state files and kmc-validate CSV are found automatically) |
| `--files` |  |  | additional result files |
| `--out` |  |  | output prefix (default folder/mobilis_benchmark) |

<a id="cmd-kmc"></a>

### `kmc`

CIF → EHT transfer integrals → crystal-graph KMC

Usage: `mobility_tool kmc [-h] --lam LAM [--carrier {hole,electron}] [--rate {marcus,jortner,fgr,marcus-lz}] [--modes MODES [MODES ...]] [--omega-eff OMEGA_EFF] [--classical-below CLASSICAL_BELOW] [--lam-out LAM_OUT] [--hw HW] [--sigma SIGMA] [--supercell SUPERCELL] [--field FIELD] [--temp TEMP] [--cutoff CUTOFF] [--walkers WALKERS] [--steps STEPS] [--pi] [--eht-scale EHT_SCALE] [--seed SEED] [--json JSON] [--qc-out QC_OUT] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | Crystal structure (CIF) |
| `--lam` (required) |  |  | Internal reorganization energy / eV |
| `--carrier` | hole | hole, electron | Charge carrier |
| `--rate` | marcus | marcus, jortner, fgr, marcus-lz | Rate expression: marcus or jortner (Marcus–Levich–Jortner) |
| `--modes` |  |  | --rate fgr: mode files of reorg-decomp (<prefix>_neutral_modes.csv and <prefix>_ion_modes.csv) |
| `--omega-eff` |  |  | --rate marcus-lz: effective frequency of the reaction coordinate / cm⁻¹ |
| `--classical-below` |  |  | --rate fgr: treat modes below this frequency / cm⁻¹ classically (default 0: all quantum) |
| `--lam-out` |  |  | Outer-sphere reorganization energy / eV |
| `--hw` | 0.2 |  | Effective mode energy ħω of the MLJ rate / eV |
| `--sigma` |  |  | Gaussian energetic disorder σ / eV |
| `--supercell` | 4 |  | Supercell size (cells per axis) |
| `--field` | 0 0 0 |  | V/cm, e.g. '1e4 0 0' |
| `--temp` | 300 |  | Temperature / K |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--walkers` | 2000 |  | Number of KMC walkers |
| `--steps` | 3000 |  | KMC hops per walker |
| `--pi` |  |  | Use the highest occupied / lowest unoccupied π orbital instead of HOMO/LUMO (for aza-aromatics and other molecules with lone-pair σ orbitals near the HOMO) |
| `--eht-scale` | 1 |  | scale of the built-in EHT couplings: 1 (default, unscaled), bench (k_h = 2.27, k_e = 2.67 from the 19-crystal B3LYP calibration, as in diagnose), hc4 (2.87 / 2.14, the four-hydrocarbon factors before v2.14.1), one number or 'k_h,k_e' from your own DFT calibration, adaptive (element- and distance-aware factor per dimer) or a model JSON of eht-scale-fit |
| `--seed` | 1 |  | KMC random seed |
| `--json` |  |  | KMC result JSON file |
| `--qc-out` |  |  | QC output prefix (.qc.json and .qc.html) |

<a id="cmd-tunneling"></a>

### `tunneling`

Hopping with quantum nuclear tunneling over all intramolecular modes (Fermi golden rule): rate against Marcus and MLJ versus temperature, and with --cif the mobility tensor and KMC

Usage: `mobility_tool tunneling [-h] --modes MODES [MODES ...] [--temps TEMPS] [--lam-out LAM_OUT] [--classical-below CLASSICAL_BELOW] [--cif CIF] [--carrier {hole,electron}] [--cutoff CUTOFF] [--kmc] [--sigma SIGMA] [--pi] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--modes` (required) |  |  | mode files of reorg-decomp: <prefix>_neutral_modes.csv and <prefix>_ion_modes.csv |
| `--temps` | 100,150,200,250,300 |  | temperatures / K, e.g. 100,200,300 |
| `--lam-out` |  |  | classical (outer-sphere) reorganization energy / eV |
| `--classical-below` |  |  | treat modes below this frequency / cm⁻¹ classically (default 0: all quantum) |
| `--cif` |  |  | crystal: mobility tensor with EHT couplings (FGR and Marcus, same λ) |
| `--carrier` | hole | hole, electron | Charge carrier |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--kmc` |  |  | --cif: also run KMC with the FGR rates (checks the tensor) |
| `--sigma` |  |  | --kmc: Gaussian site-energy disorder / eV |
| `--pi` |  |  | use the highest occupied / lowest unoccupied π orbitals |
| `--out` |  |  | write the table to this csv file |

<a id="cmd-isotope"></a>

### `isotope`

Isotope effect on hopping with quantum nuclear tunneling: masses changed (D, 13C, 15N, ... or chosen atoms), Hessians re-diagonalized, k_FGR and mobility ratios versus temperature and the contribution of each mode

Usage: `mobility_tool isotope [-h] [--sub SUB [SUB ...]] [--temps TEMPS] [--lam-out LAM_OUT] [--classical-below CLASSICAL_BELOW] [--decompose-t DECOMPOSE_T] [--top TOP] [--no-match] [--cif CIF] [--carrier {hole,electron}] [--cutoff CUTOFF] [--pi] [--out OUT] [--json JSON] [--write-modes WRITE_MODES] neutral ion`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `neutral` (required) |  |  | frequency calculation of the neutral molecule (fchk, Gaussian log or ORCA hess) |
| `ion` (required) |  |  | frequency calculation of the ion (same atom order) |
| `--sub` | ['D'] |  | substitutions, e.g. D 13C D@alkyl D@aromatic D@N 13C@1,3,7-12 X@5=2.5 D@alkyl+13C (several are compared) |
| `--temps` | 100,150,200,250,300 |  | temperatures / K, e.g. 100,200,300 |
| `--lam-out` |  |  | classical (outer-sphere) reorganization energy / eV |
| `--classical-below` |  |  | treat modes below this frequency / cm⁻¹ classically (default 0: all quantum) |
| `--decompose-t` | 300.0 |  | temperature / K of the mode-by-mode contribution table (0: skip) |
| `--top` | 8 |  | rows of the mode contribution table |
| `--no-match` |  |  | do not reorder equivalent atoms of the ion |
| `--cif` |  |  | crystal: mobility tensor with EHT couplings (FGR and Marcus, same λ) |
| `--carrier` | hole | hole, electron | Charge carrier |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--pi` |  |  | use the highest occupied / lowest unoccupied π orbitals |
| `--out` |  |  | write the table to this csv file |
| `--json` |  |  | write all results (modes of every isotopologue) to this JSON file |
| `--write-modes` |  |  | folder for the mode files of the isotopologues (input of tunneling --modes) |

<a id="cmd-tvcf"></a>

### `tvcf`

Excited-state decay rates from thermal vibration correlation functions (harmonic, frequency changes and Duschinsky rotation): radiative rate and emission spectrum (FC and Herzberg–Teller), internal conversion (non-adiabatic coupling) and intersystem crossing (spin–orbit coupling)

Usage: `mobility_tool tvcf [-h] [--initial INITIAL] [--final FINAL] [--modes MODES] [--de DE] [--temps TEMPS] [--mu MU] [--mu-debye] [--fosc FOSC] [--e-vert E_VERT] [--ht-dipole HT_DIPOLE] [--nac NAC] [--nac-modes NAC_MODES] [--soc SOC] [--ht-soc HT_SOC] [--triplet-initial] [--n-refr N_REFR] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--initial` |  |  | freq fchk of the initial state (e.g. S1 or T1) |
| `--final` |  |  | freq fchk of the final state (e.g. S0, or T1 for ISC) |
| `--modes` |  |  | instead of fchk files: table of frequencies and Huang–Rhys factors (displaced oscillators, same frequencies in both states) |
| `--de` |  |  | adiabatic energy gap E_initial − E_final / eV (default: from the fchk total energies) |
| `--temps` | 300 |  | temperatures / K, e.g. 77,300 |
| `--mu` |  |  | transition dipole (a.u., e·a0): \|μ\| or μx,μy,μz → radiative rate |
| `--mu-debye` |  |  | --mu (and --mu-s1 / --mu-t1) are in debye |
| `--fosc` |  |  | oscillator strength instead of --mu (with --e-vert) |
| `--e-vert` |  |  | vertical energy / eV belonging to --fosc (default: --de) |
| `--ht-dipole` |  |  | Herzberg–Teller: table 'mode, dμx, dμy, dμz' (a.u. per √amu·a0, initial-state normal modes in increasing frequency) |
| `--nac` |  |  | non-adiabatic coupling ⟨Φ_f\|∂Φ_i/∂R⟩ at the initial geometry, one row per atom (bohr⁻¹; ORCA output or any table) → internal conversion |
| `--nac-modes` |  |  | non-adiabatic coupling per initial-state mode, table 'mode, value' (a.u. per √amu·a0) |
| `--soc` |  |  | spin–orbit coupling / cm⁻¹ (root of the sum of \|⟨S\|H_SO\|T_m⟩\|² over the triplet sublevels) → intersystem crossing |
| `--ht-soc` |  |  | spin-vibronic (HT) part of the SOC: table 'mode, dSOC' (cm⁻¹ per √amu·a0) |
| `--triplet-initial` |  |  | the initial state is the triplet (T → S): average over its three sublevels (factor 1/3) |
| `--n-refr` | 1.0 |  | refractive index of the medium (k_r ∝ n²) |
| `--floor-cm` |  |  | raise frequencies below this value / cm⁻¹ to it |
| `--damping-fs` | 500.0 |  | Gaussian damping time / fs (Gaussian broadening σ ≈ 0.93 eV·fs / τ) |
| `--out` |  |  | prefix of the output files (<prefix>_rates.csv, <prefix>_spectrum.csv) |

<a id="cmd-tadf"></a>

### `tadf`

S1/T1 kinetics of an emitter (TADF or conventional) from three freq fchk files: k_r, k_IC, k_ISC, k_RISC and the T1 decay by TVCF, then lifetimes and quantum yields

Usage: `mobility_tool tadf [-h] --s0 S0 --s1 S1 --t1 T1 [--e-s1 E_S1] [--e-t1 E_T1] [--fosc FOSC] [--e-vert E_VERT] [--mu-s1 MU_S1] [--mu-t1 MU_T1] [--mu-debye] [--soc SOC] [--soc-t1s0 SOC_T1S0] [--soc-file SOC_FILE] [--t2 T2] [--t3 T3] [--e-t2 E_T2] [--e-t3 E_T3] [--soc-t2 SOC_T2] [--soc-t3 SOC_T3] [--ht-dipole HT_DIPOLE] [--ht-soc HT_SOC] [--qm-atoms QM_ATOMS] [--unc-gap UNC_GAP] [--unc-soc UNC_SOC] [--unc-tn UNC_TN] [--unc-ktt UNC_KTT] [--unc-samples UNC_SAMPLES] [--freeze-below FREEZE_BELOW] [--curvilinear] [--duschinsky {full,none}] [--env-cage ENV_CAGE] [--env-modes ENV_MODES] [--env-below ENV_BELOW] [--energies ENERGIES] [--ht-sv HT_SV] [--sv-samples SV_SAMPLES] [--k-tt K_TT] [--nac NAC] [--temps TEMPS] [--n-refr N_REFR] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS] [--out OUT] [--ablate] [--exp EXP] [--exp-temp EXP_TEMP] [--disorder DISORDER] [--disorder-samples DISORDER_SAMPLES] [--disorder-res DISORDER_RES] [--t2-shift {none,t1,s1}] [--disorder-center] [--balance {auto,on,off}] [--qc-out QC_OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--s0` (required) |  |  | freq fchk of S0 |
| `--s1` (required) |  |  | freq fchk of S1 (TD-DFT opt + freq) |
| `--t1` (required) |  |  | freq fchk of T1 |
| `--e-s1` |  |  | adiabatic S1 energy above S0 / eV (default: from the fchk files) |
| `--e-t1` |  |  | adiabatic T1 energy above S0 / eV (default: from the fchk files) |
| `--fosc` |  |  | S1 → S0 oscillator strength |
| `--e-vert` |  |  | vertical S1 energy / eV belonging to --fosc (default: --e-s1) |
| `--mu-s1` |  |  | instead of --fosc: \|μ(S1→S0)\| / a.u. |
| `--mu-t1` |  |  | \|μ(T1→S0)\| / a.u. from SOC-TDDFT → phosphorescence rate |
| `--mu-debye` |  |  | --mu-s1 / --mu-t1 are in debye |
| `--soc` |  |  | S1–T1 spin–orbit coupling / cm⁻¹ (or from --soc-file) |
| `--soc-t1s0` |  |  | T1–S0 spin–orbit coupling / cm⁻¹ → non-radiative T1 decay (or from --soc-file) |
| `--soc-file` |  |  | spin–orbit couplings from external program (Gaussian; table or -c CSV), ORCA (SOCME block) or a table 'S1, T2, value': S1–T1, S0–T1, S1–T2, S1–T3 are taken from it |
| `--t2` |  |  | freq fchk of T2 (optional: without it the T1 surface is used at the energy --e-t2) |
| `--t3` |  |  | freq fchk of T3 (optional, as --t2) |
| `--e-t2` |  |  | adiabatic T2 energy above S0 / eV → T2 in the kinetics |
| `--e-t3` |  |  | adiabatic T3 energy above S0 / eV → T3 in the kinetics |
| `--soc-t2` |  |  | S1–T2 spin–orbit coupling / cm⁻¹ (or from --soc-file) |
| `--soc-t3` |  |  | S1–T3 spin–orbit coupling / cm⁻¹ (or from --soc-file) |
| `--ht-dipole` |  |  | Herzberg–Teller dμ/dQ along the S1 modes (table of ht-read: 'mode, dμx, dμy, dμz', a.u. per √amu·a0) → k_r and the spectrum |
| `--ht-soc` |  |  | Herzberg–Teller dSOC(S1,T1)/dQ along the S1 modes (table of ht-read: 'mode, dSOC', cm⁻¹ per √amu·a0) → k_ISC and k_RISC |
| `--qm-atoms` |  |  | cluster (ONIOM) fchk files: the first N atoms are the molecule; its Hessian block with the environment fixed is used (oniom-gen) |
| `--unc-gap` |  |  | uncertainty of ΔE_ST / eV (standard deviation) → intervals of the rates, lifetimes and PLQY |
| `--unc-soc` |  |  | relative uncertainty of every SOC (lognormal σ, e.g. 0.3) |
| `--unc-tn` | 0.05 |  | uncertainty of Tn − T1 / eV |
| `--unc-ktt` |  |  | range of k_TT / s⁻¹ for the uncertainty, e.g. 1e10,1e12 |
| `--unc-samples` | 1000 |  | Monte Carlo samples of the uncertainty |
| `--freeze-below` |  |  | set the displacements of modes below this frequency / cm⁻¹ to zero (low-frequency torsions hindered in the solid) |
| `--curvilinear` |  |  | displacement between the minima in internal coordinates (large torsions of peripheral groups without the rectilinear artefact) |
| `--duschinsky` | full | full, none | full: rectilinear Duschinsky rotation; none: modes paired by maximum overlap, no mixing (frequency changes kept). Use none together with --curvilinear for emitters with soft aryl torsions (spurious broadening otherwise) |
| `--env-cage` |  |  | environment cage: ω_env / cm⁻¹ added in quadrature to the S0 modes below --env-below, restraint centred at the S0 minimum (hindered low modes in a film) |
| `--env-modes` |  |  | environment restraint per S0 mode from lowmode-env (JSON) |
| `--env-below` | 200.0 |  | cutoff of the caged S0 modes / cm⁻¹ (--env-cage) |
| `--energies` |  |  | adiabatic energies from hl-energies (JSON): E_S1, E_T1, E_T2, E_T3 (explicit --e-* options take precedence) |
| `--ht-sv` |  |  | second-order spin-vibronic S1–T1 coupling via T2 along the S1 modes (table of ht-read: 'mode, dV_sv', cm⁻¹ per √amu·a0) |
| `--sv-samples` | 8 |  | random relative signs of the spin-vibronic terms (mean and range are reported) |
| `--k-tt` | 100000000000.0 |  | internal conversion T(n+1) → T(n) / s⁻¹ (the upward rate follows from detailed balance) |
| `--nac` |  |  | S1–S0 non-adiabatic coupling at the S1 geometry → internal conversion: Gaussian log or fchk of TD(NAC) / a TD freq job, ORCA output, or a table (bohr⁻¹, one row per atom) |
| `--temps` | 300 |  | Temperatures / K, e.g. 100,150,200,250,300 |
| `--n-refr` | 1.0 |  | refractive index of the medium (k_r ∝ n²) |
| `--floor-cm` |  |  | raise frequencies below this value / cm⁻¹ to it |
| `--damping-fs` | 500.0 |  | Gaussian damping time / fs |
| `--out` |  |  | write the results to this JSON file |
| `--ablate` |  |  | ablation: switch off Duschinsky mixing, HT, spin-vibronic coupling, T2/T3 and the energy correction in turn and list the change of the rates |
| `--exp` |  |  | measured values for --ablate, e.g. k_RISC=1.0e5,k_r_S1=1.5e8,tau_delayed_s=2.4e-5 → log10(calc/exp) per model |
| `--exp-temp` |  |  | measured temperature series (CSV: T, then k_RISC, k_ISC, k_r, tau_d / μs, tau_p / ns, PLQY): rates are also computed at these temperatures, Arrhenius activation energies calc. vs exp. and a figure |
| `--disorder` |  |  | static disorder of the levels → ensemble transient and rates as measured: film-sites JSON, a table (dS1, dT1, dT2 [, soc] per site, e.g. TD energies of MD snapshots or tadf-snap) or sigma:S1=0.05,T1=0.045,T2=0.03,rho=0.9 (eV) |
| `--disorder-samples` | 2000 |  | sites drawn for sigma: |
| `--disorder-res` |  |  | residue of the emitter in the film-sites JSON |
| `--t2-shift` | none | none, t1, s1 | T2 shift with film-sites (no T2 charges): none (local MR state), or that of T1 / S1 |
| `--disorder-center` |  |  | keep only the spread of the shifts (levels that already refer to the film, e.g. measured), not the mean film − gas shift |
| `--balance` | auto | auto, on, off | detailed balance between ISC and RISC: the exothermic direction from the correlation function, the endothermic one from detailed balance (auto: only for an inverted gap S1 < T1; on: always; off: both from correlation functions) |
| `--qc-out` |  |  | QC output prefix (.qc.json and .qc.html) |

<a id="cmd-spectrum"></a>

### `spectrum`

Vibronic absorption, fluorescence and phosphorescence spectra from freq fchk files (TVCF, Duschinsky, optional Herzberg–Teller): peak, FWHM, Stokes shift and comparison with measured spectra

Usage: `mobility_tool spectrum [-h] --s0 S0 --s1 S1 [--t1 T1] [--e-s1 E_S1] [--e-t1 E_T1] [--fosc FOSC] [--e-vert E_VERT] [--mu MU] [--mu-debye] [--ht-dipole HT_DIPOLE] [--temps TEMPS] [--broaden BROADEN] [--damping-fs DAMPING_FS] [--floor-cm FLOOR_CM] [--exp-abs EXP_ABS] [--exp-fl EXP_FL] [--exp-phos EXP_PHOS] [--qm-atoms QM_ATOMS] [--freeze-below FREEZE_BELOW] [--curvilinear] [--duschinsky {full,none}] [--env-cage ENV_CAGE] [--env-modes ENV_MODES] [--env-below ENV_BELOW] [--shift] [--unit {nm,eV}] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--s0` (required) |  |  | freq fchk of S0 |
| `--s1` (required) |  |  | freq fchk of S1 |
| `--t1` |  |  | freq fchk of T1 → phosphorescence |
| `--e-s1` |  |  | adiabatic S1 energy / eV (default: from the fchk files) |
| `--e-t1` |  |  | adiabatic T1 energy / eV (default: from the fchk files) |
| `--fosc` |  |  | oscillator strength (only needed with --ht-dipole) |
| `--e-vert` |  |  | vertical energy / eV belonging to --fosc |
| `--mu` |  |  | instead of --fosc: \|μ(S1→S0)\| / a.u. |
| `--mu-debye` |  |  | --mu is in debye |
| `--ht-dipole` |  |  | dμ/dQ along the S1 modes (table of ht-read) |
| `--temps` | 300 |  | Temperatures / K, e.g. 100,150,200,250,300 |
| `--broaden` |  |  | additional Gaussian broadening, FWHM / meV (inhomogeneous: solvent, film) |
| `--damping-fs` | 500.0 |  | Gaussian damping time / fs (homogeneous width) |
| `--floor-cm` |  |  | raise frequencies below this value / cm⁻¹ to it |
| `--exp-abs` |  |  | measured absorption spectrum (two columns: nm or eV, intensity) |
| `--exp-fl` |  |  | measured fluorescence (PL) spectrum |
| `--exp-phos` |  |  | measured phosphorescence spectrum |
| `--qm-atoms` |  |  | cluster (ONIOM) fchk files: the first N atoms are the molecule |
| `--freeze-below` |  |  | set the displacements of modes below this frequency / cm⁻¹ to zero |
| `--curvilinear` |  |  | displacement between the minima in internal coordinates |
| `--duschinsky` | full | full, none | full: rectilinear Duschinsky rotation; none: modes paired by maximum overlap, no mixing (frequency changes kept). Use none together with --curvilinear for emitters with soft aryl torsions (spurious broadening otherwise) |
| `--env-cage` |  |  | environment cage: ω_env / cm⁻¹ added in quadrature to the S0 modes below --env-below, restraint centred at the S0 minimum (hindered low modes in a film) |
| `--env-modes` |  |  | environment restraint per S0 mode from lowmode-env (JSON) |
| `--env-below` | 200.0 |  | cutoff of the caged S0 modes / cm⁻¹ (--env-cage) |
| `--shift` |  |  | move each calculated band onto the measured peak before the shapes are compared and plotted |
| `--unit` | nm | nm, eV | x axis of the figure |
| `--out` |  |  | prefix of the output files (<prefix>_<T>K.csv / .png, _summary.json) |

<a id="cmd-ht-gen"></a>

### `ht-gen`

Gaussian inputs displaced along normal modes for Herzberg–Teller derivatives of the transition dipole or of the SOC

Usage: `mobility_tool ht-gen [-h] --fchk FCHK [--kind {soc,dipole}] [--modes MODES] [--top TOP] [--step STEP] [--fmin FMIN] [--fmax FMAX] [--temp TEMP] [--route ROUTE] [--nproc NPROC] [--mem MEM] [--charge CHARGE] [--mult MULT] --out OUT [--program {gaussian,orca}] [--overlap] [--nroots NROOTS]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--fchk` (required) |  |  | freq fchk of the initial state (S1 for emission and ISC) |
| `--kind` | soc | soc, dipole | soc: derivatives of the SOC (with external program); dipole: derivatives of the transition dipole |
| `--modes` | auto |  | auto, all, or mode numbers (1-based, increasing frequency), e.g. 1-20,35 |
| `--top` | 40 |  | auto: number of modes (soc: largest out-of-plane core displacement × thermal amplitude; dipole: lowest frequencies) |
| `--step` |  |  | displacement in dimensionless units of each mode (default 1 for dipole, 0.5 for soc) |
| `--fmin` |  |  | only modes above this frequency / cm⁻¹ |
| `--fmax` |  |  | only modes below this frequency / cm⁻¹ |
| `--temp` | 300.0 |  | temperature of the thermal amplitudes / K |
| `--route` |  |  | Gaussian route line (default: TD-B3LYP-D3(BJ)/6-31G(d), nosymm; soc: 50-50 with 6d 10f gfinput for external program) |
| `--nproc` | 16 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 48GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--charge` |  |  | Molecular charge (default 0) |
| `--mult` | 1 |  | Spin multiplicity of the neutral molecule (default 1) |
| `--out` (required) |  |  | folder for the inputs |
| `--program` | gaussian | gaussian, orca | program of the displaced jobs (orca: TDA with DOSOC, --kind soc) |
| `--overlap` |  |  | also keep what state-overlap phases need (Gaussian: more CI coefficients and fchk files; ORCA: amplitudes down to 1e-4 and Molden files) → ht-read --overlap |
| `--nroots` | 10 |  | ORCA: roots of each multiplicity |

<a id="cmd-ht-read"></a>

### `ht-read`

Herzberg–Teller derivatives from the finished jobs of ht-gen → table for tadf / tvcf / spectrum

Usage: `mobility_tool ht-read [-h] [--state STATE] [--pair PAIR] [--temp TEMP] [--out OUT] [--overlap] [--overlap-method {wf,tden}] dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | folder written by ht-gen (with manifest.json) |
| `--state` | 1 |  | dipole: excited state of the transition dipole |
| `--pair` | S1,T1 |  | soc: singlet and triplet, e.g. S1,T1 or S1,T2 |
| `--temp` | 300.0 |  | Temperature / K |
| `--out` |  |  | table to write (default <dir>/ht_<kind>.csv) |
| `--overlap` |  |  | signs of the T1–T2 vibronic couplings from wavefunction overlaps with the reference job (jobs of ht-gen --overlap) → spin-vibronic table with fixed signs |
| `--overlap-method` | wf | wf, tden | state overlap used with --overlap |

<a id="cmd-hl-gen"></a>

### `hl-gen`

ORCA input for STEOM-DLPNO-CCSD singlet and triplet excitation energies at one geometry (energies for the mixed-level scheme of hl-energies)

Usage: `mobility_tool hl-gen [-h] --geom GEOM [--method {steom,bt-steom}] [--nroots NROOTS] [--nproc NPROC] [--maxcore MAXCORE] [--charge CHARGE] [--mult MULT] [--solvent SOLVENT] --out OUT`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--geom` (required) |  |  | fchk, xyz, gjf or pdb file with the geometry (usually S0, S1 or T1) |
| `--method` | steom | steom, bt-steom | Method (functional) |
| `--nroots` | 5 |  | excited states of each multiplicity |
| `--nproc` | 16 |  | Processors per Gaussian job (%nprocshared) |
| `--maxcore` | 4000 |  | memory per core / MB |
| `--charge` |  |  | Molecular charge (default 0) |
| `--mult` | 1 |  | Spin multiplicity of the neutral molecule (default 1) |
| `--solvent` |  |  | implicit solvent (ORCA CPCM), e.g. toluene |
| `--out` (required) |  |  | ORCA input file to write |

<a id="cmd-hl-energies"></a>

### `hl-energies`

Adiabatic S1, T1, T2, T3 energies: DFT adiabatic energies corrected by the difference of high-level and DFT vertical energies at one geometry

Usage: `mobility_tool hl-energies [-h] --dft-vert DFT_VERT --hl-vert HL_VERT [--s0 S0] [--s1 S1] [--t1 T1] [--e-s1 E_S1] [--e-t1 E_T1] [--n-triplets N_TRIPLETS] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--dft-vert` (required) |  |  | DFT vertical energies (Gaussian TD 50-50 output or table) |
| `--hl-vert` (required) |  |  | high-level vertical energies at the same geometry (ORCA STEOM / TDDFT output, or a table 'S1 2.84', e.g. from SCS-CC2) |
| `--s0` |  |  | freq fchk of S0 (for the DFT adiabatic energies) |
| `--s1` |  |  | freq fchk of S1 |
| `--t1` |  |  | freq fchk of T1 |
| `--e-s1` |  |  | DFT adiabatic S1 energy / eV instead of the fchk files |
| `--e-t1` |  |  | DFT adiabatic T1 energy / eV instead of the fchk files |
| `--n-triplets` | 3 |  | number of triplets in the output (T1 … Tn) |
| `--out` | energies.json |  | Output file |

<a id="cmd-aggregate"></a>

### `aggregate`

Vibronic exciton spectra of the crystal (Holstein model, one-particle approximation): Davydov splitting, H/J character, 0–0/0–1 ratio, FWHM, dilution and disorder

Usage: `mobility_tool aggregate [-h] --cif CIF [--cutoff CUTOFF] [--charges CHARGES] [--active ACTIVE] [--mu MU] [--screening SCREENING] [--n-refr N_REFR] [--s0 S0] [--s1 S1] [--cut-cm CUT_CM] [--omega OMEGA] [--hr HR] [--e00 E00] [--sigma SIGMA] [--vmax VMAX] [--supercell SUPERCELL] [--r-max R_MAX] [--conc CONC] [--sigma-static SIGMA_STATIC] [--realizations REALIZATIONS] [--md-ps MD_PS] [--md-equil MD_EQUIL] [--temp TEMP] [--seed SEED] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--cutoff` | 4.0 |  | contact distance for the dimers / Å |
| `--charges` | indo |  | 'indo' or a Gaussian log with transition charges (as exciton) |
| `--active` | 12 |  | INDO/S–CIS active space (occupied and virtual orbitals) |
| `--mu` |  |  | rescale the transition charges to this transition dipole / D |
| `--screening` |  |  | screening factor of the Coulomb coupling |
| `--n-refr` |  |  | refractive index; screening = 1/n² unless --screening is given |
| `--s0` |  |  | freq fchk of S0 (effective mode, S and E00 from S0/S1) |
| `--s1` |  |  | freq fchk of S1 |
| `--cut-cm` | 800.0 |  | modes above this frequency form the effective mode |
| `--omega` | 170.0 |  | without fchk files: effective mode / meV |
| `--hr` | 1.0 |  | without fchk files: Huang–Rhys factor of the effective mode |
| `--e00` |  |  | 0–0 energy of the monomer / eV (default from the fchk files) |
| `--sigma` |  |  | Gaussian width of each line / meV (default: from the low-frequency modes) |
| `--vmax` | 4 |  | vibrational quanta of the effective mode |
| `--supercell` | 4,4,2 |  | periodic supercell of the exciton Hamiltonian |
| `--r-max` | 25.0 |  | range of the couplings / Å |
| `--conc` | 1 |  | fractions of occupied sites (emitter concentration), e.g. 1,0.3,0.05 |
| `--sigma-static` |  |  | static site-energy disorder σ / meV |
| `--realizations` | 10 |  | disorder / dilution realizations |
| `--md-ps` |  |  | rigid-body MD for the dynamic disorder of the couplings / ps |
| `--md-equil` | 3.0 |  | MD equilibration / ps |
| `--temp` | 300.0 |  | Temperature / K |
| `--seed` | 1 |  | random seed of the realizations |
| `--out` |  |  | JSON (and PNG) to write |

<a id="cmd-oniom-gen"></a>

### `oniom-gen`

ONIOM (QM:UFF) clusters from the CIF: the molecule in its crystal environment for S0/S1/T1 optimizations and frequencies (rates and spectra in the solid with --qm-atoms)

Usage: `mobility_tool oniom-gen [-h] --cif CIF [--radius RADIUS] [--charges CHARGES] [--level LEVEL] [--nproc NPROC] [--mem MEM] --out OUT`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--radius` | 5.0 |  | environment: molecules with an atom within this distance of the central molecule / Å |
| `--charges` |  |  | per-atom charges of the monomer in the atom order of the crystal molecule (external program .chg or one value per line) → electrostatic embedding |
| `--level` | b3lyp/6-31g(d) |  | QM method/basis of the high layer |
| `--nproc` | 16 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 48GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--out` (required) |  |  | folder for the inputs |

<a id="cmd-modes"></a>

### `modes`

Mode-resolved diagnostics of one transition: λ per mode, large-amplitude low-frequency modes, Duschinsky purity, leave-one-out rates, Cartesian vs curvilinear λ

Usage: `mobility_tool modes [-h] --initial INITIAL --final FINAL [--nac NAC] [--de DE] [--temp TEMP] [--top TOP] [--low-cm LOW_CM] [--floor-cm FLOOR_CM] [--damping-fs DAMPING_FS] [--curvilinear] [--duschinsky {full,none}] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--initial` (required) |  |  | freq fchk of the initial state |
| `--final` (required) |  |  | freq fchk of the final state |
| `--nac` |  |  | non-adiabatic coupling (as tadf --nac) → k_IC instead of the FC rate |
| `--de` |  |  | adiabatic gap / eV (default from the fchk files) |
| `--temp` | 300.0 |  | Temperature / K |
| `--top` | 8 |  | candidate modes for the leave-one-out rates |
| `--low-cm` | 400.0 |  | low-frequency range for the candidates / cm⁻¹ |
| `--floor-cm` |  |  | raise frequencies below this value / cm⁻¹ to it |
| `--damping-fs` | 500.0 |  | Gaussian damping time / fs |
| `--curvilinear` |  |  | displacements in internal coordinates |
| `--duschinsky` | full | full, none | full: rectilinear Duschinsky rotation; none: modes paired by maximum overlap, no mixing |
| `--out` |  |  | CSV of the per-mode table |

<a id="cmd-optoel"></a>

### `optoel`

Charge transport and photophysics of one crystal in one run: hole/electron mobilities, exciton coupling and aggregate emission, TADF rates and emission FWHM

Usage: `mobility_tool optoel [-h] --cif CIF --s0 S0 --s1 S1 --t1 T1 [--cation CATION] [--anion ANION] [--lam-h LAM_H] [--lam-e LAM_E] [--fosc FOSC] [--soc SOC] [--soc-file SOC_FILE] [--nac NAC] [--e-t2 E_T2] [--energies ENERGIES] [--j-scale J_SCALE] [--cutoff CUTOFF] [--temp TEMP] [--no-exciton] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--s0` (required) |  |  | freq fchk of S0 |
| `--s1` (required) |  |  | freq fchk of S1 |
| `--t1` (required) |  |  | freq fchk of T1 |
| `--cation` |  |  | freq fchk of the cation → λ_h |
| `--anion` |  |  | freq fchk of the anion → λ_e |
| `--lam-h` |  |  | λ_h / eV instead of --cation |
| `--lam-e` |  |  | λ_e / eV instead of --anion |
| `--fosc` |  |  | S1 → S0 oscillator strength |
| `--soc` |  |  | S1–T1 SOC / cm⁻¹ |
| `--soc-file` |  |  | SOC from external program / ORCA / table (as tadf) |
| `--nac` |  |  | S1–S0 NAC (as tadf) |
| `--e-t2` |  |  | adiabatic T2 energy / eV (with --soc-file) |
| `--energies` |  |  | adiabatic energies from hl-energies (JSON) |
| `--j-scale` | 1.0 |  | factor on the EHT couplings (e.g. from a DFT calibration) |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--temp` | 300.0 |  | Temperature / K |
| `--no-exciton` |  |  | skip the exciton couplings and aggregate spectrum |
| `--out` |  |  | JSON with all results |

<a id="cmd-hopping"></a>

### `hopping`

Hopping mobility with dynamic coupling disorder: rates with <V²> = <V>² + σ_V² from ceds mc / md / traj (Marcus, MLJ or FGR), zero-field tensor on the crystal graph, static vs dynamic, optional KMC check

Usage: `mobility_tool hopping [-h] --cif CIF --stats STATS [--lam LAM] [--lam-h LAM_H] [--lam-e LAM_E] [--model {marcus,mlj,fgr}] [--hw HW] [--f-classical F_CLASSICAL] [--lam-out LAM_OUT] [--modes MODES [MODES ...]] [--classical-below CLASSICAL_BELOW] [--temps TEMPS] [--carrier {hole,electron,both}] [--cutoff CUTOFF] [--kmc] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--stats` (required) |  |  | ceds mc / md / traj result csv (<V>, σ_V per group and T) or a table: group, hole, electron, sigma_hole, sigma_electron (meV) |
| `--lam` |  |  | reorganization energy / eV (both carriers) |
| `--lam-h` |  |  | λ of holes / eV |
| `--lam-e` |  |  | λ of electrons / eV |
| `--model` | marcus | marcus, mlj, fgr | rate expression |
| `--hw` | 0.17 |  | MLJ effective mode / eV |
| `--f-classical` | 0.3 |  | MLJ: fraction of λ from low-frequency modes, treated classically (default 0.3) |
| `--lam-out` |  |  | classical (outer-sphere) λ / eV, added to λ |
| `--modes` |  |  | FGR: mode files of reorg-decomp (<prefix>_neutral_modes.csv, <prefix>_ion_modes.csv) |
| `--classical-below` |  |  | FGR: modes below this / cm⁻¹ classical |
| `--temps` |  |  | Temperatures / K (default: those of --stats; 300 for a table) |
| `--carrier` | both | hole, electron, both | Charge carrier |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (as in ceds) |
| `--kmc` |  |  | independent KMC check of the tensor |
| `--out` |  |  | csv of μ_static, μ_dynamic per T and carrier |

<a id="cmd-cif-clean"></a>

### `cif-clean`

Solvates: split the cell into host and solvent molecules, report SQUEEZE / solvent-mask voids (solvent molecules per host), solvent-accessible void of the host lattice, write the desolvated P1 CIF

Usage: `mobility_tool cif-clean [-h] [--out OUT] [--probe PROBE] [--json JSON] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | Crystal structure (CIF) |
| `--out` |  |  | desolvated CIF (P1, host molecules only) |
| `--probe` | 1.2 |  | probe radius / Å for the void (default 1.2, as PLATON) |
| `--json` |  |  | report as JSON |

<a id="cmd-md-setup"></a>

### `md-setup`

GROMACS crystal MD from the CIF and external program itp/top: atom order matched by bond graph, supercell, triclinic box, topol.top, EM/NVT/NPT/production mdp per temperature, run_md.bat / run_md.sh; frames for ceds traj

Usage: `mobility_tool md-setup [-h] --cif CIF --itp ITP [ITP ...] [--outdir OUTDIR] [--name NAME] [--supercell SUPERCELL] [--rc RC] [--temps TEMPS] [--nvt-ps NVT_PS] [--npt-ps NPT_PS] [--prod-ps PROD_PS] [--out-fs OUT_FS] [--keep-solvent]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--itp` (required) |  |  | external program .itp / .top of the molecule (and of the solvent with --keep-solvent) |
| `--outdir` | md |  | output directory |
| `--name` |  |  | system name (default: the CIF name) |
| `--supercell` |  |  | na,nb,nc (default: every box width ≥ 2 (r_c + 0.15 nm)) |
| `--rc` | 1.2 |  | cut-off / nm |
| `--temps` | 300 |  | Temperatures / K, e.g. 100,150,200,250,300 |
| `--nvt-ps` | 20 |  | NVT equilibration / ps |
| `--npt-ps` | 200 |  | NPT lattice equilibration / ps |
| `--prod-ps` | 50 |  | production / ps (frames every --out-fs) |
| `--out-fs` | 5 |  | frame interval of the production run / fs |
| `--keep-solvent` |  |  | keep the explicit solvent molecules (needs their itp) |

<a id="cmd-batch2-gen"></a>

### `batch2-gen`

Second batch of Gaussian / ORCA jobs from the first (per molecule folder): external program TD at the S1 and T1 minima, four-point single points, polarizability, ORCA S1–S0 NACME; run_external program.bat

Usage: `mobility_tool batch2-gen [-h] [--molecules MOLECULES [MOLECULES ...]] [--nstates NSTATES] [--overwrite] [--only ONLY] root`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `root` (required) |  |  | folder of batch 1 (one sub-folder per molecule with NAME_01_S0_optfreq.gjf …) |
| `--molecules` |  |  | only these molecule folders |
| `--nstates` | 10 |  | TD states of the SOC jobs |
| `--overwrite` |  |  | rewrite existing batch-2 inputs |
| `--only` |  |  | only these jobs, e.g. 06,07,13 (SOC and NAC) |

<a id="cmd-lowmode-env"></a>

### `lowmode-env`

Low-frequency modes in the environment from MD: variance of the S0 mode coordinates of the molecule in a film (and in a reference run of the free molecule) → stiffer caged modes for tadf / spectrum (--env-modes)

Usage: `mobility_tool lowmode-env [-h] --s0 S0 --traj TRAJ [TRAJ ...] [--res RES] [--ref [REF ...]] [--ref-res REF_RES] [--frames FRAMES] [--temp TEMP] [--below BELOW] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--s0` (required) |  |  | freq fchk of S0 (atom order of the trajectories) |
| `--traj` (required) |  |  | MD of the molecule in its environment: .gro (all copies of residue --res) or multi-frame .xyz |
| `--res` |  |  | residue name of the molecule in the .gro files |
| `--ref` |  |  | reference MD of the free molecule with the same force field (gas phase or dilute solution): cancels the force-field error |
| `--ref-res` |  |  | residue name in the reference .gro (default --res) |
| `--frames` |  |  | last N frames of each file (0 = all) |
| `--temp` | 300.0 |  | temperature of the MD / K |
| `--below` | 200.0 |  | S0 modes below this frequency / cm⁻¹ are caged |
| `--out` |  |  | JSON for --env-modes (default lowmode_env.json) |

<a id="cmd-risc-rank"></a>

### `risc-rank`

Does a set of computed levels and S1–Tn spin–orbit couplings rank the measured k_RISC of a series correctly? Marcus rate per triplet channel (pre-equilibrated triplets), λ scanned, Spearman ρ against experiment and against simple descriptors

Usage: `mobility_tool risc-rank [-h] [--mol ITEM [ITEM ...]] [--k-exp [K_EXP ...]] [--dest-exp [DEST_EXP ...]] [--ref [REF ...]] [--lam LAM [LAM ...]] [--triplets TRIPLETS] [--set [SET ...]] [--temperature TEMPERATURE] [--methods METHODS] [--soc [SOC ...]] [--series SERIES] [--exclude [EXCLUDE ...]] [--shift EV [EV ...]] [--noise NOISE] [--figure] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--mol` |  |  | NAME LEVELS [SOC]: levels from a Gaussian TD(50-50) / ORCA TDDFT / STEOM output or a table ('S1 2.90'); SOC from ORCA (DOSOC), external program or a table ('S1, T2, 1.50'); repeat for each molecule |
| `--k-exp` |  |  | measured k_RISC / s⁻¹, NAME=value |
| `--dest-exp` |  |  | measured ΔE_ST / eV, NAME=value: ranked as a further descriptor (does the measured gap alone order k_RISC?) |
| `--ref` |  |  | reference levels and SOC of the literature, NAME=table file; ranked as a second set, and used for the SOC of molecules given without one |
| `--lam` | [0.05, 0.1, 0.2] |  | reorganization energies / eV of the S1 ↔ Tn conversion to scan |
| `--triplets` | 3 |  | triplets taken into account |
| `--set` |  |  | what-if values of the computed set: NAME:T2=3.12 (level / eV) or NAME:SOC_T2=0.6 (cm⁻¹), e.g. a T2 placed where the 77 K phosphorescence puts it |
| `--temperature` | 300.0 |  | temperature / K |
| `--methods` |  |  | JSON of dh-energies --methods instead of --mol: every functional is ranked, triplets by character, SOC assigned to them by the overlap of the configurations |
| `--soc` |  |  | with --methods: SOC outputs NAME=file (default: column soc of the table) |
| `--series` |  |  | with --methods: only the molecules of this series (column series) |
| `--exclude` |  |  | molecules shown but not counted in ρ, NAME=reason |
| `--shift` |  |  | shift E(S1) of all molecules from MIN to MAX in steps (default 0 0.3 0.05) and follow ρ |
| `--noise` |  |  | random error of E(S1) / eV, independent for every molecule: distribution of ρ (Monte Carlo) |
| `--figure` |  |  | figures: ρ against the shift, measured k_RISC against ΔE_ST, shares of the T1, T2, T3 channels |
| `--out` |  |  | prefix of the outputs (default risc_rank) |

<a id="cmd-emitter-report"></a>

### `emitter-report`

One emitter from its batch folder: tadf (rates, multistate kinetics, uncertainty) and spectrum with the best energies found (STEOM-corrected, else measured S1/T1, else TD-DFT), SOC from ORCA job 15 or given, NAC from job 13; table against experiment, figure

Usage: `mobility_tool emitter-report [-h] [--name NAME] [--mode {auto,steom,exp,td}] [--levels LEVELS] [--t2-gap T2_GAP] [--soc SOC] [--fosc FOSC] [--e-vert E_VERT] [--exp EXP] [--temps TEMPS] [--unc-gap UNC_GAP] [--unc-soc UNC_SOC] [--unc-tn UNC_TN] [--unc-samples UNC_SAMPLES] [--broaden BROADEN] [--exp-temp EXP_TEMP] [--disorder DISORDER] [--disorder-res DISORDER_RES] [--t2-shift {none,t1,s1}] [--env-cage ENV_CAGE] [--env-modes ENV_MODES] [--env-below ENV_BELOW] [--out OUT] [--vib-model {full,mr}] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | molecule folder (NAME_01_S0_optfreq.fchk …) |
| `--name` |  |  | molecule name (default: the folder name) |
| `--mode` | auto | auto, steom, exp, td | source of the energies (auto: STEOM if finished, else --levels, else TD-DFT) |
| `--levels` |  |  | measured adiabatic levels / eV, e.g. S1=2.67,T1=2.51 (T2=… optional) |
| `--t2-gap` |  |  | T2 − S1 / eV with --levels (default: vertical TD energies of job 06) |
| `--soc` |  |  | SOC / cm⁻¹ when ORCA job 15 is not finished, e.g. S1T1=0.27,S1T2=1.7 |
| `--fosc` |  |  | S1 → S0 oscillator strength (default: STEOM, else TD) |
| `--e-vert` |  |  | vertical energy / eV belonging to --fosc |
| `--exp` |  |  | measured values or a file: k_r, k_ISC, k_RISC (s⁻¹), tau_p_ns, tau_d_us, PLQY, peak_nm, fwhm_nm, fwhm_meV, e.g. k_r=5.5e7,k_RISC=1.1e5 |
| `--temps` | 300 |  | temperatures / K (the report uses 300 K) |
| `--unc-gap` |  |  | σ of the energy gaps / eV (default 0.05 STEOM, 0.03 measured, 0.1 TD) |
| `--unc-soc` | 0.3 |  | relative σ of the SOC (lognormal) |
| `--unc-tn` | 0.05 |  | σ of Tn − T1 / eV |
| `--unc-samples` | 200 |  | Monte Carlo samples |
| `--broaden` |  |  | extra Gaussian broadening of the spectrum, FWHM / meV |
| `--exp-temp` |  |  | variable-temperature data (as tadf --exp-temp) |
| `--disorder` |  |  | static disorder in the film (as tadf --disorder): film-sites JSON, table or sigma:…; the rates then come from the ensemble transient, the spectrum gets the inhomogeneous broadening |
| `--disorder-res` |  |  | residue of the emitter in the film-sites JSON |
| `--t2-shift` | none | none, t1, s1 | T2 shift with film-sites |
| `--env-cage` |  |  | environment cage ω_env / cm⁻¹ on the low S0 modes (as tadf --env-cage) |
| `--env-modes` |  |  | environment restraint per S0 mode from lowmode-env (JSON) |
| `--env-below` | 200.0 |  | cutoff of the caged S0 modes / cm⁻¹ (--env-cage) |
| `--out` |  |  | prefix of the report (default <folder>/<name>_report) |
| `--vib-model` | full | full, mr | full: Cartesian displacements and rectilinear Duschinsky rotation; mr: curvilinear displacements without Duschinsky rotation (recommended for emitters with soft aryl torsions) |

<a id="cmd-status"></a>

### `status`

State of all Gaussian / ORCA jobs of a folder: done, imaginary frequencies, error (with the reason), running, stopped, not started; missing fchk; next steps; merging the outputs of a second computer

Usage: `mobility_tool status [-h] [--merge-from MERGE_FROM] [--dry-run] [--running-min RUNNING_MIN] [--csv CSV] root`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `root` (required) |  |  | job folder (batch layout with one sub-folder per molecule, or a folder of inputs) |
| `--merge-from` |  |  | copy of the job folder from another computer: finished outputs (and their fchk) that are more complete than the local ones are copied in first |
| `--dry-run` |  |  | with --merge-from: only list what would be copied |
| `--running-min` | 30.0 |  | an unfinished output written to within this many minutes counts as running |
| `--csv` |  |  | table file (default <root>/job_status.csv) |

<a id="cmd-site-charges-gen"></a>

### `site-charges-gen`

Gaussian inputs 17–21: CHELPG charges of S0, S1, T1 (relaxed densities), cation and anion at the S0 minimum for the site energies of film-sites

Usage: `mobility_tool site-charges-gen [-h] [--molecules MOLECULES [MOLECULES ...]] [--overwrite] root`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `root` (required) |  |  | folder of the molecule folders (batch1-gen layout) |
| `--molecules` |  |  | only these molecule folders |
| `--overwrite` |  |  | rewrite existing inputs 17–21 |

<a id="cmd-film-sites"></a>

### `film-sites`

Doped film (MD .gro): energy of every molecule in its environment (charges + Thole induction): S1, T1, cation, anion; energetic disorder σ, solid-state levels, trap depths of the emitter, inhomogeneous broadening of the emission

Usage: `mobility_tool film-sites [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--multipoles [RES=FILE ...]] [--ion-multipoles [RES:STATE=FILE ...]] --guest GUEST [--sample-hosts SAMPLE_HOSTS] [--frames FRAMES] [--radius RADIUS] [--r-dd R_DD] [--r-pol R_POL] [--gas [GAS ...]] [--spectrum SPECTRUM] [--quiet] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | film structure(s), e.g. the frames of film-run |
| `--species` (required) |  |  | RESNAME=molecule folder (batch layout: 01 geometry, 17–21 charges, 12 polarizability) or RESNAME=structure file |
| `--multipoles` |  |  | distributed multipoles of the neutral molecule per residue (multipole punch, e.g. TMBT=tmbt.punch): charge, dipole and quadrupole in the permanent field; or the MD itp (RES=mol.itp): its force-field charges replace the neutral charges |
| `--ion-multipoles` |  |  | distributed multipoles of the ions (e.g. TAPC:cation=TAPC_cation.punch): the charge change and the dipole and quadrupole changes of the ion in the permanent field; needs --multipoles of the neutral molecule (same charge model) |
| `--guest` (required) |  |  | residue name of the emitter |
| `--sample-hosts` | 10 |  | host molecules sampled per frame |
| `--frames` |  |  | last N frames of each .gro (0 = all) |
| `--radius` | 20.0 |  | cluster radius / Å |
| `--r-dd` |  |  | dipole–dipole cutoff / Å (sparse solver, ~10× faster at 10 Å; 0 = dense, exact absolute levels) |
| `--r-pol` |  |  | radius / Å of the self-consistent zone (0 = whole cluster) |
| `--gas` |  |  | gas-phase values, e.g. GST:IP=6.0,EA=0.3,S1=2.70,T1=2.61 |
| `--spectrum` |  |  | calculated emitter spectrum (spectrum CSV) to broaden |
| `--quiet` |  |  | Less output |
| `--out` |  |  | prefix of the JSON and PNG (default film_sites) |

<a id="cmd-dma"></a>

### `dma`

Distributed multipole analysis of a Gaussian fchk (the algorithm of Stone's external program 2.3, validated against its reference outputs): atom-centred charges, dipoles, quadrupoles … written as a multipole punch file for site-disorder / film-sites / polar --multipoles

Usage: `mobility_tool dma [-h] [--out OUT] [--limit LIMIT] [--limit-h LIMIT_H] [--radius RADIUS] [--radius-h RADIUS_H] [--switch SWITCH] [--density DENSITY] [--jobs JOBS] fchk`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `fchk` (required) |  |  | formatted checkpoint of the neutral molecule (formchk), e.g. NAME_01_S0_optfreq.fchk |
| `--out` |  |  | punch file (default: name of the fchk with .punch) |
| `--limit` | 4 |  | highest rank at the heavy atoms (external program Limit) |
| `--limit-h` | 1 |  | highest rank at hydrogen atoms; the higher ranks go to the nearest heavy atom (external program Limit 1 H) |
| `--radius` | 0.65 |  | site radius / Å of the heavy atoms (external program default) |
| `--radius-h` | 0.325 |  | site radius / Å of hydrogen atoms (external program default) |
| `--switch` | 4.0 |  | overlap densities with an exponent sum above this value are treated analytically (original DMA), the others on Becke-partitioned grids; 0: original DMA only (external program Switch) |
| `--density` | SCF |  | density in the fchk (Total SCF Density; e.g. CC, MP2) |
| `--jobs` |  |  | worker processes for the grid part (0: all cores, at most 61) |

<a id="cmd-site-disorder"></a>

### `site-disorder`

Energetic disorder of a film (MD .gro): site energies of every molecule with charges + Thole induction, σ split into static and dynamic parts, spatial correlation C(r), width of neighbour energy differences; per-site CSV for KMC

Usage: `mobility_tool site-disorder [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--multipoles [RES=FILE ...]] [--ion-multipoles [RES:STATE=FILE ...]] [--res [RES ...]] [--states {cation,anion,S1,T1} [{cation,anion,S1,T1} ...]] [--mode {full,static}] [--max-sites MAX_SITES] [--geometry {auto,md,qm}] [--r-dd R_DD] [--r-pol R_POL] [--z-period Z_PERIOD] [--trim-z TRIM_Z] [--frames FRAMES] [--radius RADIUS] [--jobs JOBS] [--r-max R_MAX] [--dr DR] [--r-nn R_NN] [--static-corr] [--reference REFERENCE] [--temperature TEMPERATURE] [--gas [GAS ...]] [--onset-k ONSET_K] [--quiet] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | film structure(s); several frames give σ_static/σ_dyn |
| `--species` (required) |  |  | as in film-sites |
| `--multipoles` |  |  | distributed multipoles of the neutral molecule per residue (multipole punch, e.g. TMBT=tmbt.punch): charge, dipole and quadrupole in the permanent field; or the MD itp (RES=mol.itp): its force-field charges replace the neutral charges |
| `--ion-multipoles` |  |  | distributed multipoles of the ions (e.g. TAPC:cation=TAPC_cation.punch): the charge change and the dipole and quadrupole changes of the ion in the permanent field; needs --multipoles of the neutral molecule (same charge model) |
| `--res` |  |  | residues to evaluate (default: all) |
| `--states` | ['cation', 'anion'] | cation, anion, S1, T1 | states whose site energies are computed (cation = hole, anion = electron) |
| `--mode` | full | full, static | full: charges + Thole induction; static: permanent charges only (fast) |
| `--max-sites` |  |  | molecules sampled per frame (0 = all) |
| `--geometry` | auto | auto, md, qm | auto: qm for rigid molecules, md for flexible ones (RMSD to the reference > 0.5 Å); md: MD coordinates; qm: reference geometry superposed onto each molecule (λ_out without force-field vibrations) |
| `--r-dd` | 10.0 |  | dipole–dipole cutoff / Å of the sparse solver (0 = dense, exact; 10 Å: ~10× faster, site-energy differences within ~3 meV) |
| `--r-pol` |  |  | radius / Å of the self-consistent zone; beyond it first-order screened induction up to --radius (0 = whole cluster) |
| `--z-period` | none |  | z periodicity: none (slab), box (3D-periodic MD box), auto (stack the film: thickness + mean spacing) or a period in Å; same value in site-disorder and film-couplings |
| `--trim-z` |  |  | drop molecules within this distance (Å) of the top and bottom of the film (before stacking); same value in site-disorder and film-couplings |
| `--frames` |  |  | last N frames of each .gro (0 = all) |
| `--radius` | 20.0 |  | cluster radius / Å |
| `--jobs` | 1 |  | worker processes (molecules of all frames shared out; same result as 1). Windows cap 61. Set MOBILIS_MAX_WORKERS for a lower limit |
| `--r-max` | 30.0 |  | largest distance of C(r) / Å |
| `--dr` | 1.0 |  | bin width of C(r) / Å |
| `--r-nn` |  |  | neighbour cutoff / Å (0 = first minimum of g(r)) |
| `--static-corr` |  |  | correlate frame-averaged energies (static disorder) |
| `--reference` |  |  | reference structure (.gro, last frame; e.g. minimized crystal or 0 K film with the same molecules): shift of the mean site energy of the MD frames against it |
| `--temperature` | 300.0 |  | temperature of the GDM estimate / K |
| `--gas` |  |  | gas-phase IP / EA for the solid-state levels, e.g. CBP:IP=7.10,EA=0.45 |
| `--onset-k` | 2.0 |  | onset of the solid-state IE / EA = mean ∓ k·σ (Mondal 2021: k = 2) |
| `--quiet` |  |  | Less output |
| `--out` |  |  | prefix of the outputs (default site_disorder) |

<a id="cmd-site-conf"></a>

### `site-conf`

Conformational site-energy disorder of a film: EHT HOMO / LUMO of every molecule, DFT IP / EA of a few MD conformers (Gaussian single points), linear map, added to the site energies of site-disorder

Usage: `mobility_tool site-conf [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--res [RES ...]] [--frames FRAMES] [--export EXPORT] [--sample-holes] [--sampling {ranked,random,stratified}] [--exclude EXCLUDE] [--strata STRATA] [--n-conf N_CONF] [--extend-frames EXTEND_FRAMES] [--extend-molecules EXTEND_MOLECULES] [--repeat-frames REPEAT_FRAMES] [--relax] [--level LEVEL] [--nproc NPROC] [--mem MEM] [--embed EMBED] [--embed-carriers {hole,electron} [{hole,electron} ...]] [--z-period Z_PERIOD] [--calibrate CALIBRATE] [--conf-model {auto,map,gauss,combined}] [--seed SEED] [--conf-source {gas,env,relax}] [--conf-polarize] [--pol-ref {mean,species}] [--pol-radius POL_RADIUS] [--pol-inner POL_INNER] [--sampling-target SAMPLING_TARGET] [--sites SITES] [--quiet] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | same .gro as site-disorder |
| `--species` (required) |  |  | as in site-disorder |
| `--res` |  |  | residues (default: all) |
| `--frames` |  |  | last N frames of each .gro (0 = all; same as site-disorder) |
| `--export` |  |  | write Gaussian single points of --n-conf conformers to this folder |
| `--sample-holes` |  |  | probability export: only neutral/cation pairs |
| `--sampling` | ranked | ranked, random, stratified | ranked for calibration, probability samples for sampling-read |
| `--exclude` |  |  | prior conformers.csv, exclude entire molecules |
| `--strata` | 4 |  | HOMO rank strata for stratified sampling |
| `--n-conf` | 12 |  | molecules (or conformers) per species, spread over the EHT HOMO range |
| `--extend-frames` |  |  | with --export of an existing conformer folder: add this many frames per molecule (the same molecules, frames not yet used, spread over the trajectory) as new conf_xxx folders; finished jobs are kept. Use the same --gro, --species, --frames and --level as for the first export |
| `--extend-molecules` |  |  | with --export of an existing conformer folder: add this many new molecules per species, chosen where the EHT HOMO distribution has the largest gaps, each in --repeat-frames frames |
| `--repeat-frames` | 4 |  | frames per molecule (1: single conformers); several frames give the static DFT disorder directly |
| `--relax` |  |  | also export a partial relaxation: neutral optimized with the torsions of the rotatable bonds frozen at the MD values, ions at that geometry (*_rlx jobs; removes force-field bond-length noise) |
| `--level` |  |  | method/basis of the single points (default B3LYP/6-31G(d)) |
| `--nproc` | 8 |  | %nprocshared of the single points |
| `--mem` | 8GB |  | %mem of the single points |
| `--embed` |  |  | also write embedded single points: neutral ESP charges of all molecules within this distance / Å (e.g. 15) as point charges |
| `--embed-carriers` | ['hole', 'electron'] | hole, electron | embedded jobs: hole (neutral + cation), electron (neutral + anion) |
| `--z-period` | none |  | none or box (bulk glass): periodic images along z for --embed |
| `--calibrate` |  |  | folder of finished single points: fit IP / EA against the EHT levels |
| `--conf-model` | auto | auto, map, gauss, combined | conformational term: map (linear EHT → DFT map), gauss (per-molecule static offsets with the static σ of the DFT conformers), auto (gauss when the map has R² < 0.5), combined (optional: map between molecules plus an offset for the part it misses, with a bootstrap interval; wants 12 or more molecules) |
| `--seed` |  |  | --conf-model gauss or combined: random seed |
| `--conf-source` | gas | gas, env, relax | conformational term from gas-phase single points (gas), from the embedded single points minus the site-disorder shift of the same molecule (env: the term as it acts inside the film; needs --embed jobs and --sites) or from the partially relaxed single points (relax: --relax jobs) |
| `--conf-polarize` |  |  | add the conformer-specific charge redistribution of the ion in the polarizable film: Δq of each conformer (from its outputs) instead of one Δq per species, Thole induction as site-disorder |
| `--pol-ref` | mean | mean, species | --conf-polarize reference Δq: mean of the conformers (same charge model) or the species Δq of site-disorder |
| `--pol-radius` | 20.0 |  | --conf-polarize: cluster radius / Å |
| `--pol-inner` | 14.0 |  | --conf-polarize: molecules within this distance / Å carry induced dipoles (self-consistent); the others polarize to first order (0 = whole cluster, slow) |
| `--sampling-target` | 10.0 |  | target standard error (meV) of the conformational σ: the report says how many molecules it needs |
| `--sites` |  |  | _sites.csv of site-disorder: write <out>_sites.csv with the conformational term added |
| `--quiet` |  |  | Less output |
| `--out` |  |  | output prefix |

<a id="cmd-film-couplings"></a>

### `film-couplings`

Transfer integrals of all neighbouring molecules of a film (MD .gro, hosts and guests): EHT on every frame, J distribution per pair type, distance decay, off-diagonal disorder Σ, dynamic disorder of J (σ_J/⟨J⟩, ⟨J⟩²/⟨J²⟩), DFT calibration; pair CSV for KMC

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | film structure(s); several frames give the dynamic disorder |
| `--species` (required) |  |  | as in film-sites |
| `--res` |  |  | residues whose pairs are computed (default: all) |
| `--frames` |  |  | last N frames of each .gro (0 = all) |
| `--cutoff` | 4.0 |  | neighbour criterion: shortest heavy-atom distance / Å |
| `--geometry` | auto | auto, qm, md | auto: qm for rigid molecules, md for flexible ones (RMSD to the reference > 0.5 Å); qm: superposed reference geometry (packing only); md: MD coordinates (needs H atoms) |
| `--pi` |  |  | use the highest occupied / lowest empty π orbitals |
| `--orbitals` | 1 |  | frontier orbitals per molecule: J = √(ΣJ_ij²/n²) over HOMO…HOMO-(n-1) (LUMO…LUMO+(n-1)); 2 for molecules with two weakly coupled chromophores (TAPC) |
| `--max-pairs` |  |  | pairs sampled per frame (0 = all) |
| `--z-period` | none |  | z periodicity: none (slab), box (3D-periodic MD box), auto (stack the film: thickness + mean spacing) or a period in Å; same value in site-disorder and film-couplings |
| `--trim-z` |  |  | drop molecules within this distance (Å) of the top and bottom of the film (before stacking); same value in site-disorder and film-couplings |
| `--pairs` |  |  | read the pairs CSV of an earlier run instead of computing |
| `--export-dimers` |  |  | folder for Gaussian projection inputs of representative pairs |
| `--full-dft` |  |  | export every enumerated Gaussian pair to a new directory and seal inputs |
| `--calib-pairs` | 20 |  | number of pairs for --export-dimers |
| `--level` |  |  | method/basis of the dimer inputs (default B3LYP/6-31G(d); ADF: PW91/TZP) |
| `--engine` | gaussian | gaussian, adf | reference couplings of --export-dimers: gaussian (projection method) or adf (fragment method) |
| `--nproc` | 8 |  | %nprocshared of the dimer inputs |
| `--mem` | 8GB |  | %mem of the dimer inputs |
| `--calibrate` |  |  | folder of finished dimer jobs: J_DFT ≈ k·J_EHT per carrier |
| `--calib-no-replace` |  |  | use k·J_EHT also for the reference pairs |
| `--scale-h` |  |  | manual hole scale factor k |
| `--scale-e` |  |  | manual electron scale factor k |
| `--quiet` |  |  | Less output |
| `--out` |  |  | prefix of the outputs (default film_couplings) |

<a id="cmd-film-kmc"></a>

### `film-kmc`

Mobility of a film from computed site energies (site-disorder) and couplings (film-couplings): MLJ / Marcus / Miller–Abrahams rates, exact zero-field solution of the periodic network, ablations (no energetic disorder, no spatial correlation), KMC with field

Usage: `mobility_tool film-kmc [-h] --sites SITES --pairs PAIRS [--lam LAM [LAM ...]] [--lambda-json LAMBDA_JSON] [--outer-auto] [--outer-temperature OUTER_TEMPERATURE] [--lam-out LAM_OUT] [--rate {mlj,mlj2,mlj0,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--hw HW] [--gas [GAS ...]] [--carriers {hole,electron} [{hole,electron} ...]] [--temperatures [TEMPERATURES ...]] [--nondispersive] [--nd-neff ND_NEFF] [--nd-temps ND_TEMPS [ND_TEMPS ...]] [--frame-mode {average,each}] [--trim TRIM] [--temperature TEMPERATURE] [--fields [FIELDS ...]] [--kmc] [--tof-thickness [TOF_THICKNESS ...]] [--tof-fields [TOF_FIELDS ...]] [--tof-depth TOF_DEPTH] [--tof-no-transient] [--sclc-thickness [SCLC_THICKNESS ...]] [--sclc-voltages [SCLC_VOLTAGES ...]] [--sclc-fracs [SCLC_FRACS ...]] [--eps-r EPS_R] [--sclc-barrier SCLC_BARRIER] [--trap-fraction TRAP_FRACTION] [--trap-conc TRAP_CONC] [--trap-depth TRAP_DEPTH] [--trap-width TRAP_WIDTH] [--trap-seed TRAP_SEED] [--rc RC] [--site-json SITE_JSON] [--verbose] [--walkers WALKERS] [--hops HOPS] [--seed SEED] [--no-error-range] [--no-auto-range] [--out OUT] [--qc-out QC_OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--sites` (required) |  |  | _sites.csv of site-disorder (cation and/or anion energies) |
| `--pairs` (required) |  |  | _pairs.csv of film-couplings (same film and --species) |
| `--lam` |  |  | internal reorganization energy / eV: one value, or RES=value per species (λ of a pair = mean of the two); overrides --lambda-json |
| `--lambda-json` |  |  | film-lambda JSON: λ_int split into quantum / classical parts per species, λ_out, gas-phase IP / EA |
| `--outer-auto` |  |  | Use equilibrium rigid QM sites to estimate outer lambda from contacts. Requires --lam |
| `--outer-temperature` | 300.0 |  | Temperature of the equilibrium MD used by --outer-auto / K, independent of the transport temperature |
| `--lam-out` |  |  | outer-sphere reorganization energy / eV (default: from --lambda-json, else 0) |
| `--rate` | mlj | mlj, mlj2, mlj0, marcus, miller | hopping-rate model (mlj0: the T = 0 Jortner form of the literature, violates detailed balance; for comparison only) |
| `--lam-split` |  |  | with --rate mlj2: the two halves of the four-point reorganization energy per species, RES=λ1,λ2 (eV; λ1 neutral, λ2 ion relaxation); species not listed take the four-point λ1, λ2 of --lambda-json, else λ1 = λ2 |
| `--hw` | 0.2 |  | effective quantum mode of MLJ / eV |
| `--gas` |  |  | gas-phase levels when hosts and guests are mixed, e.g. HST:IP=6.1,EA=1.9 GST:IP=5.6,EA=2.6 |
| `--carriers` | ['hole', 'electron'] | hole, electron | carriers to compute |
| `--temperatures` |  |  | μ(T): temperatures / K for the exact zero-field mobility of the frozen film, fitted like experiments (GDM / correlated σ, Arrhenius E_a), e.g. 200 225 250 275 300 325 350 |
| `--nondispersive` |  |  | also extrapolate the mobility of the non-dispersive (large-system) limit: the frozen film is solved at 300–1000 K, the lowest five temperatures with at least --nd-neff effectively occupied sites are fitted with ln μ = a − (2σ/3kT)² and extrapolated to --temperature and --temperatures (Lukyanov and Andrienko 2010; Mondal et al. 2021). For films in which few sites are effectively occupied at room temperature |
| `--nd-neff` | 20.0 |  | --nondispersive: effective number of occupied sites from which a temperature counts as non-dispersive |
| `--nd-temps` |  |  | --nondispersive: temperatures / K of the scan (default 300 350 … 1000) |
| `--frame-mode` | average | average, each | average: ⟨E⟩ per molecule and ⟨J²⟩ per pair over the frames; each: every frame separately |
| `--trim` |  |  | drop molecules within this distance (Å) of the film surfaces |
| `--temperature` | 300.0 |  | temperature / K |
| `--fields` |  |  | fields (V/cm) for the exact stationary mobility along x and y, e.g. 1e4 1e5 3e5 |
| `--kmc` |  |  | also run KMC (zero field and --fields) as a check |
| `--tof-thickness` |  |  | TOF across the film: device thicknesses / nm (needs a z-periodic network: --z-period in site-disorder and film-couplings) |
| `--tof-fields` |  |  | TOF fields / V cm⁻¹ (default 1e5) |
| `--tof-depth` | 10.0 |  | depth of the injection layer / Å |
| `--tof-no-transient` |  |  | only the first-passage moments (fast; no I(t)) |
| `--sclc-thickness` |  |  | SCLC single-carrier devices: thicknesses / nm (μ(F, n) from the mean-field master equation, drift–diffusion J–V, Mott–Gurney / Murgatroyd extraction; needs a z-periodic network) |
| `--sclc-voltages` |  |  | voltages / V (default 0.1–20, 14 points) |
| `--sclc-fracs` |  |  | occupation fractions n/N of the μ(F, n) table (default 1e-6 1e-5 1e-4 1e-3 1e-2 5e-2); the table is also written to <out>_mu_n.csv |
| `--eps-r` | 3.0 |  | relative permittivity of the film (assumed) |
| `--sclc-barrier` | 0.2 |  | contact Fermi level below the centre of the DOS / eV |
| `--trap-fraction` |  |  | analysis: this fraction of the molecules becomes trap sites (impurities) at ⟨ε⟩ − --trap-depth; the network is solved with them (needs ≥ 1 trap site) |
| `--trap-conc` |  |  | analysis: dilute extrinsic traps / cm⁻³ (e.g. 1e16) in equilibrium with the network: trap-limited zero-field μ and the trap charge in the SCLC device (needs --site-json and a z-periodic network) |
| `--trap-depth` |  |  | trap depth below the centre of the DOS / eV |
| `--trap-width` |  |  | Gaussian width of the trap levels / eV |
| `--trap-seed` | 1 |  | random choice of the trap sites (--trap-fraction) |
| `--rc` |  |  | SCLC: series contact resistance / Ω cm²; J–V and the extraction also on V + J·R_c |
| `--site-json` |  |  | site-disorder JSON (cell size for the site density; default: next to --sites) |
| `--verbose` |  |  | print the progress of the μ(F, n) table |
| `--walkers` | 1000 |  | KMC carriers |
| `--hops` | 5000 |  | KMC hops per carrier |
| `--seed` | 1 |  | random seed |
| `--no-error-range` |  |  | do not compute and print the numerical error range of the mobility (it is given by default) |
| `--no-auto-range` |  |  | do not run the non-dispersive extrapolation automatically when fewer than 20 sites are effectively occupied (by default the result is then reported as a range, direct – extrapolated) |
| `--out` |  |  | prefix of the JSON (default film_kmc) |
| `--qc-out` |  |  | QC output prefix (.qc.json and .qc.html) |

<a id="cmd-film-lambda"></a>

### `film-lambda`

Reorganization energies for film-kmc: internal λ per species from the batch folders (four-point with 08–11, else harmonic from 01 and 04 / 05), split into a quantum mode and a classical part for MLJ, gas-phase IP / EA; outer λ from the fluctuation of the energy gap of neighbouring molecules over MD frames

Usage: `mobility_tool film-lambda [-h] --species SPECIES [SPECIES ...] [--sites SITES] [--pairs PAIRS] [--cutoff-cm CUTOFF_CM] [--min-frames MIN_FRAMES] [--temperature TEMPERATURE] [--charged-sites CHARGED_SITES] [--charged-mol CHARGED_MOL] [--charged-carrier {hole,electron}] [--shell SHELL] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--species` (required) |  |  | RESNAME=batch folder (as in film-sites) |
| `--sites` |  |  | site-disorder _sites.csv of equilibrium MD frames (for λ_out) |
| `--pairs` |  |  | film-couplings _pairs.csv of the same frames (for λ_out) |
| `--cutoff-cm` | 1000.0 |  | modes above this frequency (cm⁻¹) form the quantum mode of MLJ |
| `--min-frames` | 5 |  | frames a pair must be present in for λ_out |
| `--temperature` | 300.0 |  | temperature of the MD / K |
| `--charged-sites` |  |  | site-disorder _sites.csv of MD frames in which one molecule carries the charge (same molecule numbering as --sites): two-ensemble λ_out and first-shell distances, compared with linear response |
| `--charged-mol` |  |  | number of the charged molecule (column mol) |
| `--charged-carrier` | hole | hole, electron | charge of the charged MD (hole: cation, electron: anion) |
| `--shell` | 8.0 |  | neighbours of the charged molecule: centroid distance / Å |
| `--out` |  |  | prefix of the JSON (default film_lambda) |

<a id="cmd-film-workflow"></a>

### `film-workflow`

Write run_film.bat (Windows, GBK): site-disorder → film-couplings → film-lambda → film-kmc for one film; finished steps are skipped

Usage: `mobility_tool film-workflow [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] [--lambda-species [LAMBDA_SPECIES ...]] [--outdir OUTDIR] [--prefix PREFIX] [--frames FRAMES] [--z-period Z_PERIOD] [--trim-z TRIM_Z] [--radius RADIUS] [--r-dd R_DD] [--jobs JOBS] [--gas [GAS ...]] [--rate {mlj,mlj2,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--fields [FIELDS ...]] [--tof-thickness [TOF_THICKNESS ...]] [--tof-fields [TOF_FIELDS ...]] [--sclc-thickness [SCLC_THICKNESS ...]] [--eps-r EPS_R] [--sclc-barrier SCLC_BARRIER] [--preset [{sclc-oled,tof-typical} ...]] [--temperature TEMPERATURE] [--python PYTHON] [--mobilis-dir MOBILIS_DIR] [--orbitals ORBITALS] [--calib-dir CALIB_DIR] [--conf-dir CONF_DIR] [--conf-model {auto,map,gauss,combined}] [--experiment {,tof,sclc}] [--thickness THICKNESS] [--voltages [VOLTAGES ...]] [--nopause]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | film structure(s) (equilibrium MD frames) |
| `--species` (required) |  |  | RESNAME=batch folder, as in film-sites |
| `--lambda-species` |  |  | batch folders for film-lambda if different from --species |
| `--outdir` | . |  | folder for run_film.bat |
| `--prefix` | film |  | prefix of all result files |
| `--frames` |  |  | last N frames of each .gro (0 = all) |
| `--z-period` | none |  | none, box, auto or a period in Å (needed for TOF / SCLC) |
| `--trim-z` |  |  | drop molecules within this distance (Å) of the surfaces |
| `--radius` | 20.0 |  | cluster radius of the site energies / Å |
| `--r-dd` | 10.0 |  | dipole–dipole cutoff of the sparse solver / Å |
| `--jobs` | 1 |  | worker processes of site-disorder (about the number of physical cores of the machine that runs the batch file) |
| `--gas` |  |  | gas-phase levels (default: from film-lambda), e.g. HST:IP=6.1,EA=1.8 |
| `--rate` | mlj | mlj, mlj2, marcus, miller | hopping-rate model (mlj2: neutral and ion frequencies per species from the λ1, λ2 of film-lambda) |
| `--lam-split` |  |  | with --rate mlj2: RES=λ1,λ2 per species instead of the values of film-lambda |
| `--fields` | [100000.0] |  | fields of the exact in-plane mobility / V cm⁻¹ |
| `--tof-thickness` |  |  | TOF device thicknesses / nm |
| `--tof-fields` |  |  | TOF fields / V cm⁻¹ |
| `--sclc-thickness` |  |  | SCLC device thicknesses / nm |
| `--eps-r` |  |  | relative permittivity for SCLC (assumed; default 3.0) |
| `--sclc-barrier` |  |  | contact barrier for SCLC / eV (assumed; default 0.2) |
| `--preset` |  | sclc-oled, tof-typical | experimental conditions: tof-typical (TOF 1 and 3 μm, 1e5–1e6 V/cm), sclc-oled (SCLC 100 and 200 nm, ε_r 3.0, barrier 0.2 eV); options given explicitly take precedence |
| `--temperature` | 300.0 |  | temperature / K |
| `--python` | python |  | Python command on the Windows machine |
| `--mobilis-dir` |  |  | folder of Mobilis if it is not installed (sets external program) |
| `--orbitals` | 1 |  | frontier orbitals per molecule of film-couplings (2 for two-chromophore molecules such as TAPC) |
| `--calib-dir` |  |  | finished dimer jobs of film-couplings --export-dimers: calibrate the couplings in step 2 |
| `--conf-dir` |  |  | finished single points of site-conf --export: add the conformational site-energy disorder (extra step; film-kmc uses <prefix>_conf_sites.csv) |
| `--conf-model` | auto | auto, map, gauss, combined | with --conf-dir: model of the conformational term, see site-conf |
| `--experiment` |  | , tof, sclc | extra step film-network: mobility of large networks at the field and carrier density of a time-of-flight (tof) or space-charge-limited current (sclc) measurement |
| `--thickness` |  |  | film thickness of the measurement / nm, e.g. 1200 |
| `--voltages` |  |  | applied voltages / V (minus the built-in voltage) of --experiment; else --fields is used |
| `--nopause` |  |  | no pause at the end (for queues) |

<a id="cmd-film-exciton"></a>

### `film-exciton`

Exciton hopping between the emitters of a doped film: Förster (S1) and Dexter (T1, superexchange of EHT couplings) rates, KMC diffusion, diffusion lengths and the diffusion-limited annihilation constants for rolloff

Usage: `mobility_tool film-exciton [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] --guest GUEST [--sites SITES] [--mu-s1 MU_S1] [--frames FRAMES] [--r-forster R_FORSTER] [--r-dexter R_DEXTER] [--n-refr N_REFR] [--de-ct DE_CT] [--lam-s LAM_S] [--lam-t LAM_T] [--tau-s TAU_S] [--tau-t TAU_T] [--capture CAPTURE] [--temp TEMP] [--walkers WALKERS] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | film structure(s) |
| `--species` (required) |  |  | as in film-sites |
| `--guest` (required) |  |  | residue name of the emitter |
| `--sites` |  |  | film-sites JSON (site energies of the emitters) |
| `--mu-s1` |  |  | S1 transition dipole: Gaussian TD output of the emitter (same atom order) or 'x,y,z' in a.u. of the reference frame |
| `--frames` |  |  | last N frames of each .gro (0 = all) |
| `--r-forster` | 40.0 |  | cutoff of the dipole couplings / Å |
| `--r-dexter` | 7.0 |  | shortest heavy-atom distance for Dexter pairs / Å |
| `--n-refr` | 1.7 |  | refractive index (screening 1/n²) |
| `--de-ct` | 1.0 |  | charge-transfer state above T1 for the superexchange / eV |
| `--lam-s` | 0.1 |  | reorganization energy of S1 transfer / eV |
| `--lam-t` | 0.15 |  | reorganization energy of T1 transfer / eV |
| `--tau-s` | 5.0 |  | S1 lifetime / ns |
| `--tau-t` | 30.0 |  | T1 (delayed) lifetime / μs |
| `--capture` | 1.0 |  | capture radius of the annihilation / nm |
| `--temp` | 300.0 |  | Temperature / K |
| `--walkers` | 2000 |  | Number of KMC walkers |
| `--out` |  |  | prefix of the JSON (default film_exciton) |

<a id="cmd-omega-gen"></a>

### `omega-gen`

Optimal tuning of the range separation ω (IP tuning): Gaussian single points of the neutral molecule, cation and anion over a grid of ω (IOp 3/107, 3/108)

Usage: `mobility_tool omega-gen [-h] --name NAME [--outdir OUTDIR] [--omegas OMEGAS] [--functional FUNCTIONAL] [--basis BASIS] [--solvent SOLVENT] [--eps EPS] [--eps-inf EPS_INF] [--charge CHARGE] [--mult MULT] [--nproc NPROC] [--mem MEM] geom`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `geom` (required) |  |  | structure (usually the S0 minimum): fchk, log, xyz, gjf, pdb, CIF |
| `--name` (required) |  |  | molecule name (folder and file prefix) |
| `--outdir` | omega_tuning |  | folder of the job set |
| `--omegas` | 0.08:0.30:0.02 |  | ω grid / bohr⁻¹: start:stop:step or a list |
| `--functional` | wb97xd |  | range-separated functional (wb97xd, lc-wpbe, cam-b3lyp ...) |
| `--basis` | 6-31g(d) |  | Basis set |
| `--solvent` |  |  | PCM solvent (normally tuning is done in the gas phase) |
| `--eps` |  |  | PCM with a generic dielectric constant instead of a named solvent, e.g. 3 for an organic film (screened tuning) |
| `--eps-inf` |  |  | optical dielectric constant of the generic PCM (default: equal to --eps) |
| `--charge` |  |  | Molecular charge (default 0) |
| `--mult` | 1 |  | Spin multiplicity of the neutral molecule (default 1) |
| `--nproc` | 32 |  | %nprocshared |
| `--mem` | 40GB |  | %mem |

<a id="cmd-omega-read"></a>

### `omega-read`

Read the ω-tuning outputs: J(ω) = sqrt[(ε_HOMO(N) + IP)² + (ε_HOMO(N+1) + EA)²], optimal ω, figure and the IOp for the following jobs

Usage: `mobility_tool omega-read [-h] [--functional FUNCTIONAL] [--basis BASIS] [--charge CHARGE] [--j-form {l2,l1}] [--out OUT] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | folder with the *_wNNNN.out files |
| `--functional` | wb97xd |  | as in omega-gen (only for the printed --method string) |
| `--basis` | 6-31g(d) |  | as in omega-gen |
| `--charge` |  |  | charge of the neutral species |
| `--j-form` | l2 | l2, l1 | J = sqrt(J_IP² + J_EA²) (l2) or \|J_IP\| + \|J_EA\| (l1, as in Lin 2021) |
| `--out` |  |  | prefix of the figure and JSON (default: <folder>/omega_tuning) |

<a id="cmd-reopt-gen"></a>

### `reopt-gen`

Re-optimization input for a Gaussian opt+freq output with imaginary frequencies: start displaced along the imaginary mode(s), opt=(readfc,tight); nosymm when the optimization kept a symmetry that the imaginary mode breaks (symmetric saddle)

Usage: `mobility_tool reopt-gen [-h] [--amp AMP] [--reverse] [--calcfc] [--nproc NPROC] [--mem MEM] [--outdir OUTDIR] outputs [outputs ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `outputs` (required) |  |  | Gaussian opt+freq outputs (.log / .out) |
| `--amp` | 0.1 |  | largest atomic displacement / Å |
| `--reverse` |  |  | displace in the opposite direction |
| `--calcfc` |  |  | compute the force constants (the old chk is not available) |
| `--nproc` |  |  | %nprocshared (default: as in the output) |
| `--mem` |  |  | %mem (default: as in the output) |
| `--outdir` |  |  | folder of the new inputs (default: next to each output) |

<a id="cmd-inline-geom"></a>

### `inline-geom`

Rewrite Gaussian inputs that read a checkpoint (%oldchk + geom=check, guess=read, opt=readfc) with the geometry written out, taken from the output (.log / .out) or .fchk of the job %oldchk points to: the job no longer needs the chk and can run on any machine

Usage: `mobility_tool inline-geom [-h] [--source SOURCE] [--calcfc] [--outdir OUTDIR] [--in-place] inputs [inputs ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `inputs` (required) |  |  | Gaussian inputs (.gjf / .com) |
| `--source` |  |  | output or fchk to take the geometry from (default: the file named like the %oldchk next to the input) |
| `--calcfc` |  |  | opt=readfc → calcfc (default: readfc is dropped) |
| `--outdir` |  |  | folder of the new inputs (same file names) |
| `--in-place` |  |  | overwrite the inputs (default: <name>_nochk.gjf) |

<a id="cmd-batch1-gen"></a>

### `batch1-gen`

First batch of Gaussian jobs for one molecule (S0, S1, T1, cation, anion opt+freq) from a CIF (first host molecule), xyz, gjf or output; GBK Windows scripts

Usage: `mobility_tool batch1-gen [-h] --name NAME [--outdir OUTDIR] [--states STATES] [--nproc NPROC] [--mem MEM] [--method METHOD] [--solvent SOLVENT] [--keep-symmetry] [--transport] [--newline {crlf,lf}] [--xqc] geom`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `geom` (required) |  |  | structure: CIF, xyz, gjf, pdb, Gaussian log / fchk, ORCA hess |
| `--name` (required) |  |  | molecule name (folder and file prefix) |
| `--outdir` | gaussian_jobs |  | folder of the job set |
| `--states` | S0,S1,T1,cation,anion |  | states to optimize |
| `--nproc` | 32 |  | %nprocshared |
| `--mem` | 40GB |  | %mem |
| `--method` | b3lyp |  | b3lyp (B3LYP-D3BJ), pbe0, wb97xd, cam-b3lyp, m062x (all 6-31G(d)) or a Gaussian method such as 'wb97xd/def2svp' |
| `--solvent` |  |  | implicit solvent (Gaussian PCM), e.g. toluene; carried into batch2-gen and the ORCA inputs (CPCM) |
| `--keep-symmetry` |  |  | do not add nosymm when the start structure is symmetric (inversion, C2 or mirror through the centre of mass) |
| `--transport` |  |  | write the charge-transport set instead: S0 and ion optimizations, four-point single points, polarizability and CHELPG charges (01, 04, 05, 08–12, 17, 20, 21; later jobs read the structure from the previous chk) |
| `--newline` | crlf | crlf, lf | line endings of the transport inputs (lf for Linux clusters) |
| `--xqc` |  |  | --transport: scf=xqc in the ion jobs (04, 05, 08, 09, 20, 21), for molecules with near-degenerate frontier orbitals whose ion SCF oscillates (two or three weakly coupled units, e.g. mCP, MTDATA) |

<a id="cmd-bench-gen"></a>

### `bench-gen`

Benchmark set of the rates (anthracene k_r/k_ISC, azulene k_IC, benzophenone k_ISC, 4CzIPN and DABNA-type TADF): job folders, reference values with sources, scripts

Usage: `mobility_tool bench-gen [-h] [--outdir OUTDIR] [--add ADD [ADD ...]] [--nproc NPROC] [--mem MEM]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--outdir` | bench |  | benchmark folder |
| `--add` |  |  | more molecules NAME=structure (CIF / xyz), e.g. 4CzIPN=4CzIPN.cif |
| `--nproc` | 32 |  | %nprocshared |
| `--mem` | 40GB |  | %mem |

<a id="cmd-bench-run"></a>

### `bench-run`

Evaluate the benchmark: tadf for every finished molecule, table of calculated vs measured rates (log10 ratio) and published TVCF values

Usage: `mobility_tool bench-run [-h] [--T T] [--out OUT] root`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `root` (required) |  |  | benchmark folder (bench-gen) |
| `--T` | 300.0 |  | temperature / K |
| `--out` |  |  | JSON / markdown prefix |

<a id="cmd-series"></a>

### `series`

Multi-crystal summary from optoel JSON files: table (csv, markdown), four-panel figure, Spearman correlation with measured values

Usage: `mobility_tool series [-h] [--exp EXP] [--out OUT] json [json ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `json` (required) |  |  | optoel --out JSON files (one per crystal) |
| `--exp` |  |  | measured values: csv with name, PLQY_exp, kRISC_exp, peak_exp_nm, fwhm_exp_nm, mu_h_exp, mu_e_exp |
| `--out` | series |  | prefix of the output files (.csv, .md, .png) |

<a id="cmd-outcouple"></a>

### `outcouple`

OLED outcoupling and EQE: dipole emission in the device stack (plane-wave expansion), air / substrate / waveguide / SPP channels, Purcell factor, η_out(Θ), EQE = γ η_exc η_out with the TADF kinetics or the PLQY

Usage: `mobility_tool outcouple [-h] --stack STACK [--theta THETA] [--theta-json THETA_JSON] [--lam LAM] [--spectrum SPECTRUM] [--z Z] [--nk NK [NK ...]] [--plqy PLQY] [--tadf TADF] [--gamma GAMMA] [--singlet-fraction SINGLET_FRACTION] [--exp-eqe EXP_EQE] [--name NAME] [--scan-theta] [--out OUT] [--plot PLOT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--stack` (required) |  |  | device stack from the substrate: 'glass / ITO 100 / HATCN 5 / NPB 30 / EML 20 / … / LiF 0.5 / Al' (nm; one layer named EML) or a text file with it |
| `--theta` |  |  | horizontal dipole ratio Θ (default 2/3, isotropic) |
| `--theta-json` |  |  | Θ from theta --out |
| `--lam` |  |  | emission wavelength / nm (instead of --spectrum) |
| `--spectrum` |  |  | PL / EL spectrum (two columns, nm or eV) for spectral averaging |
| `--z` | 0.2,0.5,0.8 |  | emitter positions in the EML (fractions from the substrate side), averaged |
| `--nk` |  |  | measured optical constants: NAME=file (λ nm, n, k) |
| `--plqy` |  |  | PLQY of the film (without --tadf) |
| `--tadf` |  |  | tadf --out JSON: k_r, k_IC, k_ISC, k_RISC, k_nr(T1) → η_exc with the Purcell effect |
| `--gamma` | 1.0 |  | charge balance factor γ |
| `--singlet-fraction` |  |  | fraction of the excitons formed as singlets (spin statistics 0.25); several values separated by commas give a scan. With --tadf it enters the kinetics; without --tadf the emitter is treated as fluorescent (χ = singlet fraction) |
| `--exp-eqe` |  |  | measured EQE_max / % (for comparison) |
| `--name` |  |  | emitter / device name (for eqe-series) |
| `--scan-theta` |  |  | η_out and EQE for Θ = 0.6 … 1.0 |
| `--out` |  |  | JSON with all results |
| `--plot` |  |  | PNG: power spectrum K(u) and the channels |

<a id="cmd-theta"></a>

### `theta`

Horizontal dipole ratio Θ of the S1→S0 transition dipole: in a film (MD structure / frames, e.g. film-run), on a crystal facet (hkl) or from an order parameter

Usage: `mobility_tool theta [-h] [--log LOG] [--state STATE] [--film FILM] [--resname RESNAME] [--fit-atoms FIT_ATOMS] [--max-rmsd MAX_RMSD] [--zmin ZMIN] [--zmax ZMAX] [--cif CIF] [--hkl HKL] [--S S] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--log` |  |  | Gaussian TD log (S1 optimization): transition dipole and geometry |
| `--state` | 1 |  | excited state of the transition dipole |
| `--film` |  |  | film structure / frames (.gro / .pdb), normal = z |
| `--resname` |  |  | residue name of the emitter in --film |
| `--fit-atoms` |  |  | atom numbers (1-based, e.g. 1-24) of the rigid core used to orient flexible molecules (default: heavy atoms) |
| `--max-rmsd` | 1.5 |  | largest fit RMSD / Å accepted for --film (default 1.5) |
| `--zmin` |  |  | only molecules with centroid z ≥ zmin / Å |
| `--zmax` |  |  | only molecules with centroid z ≤ zmax / Å |
| `--cif` |  |  | crystal (CIF) for facet orientations |
| `--hkl` |  |  | contact plane, e.g. 001 or 1,0,-1 (default: scan of low-index facets) |
| `--S` |  |  | order parameter S → Θ = (2 − 2S)/3 |
| `--out` |  |  | JSON (for outcouple --theta-json) |

<a id="cmd-film-setup"></a>

### `film-setup`

Vapour-deposition MD of a doped film (GROMACS): host(s) and emitter in the doping ratio deposited batch by batch on a frozen substrate; writes the force field, mdp, recipe and run_film.bat

Usage: `mobility_tool film-setup [-h] --guest-itp GUEST_ITP --guest-geom GUEST_GEOM [--host-itp [HOST_ITP ...]] [--host-geom [HOST_GEOM ...]] [--host-ratio HOST_RATIO] [--wt WT] [--n N] [--box BOX] [--per-cycle PER_CYCLE] [--cycle-ps CYCLE_PS] [--T-sub T_SUB] [--T-final T_FINAL] [--cool-ps COOL_PS] [--T-mol T_MOL] [--v-dep V_DEP] [--final-ps FINAL_PS] [--outdir OUTDIR] [--seed SEED] [--cg] [--nonbond NONBOND] [--dt DT] [--speedup SPEEDUP] [--tg-exp TG_EXP] [--tg-model TG_MODEL] [--insert {random,grid}] [--grid GRID] [--thermostats {1,2}] [--new-cool-ps NEW_COOL_PS] [--seeds SEEDS]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--guest-itp` (required) |  |  | GROMACS itp of the emitter |
| `--guest-geom` (required) |  |  | geometry of the emitter in the itp atom order (fchk / xyz / log / gro) |
| `--host-itp` |  |  | GROMACS itp of the host(s); leave out for a neat film of the --guest molecule (e.g. a transport material) |
| `--host-geom` |  |  | geometries of the host(s), same order |
| `--host-ratio` |  |  | molar ratio of co-hosts, e.g. 1,1 |
| `--wt` | 3.0 |  | emitter concentration / wt% |
| `--n` | 400 |  | number of deposited molecules |
| `--box` | 8,8 |  | lateral box / nm: x,y or one value for a square box |
| `--per-cycle` | 4 |  | molecules per deposition cycle |
| `--cycle-ps` | 100.0 |  | MD time per cycle / ps |
| `--T-sub` | 300.0 |  | substrate (film) temperature / K |
| `--T-final` |  |  | cool to this temperature after the deposition / K (e.g. deposit at 0.85 Tg of the force field from bulk-run, then 300) |
| `--cool-ps` | 1000.0 |  | linear cooling T-sub → T-final / ps |
| `--T-mol` | 500.0 |  | thermal velocities of the arriving molecules / K |
| `--v-dep` | 0.1 |  | approach velocity towards the film / nm ps⁻¹ |
| `--final-ps` | 1000.0 |  | relaxation of the finished film / ps (frames for Θ) |
| `--outdir` | film |  | output directory |
| `--seed` | 1 |  | random seed |
| `--cg` |  |  | coarse-grained film: --guest-itp / --host-itp are CG itps (cg-bonded), --guest-geom / --host-geom the _mapping.json of cg-map |
| `--nonbond` |  |  | [ nonbond_params ] of cg-ibi (nonbond_params.itp), with --cg |
| `--dt` |  |  | time step / ps (default 0.002, with --cg 0.01) |
| `--speedup` |  |  | CG time-scale factor from cg-speedup (reports the effective all-atom time) |
| `--tg-exp` |  |  | measured Tg / K: with --tg-model, T-sub and T-final are scaled to the same T/Tg in the model |
| `--tg-model` |  |  | Tg of the force field or CG model / K (bulk-run, tg-fit) |
| `--insert` | random | random, grid | where new molecules are dropped: random x, y, or grid (above the least filled columns of the box, the film grows evenly) |
| `--grid` | 4 |  | columns per side for --insert grid (4: 4 × 4) |
| `--thermostats` | 1 | 1, 2 | 1: whole film at T-sub; 2: film at T-sub and each new batch cooled from T-mol to T-sub |
| `--new-cool-ps` |  |  | cooling time of a new batch with --thermostats 2 / ps (default: --cycle-ps) |
| `--seeds` | 1 |  | number of independent films (seeds) with the same recipe, in seed_01 … under --outdir |

<a id="cmd-film-run"></a>

### `film-run`

Run (or continue) the deposition prepared by film-setup with GROMACS

Usage: `mobility_tool film-run [-h] [--gmx GMX] [--nt NT] [--max-hours MAX_HOURS] [--no-speed-test] [--cycles CYCLES] [--mdrun-args MDRUN_ARGS] dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | film-setup directory |
| `--gmx` | gmx |  | GROMACS executable |
| `--nt` | auto |  | threads for mdrun; auto: a speed test of about 40 s chooses the count (at most 64 on Windows) |
| `--max-hours` | 168.0 |  | stop after the speed test when the rest of the run would take longer than this many hours (0: no limit) |
| `--no-speed-test` |  |  | start without the speed test (needs a number in --nt); the slow-down guard is off as well |
| `--cycles` |  |  | stop after this many cycles (continue later) |
| `--mdrun-args` |  |  | extra mdrun options, in quotes, e.g. "-pin on -pinoffset 0" (several runs on one machine: a different -pinoffset each) |

<a id="cmd-bulk-setup"></a>

### `bulk-setup`

Amorphous bulk reference of a force field (GROMACS): n molecules packed loosely, melted, compressed, cooled; the glass density to compare films with (film-density --bulk)

Usage: `mobility_tool bulk-setup [-h] --itp ITP [ITP ...] --geom GEOM [GEOM ...] [--n N] [--T T] [--T-melt T_MELT] [--rho0 RHO0] [--melt-ps MELT_PS] [--cool-ps COOL_PS] [--prod-ps PROD_PS] [--outdir OUTDIR] [--seed SEED]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--itp` (required) |  |  | external program itp file(s) |
| `--geom` (required) |  |  | geometries in the itp atom order (fchk / xyz / log / gro), same order as --itp |
| `--n` | 100 |  | number of molecules, one per itp (e.g. 90,10) |
| `--T` | 300.0 |  | temperature of the glass / K |
| `--T-melt` | 600.0 |  | melt temperature / K |
| `--rho0` | 0.3 |  | density of the initial loose packing / g cm⁻³ |
| `--melt-ps` | 1000.0 |  | compression and melt runs, each / ps |
| `--cool-ps` | 3000.0 |  | linear cooling T-melt → T / ps |
| `--prod-ps` | 2000.0 |  | NPT run at T / ps (density: second half) |
| `--outdir` | bulk |  | output directory |
| `--seed` | 1 |  | random seed |

<a id="cmd-bulk-run"></a>

### `bulk-run`

Run (or continue) the bulk reference prepared by bulk-setup with GROMACS

Usage: `mobility_tool bulk-run [-h] [--gmx GMX] [--nt NT] [--max-hours MAX_HOURS] [--no-speed-test] [--mdrun-args MDRUN_ARGS] dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `dir` (required) |  |  | bulk-setup directory |
| `--gmx` | gmx |  | GROMACS executable |
| `--nt` | auto |  | threads for mdrun; auto: a speed test of about 40 s chooses the count (at most 64 on Windows) |
| `--max-hours` | 168.0 |  | stop after the speed test when the rest of the run would take longer than this many hours (0: no limit) |
| `--no-speed-test` |  |  | start without the speed test (needs a number in --nt); the slow-down guard is off as well |
| `--mdrun-args` |  |  | extra mdrun options, in quotes |

<a id="cmd-job-pack"></a>

### `job-pack`

Pack calculations that run for hours on another computer into one folder: MD (bulk-setup / film-setup folders), Gaussian inputs or any Mobilis command, with checks, speed test and continuation

Usage: `mobility_tool job-pack [-h] [--md DIR [DIR ...]] [--gaussian DIR [DIR ...]] [--command TEXT] [--out OUT] [--name NAME] [--frames FRAMES] [--frame-ps FRAME_PS] [--nt NT] [--max-hours MAX_HOURS] [--zip]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--md` |  |  | folders of bulk-setup or film-setup, run one after another |
| `--gaussian` |  |  | folders with Gaussian inputs (.gjf / .com) |
| `--command` |  |  | a Mobilis command in quotes with --out, e.g. "site-disorder --gro film.gro --species NPB=NPB --out npb"; may be given several times |
| `--out` | jobs |  | output folder of the package |
| `--name` |  |  | name of the package (default: the folder name) |
| `--frames` | 20 |  | frames taken from the end of the production run of every bulk-setup folder (0: none) |
| `--frame-ps` | 100.0 |  | distance of these frames / ps |
| `--nt` | auto |  | threads for mdrun; auto: chosen by the speed test |
| `--max-hours` | 168.0 |  | stop when one step would take longer than this many hours (0: no limit) |
| `--zip` |  |  | also write the package as a zip file |

<a id="cmd-job-run"></a>

### `job-run`

Check, speed-test and run a job package; finished steps are skipped, the result package is written only when every step passed its check

Usage: `mobility_tool job-run [-h] [--check] [--nt NT] [--max-hours MAX_HOURS] [--gmx GMX] [--gaussian-dir GAUSSIAN_DIR] [--only ONLY] [--no-speed-test] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | folder written by job-pack |
| `--check` |  |  | only check the inputs and programs and test the MD speed |
| `--nt` |  |  | threads for mdrun or auto (default: as packed) |
| `--max-hours` |  |  | limit for one step / hours, 0: none (default: as packed) |
| `--gmx` |  |  | GROMACS executable (default: the variable GMX, then gmx) |
| `--gaussian-dir` |  |  | folder of g16 (default: the variable G16DIR, then the usual places) |
| `--only` |  |  | only these steps (numbers such as 01 or names, comma-separated) |
| `--no-speed-test` |  |  | start MD without the speed test |

<a id="cmd-film-density"></a>

### `film-density`

Density profile, interior density and voids of a deposited film (.gro); with --bulk the ratio to the bulk reference

Usage: `mobility_tool film-density [-h] [--bulk BULK] [--frame FRAME] [--dz DZ] [--margin MARGIN] [--sub SUB] [--out OUT] gro`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `gro` (required) |  |  | film .gro (film_deposited.gro, final.gro or final_frames.gro) |
| `--bulk` |  |  | bulk.json of bulk-run (reference density) |
| `--frame` | -1 |  | frame of a trajectory .gro (default: last) |
| `--dz` | 0.5 |  | slab thickness of the profile / nm |
| `--margin` | 1.5 |  | interior: this far from the substrate and the top / nm |
| `--sub` | SUB |  | residue name of the substrate |
| `--out` |  |  | JSON |

<a id="cmd-rolloff"></a>

### `rolloff`

Efficiency roll-off of a TADF OLED: steady-state singlet / triplet densities with TTA and STA, EQE(J)/EQE(0), J90 and J50; fit of k_TT to measured points

Usage: `mobility_tool rolloff [-h] [--tadf TADF] [--rates RATES] [--d D] [--F F] [--ktt KTT] [--kst KST] [--eqe0 EQE0] [--exp EXP] [--out OUT] [--plot PLOT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--tadf` |  |  | tadf --out JSON (k_r, k_IC, k_ISC, k_RISC, k_nr(T1)) |
| `--rates` |  |  | or: k_r=1.5e8,k_nrS=1e6,k_isc=3e7,k_risc=1e5,k_nrT=1e3 (s⁻¹) |
| `--d` | 20.0 |  | width of the recombination zone / nm (EML thickness) |
| `--F` | 1.0 |  | Purcell factor (from outcouple) |
| `--ktt` | 1e-12 |  | triplet–triplet annihilation / cm³ s⁻¹ |
| `--kst` | 1e-11 |  | singlet–triplet annihilation / cm³ s⁻¹ |
| `--eqe0` |  |  | EQE at low current / % (scales the curve) |
| `--exp` |  |  | measured points J:EQE (mA cm⁻² : %), e.g. 0.01:30.4,10:24.5 → fit of k_TT (k_ST = 10 k_TT) |
| `--out` |  |  | csv of the curve |
| `--plot` |  |  | PNG of EQE(J) |

<a id="cmd-eqe-series"></a>

### `eqe-series`

EQE decomposition across emitters from outcouple JSON files: Θ, η_out, η_exc, calculated and measured EQE, implied γ·χ; table and figure

Usage: `mobility_tool eqe-series [-h] [--out OUT] [--singlet-fraction SINGLET_FRACTION] [--waterfall] json [json ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `json` (required) |  |  | outcouple --out JSON files (with --name and --exp-eqe) |
| `--out` | eqe_series |  | prefix of the output files (.csv, .md, .png) |
| `--singlet-fraction` |  |  | recompute η_exc with this singlet fraction (JSON files with TADF rates or of fluorescent emitters, written by outcouple 1.70 or later) |
| `--waterfall` |  |  | loss waterfall of every emitter: 100% × γ × χ × Φ_PL × η_out |

<a id="cmd-shape"></a>

### `shape`

Molecular shape descriptors for orientation and linewidth: extents, aspect ratio, planarity; with a TD log the direction of the transition dipole and the Θ of a flat-lying molecule

Usage: `mobility_tool shape [-h] [--state STATE] [--out OUT] files [files ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `files` (required) |  |  | geometries (fchk / xyz / log / gro / pdb); a Gaussian TD log also gives the transition dipole |
| `--state` | 1 |  | excited state of the transition dipole |
| `--out` |  |  | csv |

<a id="cmd-dp-gen"></a>

### `dp-gen`

Strained cells for deformation-potential theory (periodic DFT inputs) and the strain table to fill in

Usage: `mobility_tool dp-gen [-h] [--strains STRAINS] [--axes AXES] [--format {cif,poscar}] [--out OUT] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | Crystal structure (CIF) |
| `--strains` | -1,-0.5,0,0.5,1 |  | strains / %, written as --strains=-1,-0.5,0,0.5,1 |
| `--axes` | a,b,c |  | lattice vectors to strain, e.g. a,b |
| `--format` | cif | cif, poscar | file format of the strained cells |
| `--out` |  |  | prefix of the written files |

<a id="cmd-dp"></a>

### `dp`

Band mobility limited by acoustic phonons (deformation-potential theory): C and E1 from the strain table, Bardeen–Shockley, and Boltzmann transport on the tight-binding band of the crystal

Usage: `mobility_tool dp [-h] [--dim {2,3}] [--size SIZE] [--mass MASS] [--cif CIF] [--cutoff CUTOFF] [--pi] [--kgrid KGRID] [--temp TEMP] [--density DENSITY] [--out OUT] table`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `table` (required) |  |  | strain table: axis, strain, energy_eV, vbm_eV, cbm_eV, volume_A3 (2D: area_A2) |
| `--dim` | 3 | 2, 3 | 3: bulk crystal (C in GPa); 2: monolayer (C in N/m) |
| `--size` |  |  | volume / Å³ (2D: area / Å²) of the unstrained cell, if not in the table |
| `--mass` |  |  | effective mass(es) / m_e for Bardeen–Shockley, one value or one per axis of the table |
| `--cif` |  |  | crystal: tight-binding band from EHT couplings → effective masses and Boltzmann transport |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--pi` |  |  | use the highest occupied / lowest unoccupied π orbitals |
| `--kgrid` | 48 |  | k points per periodic direction for Boltzmann transport |
| `--temp` | 300.0 |  | Temperature / K |
| `--density` | 1e+18 |  | carrier density for the Seebeck coefficient / cm⁻³ (2D: cm⁻²) |
| `--out` |  |  | write the results to this csv file |

<a id="cmd-project"></a>

### `project`

Project files (*.mobilis.json) that keep all settings of a study and run it again: new (from a template), show, check (arguments of every step, nothing is run), run

Usage: `mobility_tool project [-h] [--template {crystal,emitter,optoelectronic,deformation}] [--set NAME=VALUE] [--only ONLY] [--start START] [--keep-going] [--goal {crystal,film,orbital}] [--nodes NODES] [--queue QUEUE] [--capacity CAPACITY] [--ram RAM] [--once] {new,show,check,run,workspace,inspect,resume,fresh,history,enqueue,worker,queue,release} file`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `action` (required) |  | new, show, check, run, workspace, inspect, resume, fresh, history, enqueue, worker, queue, release | Action |
| `file` (required) |  |  | project file, e.g. pentacene.mobilis.json |
| `--template` | crystal | crystal, emitter, optoelectronic, deformation | new: crystal (transport with EHT couplings), emitter (TVCF S1/T1 kinetics) or deformation (deformation-potential band mobility) |
| `--set` |  |  | new / run: set a variable of the project, e.g. --set cif=pentacene.cif |
| `--only` |  |  | run: only these steps (comma-separated names) |
| `--start` |  |  | run: start from this step |
| `--keep-going` |  |  | run: continue after a failed step |
| `--goal` | crystal | crystal, film, orbital | workspace goal |
| `--nodes` |  |  | ordered stage IDs separated by commas |
| `--queue` |  |  | trusted shared directory for enqueue |
| `--capacity` | 1 |  | worker process limit or minimum cores to enqueue |
| `--ram` |  |  | minimum free memory in GiB for enqueue |
| `--once` |  |  | worker: claim at most one job |

<a id="cmd-strain-scan"></a>

### `strain-scan`

Cell scaling (strain) scan: EHT transfer integrals → mobility

Usage: `mobility_tool strain-scan [-h] [--axis {a,b,c,all}] [--range RANGE] [--lam-e LAM_E] [--lam-h LAM_H] [--temp TEMP] [--cutoff CUTOFF] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | Crystal structure (CIF) |
| `--axis` | c | a, b, c, all | Strain axis (a, b, c or all) |
| `--range` | -3:3:1 |  | Strain range start:stop:step in % |
| `--lam-e` | 0.2 |  | Electron reorganization energy / eV |
| `--lam-h` | 0.2 |  | Hole reorganization energy / eV |
| `--temp` | 300 |  | Temperature / K |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |

<a id="cmd-db"></a>

### `db`

Coupling-surface database: store the DFT dimers and transport results of a crystal (add), list the records (list), merge all dimers into one table (export)

Usage: `mobility_tool db [-h] [--project PROJECT] [--cif CIF] [--no-cif] [--ccdc CCDC] [--al AL] [--lambda REORG] [--md-csv MD_CSV] [--validation VALIDATION] [--note NOTE] [--overwrite] [--out OUT] {add,list,export} db [key]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `action` (required) |  | add, list, export | Action |
| `db` (required) |  |  | Database folder |
| `key` (required) |  |  | add: record name of the crystal, e.g. rubrene_605654 |
| `--project` |  |  | add: scan project of the crystal (folder with project.json) |
| `--cif` |  |  | add: crystal structure (cell and space group are stored; the file is copied) |
| `--no-cif` |  |  | add: do not copy the CIF (structures that may not be redistributed) |
| `--ccdc` |  |  | add: CCDC / COD deposition number |
| `--al` |  |  | add: name of the active-learning task (ceds al --name) |
| `--lambda` |  |  | add: reorganization-energy result (<name>_lambda.json) |
| `--md-csv` |  |  | add: result csv of ceds md (pair statistics, mobility against temperature) |
| `--validation` |  |  | add: result csv of ceds validate (surfaces against direct snapshots) |
| `--note` |  |  | add: free text stored in the record |
| `--overwrite` |  |  | add: replace an existing record of the same name |
| `--out` |  |  | export: output csv (default <db>/all_dimers.csv) |

<a id="cmd-photocond"></a>

### `photocond`

Photoconductivity under illumination: exciton generation, Onsager–Braun free-carrier yield, Langevin/trap recombination, steady Δσ or pulse decay

Usage: `mobility_tool photocond [-h] [--md-csv MD_CSV] [--mu-e MU_E] [--mu-h MU_H] --eps EPS [--eb EB] [--et ET] [--eopt EOPT] [--tau-s TAU_S] --wavelength WAVELENGTH --alpha ALPHA [--thickness THICKNESS] [--refl REFL] [--intensity INTENSITY] [--field FIELD] [--temp TEMP] [--fluence FLUENCE] [--zeta ZETA] [--tau-trap TAU_TRAP] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--md-csv` |  |  | result csv of ceds md: μe, μh at --temp |
| `--mu-e` |  |  | electron mobility / cm² V⁻¹ s⁻¹ |
| `--mu-h` |  |  | hole mobility / cm² V⁻¹ s⁻¹ |
| `--eps` (required) |  |  | relative permittivity (polar: Lorentz–Lorenz) |
| `--eb` |  |  | exciton binding energy / eV |
| `--et` |  |  | solid-state transport gap / eV (band edges) |
| `--eopt` |  |  | optical gap / eV (E_b = E_t − E_opt) |
| `--tau-s` | 1000.0 |  | singlet-exciton lifetime / ps (fission, radiative and non-radiative decay; default 1000) |
| `--wavelength` (required) |  |  | excitation wavelength / nm |
| `--alpha` (required) |  |  | absorption coefficient at the wavelength / cm⁻¹ |
| `--thickness` | 100.0 |  | film thickness / nm |
| `--refl` |  |  | reflectance |
| `--intensity` | 0.1 |  | intensity / W cm⁻², one or several values |
| `--field` | 1e5 |  | electric field / V cm⁻¹, one or several values |
| `--temp` | 300.0 |  | temperature / K |
| `--fluence` |  |  | pulse energy density / μJ cm⁻² (adds the decay of Δσ after a pulse) |
| `--zeta` | 1.0 |  | reduction factor of Langevin recombination |
| `--tau-trap` |  |  | trap-assisted (monomolecular) lifetime / ns |
| `--out` |  |  | result csv |

<a id="cmd-exciton"></a>

### `exciton`

Singlet-exciton transport: transition charges (INDO/S–CIS or Gaussian), TrESP couplings, Davydov splitting, Marcus rates, diffusion tensor and length, KMC, thermal fluctuations of the couplings from rigid-body MD

Usage: `mobility_tool exciton [-h] --cif CIF [--cutoff CUTOFF] [--charges CHARGES] [--state STATE] [--active ACTIVE] [--mu MU] [--screening SCREENING] [--n-refr N_REFR] [--write-gjf WRITE_GJF] [--gauss-state GAUSS_STATE] [--method METHOD] [--basis BASIS] [--lambda LAM] [--tau TAU] [--temp TEMP] [--r-max R_MAX] [--kmc KMC] [--n-show N_SHOW] [--md-ps MD_PS] [--md-equil MD_EQUIL] [--supercell SUPERCELL] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--cutoff` | 4.0 |  | contact distance for the dimers / Å (default 4.0) |
| `--charges` | indo |  | 'indo' (in-code INDO/S–CIS, default) or a Gaussian log with Pop=ESP Density=Transition=n |
| `--state` |  |  | INDO/S state index from 0 (default: lowest state with f ≥ 0.05) |
| `--active` | 12 |  | occupied and virtual orbitals in the CIS (default 12 each) |
| `--mu` |  |  | rescale the transition charges to this transition dipole / D |
| `--screening` |  |  | screening factor of the Coulomb coupling (default 1, or 1/n²) |
| `--n-refr` |  |  | refractive index; screening = 1/n² unless --screening is given |
| `--write-gjf` |  |  | only write a Gaussian input for the transition charges (molecule in the frame of this crystal) and stop |
| `--gauss-state` | 1 |  | excited state for --write-gjf (default 1) |
| `--method` | B3LYP |  | Method (functional) |
| `--basis` | 6-31G(d) |  | Basis set |
| `--lambda` | 0.15 |  | exciton reorganization energy / eV |
| `--tau` | 10.0 |  | exciton lifetime / ns |
| `--temp` | 300.0 |  | Temperature / K |
| `--r-max` | 30.0 |  | range of the coupling and lattice sums / Å |
| `--kmc` |  |  | KMC check with this number of excitons (0 = off) |
| `--n-show` | 8 |  | couplings listed |
| `--md-ps` |  |  | MD sampling time / ps (0 = static couplings only) |
| `--md-equil` | 5.0 |  | MD equilibration / ps |
| `--supercell` | 4,3,2 |  | Supercell size (cells per axis) |
| `--out` |  |  | result json |

<a id="cmd-network-audit"></a>

### `network-audit`

Periodic layer audit of CIF files, CEDS history or exported graphs

Usage: `mobility_tool network-audit [-h] --out OUT [--cutoff CUTOFF] [--trials TRIALS] [--loss-limit LOSS_LIMIT] [--replay] [--htau HTAU] [--realizations REALIZATIONS] [--seed SEED] source`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `source` (required) |  |  | CIF file or directory, manifest CSV or networks.json |
| `--out` (required) |  |  | new output directory |
| `--cutoff` | 4.0 |  | CIF minimum-atom distance cutoff in angstrom |
| `--trials` | 5 |  | periodic image tests per carrier |
| `--loss-limit` | 0.05 |  | review threshold for excluded fraction of J squared |
| `--replay` |  |  | recalculate TLT for CEDS_MD records only |
| `--htau` | 5.0 |  | hbar/tau in meV for replay |
| `--realizations` | 16 |  | disorder samples per seed |
| `--seed` | 1 |  | random seed |

<a id="cmd-periodic-tlt"></a>

### `periodic-tlt`

Periodic network dimension and matched 3D vs layer TLT

Usage: `mobility_tool periodic-tlt [-h] --out OUT [--mode {compare,adaptive,full,classify}] [--carrier {both,hole,electron}] [--size SIZE] [--temp TEMP] [--cutoff CUTOFF] [--htau HTAU] [--sigma SIGMA] [--site-mev SITE_MEV] [--realizations REALIZATIONS] [--seed SEED] [--engine {dense,sparse,auto}] [--probes PROBES] [--tail TAIL] source`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `source` (required) |  |  | CIF, folder, history CSV manifest or signed inputs.json |
| `--out` (required) |  |  | new report directory |
| `--mode` | compare | compare, adaptive, full, classify | transport analysis mode |
| `--carrier` | both | both, hole, electron | carrier type |
| `--size` |  |  | cells per axis, min 3, default near 512 total sites |
| `--temp` |  |  | K, default 300 for CIF, fixed at source T for CEDS_MD |
| `--cutoff` | 4.0 |  | CIF atom cutoff in angstrom |
| `--htau` | 5.0 |  | inelastic energy in meV |
| `--sigma` | 0.3 |  | relative EHT bond disorder, MD uses exported widths |
| `--site-mev` |  |  | standard deviation of site energies in meV |
| `--realizations` | 8 |  | disorder samples per seed |
| `--seed` | 1 |  | random seed |
| `--engine` | dense | dense, sparse, auto | auto selects sparse above 1500 sites, dense otherwise |
| `--probes` | 12 |  | random trace probes per realization |
| `--tail` | 16.0 |  | dimensionless propagation cutoff, 10 to 32 |

<a id="cmd-size-scan"></a>

### `size-scan`

Full 3D TLT finite-size and extrapolation diagnostics

Usage: `mobility_tool size-scan [-h] --out OUT [--carrier {both,hole,electron}] [--sizes SIZES] [--seeds SEEDS] [--workers WORKERS] [--tol TOL] [--temp TEMP] [--realizations REALIZATIONS] [--htau HTAU] [--sigma SIGMA] [--site-mev SITE_MEV] [--cutoff CUTOFF] [--engine {dense,sparse,auto}] [--probes PROBES] [--tail TAIL] source`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `source` (required) |  |  | CIF, directory, manifest or signed network JSON |
| `--out` (required) |  |  | reuse the same folder to resume cached blocks |
| `--carrier` | both | both, hole, electron | carrier type |
| `--sizes` |  |  | increasing L, e.g. 4,5,6,7 |
| `--seeds` | [1, 2, 3, 4] |  | comma-separated distinct seeds |
| `--workers` | 1 |  | parallel jobs |
| `--tol` | 0.05 |  | relative tolerance, default .05 |
| `--temp` |  |  | temperature in K |
| `--realizations` | 4 |  | per seed and size |
| `--htau` | 5.0 |  | inelastic energy in meV |
| `--sigma` | 0.3 |  | relative bond fluctuation |
| `--site-mev` |  |  | site standard deviation in meV |
| `--cutoff` | 4.0 |  | cutoff in Angstrom |
| `--engine` | dense | dense, sparse, auto | auto selects sparse above 1500 sites, dense otherwise |
| `--probes` | 12 |  | random trace probes per realization |
| `--tail` | 16.0 |  | dimensionless propagation cutoff, 10 to 32 |

<a id="cmd-sampling-audit"></a>

### `sampling-audit`

Audit molecule selection against matched MD frames

Usage: `mobility_tool sampling-audit [-h] [--column COLUMN] [--res RES] [--draws DRAWS] [--seed SEED] levels sample`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `levels` (required) |  |  | complete site-conf _conf.csv |
| `sample` (required) |  |  | conformers.csv with res,mol,frame |
| `--column` | eHOMO_EHT_eV |  | proxy column in eV |
| `--res` |  |  | one residue name |
| `--draws` | 2000 |  | number of draws |
| `--seed` |  |  | random seed |

<a id="cmd-sampling-read"></a>

### `sampling-read`

Estimate a width from a sealed probability sample

Usage: `mobility_tool sampling-read [-h] [--key {IP,EA,IP_emb,EA_emb}] [--draws DRAWS] [--seed SEED] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | probability sample export |
| `--key` | IP | IP, EA, IP_emb, EA_emb | paired energy to analyze |
| `--draws` | 2000 |  | number of draws |
| `--seed` |  |  | random seed |

<a id="cmd-ref-pairs"></a>

### `ref-pairs`

Match an exported neighbour-pair SQLite table to the Mobilis pair table

Usage: `mobility_tool ref-pairs [-h] --carrier {hole,electron} --distance {nm,A} --squared {eV2,meV2} --id-offset ID_OFFSET --frame-offset FRAME_OFFSET [--tol TOL] model database`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `model` (required) |  |  | Mobilis pairs CSV |
| `database` (required) |  |  | SQLite with pairs and Jeff2h or Jeff2e |
| `--carrier` (required) |  | hole, electron | enabled carrier |
| `--distance` (required) |  | nm, A | reference displacement unit |
| `--squared` (required) |  | eV2, meV2 | squared coupling unit |
| `--id-offset` (required) |  |  | reference minus Mobilis molecule index |
| `--frame-offset` (required) |  |  | reference minus Mobilis frame index |
| `--tol` | 0.01 |  | image displacement tolerance in Angstrom |

<a id="cmd-transport-compare"></a>

### `transport-compare`

Join two normalized CSV files on explicit keys

Usage: `mobility_tool transport-compare [-h] --keys KEYS [KEYS ...] --columns COLUMNS [COLUMNS ...] model reference`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `model` (required) |  |  | Mobilis CSV |
| `reference` (required) |  |  | reference CSV with matched units |
| `--keys` (required) |  |  | unique condition and identity columns |
| `--columns` (required) |  |  | numeric fields in common units |

<a id="cmd-embedding-scan"></a>

### `embedding-scan`

3D permanent Ewald field with a finite self-consistent Thole region

Usage: `mobility_tool embedding-scan [-h] --radii RADII [RADII ...] [--tol TOL] [--iterations ITERATIONS] [--threshold THRESHOLD] [--eta ETA] input`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `input` (required) |  |  | neutral periodic embedding JSON |
| `--radii` (required) |  |  | ordered radii in Angstrom |
| `--tol` | 1e-06 |  | maximum relative residual |
| `--iterations` | 300 |  | maximum solver iterations |
| `--threshold` | 1.0 |  | tolerance on last two energy changes in meV |
| `--eta` | 0.3 |  | Ewald split parameter in inverse Angstrom |

<a id="cmd-dipro-audit"></a>

### `dipro-audit`

Deduplicate and check existing G405-v1 reports

Usage: `mobility_tool dipro-audit [-h] files [files ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `files` (required) |  |  | JSON reports in meV |

<a id="cmd-film-dft-read"></a>

### `film-dft-read`

Collect all projected Gaussian dimers from a sealed full export

Usage: `mobility_tool film-dft-read [-h] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | directory generated by film-couplings --full-dft |

<a id="cmd-film-tail"></a>

### `film-tail`

Spatial disorder and tail transport controls on one orthorhombic bulk graph

Usage: `mobility_tool film-tail [-h] [--carrier {hole,electron}] [--frame FRAME] [--energy {mean,snapshot}] --lam LAM [--temperature TEMPERATURE] [--quantile QUANTILE] [--bin-width BIN_WIDTH] [--draws DRAWS] [--seed SEED] sites pairs`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `sites` (required) |  |  | site-disorder CSV |
| `pairs` (required) |  |  | film-couplings CSV from the same structure |
| `--carrier` | hole | hole, electron | carrier energy convention |
| `--frame` |  |  | fixed graph and position frame |
| `--energy` | mean | mean, snapshot | average energies by molecule or use graph frame |
| `--lam` (required) |  |  | total Marcus reorganization energy in eV |
| `--temperature` | 300 |  | temperature in K |
| `--quantile` | 0.05 |  | lower-tail fraction before ties |
| `--bin-width` | 2 |  | radial shell width in Angstrom |
| `--draws` | 100 |  | permutations per control |
| `--seed` | 42 |  | random seed |

<a id="cmd-film-time"></a>

### `film-time`

Dynamic disorder and low-energy site persistence in a molecular trajectory

Usage: `mobility_tool film-time [-h] [--carrier {hole,electron}] [--quantile QUANTILE] [--dt-ps DT_PS] [--max-lag MAX_LAG] [--draws DRAWS] [--seed SEED] sites`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `sites` (required) |  |  | site-disorder CSV with persistent molecule IDs |
| `--carrier` | hole | hole, electron | carrier energy convention |
| `--quantile` | 0.05 |  | lower-tail quantile |
| `--dt-ps` |  |  | verified spacing between stored frames in ps |
| `--max-lag` |  |  | maximum lag in frames, default min(100, frames minus one) |
| `--draws` | 999 |  | whole-frame permutations, 99 through 10000 |
| `--seed` | 42 |  | random seed |

<a id="cmd-exp-db"></a>

### `exp-db`

Import long-form TOF/SCLC observations into a new SQLite snapshot

Usage: `mobility_tool exp-db [-h] [--base BASE] measurements`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `measurements` (required) |  |  | experimental points CSV |
| `--base` |  |  | previous SQLite database file |

<a id="cmd-exp-freeze"></a>

### `exp-freeze`

Freeze a scaffold-separated mobility prediction plan before evaluation

Usage: `mobility_tool exp-freeze [-h] --model-id MODEL_ID [--model-file MODEL_FILE] [--temp-tol TEMP_TOL] [--field-tol FIELD_TOL] [--thickness-tol THICKNESS_TOL] registry predictions`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `registry` (required) |  |  | material registry CSV |
| `predictions` (required) |  |  | predicted mobility CSV |
| `--model-id` (required) |  |  | model version |
| `--model-file` |  |  | optional model file |
| `--temp-tol` |  |  | absolute temperature tolerance in K |
| `--field-tol` |  |  | absolute field tolerance in V/cm |
| `--thickness-tol` |  |  | absolute thickness tolerance in nm |

<a id="cmd-exp-validate"></a>

### `exp-validate`

Compare frozen predictions with matched experimental observations

Usage: `mobility_tool exp-validate [-h] [--draws DRAWS] [--seed SEED] frozen database`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `frozen` (required) |  |  | frozen.json in original archive |
| `database` (required) |  |  | experimental SQLite database file |
| `--draws` | 2000 |  | material bootstrap draws from 100 to 50000 |
| `--seed` | 42 |  | bootstrap seed |

<a id="cmd-film-ip-export"></a>

### `film-ip-export`

Sample an MD trajectory and prepare four vertical-IP jobs per conformer

Usage: `mobility_tool film-ip-export [-h] --gro GRO --species SPECIES [SPECIES ...] --export EXPORT [--bulk] [--molecules MOLECULES] [--frames FRAMES] [--seed SEED] [--radius RADIUS] [--level LEVEL] [--nproc NPROC] [--mem MEM]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | MD trajectory GRO |
| `--species` (required) |  |  | residue=batch folder with fitted charges |
| `--export` (required) |  |  | new input folder |
| `--bulk` |  |  | periodic along z as well as x and y |
| `--molecules` | 12 |  | number of molecules sampled without replacement |
| `--frames` | 4 |  | frames per molecule |
| `--seed` | 1 |  | random seed |
| `--radius` | 15.0 |  | embedding radius in Angstrom |
| `--level` | wB97XD/6-31G(d) |  | Gaussian method/basis |
| `--nproc` | 8 |  | cores per job |
| `--mem` | 8GB |  | memory per job |

<a id="cmd-film-ip"></a>

### `film-ip`

Read matched gas and embedded IP. Pass --g16 to execute missing input jobs.

Usage: `mobility_tool film-ip [-h] [--g16 G16] [--workers WORKERS] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | directory containing conformers.csv |
| `--g16` |  |  | optional g16.exe path for missing jobs |
| `--workers` | 1 |  | parallel jobs |

<a id="cmd-film-design"></a>

### `film-design`

Factorial hole transport, IP statistics and morphology size checks

Usage: `mobility_tool film-design [-h] [--summary] [--ip-stats IP_STATS] --out OUT [--tol TOL] source`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `source` (required) |  |  | manifest CSV |
| `--summary` |  |  | read a scalar contrast table |
| `--ip-stats` |  |  | per-molecule vertical IP means and SD in CSV format |
| `--out` (required) |  |  | output directory |
| `--tol` | 0.1 |  | relative size tolerance |

<a id="cmd-diagnose"></a>

### `diagnose`

Transport regime from a CIF: 2\|J\|/λ, phonon σ_J/\|J\|, interlayer coupling, π frontier orbitals -> recommended model and command (a few seconds)

Usage: `mobility_tool diagnose [-h] --lam-h LAM_H --lam-e LAM_E [--temp TEMP] [--cutoff CUTOFF] [--supercell SUPERCELL] [--no-phonons] [--uq] [--uq-samples UQ_SAMPLES] [--lam-rel LAM_REL] [--seed SEED] [--eht-scale EHT_SCALE] [--json JSON] [--qc-out QC_OUT] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | Crystal structure (CIF) |
| `--lam-h` (required) |  |  | Hole reorganization energy / eV |
| `--lam-e` (required) |  |  | Electron reorganization energy / eV |
| `--temp` | 300.0 |  | Temperature / K |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å |
| `--supercell` |  |  | Supercell of the lattice dynamics, e.g. 3,3,2 (default: >= 16 Å) |
| `--no-phonons` |  |  | Skip the lattice dynamics (no σ_J/\|J\|) |
| `--uq` |  |  | Regime probabilities from the EHT calibration error, λ and σ_J/\|J\| uncertainties (Monte Carlo) |
| `--uq-samples` | 20000 |  | Monte Carlo samples of --uq |
| `--lam-rel` | 0.1 |  | Relative uncertainty of λ for --uq |
| `--seed` |  |  | Random seed of --uq |
| `--eht-scale` | bench |  | scale of the built-in EHT couplings: bench (default: k_h = 2.27, k_e = 2.67 from the 19-crystal B3LYP calibration), hc4 (2.87 / 2.14, as before v2.14.1), one number or 'k_h,k_e' from your own DFT calibration, or an eht-scale-fit model JSON / adaptive (its hydrocarbon factor exp(a0) is used); the --uq error model is shifted by ln(k / k_bench) |
| `--json` |  |  | Write the full result to this JSON file |
| `--qc-out` |  |  | QC output prefix (.qc.json and .qc.html) |

<a id="cmd-tlt"></a>

### `tlt`

CIF → EHT transfer integrals → transient-localization (TLT) mobility and effective mass

Usage: `mobility_tool tlt [-h] [--carrier {hole,electron}] [--sigma SIGMA] [--htau HTAU] [--plane PLANE] [--size SIZE] [--realizations REALIZATIONS] [--temp TEMP] [--cutoff CUTOFF] [--pi] [--local-modes LOCAL_MODES [LOCAL_MODES ...]] [--split-cm SPLIT_CM] [--min-cm MIN_CM] [--eht-scale EHT_SCALE] [--lam LAM] [--diagnose DIAGNOSE] [--optcond] [--omega-max OMEGA_MAX] [--out OUT] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | Crystal structure (CIF) |
| `--carrier` | hole | hole, electron | Charge carrier |
| `--sigma` | 0.3 |  | σ_J/\|J\| |
| `--htau` | 5.0 |  | ħ/τ_in / meV |
| `--plane` | ab |  | lattice axes, e.g. ab, ac, bc, or auto |
| `--size` |  |  | Cells per axis of the TLT Hamiltonian (0 = automatic) |
| `--realizations` | 10 |  | Number of disorder realizations |
| `--temp` | 300 |  | Temperature / K |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--pi` |  |  | Use the highest occupied / lowest unoccupied π orbital instead of HOMO/LUMO (for aza-aromatics and other molecules with lone-pair σ orbitals near the HOMO) |
| `--local-modes` |  |  | reorg-decomp mode files of the carrier (neutral and charged state): TLT again with the polaron narrowing of the fast modes and σ_E of the slow modes |
| `--split-cm` |  |  | --local-modes: fast / slow split: a value in cm⁻¹, npj (default, max(J_max, 2k_BT), npj Comput. Mater. 2022) or kT (k_BT/hc) |
| `--min-cm` |  |  | --local-modes: leave out modes softer than this / cm⁻¹ (default 0: keep all; e.g. 30 for hindered gas-phase torsions) |
| `--eht-scale` | 1 |  | scale of the built-in EHT couplings: 1 (default, unscaled), bench (k_h = 2.27, k_e = 2.67 from the 19-crystal B3LYP calibration, as in diagnose), hc4 (2.87 / 2.14, the four-hydrocarbon factors before v2.14.1), one number or 'k_h,k_e' from your own DFT calibration, adaptive (element- and distance-aware factor per dimer) or a model JSON of eht-scale-fit |
| `--lam` |  |  | reorganization energy / eV of the carrier: check the transport regime first (2\|J\|/λ with the benchmark-scaled EHT couplings, as in diagnose) and warn when TLT does not apply |
| `--diagnose` |  |  | JSON written by diagnose --json: check the regime with its result (overrides --lam) |
| `--optcond` |  |  | also compute the optical conductivity μ(ω) (Kubo formula with the same Hamiltonians): displaced Drude peak in the THz range, comparable with terahertz / infrared spectra |
| `--omega-max` | 60.0 |  | --optcond: highest ħω / meV |
| `--out` |  |  | --optcond: prefix of the JSON and figure |

<a id="cmd-vibronic"></a>

### `vibronic`

Vibronically resolved phosphorescence spectrum and energy-gap law from FCHT Huang-Rhys factors

Usage: `mobility_tool vibronic [-h] --ev EV [--temp TEMP] [--fwhm FWHM] log`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `log` (required) |  |  | Gaussian output (log) |
| `--ev` (required) |  |  | Vertical emission energy / eV |
| `--temp` | 300 |  | Temperature / K of the vibronic spectrum |
| `--fwhm` | 0.05 |  | Line width (FWHM) / eV |

<a id="cmd-kmc-validate"></a>

### `kmc-validate`

KMC self-check: comparison with exact solutions case by case (optionally writes a CSV and a comparison figure)

Usage: `mobility_tool kmc-validate [-h] [--quick] [--cif CIF] [--cutoff CUTOFF] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--quick` |  |  | Fewer walkers and cases (about 1/3 of the time) |
| `--cif` |  |  | Cell with several molecules: add a comparison of crystal-graph KMC with the homogenized exact solution for this crystal (built-in EHT couplings) |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å |
| `--out` |  |  | Output file |

<a id="cmd-scan"></a>

### `scan`

Batch scan workflow: project / level / grid / validation set / symmetry check / results / report / archive

Usage: `mobility_tool scan [-h] {new,level,grid,valid,check,clone,import,status,precheck,collect,cp,ti,report,archive} ...`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `action` (required) |  | new, level, grid, valid, check, clone, import, status, precheck, collect, cp, ti, report, archive | Action |

<a id="cmd-ceds"></a>

### `ceds`

CEDS dynamic disorder and mobility vs temperature (crystal local-potential MC + coupling surfaces + TLT)

Usage: `mobility_tool ceds [-h] --cif CIF [--project PROJECT] [--monomer MONOMER] [--frame {all,core}] [--name NAME] [--level LEVEL] [--source {project,eht}] [--eht-fallback] [--temps TEMPS] [--samples SAMPLES] [--n-local N_LOCAL] [--htau HTAU] [--cutoff CUTOFF] [--scale SCALE] [--ueq UEQ] [--ueq-from-cif] [--g-csv G_CSV] [--fdx-csv FDX_CSV] [--slip-csv SLIP_CSV] [--dy-line DY_LINE] [--model {grid,r2}] [--gphi-csv [GPHI_CSV ...]] [--local-csv [LOCAL_CSV ...]] [--sigma-only] [--pairs PAIRS] [--out OUT] [--supercell SUPERCELL] [--md-charges MD_CHARGES] [--md-equil MD_EQUIL] [--md-prod MD_PROD] [--md-dt MD_DT] [--md-every MD_EVERY] [--md-rc MD_RC] [--htau-list HTAU_LIST] [--raw-geometry] [--frame-tlt [N_FRAMES]] [--local-modes-hole LOCAL_MODES_HOLE [LOCAL_MODES_HOLE ...]] [--local-modes-electron LOCAL_MODES_ELECTRON [LOCAL_MODES_ELECTRON ...]] [--split-cm SPLIT_CM] [--min-cm MIN_CM] [--frame-stride K] [--jobs JOBS] [--save-traj SAVE_TRAJ] [--no-save-traj] [--rerun-md] [--traj TRAJ] [--n-snap N_SNAP] [--md-half] [--md-k MD_K] [--md-top MD_TOP] [--traj-stride TRAJ_STRIDE] [--skip-ps SKIP_PS] [--skip-frames SKIP_FRAMES] [--dt-frame DT_FRAME] [--timestep TIMESTEP] [--type-map TYPE_MAP] [--core-atoms CORE_ATOMS] [--resname RESNAME] [--traj-supercell TRAJ_SUPERCELL] [--ph-quantum] [--ph-htau-auto] [--ph-gamma] [--ph-real PH_REAL] [--ph-external PH_EXTERNAL] [--ph-structure PH_STRUCTURE] [--ph-length-unit {auto,angstrom,bohr}] [--ph-phase {positions,cell}] [--al-init AL_INIT] [--al-abs AL_ABS] [--al-seed AL_SEED] [--al-batch AL_BATCH] [--al-target AL_TARGET] [--al-pool AL_POOL] [--al-delta {auto,on,off}] [--al-goal {auto,sigma,mu}] [--al-calib {auto,fixed,loo}] [--al-mu-target AL_MU_TARGET] [--al-calib-report] [--al-budget [N_BOOT]] [--al-budget-sigma-e AL_BUDGET_SIGMA_E] [--al-mu-draws AL_MU_DRAWS] [--al-surfaces AL_SURFACES] [--force] [--eht-scale EHT_SCALE] {run,local,md,traj,snapshots,validate,al,phonons}`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `action` (required) |  | run, local, md, traj, snapshots, validate, al, phonons | run: local MC for σ_V and μ(T); local: DFT local scans for the crystal dimers; md: full-crystal rigid-body MD for σ_V and μ(T); snapshots: configurations from the MD trajectory as ADF batches for direct frame-by-frame calculation; validate: snapshot results compared with the coupling surfaces; al: active learning of the coupling surfaces (the first run writes ADF batch 1; run again after the calculations to fit and write the next batch until convergence); phonons: rigid-body lattice dynamics, contribution of each phonon branch to σ_V and the mobility (killer phonons); traj: flexible-molecule trajectory from an external MD program (GROMACS, external program) instead of the rigid-body MD |
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--project` |  |  | Scan project (source of the coupling surfaces / destination of local scans) |
| `--monomer` |  |  | Rigid monomer (xyz / gjf / log or project.json); default: the scan-project monomer or the molecule in the crystal |
| `--frame` | all | all, core | Molecular-frame definition without a scan project (with a project its setting is used) |
| `--name` | ceds_local |  | Name of the local scan |
| `--level` |  |  | Computational level of the scan project |
| `--source` | project | project, eht | Source of the coupling surfaces |
| `--eht-fallback` |  |  | Use built-in EHT surfaces for dimers without DFT surfaces |
| `--temps` | 100 150 200 250 300 |  | Temperatures / K, e.g. 100,150,200,250,300 |
| `--samples` | 1500 |  | Monte Carlo samples per temperature |
| `--n-local` | 150 |  | Configurations of a local scan |
| `--htau` | 5.0 |  | ħ/τ_in / meV |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--scale` | 1.0 |  | Pair-potential scale |
| `--ueq` |  |  | Target U_eq / Å² (calibrates the fluctuation amplitude to the crystallographic displacement parameters) |
| `--ueq-from-cif` |  |  | Take U_iso / U_aniso from the CIF as the target |
| `--g-csv` |  |  | Product model: results table (results.csv) of the G(z, Δy, φ) grid at Δx = 0 |
| `--fdx-csv` |  |  | Product model: results table of the Δx scan of a rotated dimer (gives f(Δx)) |
| `--slip-csv` |  |  | Product model: without a Δx scan, take f(Δx) from one row of a parallel-dimer slip map (results.csv or slip_full.csv) |
| `--dy-line` | 1.0 |  | Δy / Å of the slip-map row used for f(Δx) |
| `--model` | grid | grid, r2 | grid: bicubic G grid × f(Δx); r2: rotation model f·g(Δy,φ)·exp[−β(Δy)(z−4.8)] |
| `--gphi-csv` |  |  | r2 model: results table of the dense φ scan (fitted with the G grid for g) |
| `--local-csv` |  |  | Local-scan results table (results.csv with a group column): fit the local surface directly without ADF outputs |
| `--sigma-only` |  |  | Compute σ_V only, no TLT |
| `--pairs` |  |  | local / snapshots: process only these groups, e.g. "3,7"; "parallel" = all parallel neighbours (snapshots: all neighbours by default) |
| `--out` |  |  | Results CSV (md also writes a .png of the same name) |
| `--supercell` | 4,3,2 |  | Supercell na,nb,nc |
| `--md-charges` |  |  | Atomic charges for the MD electrostatics: Gaussian output (ESP charges from pop=mk preferred); recommended for molecules with N/O/metals |
| `--md-equil` | 5.0 |  | Equilibration time per temperature / ps |
| `--md-prod` | 30.0 |  | Sampling time per temperature / ps |
| `--md-dt` | 5.0 |  | Time step / fs |
| `--md-every` | 4 |  | Store a frame every this many steps |
| `--md-rc` | 9.0 |  | Non-bonded cutoff / Å (LJ switching starts at rc−1) |
| `--htau-list` |  |  | Also compute μ for these ħ/τ (meV), e.g. "2,10" |
| `--raw-geometry` |  |  | Do not shift the mean structure back to the experimental one (use the force-field mean structure) |
| `--frame-tlt` |  |  | md: TLT with the Hamiltonians of N_FRAMES MD frames on the MD supercell (default 24), compared with independent Gaussian draws and with independent draws from the MD distributions on the same lattice. Needs a supercell of at least 8 cells along the two transport directions, e.g. --supercell 12,12,2 (each layer of the supercell is one TLT lattice) |
| `--local-modes-hole` |  |  | run / md / traj: reorg-decomp mode files of the hole (neutral and cation): TLT also with the polaron narrowing of the fast intramolecular modes and σ_E of the slow ones |
| `--local-modes-electron` |  |  | the same for the electron (neutral and anion) |
| `--split-cm` |  |  | --local-modes-*: fast / slow split: a value in cm⁻¹, npj (default, max(J_max, 2k_BT) at each temperature, npj Comput. Mater. 2022) or kT (k_BT/hc) |
| `--min-cm` |  |  | --local-modes-*: leave out modes softer than this / cm⁻¹ (default 0: keep all) |
| `--frame-stride` |  |  | md --frame-tlt: evaluate the coupling statistics on every K-th MD frame (default: about 300 frames, i.e. K = 5 for 30 ps) |
| `--jobs` |  |  | EHT baseline of Δ-GP surfaces: number of processes for large batches (default: all CPU cores) |
| `--save-traj` |  |  | Folder for the trajectory of each temperature (npz) |
| `--no-save-traj` |  |  | md: do not keep the trajectories (by default they are saved to md_traj_<cif>_<supercell> in the working folder and reused when the same run is started again) |
| `--rerun-md` |  |  | md: run the MD again even if a saved trajectory with the same settings exists |
| `--traj` |  |  | snapshots: use a saved trajectory (npz) instead of running MD; traj: external MD trajectories, one per temperature (comma-separated, in the order of --temps) |
| `--n-snap` | 120 |  | snapshots: number of configurations per dimer |
| `--md-half` |  |  | local: set the local-scan range from the full-crystal MD fluctuations (±k·σ) |
| `--md-k` | 3.0 |  | local --md-half: range ±k·σ_MD |
| `--md-top` |  |  | traj: topology / starting structure (.gro, .pdb or external program dump); required when --traj is .xtc / .dcd etc. |
| `--traj-stride` | 1 |  | traj: use every n-th frame |
| `--skip-ps` |  |  | traj: discard the initial equilibration / ps (when the file has times) |
| `--skip-frames` |  |  | traj: number of initial frames to discard |
| `--dt-frame` |  |  | traj: frame interval / fs (required when the file has no times; otherwise τ_c and ħ/τ are meaningless) |
| `--timestep` |  |  | traj: external program time step / fs (converts TIMESTEP into time) |
| `--type-map` |  |  | traj: atom type or atom name → element, e.g. "1:C,2:H,3:S" (external program dumps without an element column) |
| `--core-atoms` |  |  | traj: atom numbers (from 1) of the reference monomer used in the fit; default: the largest fused ring system |
| `--resname` |  |  | traj: only molecules with this residue name (with solvent or dopant molecules) |
| `--traj-supercell` |  |  | traj: number of unit cells na,nb,nc in the MD box (default: from the box lengths) |
| `--ph-quantum` |  |  | Quantum (Bose–Einstein) phonon occupation; default classical k_BT/ω² |
| `--ph-htau-auto` |  |  | Take ħ/τ of TLT from the phonons (σ²-weighted mean ħω) instead of --htau |
| `--ph-gamma` |  |  | Also report the Γ-point-only result for comparison |
| `--ph-real` | 16 |  | TLT realizations (the numerical derivative for each branch uses the same random numbers) |
| `--ph-external` |  |  | External (DFT) phonons: phonopy mesh.yaml / qpoints.yaml / band.yaml with eigenvectors (--eigvecs); the mesh must be complete (MESH_SYMMETRY = .FALSE.) and the cell the same as the CIF. CRYSTAL, external program, QE etc. through the phonopy interface |
| `--ph-structure` |  |  | phonopy.yaml, when the --ph-external file has no structure (qpoints.yaml) |
| `--ph-length-unit` | auto | auto, angstrom, bohr | Length unit of the external file (auto: compared with the CIF cell) |
| `--ph-phase` | positions | positions, cell | Phase convention of the eigenvectors: positions = phonopy (with fractional atomic coordinates); cell = cell translations only |
| `--al-init` | 12 |  | Configurations per neighbour pair in round 1 |
| `--al-abs` | 0.3 |  | Absolute convergence floor / meV: a σ_V half-width below it also counts as converged (weakly coupled dimers) |
| `--al-seed` |  |  | Finished configurations of existing scans (comma separated) as initial training data, e.g. a previous local scan rub_local; read only in the first run, then included in every round |
| `--al-batch` | 10 |  | Configurations per unconverged neighbour pair in each later round |
| `--al-target` | 0.03 |  | Convergence criterion: relative uncertainty of σ_V (95% half-width) |
| `--al-pool` | 600 |  | Candidate pool: MD configurations per neighbour pair |
| `--al-delta` | auto | auto, on, off | Δ-learning: GP mean β₀ + β₁·V_EHT, learning only the DFT − EHT difference (on by default for new tasks; existing tasks keep their setting, switch with on / off) |
| `--al-goal` | auto | auto, sigma, mu | Target of point selection and stopping: sigma = σ_V interval of each pair (default); mu = interval of the TLT mobility, selecting points over all pairs by the posterior variance of μ (v1.21). Existing tasks keep their setting; switch with sigma / mu |
| `--al-calib` | auto | auto, fixed, loo | Calibration of the posterior intervals: fixed = fixed factor c = 2.0 (default, set on pentacene); loo = c of each pair from the standardized leave-one-out residuals of its DFT points. Both modes list c_LOO in the report. Existing tasks keep their setting |
| `--al-mu-target` |  |  | Stopping criterion of --al-goal mu: relative 95% half-width of μ (default 0.01) |
| `--al-calib-report` |  |  | Report the leave-one-out calibration factor c_LOO of each pair and the 95% interval of σ_V for c = 1.5/2.0/2.5/c_LOO (report only; the selection is unchanged) |
| `--al-budget` |  |  | al: error budget of the mobility (surface posterior, thermal samples, TLT realizations, ħ/τ, σ_E); N_BOOT = number of bootstrap resamples of the thermal samples (default 40) |
| `--al-budget-sigma-e` |  |  | Site-energy disorder σ_E / meV for --al-budget, hole and electron (e.g. "31,46", from polar) |
| `--al-mu-draws` | 30 |  | Posterior draws propagating the surface uncertainty to the TLT mobility after convergence (0 = off) |
| `--al-surfaces` |  |  | run / md: use the GP surfaces fitted by this active-learning task (overrides other sources) |
| `--force` |  |  | al: continue even if the previous round has unfinished configurations |
| `--eht-scale` | 1 |  | scale of the built-in EHT couplings: 1 (default, unscaled), bench (k_h = 2.27, k_e = 2.67 from the 19-crystal B3LYP calibration, as in diagnose), hc4 (2.87 / 2.14, the four-hydrocarbon factors before v2.14.1), one number or 'k_h,k_e' from your own DFT calibration, adaptive (element- and distance-aware factor per dimer) or a model JSON of eht-scale-fit (run / md / traj / phonons with --source eht or --eht-fallback) |

<a id="cmd-polar"></a>

### `polar`

Polarizable site energies (atomic charges + Thole induced dipoles): P±, solid-state IE/EA, site-energy differences and σ_E

Usage: `mobility_tool polar [-h] --cif CIF [--monomer MONOMER] [--frame {all,core}] [--gjf GJF] [--level LEVEL] [--neutral NEUTRAL] [--cation CATION] [--anion ANION] [--polar-log POLAR_LOG] [--alpha-mean ALPHA_MEAN] [--radii RADII] [--ip-gas IP_GAS] [--ea-gas EA_GAS] [--traj TRAJ] [--md-frames MD_FRAMES] [--md-centers MD_CENTERS] [--md-r MD_R] [--multipoles MULTIPOLES] [--pair] [--pair-only] [--pair-r PAIR_R] [--pair-dmax PAIR_DMAX] [--pair-center PAIR_CENTER] [--pair-max PAIR_MAX] [--out OUT] [--quiet]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--monomer` |  |  | Rigid monomer (xyz / gjf / log or project.json); default: the molecule in the crystal |
| `--frame` | all | all, core | Molecular frame: all heavy atoms or the conjugated core |
| `--gjf` |  |  | Only write the Gaussian inputs for ESP charges and polarizability (give the file-name prefix) |
| `--level` |  |  | Method/basis for --gjf (default B3LYP/6-31G(d)) |
| `--neutral` |  |  | Gaussian output of the neutral molecule (ESP charges, pop=mk) |
| `--cation` |  |  | Gaussian output of the cation (neutral geometry) |
| `--anion` |  |  | Gaussian output of the anion (neutral geometry) |
| `--polar-log` |  |  | Gaussian output with polar results: scales the atomic polarizabilities to the DFT molecular polarizability |
| `--alpha-mean` |  |  | Target mean molecular polarizability / Å³ |
| `--radii` | 14,18,22,26,30 |  | Cluster radii / Å (with a largest radius ≥ 26 Å the induction term is extrapolated as 1/R, otherwise with a Born tail; 14,18,22 for a quick estimate) |
| `--ip-gas` |  |  | Gas-phase ionization energy / eV (gives the solid-state IE) |
| `--ea-gas` |  |  | Gas-phase electron affinity / eV |
| `--traj` |  |  | Full-crystal MD trajectory (npz from ceds md --save-traj): thermal fluctuation σ_E |
| `--md-frames` | 24 |  | Number of MD frames for σ_E |
| `--md-centers` | 4 |  | Molecules computed per frame (shared among the sublattices) |
| `--md-r` | 14.0 |  | Cluster radius for snapshots / Å |
| `--multipoles` |  |  | distributed multipoles of the neutral molecule (multipole punch file, rank ≤ 2 used): replace the neutral charges in the permanent field (static and cross terms) |
| `--pair` |  |  | also compute the electron–hole (CT) pair binding energy vs distance (E_coul + E_ind) |
| `--pair-only` |  |  | only the CT pair profile (skips the site energies) |
| `--pair-r` | 22.0 |  | cluster radius of the CT pair calculation / Å |
| `--pair-dmax` | 12.0 |  | largest e–h centroid distance / Å |
| `--pair-center` | 1 |  | molecule of the unit cell that carries the hole (from 1) |
| `--pair-max` | 40 |  | at most this many partner molecules |
| `--out` |  |  | Results CSV (a .png of the same name is also written) |
| `--quiet` |  |  | Less output |

<a id="cmd-morph"></a>

### `morph`

Amorphous / MD morphology: GROMACS morphology → molecule mapping → neighbours → transfer integrals → site energies → KMC

Usage: `mobility_tool morph [-h] --gro GRO [--traj TRAJ] [--frame FRAME] --monomer MONOMER [--resname RESNAME] [--elements ELEMENTS] [--geometry {qm,md}] [--cutoff CUTOFF] [--coupling {eht,zindo,none}] [--zindo-orbitals ZINDO_ORBITALS] [--degeneracy DEGENERACY] [--import-j IMPORT_J] [--export-dimers EXPORT_DIMERS] [--max-pairs MAX_PAIRS] [--collect-dft COLLECT_DFT] [--level LEVEL] [--calib-pairs CALIB_PAIRS] [--calibrate CALIBRATE] [--calibrate-csv CALIBRATE_CSV] [--calib-no-replace] [--scale-h SCALE_H] [--scale-e SCALE_E] [--multipoles MULTIPOLES] [--site-energy {none,static,polar}] [--site-r SITE_R] [--neutral NEUTRAL] [--cation CATION] [--anion ANION] [--lam-h LAM_H] [--lam-e LAM_E] [--temp TEMP] [--field FIELD] [--walkers WALKERS] [--steps STEPS] [--out OUT] [--quiet]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | Morphology (.gro, may have several frames, or .pdb); the topology when --traj is given |
| `--traj` |  |  | .xtc / .trr / .dcd trajectory (needs external program or mdtraj) |
| `--frame` |  |  | Frame index (from 0) |
| `--monomer` (required) |  |  | Reference monomer (DFT-optimized structure: xyz / gjf / log / project.json) |
| `--resname` |  |  | Residue name to map (default: the most frequent residue with the same heavy-atom count as the monomer) |
| `--elements` |  |  | Atom-name to element map, e.g. "CA=C,HA=H" |
| `--geometry` | qm | qm, md | qm: superposed reference monomer; md: MD atom coordinates |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest heavy-atom distance / Å |
| `--coupling` | eht | eht, zindo, none | eht: built-in EHT; zindo: ZINDO/MOO (orbital projection) |
| `--zindo-orbitals` |  |  | fchk of a Gaussian ZINDO monomer calculation for ZINDO/MOO (default: built-in INDO/S) |
| `--degeneracy` |  |  | Near-degeneracy threshold / meV (0 = no merging) |
| `--import-j` |  |  | Read transfer integrals from a CSV (pair, J_hole_meV, J_electron_meV) |
| `--export-dimers` |  |  | Folder for the Gaussian projection inputs of the neighbour pairs |
| `--max-pairs` |  |  | --export-dimers writes only the first N pairs (0 = all) |
| `--collect-dft` |  |  | Read back the Gaussian results (fchk) of the --export-dimers folder |
| `--level` |  |  | Gaussian method/basis (default B3LYP/6-31G(d)) |
| `--calib-pairs` |  |  | --export-dimers writes only N representative pairs chosen across the \|J\| distribution (for DFT calibration, typically 15–30) |
| `--calibrate` |  |  | Calibrate EHT / ZINDO with the finished Gaussian dimers of this folder: one scale factor k for holes and one for electrons |
| `--calibrate-csv` |  |  | As --calibrate, with reference J from a CSV (pair, J_hole_meV, J_electron_meV) |
| `--calib-no-replace` |  |  | After calibration, pairs with a reference value also use k × semiempirical (default: use the reference value) |
| `--scale-h` |  |  | Manual hole scale factor k (J ← k·J_semiempirical) |
| `--scale-e` |  |  | Manual electron scale factor k |
| `--multipoles` |  |  | distributed multipoles of the neutral molecule (multipole punch file) for --site-energy polar |
| `--site-energy` | static | none, static, polar | Site energies: static = electrostatics of atomic charges; polar = electrostatics + Thole induction (about 0.5 s per molecule) |
| `--site-r` |  |  | Site-energy cutoff radius / Å (static default 30, polar default 14) |
| `--neutral` |  |  | Gaussian output of the neutral molecule (ESP charges) |
| `--cation` |  |  | Gaussian output of the cation (ESP charges) |
| `--anion` |  |  | Gaussian output of the anion (ESP charges) |
| `--lam-h` |  |  | Hole reorganization energy / eV (runs KMC if given) |
| `--lam-e` |  |  | Electron reorganization energy / eV |
| `--temp` | 300.0 |  | Temperature / K |
| `--field` |  |  | Field for an additional field mobility / V cm⁻¹ (averaged along x, y, z) |
| `--walkers` | 1000 |  | Number of KMC walkers |
| `--steps` | 4000 |  | KMC hops per walker |
| `--out` |  |  | Output prefix (writes _sites.csv, _pairs.csv and .png) |
| `--quiet` |  |  | Less output |

<a id="cmd-zindo"></a>

### `zindo`

ZINDO/MOO transfer integrals (orbital projection): single dimer, test set against Gaussian

Usage: `mobility_tool zindo [-h] [--dimer DIMER] [--na NA] [--orbitals ORBITALS] [--degeneracy DEGENERACY] [--cif CIF] [--monomer MONOMER] [--frame {all,core}] [--cutoff CUTOFF] [--level LEVEL] [--out OUT] [--dir DIR] {pair,bench-inputs,bench}`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `action` (required) |  | pair, bench-inputs, bench | pair: one dimer; bench-inputs: write Gaussian ZINDO and DFT inputs of the test set; bench: summarize the test |
| `--dimer` |  |  | pair: dimer structure (the first --na atoms are A) |
| `--na` |  |  | Number of atoms of monomer A in the dimer file |
| `--orbitals` |  |  | pair: fchk of a Gaussian ZINDO monomer (default: built-in INDO/S) |
| `--degeneracy` |  |  | Near-degeneracy threshold / meV |
| `--cif` |  |  | bench-inputs: crystal (all inequivalent neighbour pairs) |
| `--monomer` |  |  | bench-inputs: reference monomer (DFT-optimized structure) |
| `--frame` | all | all, core | Molecular frame: all heavy atoms or the conjugated core |
| `--cutoff` | 4.0 |  | Neighbour criterion: shortest atom-atom distance / Å (default 4.0) |
| `--level` |  |  | bench-inputs: DFT method/basis (default B3LYP/6-31G(d)) |
| `--out` |  |  | bench-inputs: output folder; bench: results CSV |
| `--dir` |  |  | bench: test-set folder |

<a id="cmd-cif2gro"></a>

### `cif2gro`

Write a crystal supercell as a GROMACS .gro file (starting structure / morphology workflow test)

Usage: `mobility_tool cif2gro [-h] --cif CIF [--monomer MONOMER] [--frame {all,core}] [--supercell SUPERCELL] [--resname RESNAME] --out OUT`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--cif` (required) |  |  | Crystal structure (CIF) |
| `--monomer` |  |  | Replace the molecules of the crystal by this monomer (e.g. a DFT-optimized structure) |
| `--frame` | all | all, core | Molecular frame: all heavy atoms or the conjugated core |
| `--supercell` | 4,3,2 |  | Supercell size (cells per axis) |
| `--resname` | MOL |  | Residue name in the .gro file |
| `--out` (required) |  |  | Output file |

<a id="cmd-fret"></a>

### `fret`

Förster transfer: spectral overlap J and Förster radius R0 from the donor emission and the acceptor absorption (measured, or computed with spectrum / TD)

Usage: `mobility_tool fret [-h] --donor-em DONOR_EM [--acceptor-abs ACCEPTOR_ABS] [--acceptor-f ACCEPTOR_F] [--acceptor-eps-max ACCEPTOR_EPS_MAX] [--acceptor-td ACCEPTOR_TD] [--acceptor-fwhm ACCEPTOR_FWHM] [--acceptor-states ACCEPTOR_STATES] [--n N] [--plqy PLQY] [--kappa2-r0 KAPPA2_R0] [--k-r-donor K_R_DONOR] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--donor-em` (required) |  |  | donor (sensitizer) emission: file with x (nm or eV) and intensity; 'file.csv:column' picks a column, e.g. the fluorescence column of spectrum |
| `--acceptor-abs` |  |  | acceptor absorption: file with x (nm or eV) and ε (or a band shape with --acceptor-f / --acceptor-eps-max) |
| `--acceptor-f` |  |  | oscillator strength: scale the --acceptor-abs band shape to ε |
| `--acceptor-eps-max` |  |  | measured ε at the band maximum / M⁻¹cm⁻¹ |
| `--acceptor-td` |  |  | instead: Gaussian TD output of the acceptor (vertical singlets with Gaussian bands) |
| `--acceptor-fwhm` | 0.25 |  | --acceptor-td: band FWHM / eV |
| `--acceptor-states` |  |  | --acceptor-td: use only the first N singlets |
| `--n` | 1.8 |  | refractive index of the film (1.7–1.8 for organic films) |
| `--plqy` | 1.0 |  | donor quantum yield Φ_D in R0 |
| `--kappa2-r0` | 0.6666666666666666 |  | κ² in R0 (2/3: isotropic dynamic average) |
| `--k-r-donor` |  |  | radiative rate of the donor / s⁻¹: print k_FRET at 1–5 nm |
| `--out` |  |  | prefix of the output files |

<a id="cmd-hyperfluor"></a>

### `hyperfluor`

Hyperfluorescence film host : sensitizer : terminal emitter: FRET and Dexter transfer, PLQY, colour purity and transient vs emitter concentration

Usage: `mobility_tool hyperfluor [-h] [--donor-em DONOR_EM] [--acceptor-abs ACCEPTOR_ABS] [--acceptor-f ACCEPTOR_F] [--acceptor-eps-max ACCEPTOR_EPS_MAX] [--acceptor-td ACCEPTOR_TD] [--acceptor-fwhm ACCEPTOR_FWHM] [--acceptor-states ACCEPTOR_STATES] [--n N] [--J J] [--sens SENS] [--sens-json SENS_JSON] [--emit EMIT] [--emit-json EMIT_JSON] [--wt-sens WT_SENS] [--wt-emit WT_EMIT] [--M-host M_HOST] [--M-sens M_SENS] [--M-emit M_EMIT] [--density DENSITY] [--kappa2 KAPPA2] [--theta-d THETA_D] [--theta-a THETA_A] [--dexter-k0 DEXTER_K0] [--dexter-beta DEXTER_BETA] [--dexter-singlet] [--excitation {optical,electrical}] [--direct-emitter DIRECT_EMITTER] [--nconf NCONF] [--cutoff CUTOFF] [--seed SEED] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--donor-em` |  |  | donor (sensitizer) emission: file with x (nm or eV) and intensity; 'file.csv:column' picks a column, e.g. the fluorescence column of spectrum |
| `--acceptor-abs` |  |  | acceptor absorption: file with x (nm or eV) and ε (or a band shape with --acceptor-f / --acceptor-eps-max) |
| `--acceptor-f` |  |  | oscillator strength: scale the --acceptor-abs band shape to ε |
| `--acceptor-eps-max` |  |  | measured ε at the band maximum / M⁻¹cm⁻¹ |
| `--acceptor-td` |  |  | instead: Gaussian TD output of the acceptor (vertical singlets with Gaussian bands) |
| `--acceptor-fwhm` | 0.25 |  | --acceptor-td: band FWHM / eV |
| `--acceptor-states` |  |  | --acceptor-td: use only the first N singlets |
| `--n` | 1.8 |  | refractive index of the film (1.7–1.8 for organic films) |
| `--J` |  |  | spectral overlap / M⁻¹cm⁻¹nm⁴ (instead of the spectra) |
| `--sens` |  |  | sensitizer rates / s⁻¹: 'k_r=…,k_isc=…,k_risc=…,k_nr=…,k_nrT=…' |
| `--sens-json` |  |  | tadf JSON of the sensitizer (rates of the first temperature; --sens overrides single rates) |
| `--emit` |  |  | terminal emitter rates / s⁻¹, same keys as --sens |
| `--emit-json` |  |  | tadf JSON of the terminal emitter |
| `--wt-sens` | 20.0 |  | sensitizer / wt% |
| `--wt-emit` | 0.5,1,2,3,5 |  | emitter concentrations / wt% |
| `--M-host` | 500.0 |  | molar mass of the host / g mol⁻¹ |
| `--M-sens` | 600.0 |  | molar mass of the sensitizer / g mol⁻¹ |
| `--M-emit` | 700.0 |  | molar mass of the emitter / g mol⁻¹ |
| `--density` | 1.1 |  | film density / g cm⁻³ |
| `--kappa2` | static |  | orientation factor: static (sampled dipole orientations of a rigid film) or a number (2/3: dynamic average) |
| `--theta-d` |  |  | horizontal dipole ratio Θ of the sensitizer (theta); default isotropic |
| `--theta-a` |  |  | horizontal dipole ratio Θ of the emitter |
| `--dexter-k0` |  |  | Dexter rate to an emitter at nearest-neighbour distance / s⁻¹ (0: off; not known from spectra, scan it) |
| `--dexter-beta` | 1.0 |  | Dexter attenuation β / Å⁻¹, k = k0 exp[−β(r − a)] |
| `--dexter-singlet` |  |  | Dexter transfer of singlets as well (same rate) |
| `--excitation` | optical | optical, electrical | optical: singlets on the sensitizer; electrical: 25% singlets, 75% triplets |
| `--direct-emitter` |  |  | fraction of the excitons formed directly on the emitter (charge trapping) |
| `--nconf` | 4000 |  | sampled sensitizer environments per concentration |
| `--cutoff` |  |  | radius of the explicit emitters / nm (default 3 R0, at least 4 nm; continuum beyond) |
| `--seed` | 1 |  | random seed of the sampled sensitizer environments |
| `--out` |  |  | prefix of the output files |

<a id="cmd-chiral"></a>

### `chiral`

ECD and CPL: rotatory strengths, dissymmetry factors g_abs / g_lum, electronic and vibronic (TVCF, Duschinsky, Herzberg–Teller) spectra from Gaussian TD outputs

Usage: `mobility_tool chiral [-h] [--td TD] [--cpl-td CPL_TD] [--s0 S0] [--s1 S1] [--state STATE] [--cpl-state CPL_STATE] [--e-s1 E_S1] [--nstates NSTATES] [--fwhm FWHM] [--gauge {length,velocity}] [--ht-dipole HT_DIPOLE] [--ht-magnetic HT_MAGNETIC] [--ht-abs-dipole HT_ABS_DIPOLE] [--ht-abs-magnetic HT_ABS_MAGNETIC] [--temp TEMP] [--broaden BROADEN] [--damping-fs DAMPING_FS] [--floor-cm FLOOR_CM] [--curvilinear] [--duschinsky {full,none}] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--td` |  |  | Gaussian TD output at the S0 geometry → ECD / UV spectra and g_abs |
| `--cpl-td` |  |  | Gaussian TD output at the S1 minimum (opt td or TD single point) → CPL and g_lum |
| `--s0` |  |  | freq fchk of S0 (vibronic bands) |
| `--s1` |  |  | freq fchk of S1 (vibronic bands) |
| `--state` | 1 |  | --td: excited state of the vibronic ECD band |
| `--cpl-state` | 1 |  | --cpl-td: emitting state |
| `--e-s1` |  |  | adiabatic S1 energy / eV (default: from the fchk files) |
| `--nstates` |  |  | --td: use only the first N states in the electronic spectra |
| `--fwhm` | 0.25 |  | electronic spectra: Gaussian FWHM / eV |
| `--gauge` | length | length, velocity | rotatory strengths of the electronic spectra |
| `--ht-dipole` |  |  | CPL: dμ/dQ along the S1 modes (ht_dipole.csv of ht-read) |
| `--ht-magnetic` |  |  | CPL: dm/dQ along the S1 modes (ht_magnetic.csv of ht-read) |
| `--ht-abs-dipole` |  |  | ECD: dμ/dQ along the S0 modes |
| `--ht-abs-magnetic` |  |  | ECD: dm/dQ along the S0 modes |
| `--temp` | 300.0 |  | Temperature / K |
| `--broaden` |  |  | additional Gaussian broadening of the vibronic bands, FWHM / meV |
| `--damping-fs` | 500.0 |  | Gaussian damping time / fs (homogeneous width) |
| `--floor-cm` |  |  | raise frequencies below this value / cm⁻¹ to it |
| `--curvilinear` |  |  | displacement between the minima in internal coordinates |
| `--duschinsky` | full | full, none | full: rectilinear Duschinsky rotation; none: modes paired by maximum overlap |
| `--out` |  |  | prefix of the output files |

<a id="cmd-rraman"></a>

### `rraman`

Resonance Raman spectra and excitation profiles (time-dependent, displaced oscillators of the S0 modes, T = 0)

Usage: `mobility_tool rraman [-h] [--s0 S0] [--s1 S1] [--modes MODES] [--e00 E00] [--gamma-cm GAMMA_CM] [--sigma-inh-cm SIGMA_INH_CM] [--exc EXC] [--top TOP] [--top-profiles TOP_PROFILES] [--raman-fwhm RAMAN_FWHM] [--floor-cm FLOOR_CM] [--curvilinear] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--s0` |  |  | freq fchk of S0 |
| `--s1` |  |  | freq fchk of the resonant state (S1 minimum) |
| `--modes` |  |  | instead: mode table (freq / cm⁻¹, Huang–Rhys factor S) of the ground state, e.g. from reorg-decomp or fcht-read |
| `--e00` |  |  | 0–0 energy / eV (default: from the fchk files) |
| `--gamma-cm` | 300.0 |  | homogeneous half width Γ / cm⁻¹ (Lorentzian) |
| `--sigma-inh-cm` |  |  | inhomogeneous width σ / cm⁻¹ (Gaussian, E00) |
| `--exc` |  |  | excitation wavelengths / nm (default: absorption maximum) |
| `--top` | 8 |  | lines listed per excitation |
| `--top-profiles` | 6 |  | excitation profiles written and plotted |
| `--raman-fwhm` | 10.0 |  | Raman line width / cm⁻¹ |
| `--floor-cm` |  |  | raise frequencies below this value / cm⁻¹ to it |
| `--curvilinear` |  |  | displacement between the minima in internal coordinates |
| `--out` |  |  | prefix of the output files |

<a id="cmd-tpa"></a>

### `tpa`

Two-photon absorption: δ and σ (GM) by sum over states from transition dipoles between all states, two-state model, spectrum

Usage: `mobility_tool tpa [-h] --dipoles DIPOLES [--td TD] [--nstates NSTATES] [--finals FINALS] [--gamma GAMMA] [--damping DAMPING] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--dipoles` (required) |  |  | table 'i j μx μy μz [ΔE/eV]' of transition dipoles between all states (0 = ground; i = j: state dipoles), e.g. exported by external program |
| `--td` |  |  | Gaussian TD output: excitation energies (else from the table) |
| `--nstates` |  |  | states in the sum (default all; check convergence) |
| `--finals` |  |  | final states, e.g. 1-5 (default all) |
| `--gamma` | 0.1 |  | Lorentzian half width of the TPA bands / eV |
| `--damping` |  |  | damping of the intermediate states / eV (0: none) |
| `--out` |  |  | prefix of the output files |

<a id="cmd-color"></a>

### `color`

CIE 1931 / 1976 colour coordinates, dominant wavelength, purity and luminous efficacy of an emission spectrum; with --stack the angle-resolved colour shift of the OLED

Usage: `mobility_tool color [-h] --spectrum SPECTRUM [--x-unit {auto,nm,ev}] [--quantity {auto,photon,power}] [--gamut {bt2020,dci-p3,srgb,ntsc}] [--white {d65,e,c}] [--stack STACK] [--theta THETA] [--theta-json THETA_JSON] [--z Z] [--nk [NK ...]] [--angles ANGLES] [--wl-points WL_POINTS] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--spectrum` (required) |  |  | emission spectrum: x (nm or eV) and intensity; 'file.csv:column' picks a column (e.g. the fluorescence column of spectrum) |
| `--x-unit` | auto | auto, nm, ev | unit of the x column |
| `--quantity` | auto | auto, photon, power | photon counts or power (auto: per eV → photon, as written by spectrum; per nm → power) |
| `--gamut` | bt2020 | bt2020, dci-p3, srgb, ntsc | colour gamut whose nearest primary is reported |
| `--white` | d65 | d65, e, c | white point for the dominant wavelength |
| `--stack` |  |  | device stack as for outcouple (text or file): angular colour shift |
| `--theta` |  |  | horizontal dipole ratio Θ (default 2/3) |
| `--theta-json` |  |  | JSON of the theta command |
| `--z` | 0.5 |  | emitter position(s) in the EML (fractions from the substrate side) |
| `--nk` |  |  | optical constants NAME=file (λ n k), as for outcouple |
| `--angles` |  |  | viewing angles / ° (default 0–80 in steps of 5) |
| `--wl-points` | 41 |  | wavelengths at which the cavity is computed |
| `--out` |  |  | prefix of the output files |

<a id="cmd-bde-gen"></a>

### `bde-gen`

Bond dissociation energies: Gaussian inputs of the radical (and ion) fragments of every acyclic single bond, equivalent bonds grouped

Usage: `mobility_tool bde-gen [-h] [--outdir OUTDIR] [--name NAME] [--states STATES] [--with-h] [--method METHOD] [--nproc NPROC] [--mem MEM] [--no-freq] structure`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `structure` (required) |  |  | parent structure (S0 output / fchk / xyz / gjf / pdb) |
| `--outdir` | bde |  | folder of the fragment jobs |
| `--name` |  |  | name prefix of the jobs (default: file name) |
| `--states` | cation,anion |  | ionic fragments to compute: cation, anion (comma list; empty for neutral radicals only) |
| `--with-h` |  |  | also cut bonds to hydrogen |
| `--method` | b3lyp |  | method as in batch1-gen (b3lyp, wb97xd, pbe0, … or a Gaussian method/basis string); use that of the parent jobs |
| `--nproc` | 32 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 40GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--no-freq` |  |  | opt only (electronic BDE); default opt+freq (enthalpies) |

<a id="cmd-bde-read"></a>

### `bde-read`

Bond dissociation energies in S0, S1, T1, cation and anion from the fragment jobs and the parent outputs; margins against TTA and triplet–polaron annihilation

Usage: `mobility_tool bde-read [-h] --s0 S0 [--cation CATION] [--anion ANION] [--s1 S1] [--t1 T1] [--e-s1 E_S1] [--e-t1 E_T1] [--energy {auto,electronic,enthalpy}] [--out OUT] folder`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | folder of bde-gen |
| `--s0` (required) |  |  | parent S0 output (opt or opt+freq) |
| `--cation` |  |  | parent cation output (opt / opt+freq) |
| `--anion` |  |  | parent anion output |
| `--s1` |  |  | parent S1 output (TD opt): adiabatic E(S1) |
| `--t1` |  |  | parent T1 output (TD opt): adiabatic E(T1) |
| `--e-s1` |  |  | E(S1) / eV instead of --s1 |
| `--e-t1` |  |  | E(T1) / eV instead of --t1 |
| `--energy` | auto | auto, electronic, enthalpy | auto: enthalpies when every output has a frequency calculation |
| `--out` |  |  | prefix of the output files (default FOLDER/bde) |

<a id="cmd-refractive"></a>

### `refractive`

Refractive indices n_o (in-plane) and n_e (film normal) of an amorphous film from the polarizability, density and orientation (Lorentz–Lorenz / Vuks, or per-molecule Thole with the tensor Clausius–Mossotti relation)

Usage: `mobility_tool refractive [-h] --polar POLAR [--mw MW] [--density DENSITY] [--density-json DENSITY_JSON] [--film [FILM ...]] [--thole] [--thole-fit {iso,full}] [--trim TRIM] [--wavelength WAVELENGTH] [--max-mol MAX_MOL] [--resname RESNAME] [--fit-atoms FIT_ATOMS] [--max-rmsd MAX_RMSD] [--S S] [--theta THETA] [--write-nk WRITE_NK] [--write-nk-e WRITE_NK_E] [--e0 E0] [--lam LAM] [--td TD] [--gamma GAMMA] [--lineshape {gauss,lorentz}] [--td-shift TD_SHIFT] [--e-bg E_BG] [--profile PROFILE] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--polar` (required) |  |  | Gaussian polar output (e.g. job 12 of batch1-gen --transport) or fchk, or ORCA polarizability output |
| `--mw` |  |  | molar mass / g mol⁻¹ (default from the geometry) |
| `--density` |  |  | film density / g cm⁻³ |
| `--density-json` |  |  | bulk.json (bulk-run) or film-density JSON |
| `--film` |  |  | MD film (.gro, film-setup atom order): orientation of every molecule; with --thole also several films, a film directory or a seeds directory |
| `--thole` |  |  | polarizability of every molecule in its own film conformation (atomic Thole model calibrated on the --polar result) and tensor Clausius–Mossotti relation; surface layers left out |
| `--thole-fit` | full | iso, full | --thole calibration: iso (mean polarizability) or full (also the three principal values) |
| `--trim` | 1.0 |  | --thole: film surface layers left out at the bottom and top / nm |
| `--wavelength` | 620.0 |  | --thole: wavelength of the result / nm, with --td or --e0 (ellipsometry is often quoted at 620) |
| `--max-mol` |  |  | --thole: at most this many molecules per frame (0: all) |
| `--resname` |  |  | --film: residue name of the molecule |
| `--fit-atoms` |  |  | atom numbers (1-based, e.g. 1-24) of the rigid core used to orient flexible molecules (default: heavy atoms) |
| `--max-rmsd` | 1.5 |  | largest fit RMSD / Å accepted for --film (default 1.5) |
| `--S` |  |  | order parameter of the long polarizability axis |
| `--theta` |  |  | Θ = ⟨sin²β⟩ of the long polarizability axis |
| `--write-nk` |  |  | write an n k table (n_o) for outcouple --nk |
| `--write-nk-e` |  |  | write an n k table of n_e (out-of-plane) |
| `--e0` |  |  | oscillator energy / eV for n(λ): α(ω) = α(0)/(1 − (ħω/E0)²); about the first strong absorption |
| `--lam` | 380:800:20 |  | wavelengths / nm for --e0, start:end:step or a list |
| `--td` |  |  | Gaussian TD output of the same molecule: n(λ) and absorption k(λ) for in-plane and out-of-plane light from the excited states (sum over states) |
| `--gamma` | 0.15 |  | --td: width of each absorption band / eV |
| `--lineshape` | gauss | gauss, lorentz | --td: band shape; gauss (default): no absorption tail far below the band, as in amorphous films |
| `--td-shift` |  |  | --td: shift of all excited-state energies / eV, e.g. measured minus computed absorption peak |
| `--e-bg` |  |  | --td: energy of the oscillator for the part of α not covered by the states / eV (default 1.5 × highest state) |
| `--profile` |  |  | --film: depth profile of n_o, n_e in slices of this thickness / Å (surface layers) |
| `--out` |  |  | prefix of the output files |

<a id="cmd-evap"></a>

### `evap`

Vacuum evaporation: cohesive energy and sublimation enthalpy from MD, sublimation temperature vs vapour pressure, homolysis temperature of the weakest bond

Usage: `mobility_tool evap [-h] [--bulk-xvg BULK_XVG] [--e-bulk E_BULK] [--gas-xvg GAS_XVG] [--e-gas E_GAS] [--n-mol N_MOL] --mw MW [--density DENSITY] [--temp TEMP] [--bulk-json BULK_JSON] [--dS-sub DS_SUB] [--ref-T REF_T] [--ref-p REF_P] [--p-vap P_VAP] [--bde BDE] [--bde-json BDE_JSON] [--A A] [--k-crit K_CRIT] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--bulk-xvg` |  |  | gmx energy output of the bulk production run (Potential) |
| `--e-bulk` |  |  | mean potential energy of the bulk box / kJ mol⁻¹ |
| `--gas-xvg` |  |  | gmx energy output of one isolated molecule (same force field, T) |
| `--e-gas` |  |  | mean potential energy of one isolated molecule / kJ mol⁻¹ |
| `--n-mol` |  |  | molecules in the bulk box |
| `--mw` (required) |  |  | molar mass / g mol⁻¹ |
| `--density` |  |  | bulk density / g cm⁻³ |
| `--temp` |  |  | MD temperature / K |
| `--bulk-json` |  |  | bulk.json of bulk-run (density, T, molecule count) |
| `--dS-sub` |  |  | sublimation entropy at 1 bar / J mol⁻¹ K⁻¹ |
| `--ref-T` |  |  | measured sublimation temperature / K at --ref-p |
| `--ref-p` | 1.0 |  | pressure of the reference point / Pa |
| `--p-vap` | 0.01,0.1,1 |  | source vapour pressures / Pa for the sublimation temperature |
| `--bde` |  |  | weakest BDE(S0) / eV |
| `--bde-json` |  |  | bde-read JSON (weakest bond) |
| `--A` | 1000000000000000.0 |  | pre-exponential factor of homolysis / s⁻¹ |
| `--k-crit` | 1e-05 |  | homolysis rate counted as decomposition / s⁻¹ |
| `--out` |  |  | prefix of the output files |

<a id="cmd-device-diagram"></a>

### `device-diagram`

OLED energy-level diagram; injection steps, traps on the emitter and triplet confinement

Usage: `mobility_tool device-diagram [-h] --stack STACK [--levels LEVELS] [--emitter-name EMITTER_NAME] [--emitter-ip EMITTER_IP] [--emitter-ea EMITTER_EA] [--emitter-s1 EMITTER_S1] [--emitter-t1 EMITTER_T1] [--host-name HOST_NAME] [--host-ip HOST_IP] [--host-ea HOST_EA] [--host-t1 HOST_T1] [--barrier-warn BARRIER_WARN] [--trap-warn TRAP_WARN] [--t1-margin T1_MARGIN] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--stack` (required) |  |  | layers separated by \|, e.g. 'ITO \| HAT-CN \| TAPC \| EML(mCP:emitter) \| TPBi \| LiF/Al' |
| `--levels` |  |  | your level table (JSON or CSV, columns name/homo/lumo/t1/s1/wf/role/cgl) |
| `--emitter-name` | emitter |  | label of the emitter in the diagram |
| `--emitter-ip` |  |  | emitter HOMO level (solid-state IP) / eV |
| `--emitter-ea` |  |  | emitter LUMO level (solid-state EA) / eV |
| `--emitter-s1` |  |  | emitter S1 energy / eV |
| `--emitter-t1` |  |  | emitter T1 energy / eV (triplet confinement) |
| `--host-name` | host |  | label of the host in the diagram |
| `--host-ip` |  |  | host HOMO level (solid-state IP) / eV |
| `--host-ea` |  |  | host LUMO level (solid-state EA) / eV |
| `--host-t1` |  |  | host T1 energy / eV |
| `--barrier-warn` | 0.3 |  | report steps larger than this / eV |
| `--trap-warn` | 0.3 |  | report traps deeper than this / eV |
| `--t1-margin` | 0.1 |  | report neighbours with T1 less than this above the emitter / eV |
| `--out` |  |  | prefix of the output files |

<a id="cmd-phosphor"></a>

### `phosphor`

Phosphorescence from the three T1 sublevels: zero-field splitting, radiative rates, τ(T) and PLQY(T); fit to measured lifetimes

Usage: `mobility_tool phosphor [-h] [--orca-soc ORCA_SOC] [--levels-cm LEVELS_CM] [--f F] [--kr KR] [--knr KNR] [--n N] [--temps TEMPS] [--exp-tau EXP_TAU] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--orca-soc` |  |  | ORCA SOC-TDDFT output (lowest three SOC states) |
| `--levels-cm` |  |  | instead: three sublevel energies / cm⁻¹ |
| `--f` |  |  | with --levels-cm: oscillator strengths of the sublevels |
| `--kr` |  |  | with --levels-cm: radiative rates / s⁻¹ |
| `--knr` |  |  | non-radiative rates of the sublevels / s⁻¹ |
| `--n` | 1.0 |  | refractive index of the medium (k_r ∝ n²; 1: gas phase) |
| `--temps` | 4,10,20,50,77,150,200,250,300 |  | temperatures / K |
| `--exp-tau` |  |  | measured lifetimes 'T:τ_μs,…' to fit ZFS and sublevel rates |
| `--out` |  |  | prefix of the output files |

<a id="cmd-theta-calib"></a>

### `theta-calib`

Calibrate computed horizontal dipole ratios Θ (vapour-deposition MD, which is biased towards face-on) on emitters of the same series with measured Θ: S = 1 − 3Θ/2, S_exp = k·S_calc, leave-one-out errors, calibrated Θ for outcouple --theta-json

Usage: `mobility_tool theta-calib [-h] [--ref [REF ...]] [--predict [PREDICT ...]] [--table TABLE] [--model {scale,linear,auto}] [--out OUT] [--write-dir WRITE_DIR]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--ref` |  |  | reference emitters 'computed=measured': theta JSON or number on the left, measured Θ on the right (fraction or percent), e.g. A_theta.json=0.92 B_theta.json=94 |
| `--predict` |  |  | emitters to predict: theta JSON (theta --out) or numbers |
| `--table` |  |  | instead or in addition: CSV with columns name, theta_calc (number or theta JSON), theta_exp (empty for emitters to predict) |
| `--model` | scale | scale, linear, auto | scale: S_exp = k·S_calc (keeps isotropy; works from one reference); linear: S_exp = a + b·S_calc (≥ 4 references); auto: linear when ≥ 4 references span the computed S, else scale |
| `--out` |  |  | JSON with the fit, the leave-one-out errors and all calibrated values |
| `--write-dir` |  |  | folder for one <name>_theta_cal.json per emitter (outcouple --theta-json, color --theta-json) |

<a id="cmd-tg-fit"></a>

### `tg-fit`

Glass transition temperature from ρ(T) on cooling: two-line fit, R²–T hill-top method (Lin 2021) and hyperbola (Patrone 2016), with bootstrap errors

Usage: `mobility_tool tg-fit [-h] [--window WINDOW] [--bin BIN] [--bootstrap BOOTSTRAP] [--seed SEED] [--prefer {r2,two-line,hyperbola}] [--out OUT] data`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `data` (required) |  |  | bulk.json of bulk-run, a gmx energy xvg with Temperature and Density, or a table T, ρ |
| `--window` | 200 |  | window(s) a / K of the R²–T method, e.g. 150,200,250 |
| `--bin` |  |  | average the points in temperature bins of this width / K |
| `--bootstrap` | 200 |  | bootstrap samples for the errors (0: none) |
| `--seed` | 1 |  | random seed of the bootstrap |
| `--prefer` | r2 | r2, two-line, hyperbola | method whose Tg tg-calib takes from the JSON |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-tg-calib"></a>

### `tg-calib`

Calibrate computed Tg on measured ones (linear fit, leave-one-out error)

Usage: `mobility_tool tg-calib [-h] [--ref [REF ...]] [--table TABLE] [--predict [PREDICT ...]] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--ref` |  |  | reference compounds: name=Tg_MD:Tg_exp, Tg_MD=Tg_exp or tg-fit.json=Tg_exp (K; suffix C for °C) |
| `--table` |  |  | csv with name, Tg_sim, Tg_exp (K) or Tg_sim_C, Tg_exp_C (°C) |
| `--predict` |  |  | computed Tg of new compounds (K, or suffix C) |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-order"></a>

### `order`

Order parameters of the molecular axes in a film (long axis, plane normal S_z, depth profile), as in Scherer 2024

Usage: `mobility_tool order [-h] [--resname RESNAME] [--atoms ATOMS] [--frames FRAMES] [--trim-bottom TRIM_BOTTOM] [--trim-top TRIM_TOP] [--slabs SLABS] [--T T] [--out OUT] film [film ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `film` (required) |  |  | film structure (.gro / .pdb, several frames allowed); several films or a seeds directory of film-setup --seeds: mean ± standard deviation over the seeds |
| `--resname` |  |  | residue name (default: the most common one) |
| `--atoms` |  |  | atom numbers within the residue for the axes, e.g. the conjugated core 1-24 (default: heavy atoms) |
| `--frames` |  |  | frame numbers (0-based), e.g. 0,5,10 (default: all) |
| `--trim-bottom` |  |  | leave out this many nm above the lowest centroid |
| `--trim-top` |  |  | leave out this many nm below the highest centroid |
| `--slabs` | 5 |  | slabs of the depth profile |
| `--T` |  |  | deposition temperature / K (stored for order-model) |
| `--out` |  |  | prefix of the JSON |

<a id="cmd-order-model"></a>

### `order-model`

Fit the rate model of molecular orientation during deposition, S(T) = [S_f + η S_u]/(1 + η), and predict S for other temperatures and deposition rates

Usage: `mobility_tool order-model [-h] [--Sf SF] [--Su SU] [--T-pred T_PRED] [--rate-factor RATE_FACTOR] [--out OUT] table`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `table` (required) |  |  | table T / K, S (two columns) |
| `--Sf` |  |  | fix the order parameter of flat-lying molecules |
| `--Su` |  |  | fix the order parameter of standing molecules |
| `--T-pred` |  |  | temperatures / K for predictions, e.g. 300,320 |
| `--rate-factor` |  |  | deposition rate changed by these factors, e.g. 1e-3,1e-6 |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-multipole"></a>

### `multipole`

Dipole and quadrupole moments in the molecular frame (Θ along the long axis and the π-plane normal, Qπ) from Gaussian outputs

Usage: `mobility_tool multipole [-h] [--source {density,charges}] [--out OUT] logs [logs ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `logs` (required) |  |  | Gaussian outputs (single point or optimization) |
| `--source` | density | density, charges | moments printed by Gaussian (electron density) or from the atomic charges of the output |
| `--out` |  |  | JSON (one file) or csv prefix (several files) |

<a id="cmd-film-dipoles"></a>

### `film-dipoles`

Distribution of molecular dipoles in an MD film (conformational spread), from the MD coordinates and the charges of the molecule

Usage: `mobility_tool film-dipoles [-h] --charges CHARGES [--resname RESNAME] [--frames FRAMES] [--gas GAS] [--out OUT] film`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `film` (required) |  |  | film or bulk structure (.gro / .pdb) |
| `--charges` (required) |  |  | Gaussian output with ESP charges, or a list of charges in the atom order of the residue |
| `--resname` |  |  | residue name (default: the most common one) |
| `--frames` |  |  | frame numbers (0-based) (default: all) |
| `--gas` |  |  | Gaussian output of the isolated molecule for the gas-phase dipole |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-ct-number"></a>

### `ct-number`

Charge-transfer number of excited states between fragments (Löwdin Ω analysis of the transition density), ΔE_ST and the near-triplet rule of Lin 2021

Usage: `mobility_tool ct-number [-h] --frag FRAG [FRAG ...] [--states STATES] [--tn-window TN_WINDOW] [--tn-dct TN_DCT] [--out OUT] fchk log`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `fchk` (required) |  |  | fchk of the ground state of the TD calculation |
| `log` (required) |  |  | Gaussian TD output (singlets, triplets or 50-50) |
| `--frag` (required) |  |  | fragments NAME=atoms, e.g. core=1-24 arms=25-80 (atoms not listed form the fragment 'rest') |
| `--states` |  |  | state numbers, e.g. 1-6 (default: all) |
| `--tn-window` | 0.1 |  | \|E(S1) − E(Tn)\| window / eV |
| `--tn-dct` | 0.5 |  | minimum \|CT(S1) − CT(Tn)\| of the rule |
| `--out` |  |  | prefix of the JSON |

<a id="cmd-fmo-ratio"></a>

### `fmo-ratio`

Frontier-orbital ratios R_A, R_D of donor and acceptor fragments (CT versus local excitation)

Usage: `mobility_tool fmo-ratio [-h] --donor DONOR --acceptor ACCEPTOR [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--donor` (required) |  |  | fchk / Gaussian output of the donor fragment, or HOMO,LUMO in eV (negative numbers: --donor=-5.5,-1.0) |
| `--acceptor` (required) |  |  | fchk / Gaussian output of the acceptor fragment, or HOMO,LUMO |
| `--out` |  |  | JSON file |

<a id="cmd-screen"></a>

### `screen`

Rule-based screening and ranking of molecules (IE/EA window, ΔE_ST, near-triplet rule, dipole, Qπ, EL estimate)

Usage: `mobility_tool screen [-h] [--table [TABLE ...]] [--collect [COLLECT ...]] [--name-regex NAME_REGEX] [--preset [PRESET ...]] [--rule [RULE ...]] [--el-shift EL_SHIFT] [--tn-window TN_WINDOW] [--tn-dct TN_DCT] [--strict] [--sort SORT] [--descending] [--top TOP] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--table` |  |  | csv with name and the quantities (IE, EA, S1, T1, CT_S1 …) |
| `--collect` |  |  | folders (or files) with ct-number, multipole and omega-read JSON outputs |
| `--name-regex` |  |  | regular expression for the molecule name in file names |
| `--preset` |  |  | rule sets: tadf-single-layer, trap-free-film |
| `--rule` |  |  | rules, e.g. 'IE<=6.2' 'dEST<0.1' 'dipole<2' |
| `--el-shift` |  |  | EL maximum = S1 − shift (eV; 0.266 in Lin 2021) |
| `--tn-window` | 0.1 |  | near-triplet window / eV |
| `--tn-dct` | 0.5 |  | near-triplet minimum \|ΔCT\| |
| `--strict` |  |  | a quantity that is not known fails the rule |
| `--sort` |  |  | rank the molecules by this quantity, e.g. dest |
| `--descending` |  |  | largest value first |
| `--top` | 30 |  | rows printed |
| `--out` |  |  | prefix of the csv and figure |

<a id="cmd-bench-ref"></a>

### `bench-ref`

Literature reference data of amorphous OLED materials (Mondal 2021, Scherer 2024, Lin 2021) and the comparison of your results with them

Usage: `mobility_tool bench-ref [-h] [--dataset {mondal2021,scherer2024,lin2021tadf,exp4}] [--results RESULTS] [--list] [--write WRITE] [--detail] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--dataset` | mondal2021 | mondal2021, scherer2024, lin2021tadf, exp4 | reference data set |
| `--results` |  |  | csv with name and quantities (see --list) |
| `--list` |  |  | list the data sets and their quantities |
| `--write` |  |  | with --list: write the data sets as csv into this folder |
| `--detail` |  |  | print every reference value with method, conditions and source (exp4: measured values of TAPC, NPB, CBP, mCP) |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-torsion-gen"></a>

### `torsion-gen`

Gaussian relaxed scan input of a dihedral (for torsion-fit)

Usage: `mobility_tool torsion-gen [-h] --atoms ATOMS [--step STEP] [--level LEVEL] [--charge CHARGE] [--mult MULT] [--nproc NPROC] [--mem MEM] [--out OUT] structure`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `structure` (required) |  |  | optimized structure (xyz / gjf / log / fchk / pdb) |
| `--atoms` (required) |  |  | dihedral i,j,k,l (atom numbers from 1) |
| `--step` | 10.0 |  | scan step / degree (default 10 → 36 points) |
| `--level` | B3LYP/6-31G(d) EmpiricalDispersion=GD3BJ |  | method / basis |
| `--charge` |  |  | Molecular charge (default 0) |
| `--mult` | 1 |  | Spin multiplicity of the neutral molecule (default 1) |
| `--nproc` | 8 |  | Processors per Gaussian job (%nprocshared) |
| `--mem` | 8GB |  | Memory per Gaussian job (%mem), e.g. 16GB |
| `--out` |  |  | input file name |

<a id="cmd-torsion-fit"></a>

### `torsion-fit`

Fit a torsion profile (relaxed scan, optionally minus the force field without this torsion) to Fourier / RB terms: itp lines, barrier, conformer populations

Usage: `mobility_tool torsion-fit [-h] --qm QM [--atoms ATOMS] [--mm MM] [--unit {auto,hartree,kj,kcal}] [--terms TERMS] [--asym] [--weight-T WEIGHT_T] [--temp TEMP] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--qm` (required) |  |  | Gaussian relaxed-scan log (with --atoms) or a table φ, E |
| `--atoms` |  |  | dihedral i,j,k,l (from 1); needed for a Gaussian log |
| `--mm` |  |  | table φ, E_MM of the force field with this torsion switched off (kJ/mol) |
| `--unit` | auto | auto, hartree, kj, kcal | energy unit of tables |
| `--terms` | 4 |  | Fourier terms (≤ 5 also gives the RB form) |
| `--asym` |  |  | also sin terms (asymmetric profile; no RB form) |
| `--weight-T` |  |  | Boltzmann weights at this temperature / K |
| `--temp` | 300.0 |  | temperature of the conformer populations / K |
| `--out` |  |  | prefix of the JSON, itp and figure |

<a id="cmd-ff-charges"></a>

### `ff-charges`

Force-field charges from a QM calculation written into an itp: graph matching, symmetry averaging, scaling, integer total, dipole check

Usage: `mobility_tool ff-charges [-h] --itp ITP --charges CHARGES [--kind {auto,esp,cm5,mulliken}] [--scale SCALE] [--total TOTAL] [--no-sym] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--itp` (required) |  |  | molecule itp to update ([ atoms ] and [ bonds ]) |
| `--charges` (required) |  |  | Gaussian output (ESP / CM5 / Mulliken) or a file with lines 'element x y z q' (atomic charges from a partitioning program) |
| `--kind` | auto | auto, esp, cm5, mulliken | charges to take from a Gaussian output (auto: ESP, then CM5, then Mulliken) |
| `--scale` | 1.0 |  | multiply all charges (e.g. 1.2 for CM5 in condensed phase) |
| `--total` |  |  | total charge (default: nearest integer) |
| `--no-sym` |  |  | do not average symmetry-equivalent atoms |
| `--out` |  |  | new itp (default <itp>_q.itp) |

<a id="cmd-ff-build"></a>

### `ff-build`

Force field of one molecule from its optimized structure, no external topology program: bonds and angles from the geometry, external program-type atom types, torsions by bond class, fast charges or ESP charges; writes itp + gro for bulk-setup / film-setup / md-setup

Usage: `mobility_tool ff-build [-h] [--name NAME] [--charges CHARGES] [--kind {auto,esp,cm5,mulliken}] [--scale SCALE] [--total TOTAL] [--no-sym] [--out OUT] structure`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `structure` (required) |  |  | optimized structure (xyz / gjf / log / fchk / pdb) |
| `--name` |  |  | molecule and residue name (≤ 5 characters used as residue name) |
| `--charges` |  |  | Gaussian output (ESP / CM5 / Mulliken) or a file with lines 'element x y z q'; default: fast Gasteiger–Marsili charges |
| `--kind` | auto | auto, esp, cm5, mulliken | charges to take from a Gaussian output (auto: ESP, then CM5, then Mulliken) |
| `--scale` | 1.0 |  | multiply all charges (e.g. 1.2 for CM5 in condensed phase) |
| `--total` |  |  | total charge of the molecule |
| `--no-sym` |  |  | do not average symmetry-equivalent atoms |
| `--out` | ff |  | output folder |

<a id="cmd-cg-map"></a>

### `cg-map`

Coarse-grained mapping of a molecule (rings and groups of heavy atoms → beads) and of all-atom MD frames onto CG frames

Usage: `mobility_tool cg-map [-h] [--mapping MAPPING] [--ring-beads RING_BEADS] [--size SIZE] [--gro GRO] [--resname RESNAME] [--out OUT] structure`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `structure` (required) |  |  | reference molecule (xyz / gjf / log / fchk / pdb), atom order of the MD |
| `--mapping` |  |  | mapping file: one bead per line 'NAME: 1-6,13,14' (default automatic) |
| `--ring-beads` | 1 |  | beads per ring in the automatic mapping (1–3) |
| `--size` | 4 |  | largest number of heavy atoms of a non-ring bead |
| `--gro` |  |  | all-atom MD frames (.gro) to map |
| `--resname` |  |  | residue name of the molecule in --gro |
| `--out` |  |  | prefix of the output files |

<a id="cmd-cg-bonded"></a>

### `cg-bonded`

Bonded CG parameters by Boltzmann inversion of the mapped all-atom distributions: CG itp, tables, figure

Usage: `mobility_tool cg-bonded [-h] --mapping MAPPING --gro GRO [--temp TEMP] [--name NAME] [--eps EPS] [--k-max K_MAX] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--mapping` (required) |  |  | _mapping.json of cg-map |
| `--gro` (required) |  |  | CG frames of cg-map (mapped all-atom MD) |
| `--temp` | 300.0 |  | temperature of the all-atom MD / K |
| `--name` | CGMOL |  | molecule name in the itp |
| `--eps` | 2.0 |  | initial LJ ε of the beads / kJ mol⁻¹ |
| `--k-max` |  |  | cap of the bond force constants / kJ mol⁻¹ nm⁻² (stiff bonds limit the time step) |
| `--out` |  |  | prefix of the output files |

<a id="cmd-cg-ibi"></a>

### `cg-ibi`

Non-bonded CG potentials by iterative Boltzmann inversion of the bead RDFs (with an optional pressure correction): GROMACS tables per bead-type pair

Usage: `mobility_tool cg-ibi [-h] [--mapping MAPPING] [--target TARGET] [--state STATE] [--current CURRENT] [--temp TEMP] [--alpha ALPHA] [--pressure PRESSURE] [--p-target P_TARGET] [--p-scale P_SCALE] [--r-max R_MAX] [--dr DR] [--table-ext TABLE_EXT] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--mapping` |  |  | _mapping.json of cg-map (first iteration) |
| `--target` |  |  | mapped all-atom frames (.gro of cg-map): target RDFs (first iteration) |
| `--state` |  |  | ibi_state.json of the previous iteration |
| `--current` |  |  | frames of the CG MD run with the last tables |
| `--temp` | 300.0 |  | temperature / K (first iteration) |
| `--alpha` | 0.2 |  | IBI damping factor |
| `--pressure` |  |  | pressure of the CG run / bar (adds a linear correction) |
| `--p-target` | 1.0 |  | target pressure / bar |
| `--p-scale` | 0.1 |  | size of the pressure correction / kT |
| `--r-max` | 15.0 |  | cut-off of the potentials / Å |
| `--dr` | 0.2 |  | RDF bin / Å |
| `--table-ext` | 1.0 |  | tables extend to this distance / nm |
| `--out` |  |  | output folder (default: cg_ibi or the folder of --state) |

<a id="cmd-cg-speedup"></a>

### `cg-speedup`

Time-scale factor of a CG model: centre-of-mass diffusion of the CG run against the mapped all-atom run at the same temperature

Usage: `mobility_tool cg-speedup [-h] --aa AA --cg CG --mapping MAPPING [--resname RESNAME] [--dt-aa DT_AA] [--dt-cg DT_CG] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--aa` (required) |  |  | mapped all-atom frames (.gro of cg-map --gro) |
| `--cg` (required) |  |  | frames of the CG MD (.gro, same molecules and temperature) |
| `--mapping` (required) |  |  | _mapping.json of cg-map |
| `--resname` |  |  | residue name (default: all molecules with the bead count) |
| `--dt-aa` |  |  | time between all-atom frames / ps (default: t= in the gro titles) |
| `--dt-cg` |  |  | time between CG frames / ps (default: t= in the gro titles) |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-cg-backmap"></a>

### `cg-backmap`

CG film → all-atom film: best-fitting all-atom conformer per molecule superposed on the beads; topology, energy minimisation and relaxation inputs

Usage: `mobility_tool cg-backmap [-h] --species SPECIES [SPECIES ...] [--library [LIBRARY ...]] [--frame FRAME] [--contact CONTACT] [--ff-top FF_TOP] [--expand EXPAND] [--max-conf MAX_CONF] [--k-best K_BEST] [--temp TEMP] [--rc RC] [--relax-ps RELAX_PS] [--out OUT] [--run] [--gmx GMX] [--nt NT] film`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `film` (required) |  |  | CG film frames (.gro, e.g. final_frames.gro of film-run with --cg) |
| `--species` (required) |  |  | NAME=mapping.json,aa.itp[,aa_geometry] per residue name of the CG film |
| `--library` |  |  | all-atom MD frames (.gro) as conformer library, NAME=file for one species |
| `--frame` | -1 |  | frame of the CG film (default: the last) |
| `--contact` | 1.0 |  | atom–atom distance between molecules counted as a clash / Å |
| `--ff-top` |  |  | all-atom topol.top whose [ defaults ] / [ atomtypes ] are used when the itp files carry no atom types |
| `--expand` | 1.0 |  | scale the CG film by this factor first, e.g. (ρ_CG/ρ_all-atom)^(1/3) when the CG film is denser |
| `--max-conf` | 2000 |  | largest number of library conformers (random subset) |
| `--k-best` | 8 |  | conformers tried per clashing molecule (lowest bead RMSD first) |
| `--temp` | 300.0 |  | temperature of the relaxation / K |
| `--rc` | 1.2 |  | cut-off / nm |
| `--relax-ps` | 50.0 |  | length of the relaxation / ps |
| `--out` | backmap |  | output folder |
| `--run` |  |  | run the minimisation and relaxation with GROMACS |
| `--gmx` | gmx |  | GROMACS command |
| `--nt` | 8 |  | threads of mdrun |

<a id="cmd-gsp"></a>

### `gsp`

Spontaneous orientation polarization and surface potential (mV/nm) of a deposited film from the MD charges

Usage: `mobility_tool gsp [-h] [--film-dir FILM_DIR] [--charges [CHARGES ...]] [--eps EPS] [--trim TRIM] [--dz DZ] [--thickness THICKNESS] [--out OUT] [film ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `film` (required) |  |  | film frames (.gro; default final_frames.gro of --film-dir); several films or a seeds directory of film-setup --seeds: mean ± standard deviation |
| `--film-dir` |  |  | film-setup directory: charges from its itp files |
| `--charges` |  |  | NAME=file with the charges of residue NAME (itp, Gaussian output or one value per line) |
| `--eps` | 3.0 |  | electronic permittivity that screens the potential (≈ n², e.g. from refractive) |
| `--trim` | 10.0 |  | Å left out at the bottom and top of the film for the interior polarization |
| `--dz` | 0.5 |  | bin of the charge profile / Å |
| `--thickness` |  |  | also give the surface potential of a film of this thickness / nm |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-tsl"></a>

### `tsl`

Thermally stimulated luminescence glow curve from a computed DOS (site energies or σ), compared with a measured curve

Usage: `mobility_tool tsl [-h] [--sigma SIGMA] [--energies ENERGIES] [--column COLUMN] [--flip] [--bw BW] [--n0 N0] [--density DENSITY] [--mw MW] [--alpha ALPHA] [--nu0 NU0] [--beta BETA] [--t0 T0] [--tmax TMAX] [--dT DT] [--dwell DWELL] [--p-rec P_REC] [--exp EXP] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--sigma` |  |  | width of a Gaussian DOS / eV |
| `--energies` |  |  | site energies / eV (CSV or text; e.g. film-sites or site-disorder output) |
| `--column` |  |  | column of --energies (default: first numeric column) |
| `--flip` |  |  | reverse the sign of the energies (deep states must be low) |
| `--bw` |  |  | smoothing of the site-energy histogram / eV |
| `--n0` | 1e+21 |  | site density / cm⁻³ |
| `--density` |  |  | film density / g cm⁻³ (with --mw instead of --n0) |
| `--mw` |  |  | molar mass / g mol⁻¹ |
| `--alpha` | 2.0 |  | localization length / Å |
| `--nu0` | 1000000000000.0 |  | attempt-to-hop frequency / s⁻¹ |
| `--beta` | 0.1 |  | heating rate / K s⁻¹ |
| `--t0` | 5.0 |  | start temperature / K |
| `--tmax` | 300.0 |  | end temperature / K |
| `--dT` | 0.25 |  | temperature step / K |
| `--dwell` | 600.0 |  | time between excitation and heating / s |
| `--p-rec` | 0.01 |  | probability that a released carrier recombines |
| `--exp` |  |  | measured glow curve: T / K, intensity |
| `--out` |  |  | prefix of the output files (default tsl) |

<a id="cmd-cg-lj"></a>

### `cg-lj`

12-6 pair parameters of a CG model fitted to the all-atom bead RDFs and density by short NPT runs (GROMACS); the analytic alternative to the IBI tables for current GROMACS

Usage: `mobility_tool cg-lj [-h] --mapping MAPPING --itp ITP --target TARGET [--start START] [--temp TEMP] [--density DENSITY] [--state2 STATE2] [--iter ITER] [--ns NS] [--every EVERY] [--gmx GMX] [--nt NT] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--mapping` (required) |  |  | _mapping.json of cg-map |
| `--itp` (required) |  |  | CG itp of cg-bonded |
| `--target` (required) |  |  | mapped all-atom frames (.gro of cg-map --gro) |
| `--start` |  |  | CG start structure (default: first frame of --target) |
| `--temp` | 300.0 |  | temperature of the all-atom MD / K |
| `--density` |  |  | target density / g cm⁻³ (default: from --target) |
| `--state2` |  |  | second all-atom state point T:density (K:g cm⁻³) to fix the cohesion |
| `--iter` | 12 |  | maximum iterations |
| `--ns` | 1.0 |  | length of each NPT run / ns |
| `--every` | 4 |  | use every n-th target frame |
| `--gmx` | gmx |  | GROMACS command |
| `--nt` | 4 |  | threads of mdrun |
| `--out` | cg_lj |  | output folder |

<a id="cmd-state-track"></a>

### `state-track`

Follow excited states along an optimization, scan or frames by the overlap of their excitation vectors: root flips, continuous state labels, selection of the state of interest and a restart input on the right state

Usage: `mobility_tool state-track [-h] [--root ROOT] [--min-overlap MIN_OVERLAP] [--select {lowest,bright,brightest,match,ct,le}] [--mult MULT] [--f-min F_MIN] [--ref REF] [--fchk FCHK] [--frag [FRAG ...]] [--color-overlap] [--write-restart WRITE_RESTART] [--charge CHARGE] [--spin-mult SPIN_MULT] [--out OUT] logs [logs ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `logs` (required) |  |  | Gaussian TD outputs: one optimization log, or several outputs in order |
| `--root` |  |  | root followed at the first step (default: the one marked for optimization, else 1) |
| `--min-overlap` | 0.5 |  | overlap below which two states are not taken as the same state |
| `--select` |  | lowest, bright, brightest, match, ct, le | pick a state in the last set: lowest, lowest bright (f ≥ --f-min), brightest, best match to --ref, largest / smallest charge-transfer number (needs --fchk, --frag) |
| `--mult` |  |  | restrict the selection to Singlet, Triplet, Doublet … |
| `--f-min` | 0.05 |  | oscillator strength of a bright state |
| `--ref` |  |  | reference state FILE:N for --select match, e.g. fc_td.log:2 |
| `--fchk` |  |  | fchk of the last output for --select ct / le |
| `--frag` |  |  | fragments NAME=atoms for --select ct / le, e.g. D=1-20 A=21-40 |
| `--color-overlap` |  |  | second figure: energy of every state at every step coloured by its overlap with the reference state (--ref, else the root followed at the first step) |
| `--write-restart` |  |  | write a Gaussian input on the tracked state (from the step before the first flip) |
| `--charge` |  |  | charge of the restart input |
| `--spin-mult` | 1 |  | spin multiplicity of the restart input |
| `--out` |  |  | prefix of the JSON, CSV and figure |

<a id="cmd-diabat"></a>

### `diabat`

Diabatic states and couplings between local and charge-transfer excitations (generalized Mulliken–Hush and fragment charge difference) from one TD output and its fchk

Usage: `mobility_tool diabat [-h] --states STATES --frag FRAG [FRAG ...] [--donor DONOR] [--acceptor ACCEPTOR] [--method {gmh,fcd,both}] [--ground] [--axis AXIS] [--dipoles DIPOLES] [--out OUT] fchk log`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `fchk` (required) |  |  | fchk of the ground state of the TD calculation |
| `log` (required) |  |  | Gaussian TD output (configurations printed for every state) |
| `--states` (required) |  |  | excited states to mix, e.g. 1-3 or 1,4 |
| `--frag` (required) |  |  | fragments NAME=atoms, e.g. D=1-20 A=21-40 (atoms not listed form the fragment rest) |
| `--donor` |  |  | donor fragment (default: the first) |
| `--acceptor` |  |  | acceptor fragment (default: the second) |
| `--method` | both | gmh, fcd, both | diabatization operator |
| `--ground` |  |  | include the ground state (couplings to the ground state, e.g. charge recombination) |
| `--axis` |  |  | transfer axis x,y,z for GMH (default: donor → acceptor centroids) |
| `--dipoles` |  |  | table 'i j μx μy μz' (e bohr) of state and transition dipoles for GMH instead of the point-charge dipoles |
| `--out` |  |  | prefix of the JSON file |

<a id="cmd-film-network"></a>

### `film-network`

Mobility of large networks with the disorder statistics of a computed film: the film network is tiled, site energies are redrawn as a correlated random field and couplings by hop length; μ versus box size and its limit μ∞

Usage: `mobility_tool film-network [-h] --sites SITES --pairs PAIRS [--lam LAM [LAM ...]] [--lambda-json LAMBDA_JSON] [--outer-auto] [--outer-temperature OUTER_TEMPERATURE] [--lam-out LAM_OUT] [--rate {mlj,mlj2,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--hw HW] [--gas [GAS ...]] [--carriers {hole,electron} [{hole,electron} ...]] [--temperature TEMPERATURE] [--sizes SIZES] [--seeds SEEDS] [--seed SEED] [--couplings {resample,keep}] [--corr CORR] [--fields [FIELDS ...]] [--experiment {,tof,sclc}] [--thickness THICKNESS] [--voltages [VOLTAGES ...]] [--density DENSITY] [--eps-r EPS_R] [--tof-films TOF_FILMS] [--trim TRIM] [--no-ablation] [--no-error-range] [--temperatures [TEMPERATURES ...]] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--sites` (required) |  |  | _sites.csv of site-disorder (as film-kmc) |
| `--pairs` (required) |  |  | _pairs.csv of film-couplings (as film-kmc) |
| `--lam` |  |  | internal reorganization energy / eV: one value, or RES=value per species |
| `--lambda-json` |  |  | JSON of film-lambda: λ, λ_out and gas-phase levels per carrier (as film-kmc); --lam and --lam-out override it |
| `--outer-auto` |  |  | Use equilibrium rigid QM sites to estimate outer lambda from contacts. Requires --lam |
| `--outer-temperature` | 300.0 |  | Temperature of the equilibrium MD used by --outer-auto / K, independent of the transport temperature |
| `--lam-out` |  |  | outer-sphere (classical) reorganization energy / eV; MLJ needs a finite value (default: from --lambda-json, else 0.1) |
| `--rate` | mlj | mlj, mlj2, marcus, miller | hopping-rate model |
| `--lam-split` |  |  | with --rate mlj2: RES=λ1,λ2 per species (as film-kmc) |
| `--hw` | 0.2 |  | effective quantum mode of MLJ / eV |
| `--gas` |  |  | gas-phase levels when hosts and guests are mixed (as film-kmc) |
| `--carriers` | ['hole'] | hole, electron | carrier types to compute |
| `--temperature` | 300.0 |  | temperature / K |
| `--sizes` | 1,2,3,4 |  | supercell sizes N (N × N, or N × N × N for boxes periodic in z) |
| `--seeds` | 3 |  | random networks per size |
| `--seed` | 1 |  | random seed |
| `--couplings` | resample | resample, keep | redraw couplings by hop length (resample) or copy them with the tiles (keep) |
| `--corr` |  |  | correlation a,ξ (ξ in Å) instead of the fit to the film |
| `--fields` |  |  | field strengths / V/cm: μ(F) of the largest networks and the Poole–Frenkel slope, to compare with time-of-flight data at the measured fields, e.g. 1.66e5 2.5e5 3.33e5 4.13e5 |
| `--experiment` |  | , tof, sclc | mobility at the conditions of a measurement: carrier density of a time-of-flight (tof, upper bound from C·V) or space-charge-limited current (sclc) experiment, from --thickness and the fields |
| `--thickness` |  |  | film thickness of the measurement / nm, e.g. 1200 |
| `--voltages` |  |  | applied voltages / V (minus the built-in voltage) instead of --fields; field = V / thickness |
| `--density` |  |  | carrier density / cm⁻³, when it is known, instead of the value from --experiment |
| `--eps-r` | 3.0 |  | relative permittivity of the film for --experiment |
| `--tof-films` | 4 |  | with --experiment tof: random films of the full thickness for the photocurrent transients (0 = skip; about half a minute per film and field for 1 µm) |
| `--trim` |  |  | drop molecules within this distance (Å) of the film surfaces |
| `--no-ablation` |  |  | skip the comparison with uncorrelated energies |
| `--no-error-range` |  |  | do not compute and print the numerical error range of the mobility (it is given by default) |
| `--temperatures` |  |  | μ(T) of the largest networks at these temperatures / K, fitted like experimental data (GDM σ, Arrhenius E_a) without the finite-size error of the film, e.g. 200 225 250 275 300 325 350 |
| `--out` |  |  | prefix of the JSON and figures |

<a id="cmd-film-units"></a>

### `film-units`

Hopping units inside molecules: split molecules of weakly coupled units (e.g. two triarylamine halves) into units with unit energies, intramolecular and intermolecular unit couplings; sites and pairs CSV for film-kmc

Usage: `mobility_tool film-units [-h] --gro GRO [GRO ...] --species SPECIES [SPECIES ...] --units RES=SPEC [RES=SPEC ...] --sites SITES --pairs PAIRS [--frames FRAMES] [--carriers {hole,electron} [{hole,electron} ...]] [--radius RADIUS] [--eps-scale EPS_SCALE] [--z-period {none,box}] [--induction] [--induction-inner INDUCTION_INNER] [--unit-lambda RES=SPEC [RES=SPEC ...]] [--lambda-json LAMBDA_JSON] [--export-fragments EXPORT_FRAGMENTS] [--no-loc] [--quiet] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` (required) |  |  | same .gro as site-disorder and film-couplings |
| `--species` (required) |  |  | as in site-disorder |
| `--units` (required) |  |  | units per residue: RES=auto (split at sp³ carbons) or atom ranges RES=1-40;41-80 |
| `--sites` (required) |  |  | _sites.csv of site-disorder (molecule level) |
| `--pairs` (required) |  |  | _pairs.csv of film-couplings (neighbour list and images) |
| `--frames` |  |  | last N frames of each .gro (0 = all; as site-disorder) |
| `--carriers` | ['hole', 'electron'] | hole, electron | carrier types to compute |
| `--radius` | 20.0 |  | environment radius / Å of the localization term |
| `--eps-scale` | 1.0 |  | scale of the EHT unit-energy differences (EHT usually underestimates conformational shifts) |
| `--z-period` | none | none, box | box: 3D-periodic bulk glass |
| `--induction` |  |  | localization term with induction: the charge of each unit in the polarizable environment (Thole, as site-disorder) instead of the permanent-charge potential only |
| `--induction-inner` | 10.0 |  | --induction: molecules within this distance / Å are polarized self-consistently, the others to first order |
| `--unit-lambda` |  |  | reorganization energy of the units: RES=λ (eV, all units), RES=λ1,λ2 (one per unit) or RES=neutral_freq,ion_freq (frequency outputs of the molecule: atom decomposition of λ scaled by the ion charge on each unit; needs --lambda-json). Writes <out>_lambda.json for film-kmc |
| `--lambda-json` |  |  | JSON of film-lambda (λ, λ_out, gas-phase levels): the unit λ replace the molecular λ in a copy (<out>_lambda.json) |
| `--export-fragments` |  |  | write capped unit fragments (H on the cut bonds) to this folder, for a four-point λ of each unit (reorg-gen) |
| `--no-loc` |  |  | leave out the electrostatic localization term (charge change on one unit instead of the whole molecule); for comparison |
| `--quiet` |  |  | Less output |
| `--out` |  |  | prefix of the outputs (default film_units) |

<a id="cmd-film-kmc-mc"></a>

### `film-kmc-mc`

Many carriers at once on the computed film: explicit carriers with site exclusion and Coulomb repulsion, μ versus carrier density compared with the mean-field result and the single carrier

Usage: `mobility_tool film-kmc-mc [-h] --sites SITES --pairs PAIRS [--lam LAM [LAM ...]] [--lambda-json LAMBDA_JSON] [--lam-out LAM_OUT] [--rate {mlj,mlj2,marcus,miller}] [--lam-split [LAM_SPLIT ...]] [--hw HW] [--gas [GAS ...]] [--carrier {hole,electron,both}] [--lam-electron [LAM_ELECTRON ...]] [--k-rec K_REC] [--temperature TEMPERATURE] [--fractions FRACTIONS] [--field FIELD] [--direction {x,y,z}] [--eps-r EPS_R] [--r-cut R_CUT] [--steps STEPS] [--tile TILE] [--seed SEED] [--trim TRIM] [--no-mean-field] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--sites` (required) |  |  | _sites.csv of site-disorder (as film-kmc) |
| `--pairs` (required) |  |  | _pairs.csv of film-couplings (as film-kmc) |
| `--lam` |  |  | internal reorganization energy / eV: one value, or RES=value per species |
| `--lambda-json` |  |  | JSON of film-lambda: λ, λ_out and gas-phase levels per carrier (as film-kmc); --lam and --lam-out override it |
| `--lam-out` |  |  | outer-sphere (classical) reorganization energy / eV; MLJ needs a finite value (default: from --lambda-json, else 0.1) |
| `--rate` | mlj | mlj, mlj2, marcus, miller | hopping-rate model |
| `--lam-split` |  |  | with --rate mlj2: RES=λ1,λ2 per species (as film-kmc) |
| `--hw` | 0.2 |  | effective quantum mode of MLJ / eV |
| `--gas` |  |  | gas-phase levels when hosts and guests are mixed (as film-kmc) |
| `--carrier` | hole | hole, electron, both | carrier type of the run; both: holes and electrons together with recombination (μ of each, recombination coefficient against the Langevin value, where excitons form) |
| `--lam-electron` |  |  | with --carrier both: reorganization energy of the electrons if different from --lam |
| `--k-rec` |  |  | with --carrier both: recombination rate of an electron–hole pair on neighbouring molecules / s⁻¹ (0 = instant) |
| `--temperature` | 300.0 |  | temperature / K |
| `--fractions` | 0.001,0.003,0.01,0.03 |  | carrier densities n/N (carriers per site); 10⁻³–10⁻² is typical of an OLED transport layer |
| `--field` | 100000.0 |  | field strength of the drift / V cm⁻¹ |
| `--direction` | x | x, y, z | field direction (must be a periodic direction of the film box) |
| `--eps-r` | 3.0 |  | relative permittivity screening the carrier repulsion |
| `--r-cut` |  |  | Coulomb cut-off / Å (default: 30 Å or half the box, whichever is smaller; half the box with --carrier both) |
| `--steps` | 40000 |  | hops per run (the first half is relaxation) |
| `--tile` |  |  | supercell N of the film (default: smallest N with at least 8 carriers at the lowest density) |
| `--seed` | 1 |  | random seed |
| `--trim` |  |  | drop molecules within this distance (Å) of the film surfaces |
| `--no-mean-field` |  |  | skip the mean-field comparison |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-adp-disorder"></a>

### `adp-disorder`

Dynamic disorder of the transfer integrals from the measured atomic displacement parameters of the CIF: rigid-body TLS fit, sampling at the target temperature, EHT couplings; bounds of σ_J and its shares by motion

Usage: `mobility_tool adp-disorder [-h] [--temp TEMP] [--t-meas T_MEAS] [--scale SCALE] [--samples SAMPLES] [--cutoff CUTOFF] [--min-j MIN_J] [--with-h] [--pi] [--seed SEED] [--tlt] [--plane PLANE] [--htau HTAU] [--size SIZE] [--realizations REALIZATIONS] [--eht-scale EHT_SCALE] [--out OUT] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | single-crystal CIF with anisotropic displacement parameters (U_ij) |
| `--temp` | 300.0 |  | target temperature / K |
| `--t-meas` |  |  | measurement temperature / K (default: from the CIF, else 293 K) |
| `--scale` |  |  | amplitude scale factor instead of T/T_meas (e.g. 1 to keep the measured amplitudes) |
| `--samples` | 100 |  | samples per dimer and bound |
| `--cutoff` | 4.0 |  | neighbour search: shortest atom distance / Å |
| `--min-j` | 2.0 |  | leave out pairs with \|J\| below this / meV |
| `--with-h` |  |  | include hydrogen atoms (isotropic U) in the TLS fit |
| `--pi` |  |  | use the highest occupied / lowest unoccupied π orbitals |
| `--seed` | 7 |  | random seed |
| `--tlt` |  |  | also run transient localization with the σ of every bond (both bounds) |
| `--plane` | ab |  | --tlt: transport plane |
| `--htau` | 5.0 |  | --tlt: ħ/τ / meV |
| `--size` |  |  | --tlt: supercell size (0: automatic) |
| `--realizations` | 10 |  | --tlt: disorder realizations |
| `--eht-scale` | 1 |  | --tlt: scale of the EHT couplings (as in tlt) |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-tlt-map"></a>

### `tlt-map`

Band anisotropy map of the transport layer: J̄, Θ, φ, loop sign (frustrated or not), transient-localization gain of the isotropic ideal and literature values

Usage: `mobility_tool tlt-map [-h] [--plane PLANE] [--carrier {hole,electron} [{hole,electron} ...]] [--cutoff CUTOFF] [--min-frac MIN_FRAC] [--sigma SIGMA] [--adp-json ADP_JSON] [--htau HTAU] [--temp TEMP] [--size SIZE] [--realizations REALIZATIONS] [--no-tlt] [--eht-scale EHT_SCALE] [--ref REF] [--pi] [--out OUT] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | crystal structure |
| `--plane` | ab |  | transport plane (ab, bc, ac) |
| `--carrier` | ['hole', 'electron'] | hole, electron | carriers |
| `--cutoff` | 4.0 |  | neighbour search: shortest atom distance / Å |
| `--min-frac` | 0.1 |  | couplings below this fraction of the largest are not used for the triangle |
| `--sigma` | 0.3 |  | σ_J/J for the model TLT |
| `--adp-json` |  |  | take σ_J/J from adp-disorder (geometric mean of the bounds) |
| `--htau` | 5.0 |  | ħ/τ / meV for the model TLT |
| `--temp` | 300.0 |  | temperature / K |
| `--size` | 24 |  | model lattice size |
| `--realizations` | 8 |  | disorder realizations |
| `--no-tlt` |  |  | only the map, no model TLT |
| `--eht-scale` | bench |  | scale of the EHT couplings for J̄ and the model TLT (default bench: scaled to DFT dimer projection, comparable with the literature values; 1: unscaled) |
| `--ref` |  |  | show literature values of this material (e.g. rubrene, pentacene, C8-BTBT; 'all' for the whole table) |
| `--pi` |  |  | use the highest occupied / lowest unoccupied π orbitals |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-fet-check"></a>

### `fet-check`

Reliability of a measured transistor mobility before comparing it with calculations: μ(V_G), reliability factor r and μ_eff, threshold, kink warning; contact resistance and intrinsic mobility from several channel lengths

Usage: `mobility_tool fet-check [-h] [--mode {sat,lin}] [--vd VD] --length LENGTH --width WIDTH [--ci CI] [--eps EPS] [--thickness THICKNESS] [--window WINDOW] [--tlm TLM] [--vg-tlm VG_TLM] [--vth VTH] [--out OUT] transfer`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `transfer` (required) |  |  | transfer curve: table V_G (V), I_D (A) |
| `--mode` | sat | sat, lin | saturation or linear regime |
| `--vd` |  |  | drain voltage / V (linear regime) |
| `--length` (required) |  |  | channel length L / μm |
| `--width` (required) |  |  | channel width W / μm |
| `--ci` |  |  | gate capacitance / nF cm⁻² |
| `--eps` |  |  | dielectric constant of the gate insulator |
| `--thickness` |  |  | gate insulator thickness / nm |
| `--window` | 2 |  | points on each side for the smoothed derivative |
| `--tlm` |  |  | table L_um, R_on_ohm of devices with different channel lengths |
| `--vg-tlm` | -40.0 |  | --tlm: gate voltage of the resistances / V |
| `--vth` |  |  | --tlm: threshold voltage / V (default: from the transfer curve) |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-mu-t"></a>

### `mu-t`

Temperature dependence of calculated and measured mobilities: power-law exponent n (μ ∝ T^−n), activation energy, band-like or activated, comparison

Usage: `mobility_tool mu-t [-h] [--calc [CALC ...]] [--exp [EXP ...]] [--tmin TMIN] [--tmax TMAX] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--calc` |  |  | calculated series: [name=]file (table T, μ or JSON rows) |
| `--exp` |  |  | measured series: [name=]file (table T, μ) |
| `--tmin` |  |  | lowest temperature of the fits / K |
| `--tmax` | 1000000000.0 |  | highest temperature of the fits / K |
| `--out` |  |  | prefix of the JSON and figure |

<a id="cmd-case"></a>

### `case`

Built-in example cases with real molecules: copy the input files, run the built-in steps, compare the results with measured values

Usage: `mobility_tool case [-h] [--to TO] [--force] [--dir DIR] [--only ONLY] [--keep-going] [--quiet] [--reference] [--out OUT] [--track {,demo,formal,all}] {list,info,open,run,compare} [name]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `action` (required) |  | list, info, open, run, compare | list: the cases; info: the steps; open: copy a case into a working folder; run: the built-in steps in that folder; compare: results vs measured values |
| `name` (required) |  |  | case name, e.g. mcp |
| `--to` |  |  | open: target folder (default: the case's folder name in the current folder) |
| `--force` |  |  | open: refresh the bundled files of an existing folder |
| `--dir` |  |  | run / compare: the working folder of the case (default: the current folder when it is a copy of the case, else the case's folder name) |
| `--only` |  |  | run: only these steps (comma-separated step names) |
| `--keep-going` |  |  | run: continue after a failed step |
| `--quiet` |  |  | run: do not print the output of the steps |
| `--reference` |  |  | compare: use the bundled reference results |
| `--out` |  |  | compare: also write the results as a csv for bench-ref |
| `--track` |  | , demo, formal, all | info / run / compare: demo (fast teaching route, default for run and compare), formal (production inputs, compared at the measuring conditions) or all |

<a id="cmd-exp-compare"></a>

### `exp-compare`

Measured optical data against the predictions: PL / absorption / PLE / phosphorescence spectra (peak, FWHM, onset, Stokes shift, shape overlap), decay curves (one or two exponentials, rates with the PLQY) and ellipsometry n, k; text exports of the instruments are read directly

Usage: `mobility_tool exp-compare [-h] [--pl PL] [--abs ABS] [--ple PLE] [--phos PHOS] [--decay DECAY] [--irf IRF] [--nk NK] [--plqy PLQY] [--phi-prompt PHI_PROMPT] [--calc-spectrum CALC_SPECTRUM] [--calc-abs CALC_ABS] [--calc-pl CALC_PL] [--calc-phos CALC_PHOS] [--calc-td CALC_TD] [--td-fwhm TD_FWHM] [--td-shift TD_SHIFT] [--calc-rates CALC_RATES] [--temp TEMP] [--calc-nk CALC_NK] [--abs-band {lowest,max}] [--baseline {auto,edge,none}] [--time-unit {,ps,ns,us,ms,s}] [--nexp {1,2}] [--fit-start FIT_START] [--fit-end FIT_END] [--shift] [--unit {nm,eV}] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--pl` |  |  | measured PL (fluorescence) spectrum; FILE@N or FILE@name picks a column |
| `--abs` |  |  | measured absorption (absorbance or transmittance) spectrum |
| `--ple` |  |  | measured PL excitation spectrum (compared with the calculated absorption) |
| `--phos` |  |  | measured phosphorescence spectrum (low temperature or delayed gate) |
| `--decay` |  |  | measured PL decay (time, counts) |
| `--irf` |  |  | instrument response of the decay (same time axis): reconvolution fit |
| `--nk` |  |  | measured n, k (ellipsometry export: wavelength or energy, n, k; or n_o, k_o, n_e, k_e) |
| `--plqy` |  |  | measured PLQY (0–1): rate constants from the decay |
| `--phi-prompt` |  |  | measured prompt part of the PLQY (default: from the intensity fractions of the fit) |
| `--calc-spectrum` |  |  | CSV of the spectrum command (E_eV, absorption, fluorescence, phosphorescence) |
| `--calc-abs` |  |  | calculated absorption as a table (x, intensity) |
| `--calc-pl` |  |  | calculated emission as a table (x, intensity) |
| `--calc-phos` |  |  | calculated phosphorescence as a table (x, intensity) |
| `--calc-td` |  |  | Gaussian or ORCA excited-state output: vertical excitations broadened into an absorption spectrum |
| `--td-fwhm` | 0.3 |  | --calc-td: Gaussian FWHM / eV |
| `--td-shift` |  |  | --calc-td: shift of the excitation energies / eV |
| `--calc-rates` |  |  | JSON of tadf, tvcf or emitter-report (k_r, k_ISC, k_RISC, τ, PLQY) |
| `--temp` | 300.0 |  | temperature / K of the calculated rates |
| `--calc-nk` |  |  | refractive JSON (with --e0 or --td) or n k table (--write-nk) |
| `--abs-band` | lowest | lowest, max | absorption band compared: the lowest-energy band (S0→S1) or the strongest |
| `--baseline` | auto | auto, edge, none | baseline of measured spectra: auto (emission: lowest points; absorption: none), edge, none |
| `--time-unit` |  | , ps, ns, us, ms, s | time unit of the decay when the header does not say |
| `--nexp` | 2 | 1, 2 | largest number of exponentials fitted |
| `--fit-start` |  |  | start of the fitted range / ns (default: maximum) |
| `--fit-end` |  |  | end of the fitted range / ns |
| `--shift` |  |  | figure: move each calculated band onto the measured peak |
| `--unit` | nm | nm, eV | x axis of the spectra figure |
| `--out` |  |  | prefix of the outputs (default exp_compare) |

<a id="cmd-film-uq"></a>

### `film-uq`

Zero-field mobility uncertainty and evidence grade

Usage: `mobility_tool film-uq [-h] [--carrier {hole,electron}] [--out OUT] --network NETWORK [--sigma-delta SIGMA_DELTA]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--carrier` | hole | hole, electron | Carrier |
| `--out` | film_uq |  | Output prefix |
| `--network` (required) |  |  | film-network JSON |
| `--sigma-delta` |  |  | GDM sensitivity ± meV |

<a id="cmd-film-ensemble"></a>

### `film-ensemble`

Independent morphology convergence

Usage: `mobility_tool film-ensemble [-h] [--carrier {hole,electron}] [--out OUT] --plan PLAN [--filename FILENAME] [--tolerance TOLERANCE]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--carrier` | hole | hole, electron | Carrier |
| `--out` | film_ensemble |  | Output prefix |
| `--plan` (required) |  |  | film-setup seeds.json |
| `--filename` | film_network.json |  | Relative network JSON in each folder |
| `--tolerance` | 0.25 |  | Fractional tolerance |

<a id="cmd-film-outer"></a>

### `film-outer`

Outer reorganization energy from equilibrium contacts

Usage: `mobility_tool film-outer [-h] [--carrier {hole,electron}] [--out OUT] --sites SITES --pairs PAIRS [--temperature TEMPERATURE] [--min-frames MIN_FRAMES] [--geometry {unknown,qm,md}]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--carrier` | hole | hole, electron | Carrier |
| `--out` | film_outer |  | Output prefix |
| `--sites` (required) |  |  | Site energies CSV |
| `--pairs` (required) |  |  | Neighbour pairs CSV |
| `--temperature` | 300.0 |  | Equilibrium MD temperature / K |
| `--min-frames` | 5 |  | Minimum contact frames |
| `--geometry` | unknown | unknown, qm, md | Declared site geometry |

<a id="cmd-solvato"></a>

### `solvato`

Solvatochromism and host polarity: absorption and emission peaks, Stokes shift and ΔE_ST in solvents or rigid hosts from the ground- and excited-state dipoles (reaction field in a spherical cavity); fit of a measured solvent series (Lippert–Mataga)

Usage: `mobility_tool solvato [-h] [--s0 S0] [--s1 S1] [--mu-g MU_G] [--mu-e MU_E] [--td-s0 TD_S0] [--td-s1 TD_S1] [--e-abs E_ABS] [--e-em E_EM] [--e-t1 E_T1] [--t1-mode {none,le,ct}] [--mu-t MU_T] [--solvents SOLVENTS] [--host HOST] [--relax RELAX] [--electronic] [--radius RADIUS] [--mass MASS] [--density DENSITY] [--exp EXP] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--s0` |  |  | ground-state output (Gaussian / ORCA): dipole and geometry |
| `--s1` |  |  | excited-state output with the relaxed S1 density (TD optimization): dipole and geometry |
| `--mu-g` |  |  | ground-state dipole / D (\|μ\| or x,y,z) instead of --s0 |
| `--mu-e` |  |  | excited-state dipole / D (\|μ\| or x,y,z) instead of --s1 |
| `--td-s0` |  |  | TD output at the S0 geometry: vertical absorption energy of S1 |
| `--td-s1` |  |  | TD output at the S1 geometry: vertical emission energy (and T1) |
| `--e-abs` |  |  | gas-phase vertical absorption energy / eV |
| `--e-em` |  |  | gas-phase vertical emission energy / eV |
| `--e-t1` |  |  | gas-phase T1 energy / eV (for ΔE_ST) |
| `--t1-mode` | none | none, le, ct | dipole of T1: le = like the ground state (locally excited), ct = like S1 (charge transfer) |
| `--mu-t` |  |  | T1 dipole / D (\|μ\| or x,y,z), overrides --t1-mode |
| `--solvents` |  |  | comma list of solvents or name:eps:n (default: eight solvents from cyclohexane to acetonitrile) |
| `--host` |  |  | rigid film hosts: zeonex, ps, pmma or name:eps:n |
| `--relax` | 1.0 |  | fraction of the orientational relaxation around the excited state (1 solution; < 1 for rigid films) |
| `--electronic` |  |  | include the electronic polarization term ½(μ_e² − μ_g²)R(n²) (by default part of the constant gas → solution offset) |
| `--radius` |  |  | cavity radius / Å (default from the molar volume) |
| `--mass` |  |  | molar mass / g/mol (default from the geometry) |
| `--density` | 1.0 |  | density for the cavity volume / g/cm³ |
| `--exp` |  |  | measured series: CSV with solvent, abs, pl (nm or eV) [, eps, n] |
| `--out` |  |  | prefix of the outputs (default solvato) |

<a id="cmd-pl-aniso"></a>

### `pl-aniso`

Fluorescence anisotropy: r₀ from the angle between the absorbing and emitting transition dipoles, Perrin depolarization in solvents and energy-migration depolarization in doped films against the concentration; comparison with measured r

Usage: `mobility_tool pl-aniso [-h] [--abs-log ABS_LOG] [--em-log EM_LOG] [--abs-state ABS_STATE] [--beta BETA] [--tau TAU] [--solvents SOLVENTS] [--temp TEMP] [--volume VOLUME] [--mass MASS] [--mol-density MOL_DENSITY] [--wt WT] [--r0-homo R0_HOMO] [--film-density FILM_DENSITY] [--theta THETA] [--walks WALKS] [--seed SEED] [--exp-r EXP_R] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--abs-log` |  |  | TD output at the S0 geometry (absorbing state) |
| `--em-log` |  |  | TD output at the S1 geometry (emitting state S1) |
| `--abs-state` | 1 |  | excited state of the absorption (1 = S1, 2 = S2 …) |
| `--beta` |  |  | angle between the two dipoles / degree instead of the outputs |
| `--tau` |  |  | fluorescence lifetime / ns (prompt component) |
| `--solvents` |  |  | comma list of solvents (viscosity from the built-in table) or name:eps:n:eta |
| `--temp` | 298.15 |  | temperature / K |
| `--volume` |  |  | molecular volume / Å³ (default M/ρ) |
| `--mass` |  |  | molar mass / g/mol (default from the geometry) |
| `--mol-density` | 1.1 |  | density for the molecular volume / g/cm³ |
| `--wt` |  |  | weight fractions of the film series / wt%, comma list |
| `--r0-homo` |  |  | Förster radius between identical molecules / nm (from fret) |
| `--film-density` | 1.18 |  | film density / g/cm³ (PMMA 1.18) |
| `--theta` |  |  | horizontal dipole ratio Θ of the film (default isotropic) |
| `--walks` | 2000 |  | random walks per concentration |
| `--seed` | 1 |  | random seed |
| `--exp-r` |  |  | measured anisotropies: CSV with sample, r [, wt_percent, viscosity_cP, tau_ns] |
| `--out` |  |  | prefix of the outputs (default pl_aniso) |

<a id="cmd-cif-substitute"></a>

### `cif-substitute`

Isostructural substitution: replace side groups of a measured crystal by new groups (alkyl, branched alkyl, phenyl, cyclohexyl, phenylalkyl … or an xyz fragment), conformer search and relaxation of the groups, the molecule and the cell with a van der Waals force field, baseline correction from the parent; structures of not-yet-made molecules of a series for transfer integrals and mobility

Usage: `mobility_tool cif-substitute [-h] [--ref REF] [--list] [--groups] [--cut CUT] [--group GROUP] [--out OUT] [--name NAME] [--seeds SEEDS] [--relax-seeds RELAX_SEEDS] [--keep KEEP] [--max-iter MAX_ITER] [--fixed-cell] [--no-angles] [--no-baseline] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | CIF of the measured parent crystal |
| `--ref` | 1 |  | reference molecule (from 1); its symmetry copies are changed the same way |
| `--list` |  |  | list the atoms and side groups that can be cut, then stop |
| `--groups` |  |  | list the group names, then stop |
| `--cut` | auto |  | bonds A-B to cut (atom numbers of the reference molecule, from --list; comma list), or auto = side groups on the largest ring system |
| `--group` |  |  | new group(s), comma list: Cn, sec:a,b, br:a,b, tBu, Ph, PhCn, Cy6, ChxCn, 4-Hep, 2EH … or a .xyz fragment with a dummy atom X; one structure per group |
| `--out` |  |  | output folder (default <cif>_subst) |
| `--name` |  |  | stem of the output files (default: CIF name) |
| `--seeds` | 40 |  | random conformers of the group tried (plus a 30° grid) |
| `--relax-seeds` | 6 |  | best seeds relaxed in the fixed cell |
| `--keep` | 3 |  | conformers relaxed with the cell; alternatives within 1 kcal/mol are written too |
| `--max-iter` | 200 |  | steps per relaxation |
| `--fixed-cell` |  |  | keep the parent cell (only the groups and the molecule move) |
| `--no-angles` |  |  | relax only the cell lengths |
| `--no-baseline` |  |  | do not remove the force-field cell error found on the parent |

<a id="cmd-ml-calib"></a>

### `ml-calib`

Calibrate computed mobilities against measured ones (Δ-learning on log μ: offset, linear, ridge on descriptors, Gaussian process), judged by leave-one-out cross-validation, with jackknife+ prediction intervals for new materials; regime-weighted consensus of TLT and hopping results as the physics baseline

Usage: `mobility_tool ml-calib [-h] [--baseline {auto,calc,consensus,tlt,hop}] [--features FEATURES] [--models MODELS] [--coverage COVERAGE] [--cv {loo,group}] [--monotone MONOTONE] [--apply APPLY] [--out OUT] table`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `table` (required) |  |  | CSV: name, mu_exp (empty for materials to predict), mu_calc or mu_tlt + mu_hop (+ p_tlt or j_over_lambda), optional mu_exp_sd and descriptor columns (J, sigma_J, lambda …) |
| `--baseline` | auto | auto, calc, consensus, tlt, hop | physics baseline: auto = mu_calc, else the TLT/hopping consensus, else the one given |
| `--features` |  |  | descriptor columns for ridge / gp (comma list; default: every numeric column that is not reserved) |
| `--models` |  |  | models to compare (default raw,scale,linear,ridge,gp; those with too few data are skipped) |
| `--coverage` | 0.8 |  | nominal coverage of the prediction intervals |
| `--cv` | loo | loo, group | cross-validation for the model choice: loo (leave one material out) or group (leave one family out; column group / family / scaffold) |
| `--monotone` |  |  | sign constraints of ridge coefficients, e.g. 'D_eff:+,sigma_over_J:-' (a descriptor may only act in the given direction) |
| `--apply` |  |  | saved model (JSON of an earlier run) applied to the table |
| `--out` |  |  | prefix of the outputs (default <table>_mlcalib) |

<a id="cmd-crystal-bench"></a>

### `crystal-bench`

Molecular-crystal mobility benchmark: a folder of CIF files → built-in EHT couplings, dynamic disorder from the measured displacement parameters, transient-localization and hopping mobilities → table against the built-in measured values → ml-calib

Usage: `mobility_tool crystal-bench [-h] [--list] [--checklist CHECKLIST] [--exp EXP] [--carrier {auto,hole,electron,both}] [--lambda-dir LAMBDA_DIR] [--lambda-table LAMBDA_TABLE] [--lam LAM] [--planes PLANES] [--temp TEMP] [--cutoff CUTOFF] [--eht-scale EHT_SCALE] [--dft-j DFT_J] [--sigma SIGMA] [--no-adp] [--htau HTAU] [--realizations REALIZATIONS] [--include-b] [--include-max] [--include-crosscheck] [--frontier {auto,pi,plain}] [--disorder {auto,major}] [--min-minor MIN_MINOR] [--cv {group,loo}] [--monotone MONOTONE] [--coverage COVERAGE] [--no-calib] [--out OUT] [folder]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | folder with one <name>.cif per crystal (names as in --list) |
| `--list` |  |  | print the built-in measured values with sources |
| `--checklist` |  |  | with --list: write the structure download checklist (CSV) |
| `--exp` |  |  | own measured values (CSV: name, carrier, mu_exp, mu_exp_sd, kind, direction, method, T_K, source, level) replacing or adding to the built-in ones |
| `--carrier` | auto | auto, hole, electron, both | auto = the carriers measured in the reference set |
| `--lambda-dir` |  |  | folder of <name>_lambda.json from the reorganization-energy step |
| `--lambda-table` |  |  | CSV name, lambda_hole, lambda_electron (eV) |
| `--lam` |  |  | one reorganization energy (eV) for crystals without one |
| `--planes` |  |  | transport plane per crystal, e.g. 'naphthalene=ab,rubrene=bc' (default: the plane with the strongest projected couplings) |
| `--temp` | 300.0 |  | temperature (K) |
| `--cutoff` | 4.0 |  | neighbour search cutoff (Å) |
| `--eht-scale` | bench |  | scale of the built-in EHT couplings (default bench) |
| `--dft-j` |  |  | CSV of DFT couplings (name, xyz or group, J_hole, J_electron in meV; the table read by eht-scale-fit) that replace the EHT couplings of these dimers; the others stay scaled EHT values |
| `--sigma` |  |  | one σ_J/\|J\| for all crystals instead of the ADP value |
| `--no-adp` |  |  | do not use displacement parameters (σ_J/J = 0.3) |
| `--htau` | 5.0 |  | ħ/τ of the transient-localization model (meV) |
| `--realizations` | 8 |  | disorder realizations per TLT run |
| `--include-b` |  |  | also calibrate on level-B values |
| `--include-max` |  |  | also calibrate on best-device values (×1.8 spread) |
| `--include-crosscheck` |  |  | also calibrate on the cross-check crystals of earlier papers |
| `--frontier` | auto | auto, pi, plain | frontier orbitals: auto = check every molecule (a lone-pair σ HOMO/LUMO is replaced by the π orbital, near-degenerate π orbitals give an effective coupling), pi = π orbitals only, plain = HOMO/LUMO as before v2.14 |
| `--disorder` | auto | auto, major | disordered CIFs: auto = ensemble of the disorder variants (hopping ⟨J²⟩, static spread added to the TLT disorder), major = main component only (as before v2.14) |
| `--min-minor` | 0.1 |  | smallest occupancy of a minor disorder component that enters the ensemble (default 0.10) |
| `--cv` | group | group, loo | cross-validation of the ml-calib step: group = leave one family (BQQDI, ADT, BTBT …) out (default), loo = leave one crystal out |
| `--monotone` |  |  | sign constraints of the ml-calib ridge model, e.g. 'D_eff:+' |
| `--coverage` | 0.8 |  | nominal coverage of the prediction intervals |
| `--no-calib` |  |  | only the table, no ml-calib step |
| `--out` |  |  | prefix of the outputs (default crystal_bench) |

<a id="cmd-dep-scan"></a>

### `dep-scan`

Substrate-temperature scan of vapour-deposited films in one directory: coarse-grained deposition at the same T/Tg for several T_sub and seeds → back-mapping → S_z, Δn, Θ, surface potential (mean ± standard deviation) → rate model and one report figure

Usage: `mobility_tool dep-scan [-h] [--cg-itp CG_ITP] [--mapping MAPPING] [--nonbond NONBOND] [--aa-itp AA_ITP] [--aa-geom AA_GEOM] [--library [LIBRARY ...]] [--ff-top FF_TOP] [--tg-exp TG_EXP] [--tg-aa TG_AA] [--tg-calib TG_CALIB] [--tg-cg TG_CG] [--T-sub T_SUB] [--seeds SEEDS] [--seed SEED] [--n N] [--box BOX] [--per-cycle PER_CYCLE] [--cycle-ps CYCLE_PS] [--final-ps FINAL_PS] [--T-mol T_MOL] [--new-cool-ps NEW_COOL_PS] [--v-dep V_DEP] [--grid GRID] [--speedup SPEEDUP] [--polar POLAR] [--td TD] [--e0 E0] [--wavelength WAVELENGTH] [--charges CHARGES] [--eps EPS] [--fit-atoms FIT_ATOMS] [--trim TRIM] [--max-mol MAX_MOL] [--exp EXP] [--only ONLY] [--stages STAGES] [--partial] [--force] [--gmx GMX] [--nt NT] [--out OUT] {setup,run,scripts,status,report} dir`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `action` (required) |  | setup, run, scripts, status, report | setup: write the scan; run: everything still missing (resumable); scripts: cluster job scripts; status: progress; report: table, rate model and figure |
| `dir` (required) |  |  | scan directory |
| `--cg-itp` |  |  | CG itp of cg-bonded (or the _lj.itp of cg-lj) |
| `--mapping` |  |  | _mapping.json of cg-map |
| `--nonbond` |  |  | nonbond_params.itp of cg-lj or cg-ibi |
| `--aa-itp` |  |  | all-atom itp of the molecule (back-mapping, charges for the surface potential) |
| `--aa-geom` |  |  | all-atom geometry in the itp atom order |
| `--library` |  |  | all-atom MD frames as conformer library for the back-mapping (recommended for flexible molecules) |
| `--ff-top` |  |  | all-atom topol.top with [ defaults ] / [ atomtypes ] when the itp has none |
| `--tg-exp` |  |  | measured Tg (K, suffix C for °C) |
| `--tg-aa` |  |  | instead of --tg-exp for a new molecule: all-atom Tg (K or tg-fit JSON), calibrated with --tg-calib |
| `--tg-calib` |  |  | tg-calib JSON for --tg-aa |
| `--tg-cg` |  |  | Tg of the CG model (K or tg-fit JSON) |
| `--T-sub` |  |  | experimental substrate temperatures / K, e.g. 280,300,320, or fractions of Tg, e.g. 0.75Tg,0.85Tg (default 0.75–0.95 Tg in five steps) |
| `--seeds` | 3 |  | independent films per temperature |
| `--seed` | 1 |  | first random seed |
| `--n` | 600 |  | molecules per film |
| `--box` | 10 |  | lateral box / nm (one value: square) |
| `--per-cycle` | 4 |  | molecules per batch |
| `--cycle-ps` | 2000.0 |  | CG time per batch / ps (surface relaxation time; check that S_z no longer changes with it) |
| `--final-ps` | 2000.0 |  | relaxation of the finished film / ps |
| `--T-mol` |  |  | temperature of new molecules / K (default 1.25 × Tg of the CG model) |
| `--new-cool-ps` |  |  | cooling time of a new batch / ps (default: --cycle-ps) |
| `--v-dep` | 0.1 |  | approach velocity / nm ps⁻¹ |
| `--grid` | 4 |  | insertion grid (columns per side) |
| `--speedup` |  |  | CG time-scale factor of cg-speedup (reported only) |
| `--polar` |  |  | Gaussian polar output: Δn with per-molecule Thole polarizabilities |
| `--td` |  |  | Gaussian TD output: Θ of the S1 transition dipole and Δn at --wavelength |
| `--e0` |  |  | instead of --td: oscillator energy / eV for Δn at --wavelength |
| `--wavelength` | 620.0 |  | wavelength of Δn / nm |
| `--charges` |  |  | charges for the surface potential (default: --aa-itp) |
| `--eps` | 3.0 |  | electronic permittivity screening the surface potential |
| `--fit-atoms` |  |  | rigid core for Θ (atom numbers, e.g. 1-24) |
| `--trim` | 1.0 |  | surface layers left out at the bottom and top / nm |
| `--max-mol` |  |  | Δn: at most this many molecules per frame (0: all) |
| `--exp` |  |  | measured values: CSV with T_sub_K and any of S_z, dn, gsp_mV_nm, theta (source column optional) |
| `--only` |  |  | run: one temperature or one film, e.g. T300 or T300/seed_01 |
| `--stages` | deposit,backmap,analyse |  | run: stages, comma separated |
| `--partial` |  |  | run: analyse a temperature before all its films are back-mapped |
| `--force` |  |  | run: redo the analysis |
| `--gmx` | gmx |  | GROMACS command |
| `--nt` | 8 |  | threads of mdrun |
| `--out` |  |  | report: prefix of the report files (default DIR/depscan_report) |

<a id="cmd-orca-read"></a>

### `orca-read`

Check ORCA files: excited states (TDA, double hybrid with the (D) correction), ground-state energy, spin–orbit couplings, and .hess files for spectrum / tadf

Usage: `mobility_tool orca-read [-h] [--out OUT] files [files ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `files` (required) |  |  | ORCA outputs and/or .hess files |
| `--out` |  |  | write the vertical energies of the first output as energies.json (tadf --energies; adiabatic energies: dh-energies) |

<a id="cmd-orca-soc"></a>

### `orca-soc`

ORCA DOSOC output → SOC table for tadf --soc-file (root-sum-square of the components, components kept)

Usage: `mobility_tool orca-soc [-h] [--map MAP] [--out OUT] output`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `output` (required) |  |  | ORCA output containing SOC matrix elements (TDA with DOSOC) |
| `--map` |  |  | state-match JSON: relabel the states of this calculation as those of the reference calculation |
| `--out` |  |  | table to write (default <output>_soc.csv) |

<a id="cmd-dh-energies"></a>

### `dh-energies`

Adiabatic S1, T1, T2, T3 energies from single points at the S0, S1 and T1 geometries (double hybrid TDA with (D), or any excited-state method) → energies.json

Usage: `mobility_tool dh-energies [-h] [--at-s0 AT_S0] [--at-s1 AT_S1] [--at-t1 AT_T1] [--definition {B,A}] [--zpe-s0 ZPE_S0] [--zpe-s1 ZPE_S1] [--zpe-t1 ZPE_T1] [--write-zpe] [--n-triplets N_TRIPLETS] [--methods METHODS] [--reference REFERENCE] [--figure] [--figure-note FIGURE_NOTE] [--by-character] [--wfn-s1 WFN_S1] [--wfn-t1 WFN_T1] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--at-s0` |  |  | single point at the S0 geometry (ORCA / Gaussian output, or a table 'E0 <Eh>', 'S1 <eV>', 'T1 <eV>') |
| `--at-s1` |  |  | single point at the S1 geometry |
| `--at-t1` |  |  | single point at the T1 geometry |
| `--definition` | B | B, A | B: lowest value over the S1 and T1 geometries; A: each state at its own minimum |
| `--zpe-s0` |  |  | Hessian of S0 (.hess, fchk or freq log) → zero-point energies |
| `--zpe-s1` |  |  | Hessian of S1 |
| `--zpe-t1` |  |  | Hessian of T1 |
| `--write-zpe` |  |  | write E00 (with ZPE) as E_S1, E_T1 … (for comparison with the 0–0 band; the rates need the electronic energies) |
| `--n-triplets` | 3 |  | triplets to report (T1 … Tn) |
| `--methods` |  |  | several molecules and functionals at once: a CSV (columns molecule, method, s0, s1, t1, optional basis, dest_calc / eV (tabulated ΔE_ST in place of outputs), dest_exp / eV, k_exp / s⁻¹, soc, series) or a folder of outputs named molecule_S1geom_method; gives ΔE_ST per method, differences between methods, errors against experiment and gaps that are inverted with some methods only |
| `--reference` |  |  | with --methods: name of the high-level method in the table; the vertical energies of the others are compared with it |
| `--figure` |  |  | with --methods: figures of calculated against measured ΔE_ST and of the levels at the S1 and T1 geometries (first method solid, second dashed) |
| `--figure-note` |  |  | with --figure: line of text under the figure of calculated against measured ΔE_ST, e.g. the source of the numbers |
| `--by-character` |  |  | write the triplets followed by their character from the S1 to the T1 geometry as E_T1, E_T2 … (default: by energy order at each geometry) |
| `--wfn-s1` |  |  | wavefunction (fchk or Molden file) of the single point at the S1 geometry: triplets are followed by wavefunction overlaps instead of configurations |
| `--wfn-t1` |  |  | wavefunction of the single point at the T1 geometry |
| `--out` | energies.json |  | energies.json to write; with --methods the prefix of the outputs (default dh_methods) |

<a id="cmd-state-match"></a>

### `state-match`

Match excited states between two calculations (other geometry, program or method) by wavefunction overlaps with signs: CIS-type determinant overlap, transition-density overlap or NTO overlap

Usage: `mobility_tool state-match [-h] --a-wfn A_WFN --a-states A_STATES --b-wfn B_WFN --b-states B_STATES [--method {wf,tden,nto}] [--min-overlap MIN_OVERLAP] [--no-align] [--figure] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--a-wfn` (required) |  |  | reference: Gaussian fchk or Molden file (ORCA: orca_2mkl name -molden) |
| `--a-states` (required) |  |  | reference: Gaussian TD output or ORCA TDA output |
| `--b-wfn` (required) |  |  | second calculation: fchk or Molden file |
| `--b-states` (required) |  |  | second calculation: TD / TDA output |
| `--method` | wf | wf, tden, nto | wf: determinant overlap (signed); tden: transition-density overlap (signed); nto: leading NTO pairs (unsigned) |
| `--min-overlap` | 0.5 |  | pairs below this \|overlap\| are flagged weak |
| `--no-align` |  |  | do not superimpose B on A (same orientation) |
| `--figure` |  |  | heat map of \|overlap\| |
| `--out` |  |  | JSON to write (default state_match.json) |

<a id="cmd-calib"></a>

### `calib`

Calibration centre: map of every predicted property against measurement (commands, built-in measured values, error targets, missing data) and, for a project folder, the calibration status found in the outputs of crystal-bench, ml-calib, theta-calib, tg-calib, bench-ref, bench-run, risc-rank and exp-compare

Usage: `mobility_tool calib [-h] [--list] [--area {,transport,film,optics,device}] [--out OUT] [folder]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | project folder to scan for calibration results (without it only the map is printed) |
| `--list` |  |  | print the calibration map also when a folder is scanned |
| `--area` |  | , transport, film, optics, device | only this area |
| `--out` |  |  | prefix of the JSON, CSV and Markdown report (default <folder>/calib_status) |

<a id="cmd-tadf-snap"></a>

### `tadf-snap`

Excited states of the emitters on MD snapshots of a host–guest film: embedded TDA + SOC jobs (point charges of the environment) per molecule and frame, then the table of S1, T1, T2, SOC for tadf-ens

Usage: `mobility_tool tadf-snap [-h] [--gro GRO [GRO ...]] [--species SPECIES [SPECIES ...]] [--res RES] [--frames FRAMES] [--every EVERY] [--n-mol N_MOL] [--program {orca,gaussian}] [--level LEVEL] [--nroots NROOTS] [--embed EMBED] [--gas] [--z-period Z_PERIOD] [--nproc NPROC] [--maxcore MAXCORE] [--mem MEM] [--export EXPORT] [--read READ] [--out OUT] [--json JSON]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--gro` |  |  | MD frames (multi-frame .gro) of the doped film |
| `--species` |  |  | RES=folder for every residue (as site-disorder: geometry and neutral ESP charges) |
| `--res` |  |  | residue name of the emitter |
| `--frames` |  |  | use the last N frames (0: all) |
| `--every` | 1 |  | every n-th frame |
| `--n-mol` |  |  | number of emitter molecules (random, the same in every frame; 0: all) |
| `--program` | orca | orca, gaussian | program of the jobs (orca: TDA with DOSOC; gaussian: energies only) |
| `--level` | wB97X-D3 def2-SVP RIJCOSX def2/J |  | method line of the jobs |
| `--nroots` | 6 |  | singlet and triplet roots |
| `--embed` | 15.0 |  | radius of the point-charge environment / Å (0: gas phase only) |
| `--gas` |  |  | also the same geometry without point charges (conformational part vs environment part) |
| `--z-period` |  |  | film periodicity in z, as site-disorder |
| `--nproc` | 8 |  | processors per job |
| `--maxcore` | 3000 |  | ORCA memory per core / MB |
| `--mem` | 8GB |  | Gaussian memory |
| `--export` |  |  | folder of the jobs (default tadf_snap) |
| `--read` |  |  | read the finished jobs of this folder → table |
| `--out` |  |  | table to write with --read (default <folder>/snapshots_states.csv) |
| `--json` |  |  | statistics as JSON (with --read) |

<a id="cmd-tadf-ens"></a>

### `tadf-ens`

Rates of an emitter in a disordered film: k_RISC averaged over the distribution of ΔE_ST and SOC (not the rate at the mean gap), ensemble transient PL, stretched exponential of the delayed fluorescence, comparison with measured TRPL

Usage: `mobility_tool tadf-ens [-h] [--nominal NOMINAL] [--gap-mean GAP_MEAN] [--lam LAM] [--soc SOC] [--soc-scale SOC_SCALE] [--kr KR] [--k-ic K_IC] [--k-t K_T] [--temp TEMP] [--frames-as {auto,static,dynamic}] [--excitation {optical,electrical}] [--samples SAMPLES] [--res RES] [--exp-trpl EXP_TRPL] [--time-unit TIME_UNIT] [--out OUT] table`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `table` (required) |  |  | table of tadf-snap (site, frame, S1, T1, T2, soc_s1t1, soc_s1t2, fosc), any table with dEST (+ soc) columns, a film-sites JSON, or sigma:mean=0.12,gap=0.03,soc=0.5,soc_rel=0.3 |
| `--nominal` |  |  | tadf JSON of the same emitter: its rates are scaled per configuration (keeps the full vibronic calculation); otherwise Marcus rates |
| `--gap-mean` |  |  | replace the mean ΔE_ST by this value / eV (e.g. the adiabatic value of dh-energies) and keep the spread |
| `--lam` |  |  | S1↔T1 reorganization energy / eV (default: from --nominal, else 0.15) |
| `--soc` |  |  | S1–T1 SOC / cm⁻¹ for tables without a SOC column |
| `--soc-scale` | 1.0 |  | scale every SOC (e.g. a level-of-theory correction) |
| `--kr` | 100000000.0 |  | S1 radiative rate / s⁻¹ (scaled per molecule by f·E² when the table has fosc) |
| `--k-ic` |  |  | S1 non-radiative rate / s⁻¹ |
| `--k-t` |  |  | T1 decay to S0 (phosphorescence + non-radiative) / s⁻¹ |
| `--temp` | 300.0 |  | temperature / K |
| `--frames-as` | auto | auto, static, dynamic | auto: frames of one molecule are averaged (fast exchange), molecules form the static ensemble; static: every row is its own molecule; dynamic: everything averaged |
| `--excitation` | optical | optical, electrical | optical (S1) or electrical (25 % S1, 75 % T1) |
| `--samples` | 2000 |  | molecules drawn for sigma: |
| `--res` |  |  | residue of the emitter in a film-sites JSON |
| `--exp-trpl` |  |  | measured transient PL (time, counts) to compare with |
| `--time-unit` |  |  | time unit of --exp-trpl when the header does not say (ns, us, ms) |
| `--out` |  |  | prefix of the outputs (default tadf_ens) |

<a id="cmd-photo-bench"></a>

### `photo-bench`

Measured photophysics of MR-TADF and inverted-gap emitters (peak, FWHM, k_r, k_RISC, delayed lifetime with article, host, temperature and grade); computed vs measured, and k_RISC calibration with intervals for new emitters

Usage: `mobility_tool photo-bench [-h] [--list] [--write WRITE] [--class {all,MR,INVEST}] [--grades GRADES] [--calc CALC] [--calibrate] [--predict PREDICT] [--features FEATURES] [--soc SOC] [--lam LAM] [--temp TEMP] [--coverage COVERAGE] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--list` |  |  | list the reference values with their sources |
| `--write` |  |  | write the reference set as CSV |
| `--class` | all | all, MR, INVEST | emitter class |
| `--grades` | AB |  | grades to use (A, AB) |
| `--calc` |  |  | computed values: CSV name[,host],k_risc,k_r,tau_d_us,peak_nm,fwhm_nm,dEST_eV |
| `--calibrate` |  |  | learn the systematic error of k_RISC (leave-one-out, intervals); without --calc a Marcus baseline from the measured ΔE_ST is used |
| `--predict` |  |  | new emitters: CSV name,k_risc (computed) or dEST_eV, medium, host_heavy |
| `--features` |  |  | descriptors (default dEST_eV,film,host_heavy) |
| `--soc` | 0.5 |  | SOC of the Marcus baseline / cm⁻¹ |
| `--lam` | 0.15 |  | λ of the Marcus baseline / eV |
| `--temp` | 300.0 |  | temperature of the Marcus baseline when the row has none / K |
| `--coverage` | 0.8 |  | nominal coverage of the intervals |
| `--out` |  |  | prefix of the outputs (default photo_bench) |

<a id="cmd-dh-decomp"></a>

### `dh-decomp`

Double-hybrid (D) correction split into v(ext), v(int), v(3) and u for singlets and triplets, with the singlet − triplet difference: where an inverted gap comes from

Usage: `mobility_tool dh-decomp [-h] [--geometry {S0,S1,T1}] [--triplet {lowest,HL}] [--n-states N_STATES] [--out OUT] files [files ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `files` (required) |  |  | ORCA double-hybrid TDA outputs with triplets, NAME=file or file; or the CSV table / the folder of dh-energies --methods |
| `--geometry` | S1 | S0, S1, T1 | with a table or folder: geometry of the outputs to split |
| `--triplet` | lowest | lowest, HL | triplet compared with S1: the lowest one, or the one with the largest HOMO→LUMO weight |
| `--n-states` | 5 |  | states listed per multiplicity |
| `--out` | dh_decomp |  | prefix of the JSON, CSV and figure (PNG and PDF) |

<a id="cmd-dh-check"></a>

### `dh-check`

Check double-hybrid excited-state inputs before submission: functional names, electrons and multiplicity, size of the (ia\|jb) file against the free disk, time estimate, doubled extensions, lock and scratch files of earlier runs

Usage: `mobility_tool dh-check [-h] [--scratch SCRATCH] [--ref-output REF_OUTPUT] [--out OUT] inputs [inputs ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `inputs` (required) |  |  | ORCA input files (.inp) or folders |
| `--scratch` |  |  | folder where the scratch files are written (default: folder of the input) |
| `--ref-output` |  |  | finished ORCA double-hybrid output of this computer, used to scale the time estimate |
| `--out` | dh_check.json |  | JSON file with the result of the check |

<a id="cmd-triplet-minima"></a>

### `triplet-minima`

Compare two triplet minima (UKS optimization of T1 and TD optimization of a triplet root): RMSD, character at every step, and the lower one from single points of one method

Usage: `mobility_tool triplet-minima [-h] [--table TABLE] [--mol ITEM [ITEM ...]] [--out OUT]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--table` |  |  | table file (CSV) with the columns molecule, uks, td, sp_uks, sp_td: all molecules at once, instead of --mol |
| `--mol` |  |  | NAME UKS_OPT TD_OPT [SP_AT_UKS SP_AT_TD]: the two optimization outputs and, for the energy decision, single points of one method at both geometries; repeat for each molecule |
| `--out` | triplet_minima |  | prefix of the JSON and figure |

<a id="cmd-spin-frag"></a>

### `spin-frag`

Share of the unpaired electron of an anion or cation on the core and on each substituent (Löwdin and Mulliken spin populations): is the ion localized on one side?

Usage: `mobility_tool spin-frag [-h] [--frag [FRAG ...]] [--out OUT] files [files ...]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `files` (required) |  |  | fchk or output of the ion, LABEL=file or file |
| `--frag` |  |  | fragments NAME=atoms, e.g. core=1-30 left=31-60 right=61-90 (default: ring core and substituents found automatically) |
| `--out` | spin_frag |  | prefix of the JSON, CSV and figure |

<a id="cmd-carrier-fig"></a>

### `carrier-fig`

Four-panel figure of the carrier properties of a series: reorganization energies, IP and EA, one-sidedness of the ions, polarizability

Usage: `mobility_tool carrier-fig [-h] [--template] [--out OUT] table`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `table` (required) |  |  | CSV with one row per molecule (columns: see --template) |
| `--template` |  |  | write an empty table with all columns to this file |
| `--out` | carrier_fig.png |  | figure (PNG; a PDF is written next to it) |

<a id="cmd-cif-audit"></a>

### `cif-audit`

Crystal structure check before a mobility calculation: disorder variants as a dimer ensemble (⟨J⟩, √⟨J²⟩, static spread), frontier orbitals (lone-pair σ HOMO/LUMO, near-degenerate π orbitals, element weights), effective number of coupled neighbours D_eff, advice; optional Gaussian jobs of the strongest dimers for eht-scale-fit

Usage: `mobility_tool cif-audit [-h] [--cutoff CUTOFF] [--eht-scale EHT_SCALE] [--min-minor MIN_MINOR] [--export-calib EXPORT_CALIB] [--n-top N_TOP] [--method METHOD] [--basis BASIS] [--out OUT] cif`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `cif` (required) |  |  | CIF file or folder of CIF files |
| `--cutoff` | 4.0 |  | neighbour search cutoff (Å) |
| `--eht-scale` | bench |  | scale of the built-in EHT couplings (default bench) |
| `--min-minor` | 0.1 |  | smallest occupancy of a minor disorder component that enters the ensemble |
| `--export-calib` |  |  | folder for Gaussian dimer-projection jobs of the strongest dimers (one subfolder per crystal with calib.json) — input of eht-scale-fit |
| `--n-top` | 4 |  | with --export-calib: dimers per crystal |
| `--method` | B3LYP |  | with --export-calib: DFT functional |
| `--basis` | 6-31G(d) |  | with --export-calib: basis set |
| `--out` |  |  | prefix of the outputs (default <name>_audit or cif_audit) |

<a id="cmd-eht-scale-fit"></a>

### `eht-scale-fit`

Fit the adaptive EHT scale ln(J_DFT/J_EHT) = a0 + Σ a_E ρ_E + b (d_min − 3.6 Å) to DFT dimer couplings (element weights ρ_E of the frontier π orbital, shortest contact d_min), leave-one-crystal-out error against one constant factor

Usage: `mobility_tool eht-scale-fit [-h] [--table TABLE] [--builtin] [--ridge RIDGE] [--no-distance] [--name NAME] [--out OUT] [folder]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `folder` (required) |  |  | folder of cif-audit --export-calib jobs with finished Gaussian fchk files |
| `--table` |  |  | CSV: name, xyz (dimer, A first), n_a, J_hole, J_electron (DFT, meV) |
| `--builtin` |  |  | add the four-hydrocarbon benchmark of the program paper |
| `--ridge` | 1.0 |  | ridge pull of the element coefficients towards 0 |
| `--no-distance` |  |  | no contact-distance term (b = 0) |
| `--name` |  |  | name stored in the model |
| `--out` |  |  | model JSON (default eht_scale_model.json) |

<a id="cmd-gui"></a>

### `gui`

Start the graphical interface

Usage: `mobility_tool gui [-h] [--lang {zh,en}]`

| Option | Default | Allowed values | Description |
|---|---|---|---|
| `--lang` |  | zh, en | Interface language (default: the last setting) |
