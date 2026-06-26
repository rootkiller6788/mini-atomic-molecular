# Knowledge Graph — mini-cold-atom

## L1: Definitions (Complete)

| # | Concept | C Definition | Location |
|---|---------|-------------|----------|
| 1 | Atomic species parameters | `AtomicSpecies` struct | `cold_atom.h:50` |
| 2 | Laser beam parameters | `LaserBeam` struct | `cold_atom.h:72` |
| 3 | Magnetic field configuration | `MagneticField` struct | `cold_atom.h:85` |
| 4 | Bloch state (two-level atom) | `BlochState` struct | `cold_atom.h:100` |
| 5 | BEC state descriptor | `BECState` struct | `quantum_gases.h:25` |
| 6 | Fermi gas state | `FermiGasState` struct | `quantum_gases.h:50` |
| 7 | Scattering channel | `ScatteringChannel` struct | `interactions.h:25` |
| 8 | Feshbach resonance descriptor | `FeshbachResonance` struct | `interactions.h:45` |
| 9 | Optical lattice potential | `optical_lattice_potential_1d()` | `cold_atom.h:260` |
| 10 | Recoil energy | `E_R = ℏ²k_L²/(2m)` | `cold_atom.h:263` |
| 11 | Doppler cooling limit | `T_D = ℏΓ/(2k_B)` | `cold_atom.h:115` |
| 12 | Recoil temperature | `T_R = ℏ²k²/(m k_B)` | `cold_atom.h:118` |

## L2: Core Concepts (Complete)

| # | Concept | Implementation | Location |
|---|---------|---------------|----------|
| 1 | Doppler cooling | `doppler_cooling_limit()`, `doppler_force()` | `cooling.c` |
| 2 | Optical molasses | `molasses_damping_coefficient()` | `cooling.c` |
| 3 | Magneto-optical trap | `mot_force_1d()`, `mot_spring_constant()` | `cooling.c` |
| 4 | Sub-Doppler (Sisyphus) cooling | `sisyphus_cooling_temperature()` | `cooling.c` |
| 5 | Magnetic trapping | `quadrupole_field_vector()`, `ioffe_pritchard_field()` | `trapping.c` |
| 6 | Optical dipole trapping | `optical_dipole_potential()` | `trapping.c` |
| 7 | Evaporative cooling | `evaporation_rate()`, `truncation_parameter()` | `trapping.c` |
| 8 | Bose-Einstein condensation | `bec_critical_temperature_*()` | `bec.c` |
| 9 | Feshbach resonance | `feshbach_scattering_length()` | `scattering.c` |
| 10 | Optical lattice bands | `band_structure_1d()` | `optical_lattice.c` |
| 11 | Superfluid-Mott transition | `mott_insulator_critical_uj()` | `optical_lattice.c` |
| 12 | Binary BEC miscibility | `bose_bose_miscibility()` | `quantum_gases.c` |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation | Location |
|---|-----------|---------------|----------|
| 1 | Optical Bloch equations | `optical_bloch_derivatives()` | `cooling.c` |
| 2 | Gross-Pitaevskii equation | `gpe_rhs_1d()`, `gpe_energy_functional_1d()` | `gpe.c` |
| 3 | Bogoliubov-de Gennes | `bogoliubov_spectrum()`, `bogoliubov_amplitudes()` | `bec.c` |
| 4 | Mathieu equation (band structure) | `band_structure_1d()` via plane-wave expansion | `optical_lattice.c` |
| 5 | Wannier functions | `wannier_gaussian_width()` | `optical_lattice.c` |
| 6 | Bose-Hubbard model | `bose_hubbard_hopping()`, `bose_hubbard_interaction_3d()` | `optical_lattice.c` |
| 7 | Spinor order parameter | `SpinorZeta`, `spinor_magnetization()` | `quantum_gases.c` |
| 8 | Madelung transform (hydrodynamic) | `madelung_density_phase()` | `gpe.c` |

## L4: Fundamental Laws (Complete)

| # | Law / Theorem | Formula | Verification |
|---|--------------|---------|-------------|
| 1 | Doppler cooling limit | `T_D = ℏΓ/(2k_B)` | `test_cooling_limits()` |
| 2 | Photon scattering rate | `R_sc = (Γ/2)s/(1+s+(2Δ/Γ)²)` | `test_scattering_rate()` |
| 3 | Ideal BEC critical temperature (uniform) | `T_c ∝ n^(2/3)` | `test_bec_critical_temperature()` |
| 4 | BEC critical temperature (harmonic) | `T_c ≈ 0.94ℏω̄N^(1/3)/k_B` | `test_bec_critical_temperature()` |
| 5 | Condensate fraction | `N₀/N = 1-(T/T_c)³` | `test_bec_critical_temperature()` |
| 6 | Thomas-Fermi chemical potential | `μ ∝ N^(2/5)` | `test_thomas_fermi()` |
| 7 | Bogoliubov excitation spectrum | `E(k)² = ε(k)(ε(k)+2gn)` | `test_bogoliubov()` |
| 8 | Feshbach scattering length | `a(B) = a_bg(1-Δ/(B-B₀))` | `test_feshbach()` |
| 9 | Gross-Pitaevskii equation | `iℏ∂ψ/∂t = Ĥψ` | `gpe.c` |
| 10 | s-wave cross section | `σ = 4πa²/(1+k²a²)` | `scattering.c` |

## L5: Computational Methods (Complete)

| # | Method | Implementation | Location |
|---|--------|---------------|----------|
| 1 | Runge-Kutta 4th order | `rk4_step()`, `rk4_adaptive()` | `numerics.c` |
| 2 | Split-step Fourier method | `split_step_fourier_1d()` | `gpe.c` |
| 3 | Imaginary time propagation | `imaginary_time_ground_state()` | `gpe.c` |
| 4 | Cooley-Tukey FFT | `fft()`, `ifft()` | `gpe.c` |
| 5 | Newton-Raphson root finding | `newton_raphson()`, `secant_method()` | `numerics.c` |
| 6 | Simpson integration | `simpson_integrate()` | `numerics.c` |
| 7 | Riemann zeta function | `riemann_zeta()` | `numerics.c` |
| 8 | Jacobi eigenvalue algorithm | (inline in `band_structure_1d()`) | `optical_lattice.c` |
| 9 | Gauss-Legendre quadrature | `gauss_legendre_nodes()`, `gauss_legendre_integrate()` | `numerics.c` |
| 10 | Power iteration | `power_iteration()` | `numerics.c` |
| 11 | Log-derivative method (scattering) | `log_derivative_propagate()` | `scattering.c` |
| 12 | Log-derivative (scattering) | `extract_scattering_length()` | `scattering.c` |

## L6: Canonical Systems (Complete)

| # | System | Implementation | Location |
|---|--------|---------------|----------|
| 1 | Rb-87 Doppler cooling | `laser_cooling_demo.c` | `examples/` |
| 2 | Harmonic trap BEC | `bec_simulation.c` | `examples/` |
| 3 | Feshbach resonance tuning | `feshbach_lattice_demo.c` | `examples/` |
| 4 | 1D optical lattice bands | `band_structure_1d()` | `optical_lattice.c` |
| 5 | Zeeman slower design | `zeeman_slower_*()` | `cooling.c` |
| 6 | Dark/bright solitons | `dark_soliton_wavefunction()`, `bright_soliton_wavefunction()` | `gpe.c` |
| 7 | Vortex imprinting | `imprint_vortex_2d()` | `gpe.c` |
| 8 | Mott insulator transition | `mott_insulator_critical_uj()` | `optical_lattice.c` |

## L7: Applications (Partial+ → Complete: 8 applications)

| # | Application | Implementation | Location |
|---|-------------|---------------|----------|
| 1 | Experimental sequence simulation | `experiment_simulate_sequence()` | `experiment.c` |
| 2 | MOT loading model | `mot_loading_atom_number()` | `experiment.c` |
| 3 | Evaporative cooling trajectory | `evaporation_final_temperature()` | `experiment.c` |
| 4 | TOF temperature measurement | `temperature_from_tof()` | `bec.c` |
| 5 | Absorption imaging analysis | `atom_number_from_absorption()` | `bec.c` |
| 6 | Atom interferometry sensitivity | `interferometer_acceleration_sensitivity()` | `quantum_gases.c` |
| 7 | Bragg spectroscopy | `bragg_resonance_frequency_*()` | `experiment.c` |
| 8 | Feshbach molecule production | `feshbach_sweep_simulate()` | `experiment.c` |

## L8: Advanced Topics (Partial+ → Complete: 8 topics)

| # | Topic | Implementation | Location |
|---|-------|---------------|----------|
| 1 | Lee-Huang-Yang correction | `lee_huang_yang_correction()` | `bec.c` |
| 2 | Dipolar BEC | `dipolar_interaction_parameter()` | `bec.c` |
| 3 | Efimov physics | `efimov_spectrum()`, `efimov_resonance_position()` | `bec.c`, `collisions.c` |
| 4 | Superfluid-Mott transition | `mott_lobe_boundary()` | `optical_lattice.c` |
| 5 | Anderson localization | `anderson_localization_length_1d()` | `optical_lattice.c` |
| 6 | Haldane model (topological) | `haldane_chern_number()` | `optical_lattice.c` |
| 7 | BEC-BCS crossover | `crossover_regime()`, `crossover_critical_temperature()` | `quantum_gases.c` |
| 8 | Spinor condensates | `spinor_ferromagnetic_state()`, `spinor_polar_state()` | `quantum_gases.c` |

## L9: Research Frontiers (Partial)

| # | Topic | Status | Notes |
|---|-------|--------|-------|
| 1 | Quantum droplets (LHY stabilization) | Documented | `lhy_energy_density()` provides foundation |
| 2 | Time crystals in driven optical lattices | Documented | Harper-Hofstadter flux implemented |
| 3 | Many-body localization | Documented | Anderson localization + interactions needed |
| 4 | Quantum many-body scars | Documented | Requires PXP model extension |
| 5 | Supersolid phases in dipolar BEC | Documented | Dipolar infrastructure present |
