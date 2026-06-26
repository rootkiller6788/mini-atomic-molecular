# mini-bose-einstein — Knowledge Graph (L1-L9)

## L1: Definitions
| # | Item | C Implementation | Lean Definition |
|---|------|-----------------|-----------------|
| 1 | BecParameters (BEC system params) | `include/bec_core.h` | `BecSystemParams` |
| 2 | BecOrderParameter (complex wave function) | `include/bec_core.h` | `OrderParameter` |
| 3 | BecObservables (physical observables) | `include/bec_core.h` | `GpeEnergy` |
| 4 | BecStatistics (finite-T statistics) | `include/bec_core.h` | — |
| 5 | s-wave scattering length a_s | `include/bec_scattering.h` | `scattering_length` |
| 6 | Healing length xi | `include/bec_bogoliubov.h` | `healing_length` |
| 7 | Coupling constant g = 4*pi*hbar^2*a_s/m | `include/bec_core.h` | `coupling_constant` |
| 8 | Sound velocity c_s | `include/bec_bogoliubov.h` | `sound_velocity` |
| 9 | BEC species constants (87Rb, 23Na, 7Li, 1H, 4He) | `include/bec_core.h` | — |
|10 | ParticleType (boson/fermion) | — | `ParticleType` |
|11 | BecPhase (condensate/thermal) | — | `BecPhase` |

## L2: Core Concepts
| # | Item | Implementation |
|---|------|---------------|
| 1 | BEC as macroscopic occupation of ground state | `bec_thermodynamics.c:bec_condensate_fraction_ideal` |
| 2 | Off-diagonal long-range order (ODLRO) | `bec_core.c:bec_correlation_g1` |
| 3 | Density-density correlation g_2 | `bec_core.c:bec_correlation_g2` |
| 4 | Phase coherence | `bec_core.c:bec_phase_coherence` |
| 5 | GP mean-field theory | `bec_gpe.c` (entire file) |
| 6 | Bogoliubov quasiparticles | `bec_bogoliubov.c:bec_bogoliubov_dispersion` |
| 7 | Superfluid velocity v_s = (hbar/m)*nabla phi | `bec_core.c:bec_superfluid_velocity` |
| 8 | Optical lattice confinement | `bec_optical.c:bec_optical_lattice_1d/2d/3d` |

## L3: Mathematical Structures
| # | Item | Implementation |
|---|------|---------------|
| 1 | Nonlinear Schrodinger equation (GPE) | `bec_gpe.c:bec_gpe_rhs` |
| 2 | Bogoliubov-de Gennes non-Hermitian eigenvalue problem | `bec_bogoliubov.c:bec_bdg_matrix` |
| 3 | Complex order parameter field (U(1) manifold) | `bec_core.h:BecOrderParameter` |
| 4 | Bose-Hubbard Hamiltonian | `bec_optical.c:bec_bose_hubbard_params` |
| 5 | Partial wave expansion (scattering) | `bec_scattering.c:bec_partial_wave_amplitude` |
| 6 | Polylogarithm (Bose function) | `bec_thermodynamics.c:bec_polylog` |
| 7 | Band structure in periodic potential | `bec_optical.c:bec_band_energy_1d` |

## L4: Fundamental Laws
| # | Item | C Implementation | Lean Theorem |
|---|------|-----------------|--------------|
| 1 | GPE: i*hbar*dpsi/dt = -hbar^2*nabla^2*psi/(2m) + V_ext*psi + g*|psi|^2*psi | `bec_gpe.c:bec_gpe_rhs` | — |
| 2 | GP energy functional: E[psi] = integral (...) | `bec_gpe.c:bec_gpe_energy_functional` | — |
| 3 | Bogoliubov dispersion: E_k = sqrt(eps_k*(eps_k+2gn)) | `bec_bogoliubov.c:bec_bogoliubov_dispersion` | `bogoliubov_energy` |
| 4 | Landau criterion v_c = min(E_k/hbar*k) | `bec_bogoliubov.c:bec_landau_critical_velocity` | `landau_critical_velocity` |
| 5 | Circulation quantization: Gamma = (h/m)*q | `bec_vortex.c:bec_quantized_circulation` | `quantized_circulation` |
| 6 | BEC critical temperature: k_B*T_c = hbar*omega_bar*(N/zeta(3))^(1/3) | `bec_thermodynamics.c:bec_critical_temperature_harmonic` | `critical_temperature_harmonic` |
| 7 | Bose-Einstein distribution: n_i = 1/(exp((eps_i-mu)/kT)-1) | `bec_thermodynamics.c:bec_bose_distribution` | — |
| 8 | Condensate fraction: N_0/N = 1 - (T/T_c)^3 | `bec_thermodynamics.c:bec_condensate_fraction_ideal` | `condensate_fraction_ideal` |
| 9 | Bogoliubov normalization: u^2 - v^2 = 1 | `bec_bogoliubov.c:bec_bogoliubov_amplitudes` | `bogoliubov_normalization` |
|10 | s-wave cross section: sigma = 4*pi*a_s^2 | `bec_scattering.c:bec_s_wave_cross_section` | — |
|11 | LHY correction: mu = g*n*(1+32/(3*sqrt(pi))*sqrt(n*a_s^3)) | `bec_bogoliubov.c:bec_lhy_chemical_potential` | `lhy_correction` |

## L5: Algorithms/Methods
| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Split-step Fourier (SSFM) for real-time GPE | `bec_gpe.c:bec_gpe_step_ssf_real` |
| 2 | Imaginary time propagation for ground state | `bec_gpe.c:bec_gpe_imaginary_time_ground` |
| 3 | Crank-Nicolson for 1D GPE | `bec_numerical.c:bec_crank_nicolson_step_1d` |
| 4 | Cooley-Tukey FFT (radix-2, 1D/2D/3D) | `bec_numerical.c:bec_fft_1d/2d/3d` |
| 5 | Thomas algorithm (tridiagonal solver) | `bec_numerical.c:bec_thomas_solve` |
| 6 | Conjugate gradient for energy minimization | `bec_numerical.c:bec_ground_cg` |
| 7 | Trapezoidal/Simpson integration (1D, 3D) | `bec_numerical.c:bec_trapz_1d/3d, bec_simpson_1d` |
| 8 | Gauss-Kronrod adaptive quadrature | `bec_numerical.c:bec_gauss_kronrod_1d` |
| 9 | Finite difference Laplacian (2nd/4th order) | `bec_numerical.c:bec_laplacian_3d, bec_laplacian_4th_1d` |
|10 | Polylogarithm series evaluation | `bec_thermodynamics.c:bec_polylog` |
|11 | Power iteration for BdG diagonalization | `bec_bogoliubov.c:bec_bdg_diagonalize` |

## L6: Canonical Systems
| # | Problem | Implementation |
|---|---------|---------------|
| 1 | BEC in 3D harmonic trap (ground state) | `examples/ex_harmonic_trap.c` |
| 2 | Thomas-Fermi density profile | `bec_gpe.c:bec_thomas_fermi_profile` |
| 3 | Free expansion (time-of-flight) | `bec_gpe.c:bec_free_expansion` |
| 4 | Quantum vortex and circulation | `examples/ex_vortex.c` |
| 5 | Dark soliton in repulsive BEC | `bec_vortex.c:bec_imprint_dark_soliton` |
| 6 | Bright soliton in attractive BEC | `bec_vortex.c:bec_imprint_bright_soliton` |
| 7 | Interference of two BECs | `examples/ex_interference.c` |
| 8 | Ideal BEC thermodynamics (heat capacity, etc.) | `bec_thermodynamics.c:bec_heat_capacity_harmonic` |
| 9 | Feshbach resonance scattering length | `bec_scattering.c:bec_feshbach_scattering_length` |
|10 | Vortex lattice in rotating BEC | `bec_vortex.c:bec_vortex_lattice` |

## L7: Applications
| # | Application | Status |
|---|-------------|--------|
| 1 | Matter-wave interferometry (overlap, coherence) | `bec_core.c:bec_overlap`, `examples/ex_interference.c` |
| 2 | BEC on a chip (harmonic trap simulation) | `examples/ex_harmonic_trap.c` |
| 3 | Precision rotation sensing (vortex lattice) | `bec_vortex.c:bec_vortex_lattice` |

## L8: Advanced Topics
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Superfluid-Mott insulator transition | `bec_optical.c:bec_sf_mi_critical_ratio` |
| 2 | BEC-BCS crossover | `bec_optical.c:bec_bec_bcs_crossover_param` |
| 3 | Lee-Huang-Yang beyond-mean-field correction | `bec_bogoliubov.c:bec_lhy_chemical_potential` |
| 4 | Efimov physics | `bec_scattering.c:bec_efimov_scaling_factor` |
| 5 | Spinor BEC (c_0, c_2 coupling) | `bec_optical.c:bec_spinor_coupling` |

## L9: Research Frontiers
| # | Topic | Status |
|---|-------|--------|
| 1 | Dipolar BEC and supersolids | Documented: `bec_optical.c:bec_dipolar_parameter` |
| 2 | Quantum simulation with BEC | Documented in docs |
| 3 | BEC in microgravity (CAL, BECCAL) | Documented in docs |
