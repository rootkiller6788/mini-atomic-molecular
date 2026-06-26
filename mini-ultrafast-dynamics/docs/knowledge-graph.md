# Knowledge Graph — mini-ultrafast-dynamics

## L1: Definitions — Complete
| Item | Implementation | Type |
|------|---------------|------|
| Planck constant, speed of light, etc. | `UD_HBAR`, `UD_C`, ... | Macro constants |
| Atomic units (time, field, energy) | `UD_T_ATOMIC`, `UD_E_FIELD_AU`, ... | Macro constants |
| Unit conversions | `ud_fs_to_au()`, `ud_ev_to_au()`, ... | Static inline functions |
| Complex number representation | `ud_complex` (double[2]) | Typedef + arithmetic |
| Spatial grid | `ud_grid_1d` | Struct |
| Wavefunction | `ud_wavefunction_1d` | Struct |
| Potential energy surface | `ud_potential_1d` | Struct |
| Observable timeseries | `ud_observable` | Struct |
| Laser pulse parameters | `ud_laser_pulse` | Struct |
| Two-state molecule | `ud_two_state_molecule` | Struct |
| Pump-probe config | `ud_pump_probe_config` | Struct |
| Density matrix | `ud_density_matrix` | Struct |
| TDSE solver config | `ud_tdse_config` | Struct |
| HHG spectrum | `ud_hhg_spectrum` | Struct |
| Strong-field ionization | `ud_strong_field_ionization` | Struct |
| Bloch vector | `ud_bloch_vector` | Struct |

## L2: Core Concepts — Complete
| Concept | Implementation |
|---------|---------------|
| Wavefunction normalization (Born rule) | `ud_wavefunction_normalize()` |
| Transform-limited pulses | `ud_time_bandwidth_product()` |
| Chirped pulses | `ud_pulse_init()` with chirp parameter |
| Pump-probe delay scanning | `ud_pump_probe_signal_exponential()` |
| Born-Oppenheimer surfaces | `ud_potential_1d` + fill functions |
| Franck-Condon principle | `ud_franck_condon_factor()` |
| Diabatic vs adiabatic states | `ud_potential_fill_avoided_crossing()` |
| Dressed states (light-matter) | `ud_dressed_state_energies()` |
| AC Stark shift (light shift) | `ud_ac_stark_shift_ground()` |
| Three-step model (HHG) | `ud_hhg_cutoff_energy_ev()` |

## L3: Mathematical Structures — Complete
| Structure | Implementation |
|-----------|---------------|
| Hilbert space inner product | `ud_autocorrelation()` |
| Hamiltonian operator | `ud_hamiltonian_apply()` |
| SU(2) Bloch sphere | `ud_bloch_vector` + `ud_bloch_purity()` |
| Fourier transform (FFT) | `fft_radix2()` in ultrafast_tdse.c |
| Tridiagonal linear algebra | `thomas_algorithm()` |
| Liouville-von Neumann equation | Optical Bloch equations `ud_bloch_step()` |

## L4: Fundamental Laws — Complete
| Law / Theorem | Implementation |
|---------------|---------------|
| Time-dependent Schrodinger eq | `ud_tdse_rk4_step()`, `ud_tdse_split_step()` |
| Born rule | `ud_wavefunction_norm()`, `ud_expectation_value()` |
| Heisenberg uncertainty | `ud_uncertainty_x()`, `ud_uncertainty_p()` |
| Rabi formula | `ud_rabi_population_excited()` |
| Landau-Zener formula | `ud_landau_zener_probability()` |
| Fermi Golden Rule | `ud_spectrum_from_autocorrelation()` |
| Ponderomotive energy | `ud_ponderomotive_energy_ev()` |
| HHG cutoff (Corkum law) | `ud_hhg_cutoff_energy_ev()` |
| ADK tunneling rate | `ud_adk_ionization_rate()` |
| Optical Bloch equations | `ud_bloch_step()` |

## L5: Computational Methods — Complete
| Method | Implementation |
|--------|---------------|
| Split-operator (2nd order) | `ud_tdse_split_step()` |
| Crank-Nicolson (implicit) | `ud_tdse_crank_nicolson()` |
| RK4 (explicit) | `ud_tdse_rk4_step()` |
| Chebyshev propagator | `ud_chebyshev_propagate()` |
| Short-Iterative Lanczos | `ud_lanczos_propagate_step()` |
| Taylor series propagator | `ud_taylor_propagate_step()` |
| Radix-2 FFT | `fft_radix2()` |
| Thomas tridiagonal solver | `thomas_algorithm()` |
| Absorbing boundaries (CAP) | `ud_absorbing_boundary()` |
| Hann/Blackman windowing | In `ud_spectrum_from_autocorrelation()` |
| Power spectrum (DFT) | `ud_power_spectrum()` |
| Spectrogram (STFT) | `ud_spectrogram()` |
| Exponential decay fitting | `ud_fit_exponential_decay()` |
| Band-pass filtering | `ud_bandpass_filter()` |
| Bessel function (portable) | `bessel_jn()` in propagator.c |
| Trapezoidal integration | Used throughout for expectation values |

## L6: Canonical Systems — Complete
| System | Implementation |
|--------|---------------|
| Harmonic oscillator (potential) | `ud_potential_fill_harmonic()` |
| Morse oscillator | `ud_potential_fill_morse()` |
| Double-well (tunneling) | `ud_potential_fill_double_well()` |
| Lennard-Jones (vdW) | `ud_potential_fill_lennard_jones()` |
| Avoided crossing (LZ) | `ud_potential_fill_avoided_crossing()` |
| Two-level atom (Rabi) | `ud_rabi_population_excited()` |
| Gaussian wavepacket | `ud_wavefunction_gaussian()` |
| Displaced wavepacket | `ud_wavefunction_displaced_gaussian()` |
| Double Gaussian (cat state) | `ud_wavefunction_double_gaussian()` |
| Morse ground state | `ud_wavefunction_morse_ground()` |

## L7: Applications — Partial+
| Application | Implementation |
|-------------|---------------|
| Femtosecond pump-probe | `ud_transient_absorption()`, `ud_differential_od()` |
| Attosecond streaking | `ud_attosecond_streaking_shift()`, `ud_streaking_spectrogram()` |
| HHG spectrum computation | `ud_hhg_spectrum_from_dipole()` |
| Photon echo (Hahn) | `ud_photon_echo_signal()` |
| Adiabatic rapid passage | `ud_adiabatic_rapid_passage()` |
| Rabi oscillation fitting | `ud_rabi_fit()` |
| Kinetic isotope effect | `ud_kinetic_isotope_effect()` |
| Transient absorption | Example 3: wavepacket + autocorrelation → spectrum |

## L8: Advanced Topics — Partial+
| Topic | Implementation |
|-------|---------------|
| Strong-field ionization (Keldysh) | `ud_keldysh_parameter()`, `ud_adk_ionization_rate()` |
| Non-adiabatic coupling | `ud_nonadiabatic_coupling()` |
| Frequency-resolved optical gating | `ud_frog_trace()` |
| Chebyshev spectral accuracy | `ud_chebyshev_propagate()` |
| Krylov subspace methods | `ud_lanczos_propagate_step()` |

## L9: Research Frontiers — Partial (Documented)
| Frontier | Status |
|----------|--------|
| Attosecond transient absorption | Documented in course-tree.md |
| Coherent control | Adiabatic passage implemented |
| Strong-field molecular dynamics | ADK + HHG framework in place |
| 2D electronic spectroscopy | Spectrogram infrastructure ready |
| Quantum wavepacket interferometry | Double Gaussian wavepacket available |
