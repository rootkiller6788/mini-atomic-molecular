# Knowledge Graph — mini-atomic-structure

## L1: Definitions — Complete ✅

| Entry | Implementation | File |
|-------|---------------|------|
| Fundamental constants (CODATA 2018) | `#define AS_HBAR ...` | `include/atomic_structure.h` |
| Atomic unit conversions | `as_ev_to_au()`, `as_au_to_nm()`, etc. | `include/atomic_structure.h` |
| Quantum numbers (n, l, m_l, m_s, j, m_j) | `as_hydrogenic_state` struct | `include/atomic_structure.h` |
| Spectroscopic notation (s, p, d, f, ...) | `as_l_to_letter()` | `include/atomic_structure.h` |
| Energy level struct | `as_energy_level` (with term symbol) | `include/atomic_structure.h` |
| Radiative transition struct | `as_spectral_line` | `include/atomic_structure.h` |
| Electron configuration struct | `as_electron_config` | `include/atomic_structure.h` |
| Hartree-Fock atom struct | `as_hartree_fock` | `include/atomic_structure.h` |
| Thomas-Fermi atom struct | `as_thomas_fermi` | `include/atomic_structure.h` |
| Zeeman/Stark structs | `as_zeeman_splitting`, `as_stark_effect` | `include/atomic_structure.h` |

## L2: Core Concepts — Complete ✅

| Concept | Implementation | File |
|---------|---------------|------|
| Bohr model energy quantization | `as_hydrogen_energy_ev()` | `src/atomic_hydrogen.c` |
| Reduced mass correction | `as_hydrogen_energy_reduced_mass()` | `src/atomic_hydrogen.c` |
| Rydberg formula | `as_rydberg_wavenumber()` | `src/atomic_hydrogen.c` |
| Pauli exclusion principle | Implicit in Aufbau and Hund's rules | `src/atomic_multielectron.c` |
| Aufbau (Madelung) principle | `as_aufbau_config()` | `src/atomic_multielectron.c` |
| Quantum defect concept | `as_effective_quantum_number()` | `src/atomic_spectra.c` |
| Spin-orbit coupling mechanism | `as_spin_orbit_constant()` | `src/atomic_fine_hyperfine.c` |
| Hyperfine interaction (Fermi contact) | `as_hyperfine_A_fermi_contact()` | `src/atomic_fine_hyperfine.c` |
| Mean-field approximation | Hartree-Fock SCF procedure | `src/atomic_hartree_fock.c` |
| Normal / anomalous Zeeman effect | `as_normal_zeeman_triplet()`, `as_zeeman_compute()` | `src/atomic_fields.c` |
| Linear / quadratic Stark effect | `as_hydrogen_linear_stark()`, `as_quadratic_stark_shift()` | `src/atomic_fields.c` |

## L3: Mathematical Structures — Complete ✅

| Structure | Implementation | File |
|-----------|---------------|------|
| Associated Laguerre polynomials | `as_laguerre_L()` | `src/atomic_hydrogen.c` |
| Associated Legendre functions | `as_legendre_P()` | `src/atomic_hydrogen.c` |
| Spherical harmonics Y_lm | `as_spherical_harmonic()` | `src/atomic_hydrogen.c` |
| Clebsch-Gordan coefficients (Racah) | `as_clebsch_gordan()` | `src/atomic_angular.c` |
| Wigner 3j symbols | `as_wigner_3j()` | `src/atomic_angular.c` |
| Wigner 6j symbols | `as_wigner_6j()` | `src/atomic_angular.c` |
| Slater-Condon integrals F^k, G^k | `as_slater_integral()` | `src/atomic_hartree_fock.c` |
| Rydberg-Ritz expansion | `as_rydberg_ritz_energy()` | `src/atomic_spectra.c` |

## L4: Fundamental Laws — Complete ✅

| Law | Implementation | File |
|-----|---------------|------|
| Schrödinger equation (radial, H atom) | Analytical via `as_hydrogenic_radial_R()`, Numerov via `as_numerov_radial()` | `src/atomic_hydrogen.c` |
| Rydberg formula (1888) | `as_rydberg_wavenumber()` | `src/atomic_hydrogen.c` |
| Hund's three rules | `as_hunds_rules_ground_term()` | `src/atomic_multielectron.c` |
| Electric dipole selection rules | `as_e1_selection_rule()` | `src/atomic_transitions.c` |
| Einstein A/B coefficients (1917) | `as_einstein_A_e1()`, `as_einstein_B_absorption()` | `src/atomic_transitions.c` |
| Fermi golden rule for transitions | `as_e1_transition_rate()` | `src/atomic_transitions.c` |
| Thomas-Reiche-Kuhn sum rule | `as_oscillator_strength_absorption()` | `src/atomic_transitions.c` |
| Koopmans' theorem | `as_koopmans_ionization()` | `src/atomic_hartree_fock.c` |
| Saha ionization equation | `as_saha_electron_density()` | `src/atomic_spectra.c` |
| Landé g-factor formula | `as_lande_g_factor()` | `src/atomic_angular.c` |
| Wigner-Eckart theorem | `as_wigner_eckart_matrix()` | `src/atomic_angular.c` |

## L5: Computational Methods — Complete ✅

| Method | Implementation | File |
|--------|---------------|------|
| Radial wavefunction on discrete grid | `as_radial_wf_alloc()` | `src/atomic_hydrogen.c` |
| Numerov method (radial ODE) | `as_numerov_radial()`, `as_numerov_outward()` | `src/atomic_hydrogen.c` |
| Hartree-Fock SCF iteration | `as_hf_scf_iteration()`, `as_hf_compute_direct_potential()` | `src/atomic_hartree_fock.c` |
| Slater integral computation | `as_slater_integral()` | `src/atomic_hartree_fock.c` |
| Thomas-Fermi ODE (RK4 shooting) | `as_thomas_fermi_solve()` | `src/atomic_hartree_fock.c` |
| CG coefficient computation (Racah) | `as_clebsch_gordan()` | `src/atomic_angular.c` |
| Voigt profile (Faddeeva approx.) | `as_voigt_profile()` | `src/atomic_spectra.c` |
| Equivalent electron term enumeration | `as_equivalent_electron_terms()` | `src/atomic_multielectron.c` |

## L6: Canonical Systems — Complete ✅

| System | Implementation | File |
|--------|---------------|------|
| Hydrogen energy spectrum | `as_hydrogen_energy_ev()` | `src/atomic_hydrogen.c` |
| Hydrogen radial wavefunctions | `as_hydrogenic_radial_R()` | `src/atomic_hydrogen.c` |
| He ground state (HF) | `as_hartree_fock_alloc()` + SCF | `src/atomic_hartree_fock.c` |
| Alkali doublets (Li, Na, K, Rb, Cs) | `as_alkali_quantum_defect()` | `src/atomic_spectra.c` |
| Fine-structure of H n=2 | `as_fine_structure_compute()` | `src/atomic_fine_hyperfine.c` |
| Hyperfine splitting (H 21 cm) | `as_hydrogen_21cm_frequency()` | `src/atomic_fine_hyperfine.c` |
| Cs-133 clock transition | `as_cs133_clock_frequency()` | `src/atomic_fine_hyperfine.c` |
| Zeeman pattern for Na D2 | `as_zeeman_compute()` | `src/atomic_fields.c` |
| Stark maps for H n=2, n=3 | `as_hydrogen_linear_stark()` | `src/atomic_fields.c` |
| Spectral series (Lyman, Balmer, ...) | `as_rydberg_wavenumber()` | `src/atomic_hydrogen.c` |
| Rydberg series for alkalis | `as_rydberg_series()` | `src/atomic_spectra.c` |

## L7: Applications — Complete ✅ (4 applications)

| Application | Implementation | File |
|-------------|---------------|------|
| Doppler thermometry | `as_doppler_width()` | `src/atomic_spectra.c` |
| Astrophysical line identification | `as_boltzmann_ratio()`, Balmer series calc | `src/atomic_spectra.c` |
| Plasma diagnostics (Saha eq.) | `as_saha_electron_density()` | `src/atomic_spectra.c` |
| Atomic clock (Cs-133) | `as_cs133_clock_frequency()` | `src/atomic_fine_hyperfine.c` |

## L8: Advanced Topics — Partial (3/5 topics)

| Topic | Implementation | File |
|-------|---------------|------|
| Breit interaction (relativistic) | `as_breit_interaction()` | `include/atomic_structure.h` (declared) |
| Multi-configuration HF (MCHF) | `as_mchf_configuration_interaction()` | `include/atomic_structure.h` (declared) |
| Dielectronic recombination | `as_dielectronic_recombination_energy()` | `src/atomic_spectra.c` |
| Lamb shift (QED) | `as_lamb_shift_estimate()` | `src/atomic_fine_hyperfine.c` |
| Non-adiabatic transitions | — (not yet implemented) | — |

## L9: Research Frontiers — Partial (documented)

| Topic | Implementation | File |
|-------|---------------|------|
| Rydberg atom blockade | `as_rydberg_blockade_radius()` | `src/atomic_spectra.c` |
| Rydberg lifetime scaling | `as_rydberg_lifetime()` | `src/atomic_spectra.c` |
| Exotic atoms (positronium, pionium) | `as_exotic_atom_energy()` | `src/atomic_spectra.c` |
| Antihydrogen spectroscopy (CPT test) | `as_antihydrogen_hyperfine()` | `src/atomic_spectra.c` |
| Quantum gravity constraints | — (documented only) | — |
