# Cold Atom Physics — Formula Reference

> All quantities in SI units. Constants defined in `cold_atom.h`.

## Laser Cooling

| Quantity | Formula | Function |
|----------|---------|----------|
| Doppler limit | T_D = ℏΓ/(2k_B) | `doppler_cooling_limit()` |
| Recoil temperature | T_R = ℏ²k²/(m k_B) | `recoil_temperature()` |
| Scattering rate | R = (Γ/2)·s/(1+s+(2Δ/Γ)²) | `scattering_rate()` |
| Doppler force | F = ℏk·R | `doppler_force()` |
| Sisyphus limit | k_B T = ℏΩ²/\|Δ\| | `sisyphus_cooling_temperature()` |

## Magneto-Optical Trap

| Quantity | Formula | Function |
|----------|---------|----------|
| MOT force (1D) | F ≈ -αv - κx | `mot_force_1d()` |
| Spring constant | κ = μ_B g_F m_F B' k s ... | `mot_spring_constant()` |
| Capture velocity | v_c ≈ Γ/k | `mot_capture_velocity()` |
| Zeeman slower field | B(z) = (ℏ/μ)(k√(v_i²-2az)-Δ) | `zeeman_slower_field()` |

## Bose-Einstein Condensation

| Quantity | Formula | Function |
|----------|---------|----------|
| T_c (uniform) | k_B T_c = (2πℏ²/m)(n/ζ(3/2))^(2/3) | `bec_critical_temperature_uniform()` |
| T_c (harmonic) | T_c ≈ 0.94 ℏω̄ N^(1/3)/k_B | `bec_critical_temperature_harmonic()` |
| Condensate fraction | N₀/N = 1-(T/T_c)³ | `bec_condensate_fraction()` |
| TF chemical potential | μ = (ℏω̄/2)(15Na/a_ho)^(2/5) | `thomas_fermi_chemical_potential()` |
| TF radius | R_i = a_ho(15Na/a_ho)^(1/5)·(ω̄/ω_i) | `thomas_fermi_radius()` |
| TF density | n(r) = max(0,(μ-V(r))/g) | `thomas_fermi_density()` |
| Healing length | ξ = ℏ/√(2mgn) | `healing_length()` |
| Speed of sound | c = √(gn/m) | `bec_speed_of_sound()` |

## Bogoliubov Excitations

| Quantity | Formula | Function |
|----------|---------|----------|
| Excitation spectrum | E(k) = √(ε_k(ε_k+2gn)) | `bogoliubov_spectrum()` |
| u_k,v_k amplitudes | \|u_k\|²±\|v_k\|² = 1 | `bogoliubov_amplitudes()` |
| Quantum depletion | n_ex/n = (8/3√π)√(na³) | `quantum_depletion()` |

## Gross-Pitaevskii Equation

| Quantity | Formula | Function |
|----------|---------|----------|
| GPE | iℏ∂ψ/∂t = [-ℏ²∇²/2m + V + g\|ψ\|²]ψ | `gpe_rhs_1d()` |
| Energy functional | E[ψ] = ∫[ℏ²\|∇ψ\|²/2m + V\|ψ\|² + g\|ψ\|⁴/2] | `gpe_energy_functional_1d()` |
| Chemical potential | μ = ∫[ℏ²\|∇ψ\|²/2m + V\|ψ\|² + g\|ψ\|⁴]/∫\|ψ\|² | `gpe_chemical_potential_1d()` |
| Split-step Fourier | ψ(t+dt) = e^{-iVdt/2ℏ}F^{-1}[e^{-iℏk²dt/2m}F[e^{-iVdt/2ℏ}ψ]] | `split_step_fourier_1d()` |

## Scattering & Feshbach Resonances

| Quantity | Formula | Function |
|----------|---------|----------|
| s-wave cross section | σ = 4πa²/(1+k²a²) | `s_wave_cross_section()` |
| s-wave phase shift | tan δ₀ = -ka | `s_wave_phase_shift()` |
| Feshbach a(B) | a(B) = a_bg[1-Δ/(B-B₀)] | `feshbach_scattering_length()` |
| Bound state energy | E_b = -ℏ²/(ma²) | `feshbach_bound_state_energy()` |
| vdW length | r_vdW = (mC₆/ℏ²)^(1/4)/2 | `van_der_waals_length()` |
| Efimov spectrum | E_n = E₀ e^{-2πn/s₀} | `efimov_spectrum()` |

## Optical Lattices

| Quantity | Formula | Function |
|----------|---------|----------|
| Lattice potential | V(x) = V₀ cos²(k_L x) | `optical_lattice_potential_1d()` |
| Recoil energy | E_R = ℏ²k_L²/(2m) | `recoil_energy()` |
| Band structure | Hψ_{n,k} = E_n(k)ψ_{n,k} | `band_structure_1d()` |
| Band gap | gap_n = E_{n+1}(zone_edge) - E_n(zone_edge) | `band_gap_1d()` |
| Bose-Hubbard hopping | J/E_R ≈ (4/√π)(V₀/E_R)^(3/4)e^{-2√(V₀/E_R)} | `bose_hubbard_hopping()` |
| On-site interaction | U/E_R ≈ √(8/π)(k_L a)(V₀/E_R)^(3/4) | `bose_hubbard_interaction_3d()` |
| Mott transition | (U/J)_c ≈ 34.97 (MF, z=6) | `mott_insulator_critical_uj()` |

## Numerical Methods

| Method | Use | Function |
|--------|-----|----------|
| RK4 (Cash-Karp adaptive) | ODE integration | `rk4_adaptive()` |
| Cooley-Tukey FFT | Spectral methods | `fft()`, `ifft()` |
| Simpson 1/3 + 3/8 | Definite integrals | `simpson_integrate()` |
| Newton-Raphson | Root finding | `newton_raphson()` |
| Riemann zeta | BEC critical temperature | `riemann_zeta()` |
| Jacobi diagonalization | Band structure | (inline) |

