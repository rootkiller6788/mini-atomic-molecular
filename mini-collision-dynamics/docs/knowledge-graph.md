# Knowledge Graph — mini-collision-dynamics

## L1: Definitions

- `collision_params_t` — Two-body collision parameters (μ, E, b, k, λ_dB)
- `partial_wave_t` — Partial wave channel (l, δ_l, S_l, η_l)
- `cross_section_t` — Cross section bundle (total, elastic, inelastic, MT, viscosity)
- `resonance_params_t` — Resonance parameters (E_R, Γ, Γ_e, Γ_i, q, δ_bg)
- `classical_deflection_t` — Classical deflection result (Θ, r_min, flags)
- `wkb_params_t` — WKB integration diagnostics
- Physical constants: COLLISION_HBAR, COLLISION_ME, COLLISION_A0, COLLISION_EH, etc.

## L2: Core Concepts

- Classical deflection function Θ(b, E) and its inverse b(Θ)
- Partial wave decomposition of scattering wavefunction
- S-matrix and its relation to phase shifts: S_l = exp(2iδ_l)
- Impact parameter ↔ scattering angle relationship
- Classical vs. quantum scattering regimes (λ_dB vs. interaction range)
- De Broglie wavelength, reduced mass, wave number
- Collision rate theory: R = n_A n_B ⟨σv⟩

## L3: Mathematical Structures

- Legendre polynomials P_l(x) — recurrence relation
- Spherical Bessel functions j_l(x), n_l(x), derivatives
- Riccati-Bessel functions ψ_l(x), χ_l(x)
- Complex scattering amplitude f(θ) and its argand diagram
- S-matrix unitarity: |S_l| = 1 for elastic scattering
- Wigner 3j symbol (semiclassical estimate for collision dynamics)
- Complex gamma function ln Γ(z) (Stirling approximation)

## L4: Fundamental Laws

- Schrödinger radial equation for partial wave l
- Optical theorem: σ_tot = (4π/k) Im f(0)
- S-matrix unitarity constraint: |S_l| ≤ 1
- Breit-Wigner formula from S-matrix pole: E_pole = E_R - iΓ/2
- Detailed balance: g_α p_α² σ(α→β) = g_β p_β² σ(β→α)
- Levinson's theorem: δ_l(0) - δ_l(∞) = π N_l
- Wigner threshold law: σ_inel ∝ k^{2l+1}
- Conservation of energy and angular momentum (classical)

## L5: Computational Methods

- Numerov integration (O(h⁶)) for radial Schrödinger equation
- WKB phase shift with Langer correction (l(l+1) → (l+½)²)
- Uniform WKB for barrier-top resonances (Berry-Mount)
- Variable phase method (Calogero) — RK4 with adaptive stepping
- First Born approximation: f(θ) = -(2μ/ħ²)(1/q) ∫ rV(r)sin(qr)dr
- Jeffreys-Born hybrid (Born at low l, WKB at high l)
- Gauss-Legendre quadrature (N=4,8,16,32)
- Gauss-Laguerre quadrature for thermal averaging

## L6: Canonical Systems

- Hard sphere scattering (classical + quantum partial waves)
- Rutherford/Coulomb scattering (analytic cross section, Sommerfeld parameter)
- Square well scattering (Ramsauer-Townsend minima)
- Lennard-Jones (12,6) deflection function (rainbow, glory)
- Breit-Wigner isolated resonance (pure elastic or with inelastic channels)
- Fano profile (q=0 window, q=1 asymmetric, |q|→∞ → Breit-Wigner)
- Penning ionization: A* + B → A + B⁺ + e⁻
- Langevin capture: ion + polarizable neutral
- Charge exchange: resonant (Firsov, Rapp-Francis), non-resonant (Demkov)

## L7: Applications

- Feshbach resonance: magnetic field tuning of scattering length a_s(B)
- Three-body recombination near Feshbach resonance: L₃ ∝ a_s⁴
- Landau-Teller vibrational relaxation: k_{1→0} ∝ exp(-3(θ_v/T)^{1/3})
- Rotational excitation in IOS approximation
- Screened Coulomb (Debye) scattering in plasmas
- Thermal rate coefficients for interstellar chemistry

## L8: Advanced Topics

- Overlapping Breit-Wigner resonances (coupled 2×2 effective Hamiltonian)
- Uniform WKB approximation (parabolic cylinder mapping)
- Supersymmetric WKB (SWKB) for shape-invariant potentials
- Demkov model for nonadiabatic charge exchange transitions
- Shape resonance width from WKB barrier penetration
- Multi-channel quantum defect theory (MQDT) framework (documented)

## L9: Research Frontiers

- Efimov physics: log-periodic modulation of three-body rate
- Ultracold chemistry: reactions at nanoKelvin temperatures
- Quantum control of collision dynamics with external fields
- Halo dimers and universality in few-body physics
