/**
 * @file    molecular_collisions.h
 * @brief   Molecular collision processes — reactive, inelastic, transport
 *
 * Domain:  Collisions involving molecules — Penning ionization,
 *          charge exchange, Langevin capture, rotational/vibrational
 *          excitation, chemical reaction dynamics.
 *
 * References:
 *   - Levine, "Molecular Reaction Dynamics" (2005)
 *   - Hasted, "Physics of Atomic Collisions", 2nd ed. (1972)
 *   - Smith, "Ion-Atom Collisions" (1989)
 *   - MIT 8.421 (Atomic and Optical Physics)
 *
 * Knowledge Coverage:
 *   L2: Reactive vs. non-reactive collisions, inelastic channels
 *   L6: Penning ionization, Langevin capture, charge exchange (canonical)
 *   L7: Interstellar chemistry, cold molecule formation
 *   L8: Coupled-channels theory, nonadiabatic transitions
 */

#ifndef MOLECULAR_COLLISIONS_H
#define MOLECULAR_COLLISIONS_H

#include "collision_dynamics.h"

/* ============================================================================
 * L6: Penning Ionization
 * ============================================================================
 *
 * Penning ionization: A* + B → A + B⁺ + e⁻
 *
 * Occurs when excited atom A* has excitation energy > ionization
 * potential of B.  The rate constant is:
 *
 *   k_P = ⟨σ_P(v) v⟩   (thermally averaged)
 *
 * Typically k_P ~ 10⁻¹⁵ – 10⁻¹⁰ m³/s for metastable noble gases.
 *
 * Mechanism (Niehaus, 1981): autoionization via exchange interaction,
 * Γ(R) = Γ₀ exp(-R/ρ) where ρ is the effective range parameter.
 */

/**
 * @brief Penning ionization rate per unit volume.
 *
 * R = n_A* n_B k_P  where k_P = σ v_rel
 *
 * @param n_A_star  Density of excited species A* [m⁻³]
 * @param n_B       Density of target species B [m⁻³]
 * @param sigma     Velocity-averaged Penning cross section [m²]
 * @param v_rel     Mean relative velocity [m/s]
 * @return          Ionization rate [m⁻³·s⁻¹]
 *
 * Reference: Hasted §5.3
 * Complexity: O(1)
 */
double penning_ionization_rate(double n_A_star, double n_B,
                               double sigma, double v_rel);

/**
 * @brief Penning ionization cross section from exchange model.
 *
 * σ_P(E) = (π/2) ρ² [ln(Γ₀/ħ v_rel ρ)]²
 *
 * where v_rel = √(2E/μ) and ρ is the range parameter.
 *
 * @param E          Collision energy [J]
 * @param mu         Reduced mass [kg]
 * @param Gamma0     Autoionization width at R → 0 [J]
 * @param rho        Range parameter [m]
 * @return           Penning cross section [m²]
 *
 * Reference: Miller, J. Chem. Phys. 52, 3563 (1970),  exchange model
 * Complexity: O(1)
 */
double penning_cross_section_exchange(double E, double mu,
                                      double Gamma0, double rho);

/**
 * @brief Thermally averaged Penning rate constant.
 *
 * k_P(T) = ∫₀^∞ σ_P(v) v f_MB(v) dv
 *
 * where f_MB(v) is the Maxwell-Boltzmann distribution at temperature T.
 *
 * Evaluated using 3-point Gauss-Laguerre quadrature.
 *
 * @param T               Temperature [K]
 * @param mu              Reduced mass [kg]
 * @param Gamma0          Autoionization width [J]
 * @param rho             Range parameter [m]
 * @return                Rate constant k_P(T) [m³/s]
 *
 * Complexity: O(N_quad)
 */
double penning_rate_constant_thermal(double T, double mu,
                                     double Gamma0, double rho);

/* ============================================================================
 * L6: Langevin Capture Model
 * ============================================================================
 *
 * For ion–molecule reactions, the long-range polarization potential
 * V(R) = -α e² / (8π ε₀ R⁴) = -α_pol / (2R⁴)
 *
 * creates a centrifugal barrier. If the collision energy exceeds the
 * barrier, capture occurs with unit probability:
 *
 *   k_L = 2π e √(α / (πε₀ μ))  = 2π √(2α_pol / μ)   [classical]
 *
 * where α is the polarizability of the neutral. k_L is independent of
 * temperature — a hallmark of ion-molecule reactions.
 */

/**
 * @brief Langevin capture rate constant (classical).
 *
 * @param alpha_pol   Polarizability [C·m²/V] (SI) or [F·m²]
 * @param mu          Reduced mass [kg]
 * @return            Langevin rate constant k_L [m³/s]
 *
 * Reference: Gioumousis & Stevenson, J. Chem. Phys. 29, 294 (1958)
 * Complexity: O(1)
 */
double langevin_capture_rate(double alpha_pol, double mu);

/**
 * @brief Langevin capture cross section (energy-dependent).
 *
 * σ_L(E) = (π e / ε₀) √(2α / E) = π √(2α_pol / E)
 *
 * @param E           Collision energy [J]
 * @param alpha_pol   Polarizability [C·m²/V]
 * @return            Capture cross section [m²]
 *
 * Complexity: O(1)
 */
double langevin_cross_section(double E, double alpha_pol);

/**
 * @brief Critical impact parameter for Langevin capture.
 *
 * b_c = (4α_pol / E)^{1/4}   [classical]
 *
 * @param E           Collision energy [J]
 * @param alpha_pol   Polarizability [C·m²/V]
 * @return            Critical impact parameter [m]
 *
 * Complexity: O(1)
 */
double langevin_critical_impact_parameter(double E, double alpha_pol);

/**
 * @brief Thermally averaged Langevin rate (quantum correction).
 *
 * At very low temperatures (T < 1 K), the classical Langevin formula
 * requires quantum corrections from the Wigner threshold law.
 *
 * @param T           Temperature [K]
 * @param alpha_pol   Polarizability [C·m²/V]
 * @param mu          Reduced mass [kg]
 * @return            Quantum-corrected Langevin rate [m³/s]
 *
 * Reference: Weck et al., PRA 104, 012817 (2021)
 * Complexity: O(1)
 */
double langevin_rate_thermal_quantum(double T, double alpha_pol, double mu);

/* ============================================================================
 * L6: Charge Exchange — Resonant and Non-Resonant
 * ============================================================================
 *
 * Resonant charge exchange: A⁺ + A → A + A⁺
 *
 * The cross section is large (~10⁻¹⁹ m²) and slowly varying with energy.
 * For a one-electron system, the cross section oscillates with velocity
 * due to phase interference between gerade and ungerade states.
 *
 * Firsov's formula:  σ_ce ≈ π a₀² [ln(A/√E)]²
 *
 * Rapp & Francis model:  σ_ce = (π/2) b_c²   with phase averaging
 */

/**
 * @brief Resonant charge exchange cross section (Firsov model).
 *
 * σ_CE(E) = π a₀² [f₀ - f₁ ln(E/E₀)]²
 *
 * where f₀, f₁ are system-dependent parameters.
 *
 * @param E          Collision energy [J]
 * @param E0         Reference energy [J]
 * @param f0         Intercept parameter
 * @param f1         Slope parameter
 * @return           Charge exchange cross section [m²]
 *
 * Reference: Firsov, JETP 21, 1001 (1951)
 * Complexity: O(1)
 */
double charge_exchange_firsov(double E, double E0, double f0, double f1);

/**
 * @brief Rapp-Francis resonant charge exchange cross section.
 *
 * Uses impact-parameter method with phase integral between
 * gerade/ungerade potentials.
 *
 * @param E           Collision energy [J]
 * @param ionization_potential Ionization potential of atom [J]
 * @param mu          Reduced mass [kg]
 * @return            Charge exchange cross section [m²]
 *
 * Reference: Rapp & Francis, J. Chem. Phys. 37, 2631 (1962)
 * Complexity: O(N_quad) for b-integration
 */
double charge_exchange_rapp_francis(double E, double ionization_potential,
                                    double mu);

/**
 * @brief Non-resonant charge exchange (Demkov model).
 *
 * For A⁺ + B → A + B⁺ with energy defect ΔE.
 * Cross section peaks when v_coll ≈ a ΔE / ħ (Massey criterion).
 *
 * @param E          Collision energy [J]
 * @param delta_E    Energy defect (I_A - I_B) [J]
 * @param mu         Reduced mass [kg]
 * @param a          Interaction range parameter [m]
 * @return           Cross section [m²]
 *
 * Reference: Demkov, JETP 18, 138 (1964)
 * Complexity: O(1)
 */
double charge_exchange_demkov(double E, double delta_E, double mu, double a);

/* ============================================================================
 * L7: Rotational / Vibrational Excitation Cross Sections
 * ============================================================================ */

/**
 * @brief Rotational excitation cross section in sudden approximation.
 *
 * For a rigid rotor colliding with an atom:
 *   σ(j→j') = (4π/k²) Σ_l (2l+1) |T_{lj→l'j'}|²
 *
 * Uses the infinite-order sudden (IOS) approximation.
 *
 * @param j_initial   Initial rotational quantum number
 * @param j_final     Final rotational quantum number
 * @param B_rot       Rotational constant [J]
 * @param params      Collision parameters
 * @return            State-to-state cross section [m²]
 *
 * Complexity: O(l_max × j_pts) for IOS matrix elements
 */
double rotational_excitation_ios(int j_initial, int j_final,
                                 double B_rot,
                                 const collision_params_t *params);

/**
 * @brief Vibrational excitation — Landau-Teller model.
 *
 * The vibrational relaxation rate for harmonic oscillator:
 *   k_{1→0}(T) ∝ exp(-3(θ_v/T)^{1/3})
 * where θ_v = ħω/k_B is the vibrational temperature.
 *
 * @param T              Temperature [K]
 * @param omega_vib      Vibrational frequency [rad/s]
 * @param mu             Reduced mass [kg]
 * @param well_depth     Interaction potential well depth [J]
 * @param range_param    Interaction range [m]
 * @return               Rate constant k_{v=1→0} [m³/s]
 *
 * Reference: Landau & Teller, Phys. Z. Sowjetunion 10, 34 (1936)
 * Complexity: O(1)
 */
double vibrational_relaxation_landau_teller(double T, double omega_vib,
                                            double mu, double well_depth,
                                            double range_param);

/* ============================================================================
 * L2: Collision Rate Theory — Generic Two-Body Rates
 * ============================================================================ */

/**
 * @brief General two-body collision rate density.
 *
 * R_{AB} = n_A n_B ⟨σ v⟩   [m⁻³·s⁻¹]
 *
 * @param n_A    Number density of species A [m⁻³]
 * @param n_B    Number density of species B [m⁻³]
 * @param sigma  Cross section [m²]
 * @param v_rel  Relative velocity [m/s]
 * @return       Volumetric reaction rate [m⁻³·s⁻¹]
 *
 * Complexity: O(1)
 */
double two_body_collision_rate(double n_A, double n_B,
                               double sigma, double v_rel);

/**
 * @brief Maxwell-Boltzmann averaged rate coefficient.
 *
 * k(T) = (1/k_B T)² √(8/(π μ k_B T)) ∫₀^∞ E σ(E) exp(-E/k_B T) dE
 *
 * Computed via Gauss-Laguerre quadrature with N points.
 *
 * @param T           Temperature [K]
 * @param mu          Reduced mass [kg]
 * @param sigma_fn    Function σ(E) returning cross section [m²]
 * @param sigma_params Parameters for sigma_fn
 * @param n_quad      Number of quadrature points (≤20)
 * @return            Thermal rate coefficient k(T) [m³/s]
 *
 * Complexity: O(n_quad)
 */
double thermal_rate_coefficient(double T, double mu,
                                double (*sigma_fn)(double E, const void *params),
                                const void *sigma_params, int n_quad);

#endif /* MOLECULAR_COLLISIONS_H */
