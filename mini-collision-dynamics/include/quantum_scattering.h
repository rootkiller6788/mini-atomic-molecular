/**
 * @file    quantum_scattering.h
 * @brief   Nonrelativistic quantum scattering theory
 *
 * Domain:  Partial wave expansion, phase shifts, S-matrix,
 *          Lippmann-Schwinger equation, Born approximation.
 *
 * References:
 *   - Sakurai & Napolitano, "Modern Quantum Mechanics", 3rd ed. (2017), Ch.7
 *   - Joachain, "Quantum Collision Theory", 3rd ed. (1983)
 *   - Bransden & Joachain, "Physics of Atoms and Molecules", Ch.10-12
 *
 * Knowledge Coverage:
 *   L2: Partial wave decomposition, asymptotic forms
 *   L3: S-matrix on Hilbert space, unitarity constraint
 *   L4: Schrödinger equation in spherical coordinates, optical theorem
 *   L6: Hard-sphere, square well, Coulomb partial wave problems
 */

#ifndef QUANTUM_SCATTERING_H
#define QUANTUM_SCATTERING_H

#include "collision_dynamics.h"

/* ============================================================================
 * L3: Partial Wave Phase Shifts
 * ============================================================================
 *
 * For a spherically symmetric potential V(r), the radial Schrödinger equation
 * for partial wave l is:
 *
 *   [ -ħ²/(2μ) d²/dr² + ħ² l(l+1)/(2μ r²) + V(r) - E ] u_l(r) = 0
 *
 * Asymptotic form (r → ∞):
 *
 *   u_l(r) ~ A_l sin(kr - lπ/2 + δ_l)
 *
 * where δ_l(E) is the scattering phase shift.
 *
 * The S-matrix element is S_l = exp(2i δ_l), and the scattering amplitude is
 *
 *   f(θ) = (1/k) Σ_{l=0}^{∞} (2l+1) e^{iδ_l} sin δ_l P_l(cos θ)
 */

/**
 * @brief Compute phase shifts for a given potential by Numerov integration.
 *
 * Integrates the radial Schrödinger equation outward from r_min to r_max
 * using the Numerov method (6th-order, O(h⁶) local error), and matches
 * to the asymptotic form at r_max to extract δ_l.
 *
 * @param phase_shifts [out] Array of length l_max+1, δ_l in [rad]
 * @param l_max        Max angular momentum quantum number
 * @param params       Collision parameters (must include V(r))
 * @return             0 on success, -1 on integration failure
 *
 * Reference: Numerov, Astron. Nachr. 230, 359 (1927)
 * Complexity: O(l_max × r_grid)  per energy
 */
int quantum_phase_shifts_numerov(double *phase_shifts, int l_max,
                                 const collision_params_t *params);

/**
 * @brief Analytic hard-sphere phase shifts (Bessel function asymptotic).
 *
 * For V(r) = ∞ (r < a), V(r) = 0 (r ≥ a):
 *   δ_l = -ka + lπ/2 - arctan(j_l(ka) / n_l(ka))
 *   For l >> ka:  δ_l ≈ (ka)^{2l+1} / [(2l+1)!!(2l-1)!!]
 *
 * @param phase_shifts [out] Array of length l_max+1
 * @param l_max        Max l
 * @param k            Wave number [1/m]
 * @param a            Hard sphere radius [m]
 * @return             0 on success
 *
 * Complexity: O(l_max) with small-angle expansions for large l
 */
int quantum_hard_sphere_phase_shifts(double *phase_shifts, int l_max,
                                     double k, double a);

/**
 * @brief Analytic square well phase shifts.
 *
 * For V(r) = -V₀ (r < a), V(r) = 0 (r ≥ a):
 *   tan δ_l = (k j_l'(ka) j_l(Ka) - K j_l(ka) j_l'(Ka)) /
 *             (k n_l'(ka) j_l(Ka) - K n_l(ka) j_l'(Ka))
 * where K = √(2μ(E+V₀))/ħ, k = √(2μE)/ħ.
 *
 * @param phase_shifts [out] Array of length l_max+1
 * @param l_max        Max l
 * @param k            External wave number [1/m]
 * @param K            Internal wave number [1/m]
 * @param a            Well radius [m]
 * @return             0 on success
 *
 * Complexity: O(l_max)
 */
int quantum_square_well_phase_shifts(double *phase_shifts, int l_max,
                                     double k, double K, double a);

/**
 * @brief Born approximation for scattering amplitude (first order).
 *
 * f^{Born}(θ) = -(2μ/ħ²) (1/q) ∫₀^{∞} r V(r) sin(qr) dr
 *
 * where q = 2k sin(θ/2) (momentum transfer).
 *
 * Valid when |V| ≪ E (high energy) or Born series converges.
 *
 * @param theta       Scattering angle [rad]
 * @param params      Collision parameters
 * @return            Complex scattering amplitude (f(θ))
 *
 * Complexity: O(N_quad) for radial integral
 */
double complex quantum_born_amplitude(double theta,
                                      const collision_params_t *params);

/**
 * @brief Distorted-wave Born approximation (DWBA) amplitude.
 *
 * DWBA improves on first Born by using distorting potentials to
 * account for strong elastic channels before treating weak coupling.
 *
 * @param theta           Scattering angle [rad]
 * @param params          Full collision parameters
 * @param distort_pot     Distorting potential (often elastic channel)
 * @param distort_params  Parameters for distorting potential
 * @return                Complex DWBA amplitude
 *
 * Complexity: O(N_quad × l_max) due to two-potential integration
 */
double complex quantum_dwba_amplitude(double theta,
                                      const collision_params_t *params,
                                      collision_potential_fn distort_pot,
                                      const void *distort_params);

/* ============================================================================
 * L4: Scattering from Phase Shifts
 * ============================================================================ */

/**
 * @brief Compute complex scattering amplitude f(θ) from phase shifts.
 *
 * f(θ) = (1/k) Σ_{l=0}^{l_max} (2l+1) e^{iδ_l} sin(δ_l) P_l(cos θ)
 *
 * @param theta        Scattering angle [rad]
 * @param l_max        Max partial wave index
 * @param phase_shifts Array of δ_l [rad], length l_max+1
 * @param k            Wave number [1/m]
 * @return             Complex scattering amplitude f(θ)
 *
 * Reference: Sakurai §7.6, Eq. (7.6.14)
 * Complexity: O(l_max)
 */
double complex quantum_scattering_amplitude(double theta, int l_max,
                                            const double *phase_shifts,
                                            double k);

/**
 * @brief Compute differential cross section from phase shifts.
 *
 * dσ/dΩ = |f(θ)|²
 *
 * @param theta        Scattering angle [rad]
 * @param l_max        Max partial wave index
 * @param phase_shifts Array of δ_l [rad]
 * @param k            Wave number [1/m]
 * @return             dσ/dΩ [m²/sr]
 *
 * Reference: Sakurai §7.6
 * Complexity: O(l_max)
 */
double quantum_differential_cross_section(double theta, int l_max,
                                          const double *phase_shifts,
                                          double k);

/**
 * @brief Compute total cross section from phase shifts (partial wave sum).
 *
 * σ_tot = (4π/k²) Σ_{l=0}^{l_max} (2l+1) sin²(δ_l)
 *
 * @param l_max        Max partial wave index
 * @param phase_shifts Array of δ_l [rad]
 * @param k            Wave number [1/m]
 * @return             Total cross section [m²]
 *
 * Reference: Sakurai Eq. (7.6.22)
 * Complexity: O(l_max)
 */
double quantum_total_cross_section(int l_max, const double *phase_shifts,
                                   double k);

/**
 * @brief Verify the optical theorem numerically.
 *
 * The optical theorem: σ_tot = (4π/k) Im f(θ=0)
 *
 * @param l_max        Max partial wave index
 * @param phase_shifts Array of δ_l [rad]
 * @param k            Wave number [1/m]
 * @return             Relative error |σ_tot - (4π/k) Im f(0)| / σ_tot
 *
 * Complexity: O(l_max)
 */
double quantum_optical_theorem_check(int l_max, const double *phase_shifts,
                                     double k);

/**
 * @brief Compute momentum-transfer cross section from phase shifts.
 *
 * σ_mt = (4π/k²) Σ_l (l+1) sin²(δ_{l+1} - δ_l)
 *
 * @param l_max        Max partial wave index
 * @param phase_shifts Array of δ_l [rad]
 * @param k            Wave number [1/m]
 * @return             σ_mt [m²]
 *
 * Reference: Mott & Massey, "Theory of Atomic Collisions", 3rd ed. (1965)
 * Complexity: O(l_max)
 */
double quantum_momentum_transfer_cross_section(int l_max,
                                               const double *phase_shifts,
                                               double k);

/**
 * @brief Compute viscosity cross section from phase shifts.
 *
 * σ_η = (4π/k²) Σ_l (l+1)(l+2)/(2l+3) sin²(δ_{l+2} - δ_l) / (2l+1)
 *
 * Used for transport coefficients in kinetic theory.
 *
 * @param l_max        Max partial wave index
 * @param phase_shifts Array of δ_l [rad]
 * @param k            Wave number [1/m]
 * @return             σ_η [m²]
 *
 * Complexity: O(l_max)
 */
double quantum_viscosity_cross_section(int l_max,
                                       const double *phase_shifts,
                                       double k);

/**
 * @brief Low-energy scattering: compute s-wave scattering length a_s.
 *
 * For k → 0, the s-wave phase shift behaves as:
 *   k cot δ₀ → -1/a_s + (1/2) r_eff k² + O(k⁴)
 *
 * The scattering length a_s characterises the zero-energy cross section:
 *   σ(k→0) = 4π a_s²
 *
 * @param phase_shifts Array with at least δ₀
 * @param k            Small wave number [1/m]
 * @param a_s          [out] Scattering length [m]
 * @return             0 on success
 *
 * Complexity: O(1)
 */
int quantum_scattering_length(const double *phase_shifts, double k,
                              double *a_s);

/**
 * @brief Compute effective range r_eff from two low-energy phase shifts.
 *
 * Uses k₁ cot δ₀(k₁) and k₂ cot δ₀(k₂) to extract a_s and r_eff
 * from the effective range expansion.
 *
 * @param k1       First wave number [1/m]
 * @param delta0_1 δ₀ at k₁
 * @param k2       Second wave number [1/m]
 * @param delta0_2 δ₀ at k₂
 * @param a_s      [out] Scattering length [m]
 * @param r_eff    [out] Effective range [m]
 * @return         0 on success
 *
 * Complexity: O(1)
 */
int quantum_effective_range(double k1, double delta0_1,
                            double k2, double delta0_2,
                            double *a_s, double *r_eff);

#endif /* QUANTUM_SCATTERING_H */
