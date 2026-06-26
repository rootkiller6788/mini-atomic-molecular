/**
 * @file    phase_shifts.h
 * @brief   Phase shift calculation methods — WKB, semiclassical, Numerov
 *
 * Domain:  Computational methods for obtaining scattering phase shifts
 *          from inter-particle potentials.
 *
 * References:
 *   - Berry & Mount, "Semiclassical approximations in wave mechanics",
 *     Rep. Prog. Phys. 35, 315 (1972)
 *   - Child, "Molecular Collision Theory" (1974), Ch.4, Ch.8
 *   - Thijssen, "Computational Physics", 2nd ed. (2007), Ch.3, Ch.9
 *   - Korsch & Mohlenkamp, J. Phys. B 11, 1941 (1978) — SWKB
 *
 * Knowledge Coverage:
 *   L3: WKB connection formulas, Maslov index, uniform approximations
 *   L5: Numerov algorithm, variable-step integration, extrapolation
 *   L6: WKB for specific potentials (LJ, exponential, power-law)
 *   L8: Uniform WKB, supersymmetric WKB (SWKB)
 */

#ifndef PHASE_SHIFTS_H
#define PHASE_SHIFTS_H

#include "collision_dynamics.h"

/* ============================================================================
 * L5: WKB (Jeffreys-Wentzel-Kramers-Brillouin) Phase Shifts
 * ============================================================================
 *
 * The WKB phase shift for partial wave l is:
 *
 *   δ_l^{WKB} = lim_{R→∞} [∫_{r_t}^{R} k_l(r) dr - ∫_{a}^{R} k_l^{(0)}(r) dr]
 *
 * where k_l(r) = √(2μ(E - V(r))/ħ² - (l+½)²/r²) is the local
 * wave number including the Langer correction (l(l+1) → (l+½)²),
 * and k_l^{(0)}(r) = √(2μE/ħ² - (l+½)²/r²) is the free-particle
 * local wave number.
 *
 * The practical WKB formula (Child, Eq. 4.79):
 *
 *   δ_l^{WKB} = ∫_{r_t}^{R} [k_l(r) - k] dr - k r_t + (l+½)π/2
 *
 * where r_t is the classical turning point (outermost).
 */

/**
 * @brief WKB phase shift for a single partial wave l.
 *
 * Uses Gauss-Legendre quadrature on transformed coordinate u = r_t/r
 * to handle the square-root singularity at the turning point.
 *
 * @param l           Orbital angular momentum quantum number
 * @param k           Wave number [1/m]
 * @param params      Full collision parameters
 * @param wkb         [out] WKB integration diagnostics
 * @return            WKB phase shift δ_l [rad]
 *
 * Reference: Child §4.4, Eq. (4.79)
 * Complexity: O(N_quad)
 */
double wkb_phase_shift_single(int l, double k,
                              const collision_params_t *params,
                              wkb_params_t *wkb);

/**
 * @brief WKB phase shifts for all partial waves l = 0..l_max.
 *
 * @param phase_shifts [out] Array of length l_max+1
 * @param l_max       Max l
 * @param params      Collision parameters
 * @param wkb_arr     [out] Optional WKB diagnostics per l (or NULL)
 * @return            0 on success
 *
 * Complexity: O(l_max × N_quad)
 */
int wkb_phase_shifts(double *phase_shifts, int l_max,
                     const collision_params_t *params,
                     wkb_params_t *wkb_arr);

/**
 * @brief WKB phase shift for inverse-power potentials V(r) = C_n / r^n.
 *
 * Analytic WKB formula (Landau & Lifshitz §132):
 *
 *   δ_l^{WKB} = (1/ħ) ∫_{r_t}^{∞} √(2μ(E - C_n/r^n - ħ²(l+½)²/(2μr²))) dr
 *            - (1/ħ) ∫_{a}^{∞} √(2μ(E - ħ²(l+½)²/(2μr²))) dr
 *
 * This provides an analytic quadrature-free approximation using
 * the incomplete beta function for n = 4, 6 (useful for
 * ion-atom polarization potentials).
 *
 * @param l           Orbital angular momentum
 * @param k           Wave number [1/m]
 * @param mu          Reduced mass [kg]
 * @param C_n         Coefficient of r^{-n} potential [J·m^n]
 * @param n           Power-law exponent (n > 2)
 * @return            WKB phase shift δ_l [rad]
 *
 * Reference: Gribakin & Flambaum, PRA 48, 546 (1993)
 * Complexity: O(1) — analytic approximation
 */
double wkb_power_law_phase_shift(int l, double k, double mu,
                                 double C_n, double n);

/**
 * @brief Uniform WKB phase shift near an orbiting resonance.
 *
 * The primitive WKB approximation diverges at the top of a barrier
 * (orbiting).  The uniform approximation (Berry & Mount §4) replaces
 * the simple connection formulas with a parabolic barrier mapping:
 *
 *   δ_l^{uniform} = δ_l^{WKB, outer} + arg Γ(½ + iφ/π) - φ/π ln(|φ|/π) + φ/π
 *
 * where φ = -i ∫_{turning points} k(r) dr through the barrier.
 *
 * @param l           Orbital angular momentum
 * @param k           Wave number [1/m]
 * @param params      Collision parameters
 * @return            Uniform WKB phase shift [rad]
 *
 * Reference: Berry & Mount (1972), §4.3
 * Complexity: O(N_quad) + O(1) for Gamma function
 */
double wkb_uniform_phase_shift(int l, double k,
                               const collision_params_t *params);

/* ============================================================================
 * L5: Numerov Integration for Radial Schrödinger Equation
 * ============================================================================
 *
 * The Numerov method solves y''(r) = f(r) y(r) with local error O(h⁶):
 *
 *   (1 - h²/12 f_{i+1}) y_{i+1} = 2(1 + 5h²/12 f_i) y_i
 *                                - (1 - h²/12 f_{i-1}) y_{i-1} + O(h⁶)
 *
 * For the radial Schrödinger equation:
 *   u_l''(r) = [l(l+1)/r² - (2μ/ħ²)(E - V(r))] u_l(r)
 */

/**
 * @brief Numerov outward integration of radial Schrödinger equation.
 *
 * Integrates u_l(r) from r_min to r_max for given l and energy.
 * Initial conditions from power-series expansion near origin:
 *   u_l(r) ~ r^{l+1} for r → 0 (regular solution).
 *
 * @param u          [out] Radial wavefunction values, length n_grid
 * @param r_grid     Radial grid points [m], length n_grid
 * @param n_grid     Number of grid points
 * @param l          Angular momentum quantum number
 * @param params     Collision parameters (E, μ, V)
 * @return           0 on success, -1 on instability
 *
 * Reference: Thijssen §3.3
 * Complexity: O(n_grid)
 */
int numerov_radial_integration(double *u, const double *r_grid,
                               int n_grid, int l,
                               const collision_params_t *params);

/**
 * @brief Extract phase shift from Numerov solution.
 *
 * At r_max, match u_l(r) ∼ A [j_l(kr) cos δ_l - n_l(kr) sin δ_l],
 * where j_l and n_l are spherical Bessel functions.
 *
 *   tan δ_l = [u(r₁) j_l(kr₂) - u(r₂) j_l(kr₁)]
 *           / [u(r₁) n_l(kr₂) - u(r₂) n_l(kr₁)]
 *
 * using two consecutive grid points r₁, r₂ near r_max.
 *
 * @param u          Numerov solution array
 * @param r_grid     Radial grid
 * @param n_grid     Number of grid points
 * @param l          Angular momentum quantum number
 * @param k          Wave number [1/m]
 * @return           Phase shift δ_l [rad]
 *
 * Complexity: O(1)
 */
double numerov_extract_phase_shift(const double *u, const double *r_grid,
                                   int n_grid, int l, double k);

/* ============================================================================
 * L5: Variable Phase Method
 * ============================================================================
 *
 * The variable phase method (Calogero, 1967) propagates the phase
 * function δ_l(r) directly from r=0 to r→∞:
 *
 *   dδ_l(r)/dr = -(2μ/ħ²) (1/k) V(r) [j_l(kr) cos δ_l(r)
 *                                     - n_l(kr) sin δ_l(r)]²
 *
 * with initial condition δ_l(0) = 0.
 *
 * Advantage: no matching needed — δ_l(r → ∞) = δ_l.
 * Disadvantage: stiff for deep potentials (requires adaptive stepping).
 */

/**
 * @brief Variable phase method for single partial wave.
 *
 * Integrates the Calogero phase equation from r_min to r_max
 * using adaptive Runge-Kutta-Fehlberg (RKF45).
 *
 * @param l           Angular momentum quantum number
 * @param k           Wave number [1/m]
 * @param params      Collision parameters
 * @param tolerance   Integration tolerance (relative)
 * @return            Phase shift δ_l [rad]
 *
 * Reference: Calogero, "Variable Phase Approach to Potential
 *            Scattering" (1967), Ch.3
 * Complexity: O(n_steps) with adaptive step size control
 */
double variable_phase_shift(int l, double k,
                            const collision_params_t *params,
                            double tolerance);

/* ============================================================================
 * L5: Jeffreys-Born Approximation
 * ============================================================================
 *
 * The Jeffreys-Born (JB) approximation interpolates between
 * WKB (high l) and Born (high E) limits:
 *
 *   δ_l^{JB} = δ_l^{WKB} for l > l*
 *   δ_l^{JB} = δ_l^{Born} for l ≤ l*
 *
 * where l* is chosen so that the two approximations agree.
 */

/**
 * @brief Jeffreys-Born hybrid phase shifts.
 *
 * Selects l* such that δ_{WKB} ≈ δ_{Born} near l* and
 * uses the more accurate approximation in each regime.
 *
 * @param phase_shifts [out] Array of length l_max+1
 * @param l_max       Max l
 * @param params      Collision parameters
 * @return            0 on success
 *
 * Complexity: O(l_max × N_quad) for WKB + O(l_max) for Born
 */
int jeffreys_born_phase_shifts(double *phase_shifts, int l_max,
                               const collision_params_t *params);

/**
 * @brief Born phase shift for partial wave l.
 *
 * δ_l^{Born} ≈ -(2μ/ħ²) ∫₀^∞ r² V(r) [j_l(kr)]² dr
 *
 * Valid when |δ_l| ≪ 1.
 *
 * @param l           Angular momentum quantum number
 * @param k           Wave number [1/m]
 * @param params      Collision parameters
 * @return            Born phase shift [rad]
 *
 * Reference: Joachain, "Quantum Collision Theory", §5.4
 * Complexity: O(N_quad)
 */
double born_phase_shift(int l, double k, const collision_params_t *params);

#endif /* PHASE_SHIFTS_H */
