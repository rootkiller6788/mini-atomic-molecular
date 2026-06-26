/**
 * @file    classical_scattering.h
 * @brief   Classical two-body scattering theory
 *
 * Domain:  Classical collision dynamics — impact parameter, deflection
 *          function, Kepler/Rutherford scattering, hard-sphere model,
 *          rainbow and glory angles.
 *
 * References:
 *   - Goldstein, Poole & Safko, "Classical Mechanics", 3rd ed. (2002), Ch.3, §3.10
 *   - Landau & Lifshitz, "Mechanics", 3rd ed. (1976), §14-§20
 *   - Child, "Molecular Collision Theory" (1974), Ch.2-3
 *
 * Knowledge Coverage:
 *   L2: Classical deflection function Θ(b), impact parameter ↔ angle
 *   L4: Conservation of energy and angular momentum along trajectories
 *   L6: Hard-sphere, Coulomb/Rutherford, Lennard-Jones potentials
 */

#ifndef CLASSICAL_SCATTERING_H
#define CLASSICAL_SCATTERING_H

#include "collision_dynamics.h"

/* ============================================================================
 * L2: Classical Deflection Function Θ(b,E)
 * ============================================================================
 *
 * For a central potential V(r), the classical deflection angle is
 *
 *   Θ(b,E) = π - 2b ∫_{r_min}^{∞} dr / [r² √(1 - b²/r² - V(r)/E)]
 *
 * where r_min is the distance of closest approach, satisfying
 * 1 - b²/r_min² - V(r_min)/E = 0.
 *
 * Θ = 0    → no deflection (large impact parameter)
 * Θ > 0    → repulsive scattering (positive deflection convention)
 * Θ < 0    → attractive scattering (negative deflection convention)
 * b = 0    → head-on collision, Θ = π for hard repulsion
 * Θ(b) undefined → orbiting/spiral (integrand singularity)
 */

/**
 * @brief Compute classical scattering angle Θ(b) for general potential.
 *
 * Evaluates the deflection integral by Gauss-Legendre quadrature.
 * The integrand is transformed to a bounded interval via u = r_min / r.
 *
 * @param result [out] Classical deflection result
 * @param params [in]  Collision parameters (must include potential fn)
 * @return       0 on success, -1 if orbiting/divergent, -2 on root failure
 *
 * Theorem: Classical deflection integral (Goldstein §3.10)
 * Complexity: O(N_quad) where N_quad = 64 (default quadrature order)
 */
int classical_scattering_angle(classical_deflection_t *result,
                               const collision_params_t *params);

/**
 * @brief Classic hard-sphere scattering angle (analytic).
 *
 * For a hard sphere of radius R:
 *   Θ = 2 arccos(b / R)   for b ≤ R
 *   Θ = 0                 for b > R
 *
 * @param b          Impact parameter [m]
 * @param sphere_radius  Hard sphere radius [m]
 * @return           Deflection angle [rad] in [0,π]
 *
 * Complexity: O(1)
 */
double classical_hard_sphere_angle(double b, double sphere_radius);

/**
 * @brief Rutherford (Coulomb) scattering angle (analytic).
 *
 * For V(r) = A/r with A = q₁q₂/(4πε₀):
 *   Θ = 2 arctan(|A| / (2Eb))    (repulsive, A>0)
 *   b(Θ) = |A| cot(Θ/2) / (2E)
 *   dσ/dΩ = (A/(4E))² csc⁴(Θ/2)
 *
 * @param b          Impact parameter [m]
 * @param E          CM collision energy [J]
 * @param A_coulomb  Coulomb parameter A = q₁q₂/(4πε₀) [J·m]
 * @return           Deflection angle [rad]
 *
 * Complexity: O(1)
 */
double classical_rutherford_angle(double b, double E, double A_coulomb);

/**
 * @brief Impact parameter b(Θ) for hard sphere (inverse function).
 *
 * b = R cos(Θ/2)  for Θ ∈ [0,π]
 *
 * @param theta         Scattering angle [rad]
 * @param sphere_radius Hard sphere radius [m]
 * @return              Impact parameter [m]
 *
 * Complexity: O(1)
 */
double hard_sphere_impact_parameter(double theta, double sphere_radius);

/**
 * @brief Impact parameter b(Θ) for Rutherford scattering (inverse).
 *
 * b = |A| cot(Θ/2) / (2E)
 *
 * @param theta      Scattering angle [rad]
 * @param E          CM collision energy [J]
 * @param A_coulomb  Coulomb parameter [J·m]
 * @return           Impact parameter [m]
 *
 * Complexity: O(1)
 */
double rutherford_impact_parameter(double theta, double E, double A_coulomb);

/* ============================================================================
 * L2: Classical Cross Sections
 * ============================================================================
 *
 * Classical differential cross section (single-valued Θ(b)):
 *
 *   dσ/dΩ =  b     /  | sin θ · dΘ/db |
 *
 *   dσ/dΩ =  Σ_i  b_i / | sin θ · (dΘ/db)_{b=b_i} |   (multi-valued)
 *
 * where the sum runs over all b_i that give the same Θ.
 */

/**
 * @brief Classical differential cross section from Θ(b).
 *
 * Uses central finite differences on the deflection function Θ(b)
 * to estimate dΘ/db, then computes dσ/dΩ.
 *
 * @param sigma     [out] Cross section structure (diff_at_angle filled)
 * @param theta     Scattering angle [rad]
 * @param params    Collision parameters
 * @param b_grid    Array of N impact parameters for numerical derivative
 * @param n_b       Number of impact parameter samples
 * @return          0 on success, -1 if no b maps to this Θ
 *
 * Complexity: O(n_b) to locate θ, then O(1) for derivative
 */
int classical_differential_cross_section(cross_section_t *sigma,
                                         double theta,
                                         const collision_params_t *params,
                                         const double *b_grid, int n_b);

/**
 * @brief Rutherford differential cross section (analytic formula).
 *
 * dσ/dΩ = (A/(4E))² csc⁴(θ/2)
 *       = (a/2)² csc⁴(θ/2) where a = A/(2E) (half distance of closest approach for b=0)
 *
 * @param theta      Scattering angle [rad]
 * @param E          CM collision energy [J]
 * @param A_coulomb  Coulomb parameter [J·m]
 * @return           dσ/dΩ [m²/sr]
 *
 * Complexity: O(1)
 */
double rutherford_differential_cross_section(double theta, double E, double A_coulomb);

/**
 * @brief Classical total cross section by b_max integration.
 *
 * σ = ∫_0^{b_max} 2πb db = π b_max²
 * where b_max is the largest impact parameter giving non-negligible
 * deflection (typically where Θ(b_max) < threshold).
 *
 * @param params    Collision parameters
 * @param b_max     Cutoff impact parameter [m]
 * @return          Total cross section [m²]
 *
 * Complexity: O(1)
 */
double classical_total_cross_section_hs(const collision_params_t *params,
                                        double b_max);

/**
 * @brief Locate rainbow angle where dΘ/db = 0.
 *
 * The rainbow angle corresponds to an extremum of the deflection function.
 * For LJ(12,6) potential: θ_R ≈ 0 at high energy → rainbow at small angles.
 *
 * @param params  Collision parameters
 * @param b_min   Lower bound for b search [m]
 * @param b_max   Upper bound for b search [m]
 * @param n_grid  Number of grid points for brute-force search
 * @param b_rainbow [out] Impact parameter at rainbow
 * @param theta_rainbow [out] Rainbow angle [rad]
 * @return        0 on success, -1 if no extremum found
 *
 * Complexity: O(n_grid) golden-section search + O(n_grid) scan
 */
int classical_rainbow_angle(const collision_params_t *params,
                            double b_min, double b_max, int n_grid,
                            double *b_rainbow, double *theta_rainbow);

/**
 * @brief Locate glory angle where Θ(b) crosses zero.
 *
 * Glory scattering occurs when different impact parameters produce
 * the same small forward scattering angle, leading to interference.
 *
 * @param params  Collision parameters
 * @param b_min   Lower bound [m]
 * @param b_max   Upper bound [m]
 * @param n_grid  Number of grid points for search
 * @param b_glory [out] Impact parameter at glory
 * @return        0 on success, -1 if no crossing found
 *
 * Complexity: O(n_grid)
 */
int classical_glory_impact_parameter(const collision_params_t *params,
                                     double b_min, double b_max, int n_grid,
                                     double *b_glory);

/**
 * @brief Lennard-Jones (12,6) deflection function via Gauss-Mehler quadrature.
 *
 * V(r) = 4ε [(σ/r)¹² - (σ/r)⁶]
 *
 * Smith (1964) showed the LJ deflection can be computed efficiently
 * using Gauss-Mehler quadrature after a clever change of variables.
 * This implementation uses simplified direct quadrature with
 * mapping to handle the singular endpoint.
 *
 * @param result  [out] Classical deflection result
 * @param epsilon Well depth ε [J]
 * @param sigma   Length parameter σ [m]
 * @param params  Collision parameters (E, b set; V auto-set)
 * @return        0 on success
 *
 * Reference: F. T. Smith, J. Chem. Phys. 42, 2419 (1965).
 * Complexity: O(N_quad)
 */
int classical_lennard_jones_deflection(classical_deflection_t *result,
                                       double epsilon, double sigma,
                                       const collision_params_t *params);

/**
 * @brief Time delay in classical scattering.
 *
 * The classical collision time delay (relative to free-particle transit)
 * is given by:
 *
 *   Δt = ∫_{r_min}^{R} (1/v_r(r) - 1/v_free) dr
 *
 * where v_r(r) is the radial speed including the potential.
 *
 * @param r_cutoff  Cutoff distance R for the integral [m]
 * @param params    Collision parameters
 * @return          Time delay [s]; negative = faster than free (attractive)
 *
 * Complexity: O(N_quad)
 */
double classical_time_delay(double r_cutoff, const collision_params_t *params);

/* L6: Classical orbiting critical impact parameter */
double classical_orbiting_critical_b(double E, double C_n, double n);

/* L6: Small-angle (impulse) approximation deflection */
double classical_small_angle_deflection(double b, double E,
                                        double C_n, double n);

/* L7: Screened Coulomb (Debye potential) deflection */
double classical_debye_deflection(double b, double E,
                                  double A_coulomb, double lambda_D);

#endif /* CLASSICAL_SCATTERING_H */
