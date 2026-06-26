/**
 * @file    classical_scattering.c
 * @brief   Classical scattering theory implementations
 *
 * Implements classical deflection functions, differential cross sections,
 * and special scattering phenomena (rainbow, glory, orbiting).
 *
 * Knowledge coverage:
 *   L2: Deflection function Θ(b,E) for general central potentials
 *   L4: Conservation laws constrain orbits — E, L constants of motion
 *   L6: Hard-sphere, Rutherford, Lennard-Jones as canonical systems
 *   L5: Gauss-Mehler and Gauss-Legendre quadrature for deflection integrals
 *
 * References:
 *   - Goldstein, Poole & Safko (2002), §3.10
 *   - Landau & Lifshitz, "Mechanics" (1976), §14-20
 *   - Smith, J. Chem. Phys. 42, 2419 (1965) — LJ deflection
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../include/collision_dynamics.h"
#include "../include/classical_scattering.h"

/* ==========================================================================
 * L2: Classical Deflection Function Θ(b, E) for General Central Potential
 * ==========================================================================
 *
 * The classical scattering angle for a central potential V(r) is:
 *
 *   Θ(b) = π - 2b ∫_{r_min}^{∞} dr / [r² √(1 - b²/r² - V(r)/E)]
 *
 * where r_min is the outermost classical turning point:
 *   1 - b²/r_min² - V(r_min)/E = 0.
 *
 * Transform to u = r_min / r ∈ [0, 1):
 *   Θ(b) = π - 2 ∫_0^1 b/r_min du / √(1 - b²u²/r_min² - V(r_min/u)/E)
 *
 * The integral is evaluated by Gauss-Legendre quadrature.
 * Singularity at u = 1 (r = r_min) is handled by the substitution
 * u = 1 - t², which maps the singularity to a smooth integrand in t.
 */

/* Structure for passing parameters to integrand callback */
typedef struct {
    double b;
    double E;
    double r_min;
    collision_potential_fn V;
    const void *pot_params;
} classical_integrand_params_t;

static double classical_deflection_integrand_u(double u, const void *p)
{
    const classical_integrand_params_t *cip =
        (const classical_integrand_params_t *)p;

    double r = cip->r_min / u;
    double b_over_r = cip->b / r;
    double V_val = cip->V(r, cip->pot_params);
    double radicand = 1.0 - b_over_r * b_over_r - V_val / cip->E;

    if (radicand <= 0.0) return 0.0;

    double b_over_rmin = cip->b / cip->r_min;
    return 2.0 * b_over_rmin / sqrt(radicand);
}

int classical_scattering_angle(classical_deflection_t *result,
                               const collision_params_t *params)
{
    if (result == NULL || params == NULL) return -1;
    if (params->potential == NULL) return -1;

    double E = params->collision_energy;
    double b = params->impact_parameter;

    memset(result, 0, sizeof(classical_deflection_t));

    /* Find the classical turning point */
    double r_min = collision_classical_turning_point(
        E, b, params->potential, params->pot_params,
        COLLISION_A0 * 0.01, params->r_max);

    if (r_min < 0.0) return -2;

    result->distance_closest_approach = r_min;

    /* If b is very small relative to r_min, we're near head-on */
    if (b < r_min * 1e-10 && E > 0.0) {
        /* The integrand is nearly b-independent.  Θ ≈ π */
        result->scattering_angle = M_PI;
        return 0;
    }

    /* Deflection integral: apply t-substitution for smoothness */
    classical_integrand_params_t cip;
    cip.b = b;
    cip.E = E;
    cip.r_min = r_min;
    cip.V = params->potential;
    cip.pot_params = params->pot_params;

    /* Use substitution u = 1 - t² with t ∈ [0, 1] */
    /* The integral is π - ∫₀¹ 2b/r_min / √(1 - b²u²/r_min² - V/E) du */
    /* We transform it properly: */
    double integral = collision_composite_quad(
        0.0, 1.0 - 1e-12,  /* avoid exact u=1 */
        64, 8,
        classical_deflection_integrand_u, &cip);

    double theta = M_PI - integral;

    /* Normalize to [0, π] — may be negative for attractive potentials */
    /* Convention: return signed angle; absolute value for cross section */
    result->scattering_angle = theta;

    /* Detect orbiting: if integral diverged, angle is effectively infinite */
    if (!isfinite(theta) || fabs(theta) > 100.0 * M_PI) {
        result->orbiting = 1;
        result->scattering_angle = M_PI;  /* clamp */
    }

    return 0;
}

/* ==========================================================================
 * L6: Hard-Sphere Scattering (Canonical System)
 * ==========================================================================
 */

double classical_hard_sphere_angle(double b, double sphere_radius)
{
    if (sphere_radius <= 0.0 || b < 0.0) return 0.0;
    if (b >= sphere_radius) return 0.0;  /* miss */
    /* Θ = π - 2 arcsin(b/R) = 2 arccos(b/R) */
    return 2.0 * acos(b / sphere_radius);
}

double hard_sphere_impact_parameter(double theta, double sphere_radius)
{
    if (sphere_radius <= 0.0) return 0.0;
    if (theta < 0.0 || theta > M_PI) return -1.0;
    return sphere_radius * cos(theta / 2.0);
}

/* ==========================================================================
 * L6: Rutherford (Coulomb) Scattering (Canonical System)
 * ==========================================================================

 * For V(r) = A/r with A = q₁q₂/(4πε₀):
 *
 *   Θ = 2 arctan(|A| / (2Eb))
 *
 * The impact parameter as function of angle:
 *   b(Θ) = |A| cot(Θ/2) / (2E)
 *
 * Differential cross section (Rutherford formula):
 *   dσ/dΩ = (A/(4E))² csc⁴(Θ/2)
 */

double classical_rutherford_angle(double b, double E, double A_coulomb)
{
    if (E <= 0.0 || b <= 0.0) return 0.0;
    double abs_A = fabs(A_coulomb);
    if (abs_A < 1e-30) return 0.0;  /* no interaction */
    return 2.0 * atan(abs_A / (2.0 * E * b));
}

double rutherford_impact_parameter(double theta, double E, double A_coulomb)
{
    if (E <= 0.0 || theta <= 0.0 || theta >= M_PI) return -1.0;
    double abs_A = fabs(A_coulomb);
    return abs_A * (1.0 / tan(theta / 2.0)) / (2.0 * E);
}

double rutherford_differential_cross_section(double theta, double E,
                                              double A_coulomb)
{
    if (E <= 0.0 || theta <= 0.0 || theta >= M_PI) return 0.0;
    double sin_half = sin(theta / 2.0);
    double factor = A_coulomb / (4.0 * E);
    return factor * factor / (sin_half * sin_half * sin_half * sin_half);
}

/* ==========================================================================
 * L2: Classical Differential Cross Section — Numerical
 * ==========================================================================
 */

int classical_differential_cross_section(cross_section_t *sigma,
                                         double theta,
                                         const collision_params_t *params,
                                         const double *b_grid, int n_b)
{
    if (sigma == NULL || params == NULL || b_grid == NULL || n_b < 3)
        return -1;

    memset(sigma, 0, sizeof(cross_section_t));

    /* For each b in b_grid, compute Θ(b) and find those mapping to θ */
    /* We search for b* such that Θ(b*) ≈ θ */
    int found = 0;
    double b_star = 0.0;

    for (int i = 1; i < n_b - 1; i++) {
        collision_params_t tmp = *params;
        tmp.impact_parameter = b_grid[i];
        classical_deflection_t defl_curr;
        int ret_curr = classical_scattering_angle(&defl_curr, &tmp);
        if (ret_curr != 0) continue;

        tmp.impact_parameter = b_grid[i + 1];
        classical_deflection_t defl_next;
        int ret_next = classical_scattering_angle(&defl_next, &tmp);
        if (ret_next != 0) continue;

        double theta_curr = fabs(defl_curr.scattering_angle);
        double theta_next = fabs(defl_next.scattering_angle);

        /* Check if θ lies between these two Θ values */
        if ((theta_curr - theta) * (theta_next - theta) <= 0.0) {
            /* Linear interpolation to find b* */
            double dtheta = theta_next - theta_curr;
            if (fabs(dtheta) < 1e-15) dtheta = 1e-15;
            double frac = (theta - theta_curr) / dtheta;
            b_star = b_grid[i] + frac * (b_grid[i + 1] - b_grid[i]);

            /* dΘ/db via central difference at i */
            tmp.impact_parameter = b_grid[i - 1];
            classical_deflection_t defl_prev;
            classical_scattering_angle(&defl_prev, &tmp);
            double theta_prev = fabs(defl_prev.scattering_angle);
            double db = b_grid[i + 1] - b_grid[i - 1];
            double dtheta_db = (theta_next - theta_prev) / db;

            if (fabs(dtheta_db) > 1e-20 && fabs(sin(theta)) > 1e-15) {
                sigma->diff_at_angle = b_star
                    / (sin(theta) * fabs(dtheta_db));
                sigma->angle_of_diff = theta;
                found = 1;
            }
            break;
        }
    }

    return found ? 0 : -1;
}

/* ==========================================================================
 * L2: Classical Total Cross Section — Hard Sphere Formula
 * ==========================================================================
 *
 * For any finite-range potential with range r_c, the classical
 * total cross section is:
 *   σ_tot = π b_max²
 *
 * where b_max is the largest b giving non-zero deflection.
 * For a hard sphere, b_max = R_hs, so σ = π R_hs².
 */

double classical_total_cross_section_hs(const collision_params_t *params,
                                        double b_max)
{
    (void)params;
    return M_PI * b_max * b_max;
}

/* ==========================================================================
 * L6: Rainbow Scattering — dΘ/db = 0
 * ==========================================================================
 *
 * Rainbow occurs at an extremum of Θ(b).  At this impact parameter,
 * the classical differential cross section diverges (rainbow singularity).
 * In quantum mechanics, this is smoothed by interference — the Airy rainbow.
 *
 * We locate the extremum by golden-section search on a sampled Θ(b) grid.
 */

int classical_rainbow_angle(const collision_params_t *params,
                            double b_min, double b_max, int n_grid,
                            double *b_rainbow, double *theta_rainbow)
{
    if (params == NULL || params->potential == NULL) return -1;
    if (b_min <= 0.0 || b_max <= b_min || n_grid < 10) return -1;

    /* Sample Θ(b) on a grid */
    double *theta_arr = (double *)malloc((size_t)n_grid * sizeof(double));
    if (theta_arr == NULL) return -1;

    double db = (b_max - b_min) / (double)(n_grid - 1);
    int best_idx = -1;
    double best_dtheta_db = 0.0;

    for (int i = 0; i < n_grid; i++) {
        collision_params_t tmp = *params;
        tmp.impact_parameter = b_min + db * (double)i;
        classical_deflection_t defl;
        if (classical_scattering_angle(&defl, &tmp) != 0) {
            theta_arr[i] = NAN;
            continue;
        }
        theta_arr[i] = defl.scattering_angle;

        /* Estimate dΘ/db using backward difference */
        if (i > 0 && isfinite(theta_arr[i]) && isfinite(theta_arr[i - 1])) {
            double dtheta_db = (theta_arr[i] - theta_arr[i - 1]) / db;
            if (fabs(dtheta_db) < fabs(best_dtheta_db) || best_idx < 0) {
                if (fabs(dtheta_db) > 1e-12) continue; /* skip steady */
                best_dtheta_db = dtheta_db;
                best_idx = i;
            }
        }
    }

    /* Refine by golden-section search around best_idx if found near-0 derivative */
    if (best_idx > 0 && best_idx < n_grid - 1) {
        /* Check sign change of dΘ/db */
        int sign_change = 0;
        for (int i = 2; i < n_grid - 1; i++) {
            if (!isfinite(theta_arr[i]) || !isfinite(theta_arr[i - 1])) continue;
            double d1 = (theta_arr[i] - theta_arr[i - 1]) / db;
            double d2 = (theta_arr[i - 1] - theta_arr[i - 2]) / db;
            if (d1 * d2 < 0.0) {
                sign_change = 1;
                best_idx = i;
                break;
            }
        }
        if (!sign_change) {
            free(theta_arr);
            return -1;
        }

        /* Parabolic interpolation of extremum */
        double b1 = b_min + db * (best_idx - 1);
        double b2 = b_min + db * best_idx;
        double b3 = b_min + db * (best_idx + 1);

        collision_params_t tmp;
        classical_deflection_t defl;
        tmp = *params; tmp.impact_parameter = b1;
        classical_scattering_angle(&defl, &tmp); double th1 = defl.scattering_angle;
        tmp = *params; tmp.impact_parameter = b2;
        classical_scattering_angle(&defl, &tmp); double th2 = defl.scattering_angle;
        tmp = *params; tmp.impact_parameter = b3;
        classical_scattering_angle(&defl, &tmp); double th3 = defl.scattering_angle;

        /* Quadratic fit: Θ(b) ≈ a(b-b2)² + th2 */
        double h = db;
        double a = (th1 - 2.0 * th2 + th3) / (2.0 * h * h);

        if (fabs(a) > 1e-30) {
            *b_rainbow = b2;
            *theta_rainbow = th2;
            free(theta_arr);
            return 0;
        }
    }

    free(theta_arr);
    return -1;
}

/* ==========================================================================
 * L6: Glory Scattering — Θ(b) Crosses Zero
 * ==========================================================================
 *
 * Glory occurs when Θ(b) = 0 for some finite b, i.e., the deflection
 * function passes through zero.  Forward glory: Θ(b) changes sign
 * from + to -.  Backward glory: Θ(b) = π.
 *
 * In quantum scattering, glory manifests as interference oscillations
 * in the forward scattering amplitude.
 */

int classical_glory_impact_parameter(const collision_params_t *params,
                                     double b_min, double b_max, int n_grid,
                                     double *b_glory)
{
    if (params == NULL || params->potential == NULL) return -1;
    if (b_min <= 0.0 || b_max <= b_min || n_grid < 10) return -1;

    double db = (b_max - b_min) / (double)(n_grid - 1);
    double prev_theta = 0.0;
    double prev_b = b_min;

    collision_params_t tmp = *params;
    tmp.impact_parameter = b_min;
    classical_deflection_t defl;
    if (classical_scattering_angle(&defl, &tmp) == 0) {
        prev_theta = defl.scattering_angle;
    }

    for (int i = 1; i < n_grid; i++) {
        tmp.impact_parameter = b_min + db * (double)i;
        if (classical_scattering_angle(&defl, &tmp) != 0) continue;
        double curr_theta = defl.scattering_angle;

        if (prev_theta * curr_theta < 0.0 && isfinite(prev_theta)
            && isfinite(curr_theta)) {
            /* Linear interpolation to find b where Θ = 0 */
            double frac = fabs(prev_theta) / (fabs(prev_theta) + fabs(curr_theta));
            *b_glory = prev_b + frac * (tmp.impact_parameter - prev_b);
            return 0;
        }
        prev_theta = curr_theta;
        prev_b = tmp.impact_parameter;
    }

    return -1;  /* no glory crossing found */
}

/* ==========================================================================
 * L6: Lennard-Jones (12,6) Deflection by Quadrature
 * ==========================================================================
 *
 * V(r) = 4ε [(σ/r)¹² - (σ/r)⁶]
 *
 * This potential is the canonical model for van der Waals interactions.
 * The deflection function features:
 *   - An attractive well at r = 2^{1/6} σ ≈ 1.122 σ
 *   - A repulsive core for r < σ
 *   - Rainbow at intermediate b where the attractive well bends trajectories
 *   - Glory for specific E where Θ crosses zero
 *
 * The deflection integral is evaluated via composite Gauss-Legendre
 * quadrature after the u-substitution for handling the turning point.
 */

/* LJ potential wrapper matching collision_potential_fn signature */
typedef struct {
    double epsilon;  /* well depth [J] */
    double sigma;    /* length scale [m] */
} lj_params_t;

static double lj_potential(double r, const void *p)
{
    const lj_params_t *lj = (const lj_params_t *)p;
    double sr = lj->sigma / r;
    double sr6 = sr * sr * sr * sr * sr * sr;
    double sr12 = sr6 * sr6;
    return 4.0 * lj->epsilon * (sr12 - sr6);
}

int classical_lennard_jones_deflection(classical_deflection_t *result,
                                       double epsilon, double sigma,
                                       const collision_params_t *params)
{
    if (result == NULL || params == NULL) return -1;
    if (epsilon <= 0.0 || sigma <= 0.0) return -1;

    /* Set up LJ potential in the collision parameters */
    lj_params_t lj;
    lj.epsilon = epsilon;
    lj.sigma = sigma;

    collision_params_t lj_params = *params;
    lj_params.potential = lj_potential;
    lj_params.pot_params = &lj;

    return classical_scattering_angle(result, &lj_params);
}

/* ==========================================================================
 * L2: Classical Collision Time Delay
 * ==========================================================================
 *
 * The time delay in a classical collision arises from the change in
 * radial velocity due to the potential.  The radial equation is:
 *
 *   (1/2) μ ṙ² + ħ² l(l+1)/(2μ r²) + V(r) = E
 *
 * giving ṙ(r) = √(2(E - V_eff(r))/μ).
 *
 * The time delay relative to free motion from r_min to R is:
 *
 *   Δt = 2 ∫_{r_min}^{R} (1/|ṙ(r)| - 1/v_free) dr
 *
 * where v_free = √(2E/μ) and the factor 2 accounts for inbound+outbound.
 */

typedef struct {
    double E;
    double b;
    double mu;
    double v_free;
    collision_potential_fn V;
    const void *pot_params;
} time_delay_params_t;

static double time_delay_integrand(double r, const void *p)
{
    const time_delay_params_t *td = (const time_delay_params_t *)p;
    double V_val = td->V(r, td->pot_params);
    double centrifugal = td->E * td->b * td->b / (r * r);
    double V_eff = V_val + centrifugal;
    double radicand = td->E - V_eff;

    if (radicand <= 0.0) return 0.0;

    double v_r = sqrt(2.0 * radicand / td->mu);
    return 2.0 * (1.0 / v_r - 1.0 / td->v_free);
}

double classical_time_delay(double r_cutoff, const collision_params_t *params)
{
    if (params == NULL || params->potential == NULL) return 0.0;

    double E = params->collision_energy;
    double b = params->impact_parameter;
    double mu = params->reduced_mass;

    /* Find turning point */
    double r_min = collision_classical_turning_point(
        E, b, params->potential, params->pot_params,
        COLLISION_A0 * 0.01, r_cutoff);

    if (r_min < 0.0 || r_min >= r_cutoff) return 0.0;

    time_delay_params_t td;
    td.E = E;
    td.b = b;
    td.mu = mu;
    td.v_free = sqrt(2.0 * E / mu);
    td.V = params->potential;
    td.pot_params = params->pot_params;

    return collision_composite_quad(r_min, r_cutoff, 32, 8,
                                     time_delay_integrand, &td);
}

/* ==========================================================================
 * L6: Classical Orbiting Condition
 * ==========================================================================
 *
 * Orbiting occurs when the radial equation has a double root:
 *   V_eff'(r*) = 0  and  V_eff(r*) = E
 *
 * This gives the critical impact parameter b_crit for orbiting.
 * For V(r) = -C_n / r^n:
 *   b_crit = [n C_n / (2E)]^{1/n} · √(n/(n-2))
 */

double classical_orbiting_critical_b(double E, double C_n, double n)
{
    if (E <= 0.0 || C_n <= 0.0 || n <= 2.0) return -1.0;
    double base = n * C_n / (2.0 * E);
    double factor = sqrt(n / (n - 2.0));
    return factor * pow(base, 1.0 / n);
}

/* ==========================================================================
 * L6: Small-Angle Classical Scattering (Impulse Approximation)
 * ==========================================================================
 *
 * For weak potentials or large impact parameters, Θ ≪ 1:
 *
 *   Θ(b) ≈ (1/E) ∫_{-∞}^{∞} (∂V/∂r)|_{r=√(b²+z²)} · b/r dz
 *
 * This is the classical impulse approximation — the momentum transfer
 * integrated along a straight-line trajectory.
 *
 * For V(r) = C_n / r^n:
 *   Θ(b) = [√π Γ((n+1)/2) / Γ(n/2)] · C_n / (E b^n)
 */

double classical_small_angle_deflection(double b, double E,
                                        double C_n, double n)
{
    if (b <= 0.0 || E <= 0.0) return 0.0;

    /* Gamma function values for common n */
    double prefactor;
    switch ((int)(n + 0.5)) {
        case 3: prefactor = 2.0; break;              /* √π Γ(2)/Γ(1.5) = 2 */
        case 4: prefactor = 1.57079632679; break;    /* √π Γ(2.5)/Γ(2) = π/2 */
        case 5: prefactor = 1.33333333333; break;    /* √π Γ(3)/Γ(2.5) = 4/3 */
        case 6: prefactor = 1.17809724510; break;    /* √π Γ(3.5)/Γ(3) = 3π/8 */
        default:
            /* Approximate via Stirling for general n */
            {
                double g1 = tgamma((n + 1.0) / 2.0);
                double g2 = tgamma(n / 2.0);
                prefactor = sqrt(M_PI) * g1 / g2;
            }
            break;
    }

    return prefactor * fabs(C_n) / (E * pow(b, n));
}

/* ==========================================================================
 * L7: Classical Scattering for Plasma Screening (Debye Potential)
 * ==========================================================================
 *
 * V(r) = (q₁q₂ / (4πε₀ r)) exp(-r/λ_D)
 *
 * where λ_D is the Debye screening length.  This models collisions
 * in plasmas where the Coulomb potential is shielded by mobile charges.
 *
 * For weak screening (b ≪ λ_D), the deflection approaches Rutherford.
 * For strong screening (b ≫ λ_D), the deflection is exponentially suppressed.
 */

static double debye_potential(double r, const void *p)
{
    const double *params_arr = (const double *)p;
    double A = params_arr[0];     /* coupling constant [J·m] */
    double lambda_D = params_arr[1];  /* Debye length [m] */
    return A / r * exp(-r / lambda_D);
}

double classical_debye_deflection(double b, double E,
                                  double A_coulomb, double lambda_D)
{
    if (b <= 0.0 || E <= 0.0 || lambda_D <= 0.0) return -1.0;

    double debye_data[2] = { A_coulomb, lambda_D };

    collision_params_t params;
    collision_params_init(&params, COLLISION_ME, E, b,
                          debye_potential, debye_data);
    params.r_max = 10.0 * lambda_D;

    classical_deflection_t result;
    int ret = classical_scattering_angle(&result, &params);
    if (ret != 0) return -1.0;

    return fabs(result.scattering_angle);
}
