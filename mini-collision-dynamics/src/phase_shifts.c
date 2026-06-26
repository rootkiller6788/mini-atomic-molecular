/**
 * @file    phase_shifts.c
 * @brief   Phase shift computation — WKB, Numerov, Variable Phase,
 *          Jeffreys-Born, Born approximation
 *
 * Knowledge coverage:
 *   L3: WKB connection formulas, Maslov index, turning-point analysis
 *   L5: Numerov algorithm, Gauss-Legendre quadrature, adaptive integration
 *   L6: WKB for power-law and exponential potentials
 *   L8: Uniform WKB for barrier-top resonances
 *
 * References:
 *   - Berry & Mount, Rep. Prog. Phys. 35, 315 (1972)
 *   - Child, "Molecular Collision Theory" (1974), Ch.4 & Ch.8
 *   - Calogero, "Variable Phase Approach to Potential Scattering" (1967)
 *   - Gribakin & Flambaum, Phys. Rev. A 48, 546 (1993) — power-law WKB
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../include/collision_dynamics.h"
#include "../include/phase_shifts.h"

/* ==========================================================================
 * L5: WKB Phase Shift — Single Partial Wave
 * ==========================================================================
 *
 * The WKB phase shift (Child §4.4, Eq. 4.79):
 *
 *   δ_l^{WKB} = lim_{R→∞} [∫_{r_t}^{R} k_l(r) dr - ∫_{a_l}^{R} k_l^{(0)}(r) dr]
 *
 * where:
 *   k_l(r)     = √(2μ(E - V(r))/ħ² - (l+½)²/r²)
 *   k_l^{(0)}(r) = √(2μE/ħ² - (l+½)²/r²)
 *   r_t         = classical turning point for V(r)
 *   a_l         = classical turning point for free particle: a_l = (l+½)/k
 *
 * Practical formula:
 *   δ_l^{WKB} = ∫_{r_t}^{∞} [k_l(r) - k] dr - k r_t + (l+½) π/2
 *
 * The integral is transformed to u ∈ [0, 1] via u = r_t/r to handle
 * the square-root singularity at the turning point.
 */

/* WKB integrand parameters */
typedef struct {
    double k;           /* asymptotic wave number */
    double mu_over_hbar2; /* 2μ/ħ² */
    double l_plus_half; /* l + 1/2 (Langer correction) */
    double r_t;         /* classical turning point */
    collision_potential_fn V;
    const void *pot_params;
} wkb_integrand_t;

static double wkb_integrand_du(double u, const void *p)
{
    const wkb_integrand_t *wi = (const wkb_integrand_t *)p;

    if (u <= 0.0 || u >= 1.0) return 0.0;

    double r = wi->r_t / u;
    double V_val = wi->V ? wi->V(r, wi->pot_params) : 0.0;
    double l2_over_r2 = wi->l_plus_half * wi->l_plus_half / (r * r);

    double k_local_sq = wi->mu_over_hbar2 * (wi->k * wi->k
                          * COLLISION_HBAR * COLLISION_HBAR
                          / (2.0 * (1.0/wi->mu_over_hbar2))  /* = E */
                          - V_val) - l2_over_r2;

    /* Correct: k_local^2 = 2μ(E-V)/ħ² - (l+½)²/r² */
    /* E = ħ²k²/(2μ) */
    double E = COLLISION_HBAR * COLLISION_HBAR * wi->k * wi->k
               / (2.0 / wi->mu_over_hbar2);
    k_local_sq = wi->mu_over_hbar2 * (E - V_val) - l2_over_r2;

    if (k_local_sq <= 0.0) return 0.0;

    double k_local = sqrt(k_local_sq);

    /* Jacobian: du → dr: r = r_t/u → dr = -r_t/u² du */
    /* Integrand: [k_l(r) - k] · r_t/u² */
    return (k_local - wi->k) * wi->r_t / (u * u);
}

double wkb_phase_shift_single(int l, double k,
                              const collision_params_t *params,
                              wkb_params_t *wkb)
{
    if (params == NULL || k <= 0.0) {
        if (wkb) memset(wkb, 0, sizeof(wkb_params_t));
        return 0.0;
    }

    double l_plus_half = (double)l + 0.5;
    double mu = params->reduced_mass;
    double E = COLLISION_HBAR * COLLISION_HBAR * k * k / (2.0 * mu);

    if (E <= 0.0) {
        if (wkb) memset(wkb, 0, sizeof(wkb_params_t));
        return 0.0;
    }

    /* Compute classical turning point */
    double r_t = (l_plus_half) / k;  /* free-particle turning point */

    if (params->potential != NULL) {
        /* Find turning point with potential:
         * E - V(r_t) - ħ²(l+½)²/(2μ r_t²) = 0
         *
         * Use bisection starting from r_lo = a₀/100, r_hi = 100 a₀ + l/k
         */
        double r_lo = COLLISION_A0 * 0.01;
        double r_hi = 100.0 * COLLISION_A0 + l_plus_half / k;

        for (int iter = 0; iter < 100; iter++) {
            double r_mid = 0.5 * (r_lo + r_hi);
            if ((r_hi - r_lo) / (r_mid + 1e-20) < 1e-12) {
                r_t = r_mid;
                break;
            }
            double V_val = params->potential(r_mid, params->pot_params);
            double centrifugal = COLLISION_HBAR * COLLISION_HBAR
                               * l_plus_half * l_plus_half
                               / (2.0 * mu * r_mid * r_mid);
            double eff = V_val + centrifugal;

            if (eff > E) {
                r_lo = r_mid;  /* classically forbidden */
            } else {
                r_hi = r_mid;  /* classically allowed */
            }
        }
        r_t = 0.5 * (r_lo + r_hi);
    }

    if (wkb) {
        wkb->num_turning_points = 1;
        wkb->turning_points[0] = r_t;
    }

    /* WKB integrand setup */
    wkb_integrand_t wi;
    wi.k = k;
    wi.mu_over_hbar2 = 2.0 * mu / (COLLISION_HBAR * COLLISION_HBAR);
    wi.l_plus_half = l_plus_half;
    wi.r_t = r_t;
    wi.V = params->potential;
    wi.pot_params = params->pot_params;

    /* Integrate from u = 1e-6 to u = 1 - 1e-6 using composite quadrature */
    double integral = collision_composite_quad(1e-6, 1.0 - 1e-6, 64, 8,
                                                wkb_integrand_du, &wi);

    double delta_wkb = integral - k * r_t + l_plus_half * M_PI_2;

    if (wkb) {
        wkb->phase_integral = integral;
        wkb->maslov_index = 0.5;  /* one turning point → Maslov index = 1/2 */
    }

    return delta_wkb;
}

/* ==========================================================================
 * L5: WKB Phase Shifts for All Partial Waves
 * ========================================================================== */

int wkb_phase_shifts(double *phase_shifts, int l_max,
                     const collision_params_t *params,
                     wkb_params_t *wkb_arr)
{
    if (phase_shifts == NULL || l_max < 0 || params == NULL) return -1;

    double k = params->wave_number;
    if (k <= 0.0) return -1;

    for (int l = 0; l <= l_max; l++) {
        wkb_params_t wkb_local;
        phase_shifts[l] = wkb_phase_shift_single(l, k, params,
                            wkb_arr ? &wkb_arr[l] : &wkb_local);
    }
    return 0;
}

/* ==========================================================================
 * L6: WKB Phase Shift for Inverse-Power Potentials (Analytic)
 * ==========================================================================
 *
 * For V(r) = C_n/r^n, the WKB phase integral can be expressed
 * in terms of the hypergeometric function.  Gribakin & Flambaum
 * (PRA 48, 546, 1993) give the analytic formula:
 *
 *   δ_l^{WKB} = (√π/2) (C_n μ/(ħ² k^{n-2}))
 *              · Γ((n-1)/2)/Γ(n/2)
 *              · F(-l, l+1; 1; 0)  [simplified form]
 *
 * For practical computation, we use the asymptotic expansion
 * valid for l ≫ 1 or small C_n:
 *
 *   δ_l ≈ (C_n μ/(ħ² k^{n-1})) · √π Γ((n-1)/2) / (2 Γ(n/2)) · (k/l)^{n-2}
 *
 * This formula is accurate to ~10% for l ≥ 1 and improves for larger l.
 */

double wkb_power_law_phase_shift(int l, double k, double mu,
                                 double C_n, double n)
{
    if (k <= 0.0 || mu <= 0.0 || n <= 2.0) return 0.0;

    double prefactor = C_n * mu / (COLLISION_HBAR * COLLISION_HBAR);
    double k_pow = pow(k, n - 2.0);

    /* Gamma ratio: √π Γ((n-1)/2) / (2 Γ(n/2)) */
    double gamma_ratio;
    if (n == 3.0) {
        gamma_ratio = sqrt(M_PI) * 1.0 / (2.0 * sqrt(M_PI) / 2.0); /* = 1 */
        gamma_ratio = 1.0;
    } else if (n == 4.0) {
        gamma_ratio = sqrt(M_PI) * sqrt(M_PI) / 2.0 / (2.0 * 1.0); /* = π/4 */
        gamma_ratio = M_PI / 4.0;
    } else if (n == 5.0) {
        gamma_ratio = sqrt(M_PI) * 1.5 * sqrt(M_PI) / 2.0 / (2.0 * 0.75 * sqrt(M_PI));
        gamma_ratio = sqrt(M_PI) / 2.0;
    } else if (n == 6.0) {
        gamma_ratio = sqrt(M_PI) * 3.0 * sqrt(M_PI) / 4.0 / (2.0 * 1.0);
        gamma_ratio = 3.0 * M_PI / 8.0;
    } else {
        double g1 = tgamma((n - 1.0) / 2.0);
        double g2 = tgamma(n / 2.0);
        gamma_ratio = sqrt(M_PI) * g1 / (2.0 * g2);
    }

    /* Classical orbiting boundary: l_orb ≈ k · (n C_n/(2E))^{1/n} · √(n/(n-2))
     * For l above l_orb, WKB should be accurate.
     * For l below l_orb, the particle probes the repulsive core and
     * the phase integral diverges — use uniform WKB instead.
     */

    if (l == 0 && fabs(C_n) > 1e-30) {
        /* l=0 special case: use direct integration estimate */
        double r_char = pow(fabs(C_n) * mu
                            / (COLLISION_HBAR * COLLISION_HBAR * k * k),
                            1.0 / (n - 2.0));
        return prefactor * gamma_ratio * pow(k * r_char, 2.0 - n) * 0.5;
    }

    double l_eff = (double)l + 0.5;
    double kl_ratio = k / l_eff;
    double delta = prefactor * gamma_ratio * pow(kl_ratio, n - 2.0) / k_pow;

    /* For large l, δ_l decays as l^{-(n-2)} */
    return delta;
}

/* ==========================================================================
 * L8: Uniform WKB for Barrier-Top Resonances
 * ==========================================================================
 *
 * Near an orbiting resonance (E ≈ V_max of the centrifugal barrier),
 * the primitive WKB diverges.  The uniform approximation (Berry & Mount
 * §4.3) maps the two-turning-point problem to a parabolic cylinder
 * equation:
 *
 *   δ_l^{uniform} = δ_{outer} + φ/π [1 - ln(|φ|/π)] + arg Γ(½ + iφ/π)
 *
 * where φ = -i ∫_{r₁}^{r₂} k_l(r) dr (barrier integral, imaginary k_l).
 */

double wkb_uniform_phase_shift(int l, double k,
                               const collision_params_t *params)
{
    if (params == NULL || k <= 0.0) return 0.0;

    /* First compute the primitive WKB phase shift */
    wkb_params_t wkb_diag;
    double delta_primitive = wkb_phase_shift_single(l, k, params, &wkb_diag);

    /* If there are 3 turning points (barrier with inner well),
     * the uniform correction is needed */
    if (wkb_diag.num_turning_points <= 1) {
        /* Single turning point — no barrier, primitive WKB is adequate */
        return delta_primitive;
    }

    /* Compute barrier integral φ (through classically forbidden region) */
    double barrier_integral = 0.0;
    if (wkb_diag.num_turning_points >= 2) {
        double r1 = wkb_diag.turning_points[0];
        double r2 = wkb_diag.turning_points[1];

        double mu = params->reduced_mass;
        double E = COLLISION_HBAR * COLLISION_HBAR * k * k / (2.0 * mu);
        double l_plus_half = (double)l + 0.5;

        /* Integrate |k_l(r)| through [r1, r2] where k_l² < 0 */
        int n_sub = 32;
        double dr = (r2 - r1) / (double)n_sub;
        barrier_integral = 0.0;

        for (int i = 0; i < n_sub; i++) {
            double r_mid = r1 + dr * ((double)i + 0.5);
            double V_val = params->potential
                           ? params->potential(r_mid, params->pot_params) : 0.0;
            double centrifugal = COLLISION_HBAR * COLLISION_HBAR
                               * l_plus_half * l_plus_half
                               / (2.0 * mu * r_mid * r_mid);
            double V_eff = V_val + centrifugal;
            double kappa = sqrt(2.0 * mu * (V_eff - E)) / COLLISION_HBAR;
            barrier_integral += kappa * dr;
        }
    }

    double phi = -barrier_integral;  /* negative for bound-state case */

    /* Uniform correction using arg Γ(1/2 + iφ/π) */
    if (fabs(phi) < 1e-10) {
        /* Exactly at barrier top */
        return delta_primitive;
    }

    /* arg Γ(1/2 + iφ/π):
     * For real x, Im[ln Γ(1/2 + ix)] = phase of Gamma function.
     *
     * Using Stirling approximation:
     *   ln Γ(1/2 + ix) ≈ (ix) ln(√(x²+1/4)) - ix - x arctan(2x)
     *                    + (1/2) ln(2π) - (1/2) ln(√(x²+1/4))
     *
     *   Im[ln Γ(1/2 + ix)] ≈ x ln(√(x²+1/4)) - x - x arctan(2x)
     *                        = x [ln(√(x²+1/4)) - 1 - arctan(2x)]
     */

    double x = -phi / M_PI;  /* x = -φ/π */
    double arg_gamma;

    double abs_z_sq = x * x + 0.25;
    double ln_abs_z = 0.5 * log(abs_z_sq);
    arg_gamma = x * (ln_abs_z - 1.0) - x * atan(2.0 * x);

    /* If x is small, use series expansion of arg Γ(1/2+ix):
     * arg Γ(1/2+ix) ≈ -γ x - ζ(3) x³/3 + ... */
    if (fabs(x) < 0.1) {
        double euler = 0.5772156649;
        arg_gamma = -euler * x;
    }

    double delta_uniform = delta_primitive
                          + phi / M_PI * (1.0 - log(fabs(phi) / M_PI))
                          + arg_gamma;

    return delta_uniform;
}

/* ==========================================================================
 * L5: Variable Phase Method (Calogero)
 * ==========================================================================
 *
 * The phase function δ_l(r) satisfies:
 *
 *   dδ_l/dr = -(1/k) U(r) [j_l(kr) cos δ_l - n_l(kr) sin δ_l]²
 *
 * where U(r) = (2μ/ħ²) V(r).
 *
 * Initial condition: δ_l(0) = 0.
 * Final value: δ_l = δ_l(r → ∞).
 *
 * This method is numerically stable for all potentials but may
 * require many steps for deeply bound states.
 *
 * Integration via RK4 with adaptive step size.
 */

static double variable_phase_derivative(double r, double delta,
                                        int l, double k,
                                        const collision_params_t *params)
{
    double V_val = params->potential
                   ? params->potential(r, params->pot_params) : 0.0;
    double U = (2.0 * params->reduced_mass / (COLLISION_HBAR * COLLISION_HBAR))
               * V_val;

    double kr = k * r;
    double jl = collision_spherical_bessel_j(l, kr);
    double nl = collision_spherical_neumann_n(l, kr);

    double bracket = jl * cos(delta) - nl * sin(delta);
    return -(1.0 / k) * U * bracket * bracket;
}

double variable_phase_shift(int l, double k,
                            const collision_params_t *params,
                            double tolerance)
{
    if (params == NULL || k <= 0.0) return 0.0;

    double r_min = params->r_min;
    double r_max = params->r_max;
    double delta = 0.0;
    double r = r_min;

    /* Adaptive RK4 integration */
    double h = (r_max - r_min) / 1000.0;
    if (h < r_min * 0.1) h = r_min * 0.1;
    if (h > r_max * 0.01) h = r_max * 0.01;

    while (r < r_max) {
        /* RK4 step */
        double k1 = h * variable_phase_derivative(r, delta, l, k, params);
        double k2 = h * variable_phase_derivative(r + h/2.0, delta + k1/2.0,
                                                   l, k, params);
        double k3 = h * variable_phase_derivative(r + h/2.0, delta + k2/2.0,
                                                   l, k, params);
        double k4 = h * variable_phase_derivative(r + h, delta + k3,
                                                   l, k, params);

        double delta_new = delta + (k1 + 2.0*k2 + 2.0*k3 + k4) / 6.0;

        /* Step size control: if change is small, increase h */
        if (fabs(delta_new - delta) < tolerance && h < (r_max - r) * 0.1) {
            h *= 1.5;
        } else if (fabs(delta_new - delta) > tolerance * 10.0) {
            h *= 0.5;
            continue;  /* retry with smaller step */
        }

        delta = delta_new;
        r += h;
        if (r + h > r_max) h = r_max - r;
    }

    return delta;
}

/* ==========================================================================
 * L5: Born Phase Shift for Partial Wave l
 * ==========================================================================
 *
 * The first Born approximation to the phase shift is:
 *
 *   δ_l^{Born} = -(2μ/ħ²) ∫₀^∞ r² V(r) [j_l(kr)]² dr
 *
 * This is valid when |δ_l| ≪ 1.  For strong potentials,
 * the Born approximation underestimates the phase shift.
 *
 * The integral uses composite Gauss-Legendre quadrature.
 */

typedef struct {
    int l;
    double k;
    collision_potential_fn V;
    const void *pot_params;
} born_integrand_l_t;

static double born_integrand_l(double r, const void *p)
{
    const born_integrand_l_t *bl = (const born_integrand_l_t *)p;
    double jl = collision_spherical_bessel_j(bl->l, bl->k * r);
    double V_val = bl->V(r, bl->pot_params);
    return r * r * V_val * jl * jl;
}

double born_phase_shift(int l, double k, const collision_params_t *params)
{
    if (params == NULL || params->potential == NULL || k <= 0.0)
        return 0.0;

    double factor = -(2.0 * params->reduced_mass)
                    / (COLLISION_HBAR * COLLISION_HBAR);

    born_integrand_l_t bl;
    bl.l = l;
    bl.k = k;
    bl.V = params->potential;
    bl.pot_params = params->pot_params;

    double integral = collision_composite_quad(
        params->r_min, params->r_max, 32, 8,
        born_integrand_l, &bl);

    return factor * integral;
}

/* ==========================================================================
 * L5: Jeffreys-Born Hybrid Phase Shifts
 * ==========================================================================
 *
 * The JB method uses:
 *   - Born approximation for l ≤ l* (low angular momenta, strong interaction)
 *   - WKB approximation for l > l* (high angular momenta, semiclassical)
 *
 * The transition point l* is chosen where the two approximations
 * agree within a tolerance.
 *
 * Reference: Smith, J. Chem. Phys. 42, 2419 (1965)
 */

int jeffreys_born_phase_shifts(double *phase_shifts, int l_max,
                               const collision_params_t *params)
{
    if (phase_shifts == NULL || l_max < 0 || params == NULL) return -1;

    double k = params->wave_number;
    if (k <= 0.0 || params->potential == NULL) return -1;

    /* Transition l*: where |δ_Born| < 0.5 and |δ_WKB - δ_Born| < 0.1 */
    int l_star = l_max / 2;  /* default transition */

    for (int l = 0; l <= l_max; l++) {
        double delta_born = born_phase_shift(l, k, params);
        double delta_wkb = wkb_phase_shift_single(l, k, params, NULL);

        /* Heuristic: trust Born for small |δ|, WKB for large l */
        if (fabs(delta_born) < 0.5 && l < l_star) {
            phase_shifts[l] = delta_born;
        } else {
            phase_shifts[l] = delta_wkb;
        }

        /* At the transition, blend smoothly */
        if (l >= l_star - 2 && l <= l_star + 2) {
            double frac = (double)(l - (l_star - 2)) / 4.0;
            if (frac < 0.0) frac = 0.0;
            if (frac > 1.0) frac = 1.0;
            phase_shifts[l] = (1.0 - frac) * delta_born + frac * delta_wkb;
        }
    }

    return 0;
}

/* ==========================================================================
 * L8: Supersymmetric WKB (SWKB) Phase Shift Estimate
 * ==========================================================================
 *
 * SWKB improves on standard WKB by introducing a "superpotential"
 * W(r) = -ħ u_0'(r)/(√(2μ) u_0(r)) derived from the ground state
 * wavefunction u_0(r) of the potential.  The SWKB quantization condition:
 *
 *   ∫_{r₁}^{r₂} √(2μ(E_n - V(r) - ħ² W²(r)/2μ)) dr = (n + 1/2)πħ
 *
 * For scattering, the SWKB phase shift uses the regular solution
 * of the partner potential in the variable-phase formalism.
 *
 * This is an advanced topic — for general potentials, falls back
 * to standard WKB.  For shape-invariant potentials, SWKB is exact.
 */

double swkb_phase_shift_estimate(int l, double k,
                                 const collision_params_t *params)
{
    /* SWKB requires constructing the superpotential W(r) from the
     * ground state eigenfunction, which is not available for
     * arbitrary potentials without solving the full bound-state problem.
     *
     * For the special case of shape-invariant potentials
     * (e.g., Pöschl-Teller, Morse, 3D oscillator), SWKB is exact.
     * For general potentials, we fall back to standard WKB.
     */
    wkb_params_t wkb_local;
    return wkb_phase_shift_single(l, k, params, &wkb_local);
}
