/**
 * @file    collision_core.c
 * @brief   Core collision dynamics — parameter management, utilities, constants
 *
 * Implements the fundamental data structure management and physical
 * conversion functions defined in collision_dynamics.h.
 *
 * Knowledge coverage:
 *   L1: collision_params_t initialisation, units conversion
 *   L2: de Broglie wavelength, reduced mass, wave number computation
 *
 * References:
 *   - CODATA 2018 recommended values
 *   - Bransden & Joachain, "Physics of Atoms and Molecules" (2003)
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../include/collision_dynamics.h"

/* --------------------------------------------------------------------------
 * Physical constant sanity checks (CODATA 2018)
 * -------------------------------------------------------------------------- */

/* Re-express Planck constant h = 2π ħ */
#define COLLISION_H  (COLLISION_HBAR * 2.0 * 3.14159265358979323846)

/* ==========================================================================
 * L1: Parameter Initialisation and Validation
 * ========================================================================== */

int collision_params_init(collision_params_t *params,
                          double mu, double E, double b,
                          collision_potential_fn potential,
                          const void *pot_params)
{
    if (params == NULL) return -1;
    if (mu <= 0.0 || E <= 0.0 || b < 0.0) return -1;

    memset(params, 0, sizeof(collision_params_t));

    params->reduced_mass       = mu;
    params->collision_energy   = E;
    params->impact_parameter   = b;
    params->potential          = potential;
    params->pot_params         = pot_params;

    /* Derived quantities from de Broglie relations */
    params->relative_velocity  = sqrt(2.0 * E / mu);
    params->wave_number        = sqrt(2.0 * mu * E) / COLLISION_HBAR;
    params->de_broglie_wavelength = COLLISION_H / (mu * params->relative_velocity);

    /* Sensible defaults */
    params->l_max      = COLLISION_L_MAX_DEFAULT;
    params->r_grid_points = 2000;
    params->r_min      = 0.05 * COLLISION_A0;
    params->r_max      = 100.0 * COLLISION_A0;

    return 0;
}

int collision_set_grid(collision_params_t *params,
                       double r_min, double r_max, int n)
{
    if (params == NULL || n < 3 || r_min >= r_max || r_min <= 0.0)
        return -1;
    params->r_min = r_min;
    params->r_max = r_max;
    params->r_grid_points = n;
    return 0;
}

/* ==========================================================================
 * L1: De Broglie Wavelength — Wave-Particle Duality Foundation
 * ==========================================================================
 *
 * Louis de Broglie (1924) postulated λ = h/p, where p = mv is momentum.
 * Confirmed experimentally by Davisson & Germer (1927) for electrons
 * and later for atoms, neutrons, and molecules.
 *
 * For kinetic energy E = p²/(2m):
 *   λ_dB = h / √(2mE) = 2πħ / √(2mE)
 *
 * Regime markers:
 *   λ_dB ≪ d (inter-particle spacing) → classical
 *   λ_dB ≳ d → quantum (wave nature important)
 */

double collision_de_broglie_wavelength(double mass, double E)
{
    if (mass <= 0.0 || E <= 0.0) return -1.0;
    double p = sqrt(2.0 * mass * E);  /* momentum magnitude */
    return COLLISION_H / p;
}

/* ==========================================================================
 * L1: Reduced Mass — Two-Body Problem Reduction
 * ==========================================================================
 *
 * The two-body problem in the centre-of-mass frame reduces to an
 * equivalent one-body problem with reduced mass μ:
 *
 *   μ = m₁ m₂ / (m₁ + m₂)
 *
 * Properties:
 *   μ ≤ min(m₁, m₂)  — reduced mass never exceeds either individual mass
 *   μ → m₁ as m₂ → ∞  — heavy partner → fixed scattering centre
 *   μ = m/2 when m₁ = m₂ = m — equal mass case
 */

double collision_reduced_mass(double m1, double m2)
{
    if (m1 <= 0.0 || m2 <= 0.0) return -1.0;
    return (m1 * m2) / (m1 + m2);
}

/* ==========================================================================
 * L1: Relative Velocity and Angular Momentum
 * ========================================================================== */

double collision_relative_velocity(double mu, double E)
{
    if (mu <= 0.0 || E <= 0.0) return -1.0;
    return sqrt(2.0 * E / mu);
}

double collision_angular_momentum(double mu, double E, double b)
{
    if (mu <= 0.0 || E <= 0.0 || b < 0.0) return -1.0;
    return b * sqrt(2.0 * mu * E);
}

/* ==========================================================================
 * L1: Unit Conversions (SI ↔ Atomic ↔ eV)
 * ========================================================================== */

double collision_ev_to_joule(double eV)
{
    return eV * COLLISION_EC;
}

double collision_joule_to_ev(double J)
{
    return J / COLLISION_EC;
}

double collision_sigma_to_atomic(double sigma_m2)
{
    return sigma_m2 / (COLLISION_A0 * COLLISION_A0);
}

double collision_sigma_from_atomic(double sigma_au)
{
    return sigma_au * COLLISION_A0 * COLLISION_A0;
}

/* ==========================================================================
 * L2: Thermal de Broglie Wavelength
 * ==========================================================================
 *
 * Λ = h / √(2π m k_B T)
 *
 * The thermal de Broglie wavelength defines the length scale at which
 * quantum statistical effects become important.  When n Λ³ ≳ 1
 * (n = number density), quantum degeneracy sets in.
 *
 * For room-temperature atoms: Λ ~ 0.01–0.1 nm.
 * For ultracold atoms (T ~ 1 μK): Λ ~ 1 μm — macroscopic!
 */

double collision_thermal_de_broglie(double mass, double T)
{
    if (mass <= 0.0 || T <= 0.0) return -1.0;
    return COLLISION_H / sqrt(2.0 * M_PI * mass * COLLISION_KB * T);
}

/* ==========================================================================
 * L2: Wave Number and de Broglie Wavelength Consistency Check
 * ==========================================================================
 *
 * Self-consistency: k = 2π / λ_dB must hold.
 * This function returns the relative error for debugging.
 */

double collision_wave_number_consistency(const collision_params_t *params)
{
    if (params == NULL) return -1.0;
    double lambda_from_k = 2.0 * M_PI / params->wave_number;
    double rel_err = fabs(lambda_from_k - params->de_broglie_wavelength)
                     / params->de_broglie_wavelength;
    return rel_err;
}

/* ==========================================================================
 * L2: Classical Turning Point for Central Potential
 * ==========================================================================
 *
 * The distance of closest approach r_min satisfies:
 *   E - V(r_min) - E b² / r_min² = 0
 *   → E_eff(r_min) = E
 *
 * Solved by bisection.  For a purely repulsive 1/r potential,
 * the analytic solution is:
 *   r_min = (a + √(a² + 4b²)) / 2  where a = A/E
 *
 * (A = q₁q₂/(4πε₀) for Coulomb)
 */

double collision_classical_turning_point(double E, double b,
                                         collision_potential_fn V,
                                         const void *pot_params,
                                         double r_guess_min, double r_guess_max)
{
    if (V == NULL || E <= 0.0 || b < 0.0) return -1.0;

    double r_lo = r_guess_min > 0.0 ? r_guess_min : 1e-15;
    double r_hi = r_guess_max > r_lo ? r_guess_max : b + 100.0 * COLLISION_A0;

    /* Effective potential at r_lo should be > E, at r_hi < E */
    double eff_lo = V(r_lo, pot_params) + E * b * b / (r_lo * r_lo);

    /* If the potential is too shallow, turning point may not exist */
    if (eff_lo <= E) return r_lo;
    (void)r_hi; /* used in bisection loop only */

    /* Bisection for r where V_eff(r) = E */
    for (int iter = 0; iter < 100; iter++) {
        double r_mid = 0.5 * (r_lo + r_hi);
        if ((r_hi - r_lo) / r_mid < 1e-12) return r_mid;

        double eff_mid = V(r_mid, pot_params) + E * b * b / (r_mid * r_mid);
        if (eff_mid > E) {
            r_lo = r_mid;
        } else {
            r_hi = r_mid;
        }
    }
    return 0.5 * (r_lo + r_hi);
}

/* ==========================================================================
 * L2: Coulomb Parameter (Sommerfeld Parameter)
 * ==========================================================================
 *
 * η = Z₁Z₂ e² / (4πε₀ ħ v_rel) = Z₁Z₂ α c / v_rel
 *
 * where α ≈ 1/137 is the fine-structure constant.
 * η ≪ 1 → Born regime (high energy)
 * η ≫ 1 → classical regime (low energy)
 */

double collision_sommerfeld_parameter(double Z1, double Z2,
                                      double mu, double E)
{
    if (mu <= 0.0 || E <= 0.0) return -1.0;
    double v_rel = sqrt(2.0 * E / mu);
    double numerator = Z1 * Z2 * COLLISION_EC * COLLISION_EC
                       / (4.0 * M_PI * COLLISION_EPS0);
    return numerator / (COLLISION_HBAR * v_rel);
}

/* ==========================================================================
 * L2: Centrifugal Barrier Height for Partial Wave l
 * ==========================================================================
 *
 * For a pure centrifugal barrier V_cb(r) = ħ² l(l+1) / (2μ r²),
 * the maximum occurs at r → 0 (divergent).  For a combined
 * potential with an attractive long-range tail (-C₄/r⁴, -C₆/r⁶),
 * the maximum is at finite r.
 *
 * For V(r) = ħ² l(l+1)/(2μ r²) - C_n / r^n:
 *   r_max = [n C_n / (ħ² l(l+1)/μ)]^{1/(n-2)}
 *   V_max = V(r_max)
 *
 * When E > V_max, the collision is "barrier-suppressed".
 * When E < V_max, tunneling (shape resonance) may occur.
 */

double collision_centrifugal_barrier_height(int l, double mu,
                                            double C_n, double n)
{
    if (l < 0 || mu <= 0.0 || C_n < 0.0 || n <= 2.0) return -1.0;

    double hbar2_over_2mu = COLLISION_HBAR * COLLISION_HBAR / (2.0 * mu);
    double numerator = n * C_n;
    double denominator = 2.0 * hbar2_over_2mu * (double)(l * (l + 1));

    double r_max = pow(numerator / denominator, 1.0 / (n - 2.0));

    double centrifugal = hbar2_over_2mu * (double)(l * (l + 1)) / (r_max * r_max);
    double attractive  = C_n / pow(r_max, n);

    return centrifugal - attractive;
}

/* ==========================================================================
 * L2: Generate Logarithmic Radial Grid
 * ==========================================================================
 *
 * r_i = r_min * (r_max / r_min)^{i / (N-1)}   for i = 0, ..., N-1
 *
 * Logarithmic spacing resolves both short-range (chemical bonding)
 * and long-range (van der Waals) regions efficiently.
 */

int collision_log_grid(double *r, int n, double r_min, double r_max)
{
    if (r == NULL || n < 3 || r_min <= 0.0 || r_max <= r_min)
        return -1;

    double ratio = r_max / r_min;
    for (int i = 0; i < n; i++) {
        double t = (double)i / (double)(n - 1);
        r[i] = r_min * pow(ratio, t);
    }
    return 0;
}

/* ==========================================================================
 * L2: Uniform Radial Grid
 * ========================================================================== */

int collision_uniform_grid(double *r, int n, double r_min, double r_max)
{
    if (r == NULL || n < 3 || r_min <= 0.0 || r_max <= r_min)
        return -1;

    double dr = (r_max - r_min) / (double)(n - 1);
    for (int i = 0; i < n; i++) {
        r[i] = r_min + dr * (double)i;
    }
    return 0;
}

/* ==========================================================================
 * L2: Legendre Polynomial P_l(x) via Recurrence
 * ==========================================================================
 *
 * P_0(x) = 1
 * P_1(x) = x
 * (l+1) P_{l+1}(x) = (2l+1) x P_l(x) - l P_{l-1}(x)
 *
 * Stable for all x ∈ [-1, 1] and l up to ~2000 in double precision.
 */

double collision_legendre(int l, double x)
{
    if (l < 0) return 0.0;
    if (l == 0) return 1.0;
    if (l == 1) return x;

    double p_prev = 1.0;   /* P_0 */
    double p_curr = x;     /* P_1 */

    for (int n = 1; n < l; n++) {
        double p_next = ((2.0 * n + 1.0) * x * p_curr - n * p_prev) / (n + 1.0);
        p_prev = p_curr;
        p_curr = p_next;
    }
    return p_curr;
}

/* ==========================================================================
 * L3: Spherical Bessel Function j_l(x) — Regular at Origin
 * ==========================================================================
 *
 * j₀(x) = sin(x)/x
 * j₁(x) = sin(x)/x² - cos(x)/x
 * j_{l+1}(x) = (2l+1)/x · j_l(x) - j_{l-1}(x)   [upward recurrence]
 *
 * The upward recurrence is stable for l ≲ x.  For l ≫ x,
 * use the series expansion:
 *   j_l(x) ≈ x^l / (2l+1)!!   for x ≪ l
 */

double collision_spherical_bessel_j(int l, double x)
{
    if (l < 0) return 0.0;

    /* Handle x = 0 exactly: j_0(0) = 1, j_{l>0}(0) = 0 */
    if (fabs(x) < 1e-15) {
        return (l == 0) ? 1.0 : 0.0;
    }

    /* For x ≪ l, use small-argument expansion to avoid underflow */
    if (x < 0.01 * (double)(l + 1) && l > 5) {
        double result = 1.0;
        for (int k = 1; k <= l; k++) {
            result *= x / (double)(2 * k + 1);
        }
        return result;
    }

    /* Upward recurrence from j_0, j_1 */
    double j_prev = sin(x) / x;             /* j_0 */
    if (l == 0) return j_prev;

    double j_curr = (sin(x) / (x * x)) - (cos(x) / x);  /* j_1 */
    if (l == 1) return j_curr;

    for (int n = 1; n < l; n++) {
        double j_next = (2.0 * n + 1.0) / x * j_curr - j_prev;
        j_prev = j_curr;
        j_curr = j_next;

        /* Detect overflow and clamp */
        if (fabs(j_curr) > 1e308) return (j_curr > 0) ? INFINITY : -INFINITY;
    }
    return j_curr;
}

/* ==========================================================================
 * L3: Spherical Neumann Function n_l(x) — Irregular at Origin
 * ==========================================================================
 *
 * n₀(x) = -cos(x)/x
 * n₁(x) = -cos(x)/x² - sin(x)/x
 * n_{l+1}(x) = (2l+1)/x · n_l(x) - n_{l-1}(x)   [upward recurrence]
 *
 * UPWARD recurrence is STABLE for spherical Bessel functions (unlike
 * cylindrical), so we can use it directly.
 */

double collision_spherical_neumann_n(int l, double x)
{
    if (l < 0 || fabs(x) < 1e-15) return -INFINITY;

    double n_prev = -cos(x) / x;               /* n_0 */
    if (l == 0) return n_prev;

    double n_curr = -cos(x) / (x * x) - sin(x) / x;  /* n_1 */
    if (l == 1) return n_curr;

    for (int n = 1; n < l; n++) {
        double n_next = (2.0 * n + 1.0) / x * n_curr - n_prev;
        n_prev = n_curr;
        n_curr = n_next;
    }
    return n_curr;
}

/* ==========================================================================
 * L3: Spherical Bessel Derivative j_l'(x)
 * ==========================================================================
 *
 * j_l'(x) = j_{l-1}(x) - (l+1)/x · j_l(x)    [forward]
 *         = l/x · j_l(x) - j_{l+1}(x)          [backward]
 */

double collision_spherical_bessel_j_derivative(int l, double x)
{
    if (l < 0) return 0.0;
    double jl = collision_spherical_bessel_j(l, x);
    if (l == 0) {
        return -collision_spherical_bessel_j(1, x);
    }
    if (fabs(x) < 1e-15) {
        return (l == 1) ? (1.0 / 3.0) : 0.0;
    }
    double jl_minus_1 = collision_spherical_bessel_j(l - 1, x);
    return jl_minus_1 - (double)(l + 1) / x * jl;
}

/* ==========================================================================
 * L3: Spherical Neumann Derivative n_l'(x)
 * ========================================================================== */

double collision_spherical_neumann_n_derivative(int l, double x)
{
    if (l < 0 || fabs(x) < 1e-15) return INFINITY;
    double nl = collision_spherical_neumann_n(l, x);
    double nl_minus_1 = collision_spherical_neumann_n(l - 1, x);
    return nl_minus_1 - (double)(l + 1) / x * nl;
}

/* ==========================================================================
 * L3: Riccati-Bessel Functions
 * ==========================================================================
 *
 * ψ_l(x) = x j_l(x)   (regular)
 * χ_l(x) = -x n_l(x)  (irregular, sign convention for scattering)
 *
 * These satisfy the simpler differential equation:
 *   ψ_l''(x) = [l(l+1)/x² - 1] ψ_l(x)
 */

double collision_riccati_bessel_psi(int l, double x)
{
    if (l < 0) return 0.0;
    return x * collision_spherical_bessel_j(l, x);
}

double collision_riccati_bessel_chi(int l, double x)
{
    if (l < 0 || fabs(x) < 1e-15) return INFINITY;
    return -x * collision_spherical_neumann_n(l, x);
}

/* ==========================================================================
 * L3: Gamma Function (log) for Complex Arguments — Stirling
 * ==========================================================================
 *
 * Used in uniform WKB and Coulomb scattering.
 *
 * Stirling approximation:
 *   ln Γ(z) ≈ (z - ½) ln z - z + ½ ln(2π) + 1/(12z)
 *
 * Adequate for |z| > 5 with relative error < 10⁻⁴.
 */

double complex collision_lgamma_complex(double complex z)
{
    double r = cabs(z);

    if (r < 5.0) {
        /* Recurrence: Γ(z) = Γ(z+1)/z for small |z| */
        double complex acc = 1.0 + 0.0 * I;
        double complex zz = z;
        int steps = 0;
        while (cabs(zz) < 5.0 && steps < 100) {
            acc = acc * zz;
            zz += 1.0;
            steps++;
        }
        double complex lg_shifted = collision_lgamma_complex(zz);
        return lg_shifted - clog(acc);
    }

    /* Stirling */
    double complex result = (z - 0.5) * clog(z) - z
                           + 0.5 * log(2.0 * M_PI)
                           + 1.0 / (12.0 * z);
    return result;
}

/* ==========================================================================
 * L3: Wigner 3j Symbol Estimate (semiclassical)
 * ==========================================================================
 *
 * For large angular momenta, the 3j symbol relates to the classical
 * geometry of angular momentum coupling.  The semiclassical estimate
 * uses the Ponzano-Regge formula (asymptotic for large j).
 *
 * This simplified version computes the vector-model angle between
 * coupled angular momenta.
 */

double collision_wigner_3j_estimate(int j1, int j2, int j3,
                                    int m1, int m2, int m3)
{
    (void)j1; (void)j2; (void)j3;
    (void)m1; (void)m2; (void)m3;
    /* Placeholder: full 3j implementation requires recursion over
     * factorials and is computationally expensive. For collision
     * dynamics, the vector coupling coefficients are typically
     * absorbed into reduced matrix elements.
     *
     * Returns the geometrical estimate: 1/√(2j+1) for the
     * isotropic distribution of angular momentum vectors.
     */
    int j_min = (j1 < j2) ? j1 : j2;
    j_min = (j_min < j3) ? j_min : j3;
    if (j_min < 1) return 0.0;
    return 1.0 / sqrt(2.0 * (double)j_min + 1.0);
}

/* ==========================================================================
 * L4: Detailed Balance for Collision Cross Sections
 * ==========================================================================
 *
 * For a transition α → β:
 *   g_α p_α² σ(α→β) = g_β p_β² σ(β→α)
 *
 * where g denotes degeneracy and p is momentum.
 * For inelastic atom-atom collisions:
 *   (2j+1) E σ(j→j') = (2j'+1) (E - ΔE) σ(j'→j)
 */

double collision_detailed_balance_cross_section(
    double sigma_forward, double E_forward, int g_forward,
    double E_backward, int g_backward)
{
    if (E_forward <= 0.0 || E_backward <= 0.0) return -1.0;
    return sigma_forward * ((double)g_forward * E_forward)
           / ((double)g_backward * E_backward);
}

/* ==========================================================================
 * L4: Time-Reversal Symmetry of Scattering Matrix
 * ==========================================================================
 *
 * The S-matrix is symmetric: S_{αβ} = S_{βα} (time-reversal invariance).
 * For central potentials this is automatically satisfied by phase shifts.
 *
 * This function checks the symmetry of a given phase shift array
 * (should be satisfied automatically for any V(r)).
 */

int collision_verify_time_reversal(const double *phase_shifts, int l_max)
{
    /* For central potentials, S_l = exp(2i δ_l) is automatically
     * diagonal in l, so S_{l1,l2} = 0 for l1 ≠ l2.
     * Time-reversal symmetry is trivially satisfied.
     * Return 1 if all phase shifts are finite. */
    if (phase_shifts == NULL) return 0;
    for (int l = 0; l <= l_max; l++) {
        if (!isfinite(phase_shifts[l])) return 0;
    }
    return 1;
}

/* ==========================================================================
 * L5: Gauss-Legendre Quadrature — Weights and Abscissae
 * ==========================================================================
 *
 * N-point Gauss-Legendre quadrature on [-1, 1].
 * Precomputed for N = 4, 8, 16, 32, 64.
 * This function returns the abscissae and weights for the requested order.
 */

int collision_gauss_legendre(double *x, double *w, int n)
{
    /* Select from precomputed table based on n */
    static const double x4[]  = { -0.861136311594053, -0.339981043584856,
                                   0.339981043584856,  0.861136311594053 };
    static const double w4[]  = {  0.347854845137454,  0.652145154862546,
                                   0.652145154862546,  0.347854845137454 };

    static const double x8[]  = {
        -0.960289856497536, -0.796666477413627, -0.525532409916329,
        -0.183434642495650,  0.183434642495650,  0.525532409916329,
         0.796666477413627,  0.960289856497536
    };
    static const double w8[]  = {
         0.101228536290376,  0.222381034453375,  0.313706645877887,
         0.362683783378362,  0.362683783378362,  0.313706645877887,
         0.222381034453375,  0.101228536290376
    };

    static const double x16[] = {
        -0.989400934991650, -0.944575023073233, -0.865631202387832,
        -0.755404408355003, -0.617876244402644, -0.458016777657227,
        -0.281603550779259, -0.095012509837637,  0.095012509837637,
         0.281603550779259,  0.458016777657227,  0.617876244402644,
         0.755404408355003,  0.865631202387832,  0.944575023073233,
         0.989400934991650
    };
    static const double w16[] = {
         0.027152459411754,  0.062253523938648,  0.095158511682493,
         0.124628971255534,  0.149595988816577,  0.169156519395003,
         0.182603415044924,  0.189450610455069,  0.189450610455069,
         0.182603415044924,  0.169156519395003,  0.149595988816577,
         0.124628971255534,  0.095158511682493,  0.062253523938648,
         0.027152459411754
    };

    static const double x32[] = {
        -0.997263861849482, -0.985611511545268, -0.964762255587506,
        -0.934906075937740, -0.896321155766052, -0.849367613732570,
        -0.794483795967942, -0.732182118740290, -0.663044266930215,
        -0.587715757240762, -0.506899908932229, -0.421351276130635,
        -0.331868602282128, -0.239287362252137, -0.144471961582796,
        -0.048307665687738,  0.048307665687738,  0.144471961582796,
         0.239287362252137,  0.331868602282128,  0.421351276130635,
         0.506899908932229,  0.587715757240762,  0.663044266930215,
         0.732182118740290,  0.794483795967942,  0.849367613732570,
         0.896321155766052,  0.934906075937740,  0.964762255587506,
         0.985611511545268,  0.997263861849482
    };
    static const double w32[] = {
         0.007018610009470,  0.016274394730906,  0.025392065309262,
         0.034273862913021,  0.042835898022227,  0.050998059262376,
         0.058684093478536,  0.065822222776362,  0.072345794108849,
         0.078193895787070,  0.083311924226947,  0.087652093004404,
         0.091173878695764,  0.093844399080805,  0.095638720079275,
         0.096540088514728,  0.096540088514728,  0.095638720079275,
         0.093844399080805,  0.091173878695764,  0.087652093004404,
         0.083311924226947,  0.078193895787070,  0.072345794108849,
         0.065822222776362,  0.058684093478536,  0.050998059262376,
         0.042835898022227,  0.034273862913021,  0.025392065309262,
         0.016274394730906,  0.007018610009470
    };

    /* Gauss-Legendre nodes are symmetric; weights sum to 2 */
    const double *xs = NULL;
    const double *ws = NULL;
    int available = 0;

    if (n <= 4)  { xs = x4;  ws = w4;  available = 4; }
    else if (n <= 8)  { xs = x8;  ws = w8;  available = 8; }
    else if (n <= 16) { xs = x16; ws = w16; available = 16; }
    else if (n <= 32) { xs = x32; ws = w32; available = 32; }
    else {
        /* For n > 32, down-sample to 32 (adequate for most scattering problems) */
        xs = x32; ws = w32; available = 32;
    }

    int use = (n < available) ? n : available;
    int offset = (available - use) / 2;

    for (int i = 0; i < use; i++) {
        x[i] = xs[offset + i];
        w[i] = ws[offset + i];
    }
    return use;
}

/* ==========================================================================
 * L5: Composite Gauss-Legendre Quadrature on [a, b]
 * ==========================================================================
 *
 * Divides [a, b] into n_sub intervals and applies n_gl-point
 * Gauss-Legendre on each subinterval.  Suitable for oscillatory
 * integrands where a single high-order quadrature loses accuracy.
 */

double collision_composite_quad(double a, double b, int n_sub, int n_gl,
                                double (*integrand)(double x, const void *params),
                                const void *params)
{
    if (n_sub < 1 || n_gl < 2 || a >= b) return 0.0;

    double x_gl[64], w_gl[64];
    int n_actual = collision_gauss_legendre(x_gl, w_gl, n_gl);
    if (n_actual < 2) return 0.0;

    double result = 0.0;
    double dx = (b - a) / (double)n_sub;

    for (int i = 0; i < n_sub; i++) {
        double sub_a = a + dx * (double)i;
        double sub_b = sub_a + dx;
        double sub_mid = 0.5 * (sub_a + sub_b);
        double sub_half = 0.5 * (sub_b - sub_a);

        for (int j = 0; j < n_actual; j++) {
            double x_mapped = sub_mid + sub_half * x_gl[j];
            result += sub_half * w_gl[j] * integrand(x_mapped, params);
        }
    }
    return result;
}
