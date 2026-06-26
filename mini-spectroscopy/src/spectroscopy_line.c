/**
 * spectroscopy_line.c ? Line shapes, broadening mechanisms, Voigt profile
 *
 * Reference: Huml??ek (1982), Demtr?der (2014), Whiting (1968)
 */

#include "spectroscopy_line.h"
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Lorentzian (Cauchy) Profile
 *
 * g_L(?) = (? / 2?) / ((? - ?_0)? + (?/2)?)
 *
 * FWHM = ?, peak = 2/(??), normalized (? g_L d? = 1)
 * ============================================================ */

double lorentzian(double nu, double nu0, double Gamma)
{
    double half_gamma = Gamma * 0.5;
    double dnu = nu - nu0;
    return (half_gamma / M_PI) / (dnu * dnu + half_gamma * half_gamma);
}

double lorentzian_peak(double Gamma)
{
    /* g_L(?0) = 2/(? ?) */
    return 2.0 / (M_PI * Gamma);
}

/* ============================================================
 * Gaussian (Doppler) Profile
 *
 * g_G(?) = 1/(??(2?)) exp(-(?-?0)?/(2??))
 *
 * FWHM = 2??(2ln2) ? 2.35482 ?
 * ============================================================ */

double gaussian_profile(double nu, double nu0, double sigma)
{
    double dnu = nu - nu0;
    double inv_sigma = 1.0 / sigma;
    double exponent = -0.5 * dnu * dnu * inv_sigma * inv_sigma;

    /* Guard underflow */
    if (exponent < -700.0) return 0.0;

    return (1.0 / (sigma * sqrt(2.0 * M_PI))) * exp(exponent);
}

double gaussian_peak(double sigma)
{
    return 1.0 / (sigma * sqrt(2.0 * M_PI));
}

/* ============================================================
 * Doppler Broadening
 *
 * From Maxwell-Boltzmann distribution projected onto line-of-sight,
 * the full width at half maximum is:
 *
 *   ??_D = ?_0 ?(8 k_B T ln2 / (m c?))
 *
 * For typical atomic transitions at 300 K:
 *   Hydrogen (m=1.67e-27): ??_D/? ? 1.4?10?? ? ~5.6 GHz at 400 THz
 *   Sodium (m=3.8e-26): ??_D/? ? 3.0?10?? ? ~1.5 GHz at 509 THz
 * ============================================================ */

double doppler_width_fwhm(double nu0, double T, double m)
{
    /* ??_D (FWHM) = ?0 * sqrt(8 k_B T ln(2) / (m c^2)) */
    double arg = 8.0 * SPEC_K_B * T * log(2.0)
                 / (m * SPEC_C_LIGHT * SPEC_C_LIGHT);
    return nu0 * sqrt(arg);
}

double doppler_width_sigma(double nu0, double T, double m)
{
    /* ?_D = ?0 * sqrt(k_B T / (m c^2))
     * FWHM = 2??(2ln2) ? 2.35482 ? */
    double arg = SPEC_K_B * T / (m * SPEC_C_LIGHT * SPEC_C_LIGHT);
    return nu0 * sqrt(arg);
}

/* ============================================================
 * Collisional (Pressure) Broadening
 *
 * ?_coll = N ?_cs ?v_rel? / ?
 * ?v_rel? = ?(8 k_B T / (? ?))
 *
 * For typical gas at 1 atm, 300 K:
 *   N ? 2.5?10?? m??
 *   ?_cs ? 10??? m? (gas-kinetic cross-section)
 *   ?_coll ? 10? to 10?? Hz (few GHz)
 * ============================================================ */

double collisional_width(double N, double sigma_cs, double T,
                          double reduced_mass)
{
    /* Mean relative speed ?v_rel? */
    double v_rel = sqrt(8.0 * SPEC_K_B * T / (M_PI * reduced_mass));
    /* ?_coll = N * ?_cs * v_rel */
    return N * sigma_cs * v_rel;  /* [s??], this is the rate, divide by ? for FWHM? */
}

double natural_width_from_lifetime(double tau)
{
    /* ?_nat = 1 / (2? ?) in [Hz] FWHM
     * From energy-time uncertainty: ?E ? ? ?
     * ? = ?E/? (angular) ? ?_FWHM = ?/(2?) = 1/(2? ?) */
    if (tau <= 0.0) return INFINITY;
    return 1.0 / (2.0 * M_PI * tau);
}

/* ============================================================
 * Huml??ek w4 Algorithm for the Faddeeva function w(z)
 *
 * Implements the rational approximation from
 * Huml??ek, JQSRT 27, 437 (1982), designed for rapid Voigt
 * computation with relative error ~10??.
 *
 * The Faddeeva (complex error) function:
 *   w(z) = exp(-z?) erfc(-iz)
 *
 * The Voigt profile V(x,y) = Re[w(x+iy)]/(??(2?))
 * where x = (?-?0)/?, y = ?_L/(2?) (scaled coordinates)
 *
 * Huml??ek splits the (x,y) plane into 4 regions with
 * different rational approximations optimized for each.
 *
 * Region I:  |x| + y < 15 (w4)
 * Region II: |x| + y ? 15 (asymptotic expansion)
 * ============================================================ */

/* Coefficients for Huml??ek region I (12-point approximation) */
static const double hum_t[6] = {
    0.314240376254359, 0.947788391240164,
    1.597682635152605, 2.279507080501059,
    3.020637025120890, 3.889724897869782
};

static const double hum_alpha[6] = {
    1.011728045548064, -0.751971469352532e-3,
    1.255772695803296e-2, 1.002200487075817e-2,
    -2.420681350439308e-4, 5.008480613157797e-7
};

static const double hum_beta[6] = {
    1.393237105034815, 0.231152406188795,
    -0.155351466906923, 6.218366233158791e-3,
    9.190829860742203e-5, -6.275259553003965e-7
};

double humlicek_w4(double x, double y)
{
    /* Normalize: y ? 0 (profile is symmetric in y) */
    double ya = fabs(y);
    double r = x * x + ya * ya;

    if (r > 225.0) {
        /* Region II: |x|+y ? 15, use asymptotic expansion
         * Re[w(z)] ? (x/(??))/(x?+y?) for large |z| */
        return (x / sqrt(M_PI)) / (r);
    }

    /* Region I: Huml??ek 12-point rational approximation */
    double s_re = 0.0, s_im = 0.0;
    double x2 = x * x;

    for (int i = 0; i < 6; i++) {
        double denom = (x2 + (hum_t[i] + ya) * (hum_t[i] + ya));
        double denom2 = denom * denom;

        /* ?_i (t_i+y) + ?_i x */
        double num_re = hum_alpha[i] * (hum_t[i] + ya)
                       + hum_beta[i] * x;
        double num_im = hum_beta[i] * (hum_t[i] + ya)
                       - hum_alpha[i] * x;

        s_re += num_re / denom2;
        s_im += num_im / denom2;
    }

    return s_re;
}

/* ============================================================
 * Voigt Profile
 *
 * The Voigt function:
 *   V(?) = (y/?) ? exp(-t?) / ((x-t)? + y?) dt
 *        = Re[w(x+iy)] / (??(2?))
 *
 * where x = (?-?0)/?_G, y = ?_L/(2 ?_G)
 *
 * FWHM approximation (Olivero & Longbothum, 1977):
 *   ??_V ? 0.5346 ?_L + ?(0.2166 ?_L? + ??_D?)
 * error < 0.02%
 * ============================================================ */

double voigt_faddeeva(double x, double y)
{
    double w_re = humlicek_w4(x, y);
    return w_re / (sqrt(2.0 * M_PI));
}

double voigt_profile(double nu, double nu0, double Gamma_L, double sigma_G)
{
    if (sigma_G <= 0.0) {
        /* Pure Lorentzian limit */
        return lorentzian(nu, nu0, Gamma_L);
    }
    if (Gamma_L <= 0.0) {
        /* Pure Gaussian limit */
        return gaussian_profile(nu, nu0, sigma_G);
    }

    double x = (nu - nu0) / sigma_G;
    double y = Gamma_L / (2.0 * sigma_G);

    /* y < 0.01: Gaussian-dominated, but Huml??ek handles it */
    return voigt_faddeeva(x, y) / sigma_G;
}

/* ============================================================
 * Convolution rules
 * ============================================================ */

void convolve_ll(double Gamma1, double Gamma2, double *Gamma_total)
{
    /* Convolution of two Lorentzians = Lorentzian with ? = ?1 + ?2
     * This is because Lorentzian = Cauchy(?0, ?/2) and the sum
     * of Cauchy random variables is Cauchy with scale = s1 + s2 */
    *Gamma_total = Gamma1 + Gamma2;
}

void convolve_gg(double sigma1, double sigma2, double *sigma_total)
{
    /* Convolution of two Gaussians = Gaussian with ?? = ?1? + ?2? */
    *sigma_total = sqrt(sigma1 * sigma1 + sigma2 * sigma2);
}

double effective_width_voigt(double Gamma_L, double Gamma_D_FWHM)
{
    /* Olivero & Longbothum (1977), JQSRT 17, 233
     * Accurate to 0.02% for 0 ? ?_L/?_D ? ? */
    double f_L = Gamma_L / Gamma_D_FWHM;
    return Gamma_D_FWHM * (1.0692 * f_L
           + sqrt(0.86639 * f_L * f_L + 1.0));
}

void generate_line_profile(double *nu_array, double *vals, int n_points,
                           double nu0, double Gamma_L, double sigma_G,
                           double amplitude)
{
    for (int i = 0; i < n_points; i++) {
        vals[i] = amplitude * voigt_profile(nu_array[i], nu0,
                                             Gamma_L, sigma_G);
    }
}
