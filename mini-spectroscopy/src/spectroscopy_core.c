/**
 * spectroscopy_core.c ? Core spectroscopy implementations
 *
 * Implements: Beer-Lambert law, Einstein relations, oscillator strength,
 *             Einstein rate equations, blackbody spectral radiance.
 *
 * Reference: Bernath (2020), Hollas (2004), MIT 8.421
 */

#include "spectroscopy_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Beer-Lambert Law
 * ============================================================ */

double beer_lambert_intensity(double I0, double epsilon, double c, double l)
{
    /* I = I0 * 10^(-epsilon * c * l)
     * Guard against negative inputs; if epsilon*c*l is huge, I?0 */
    double A = epsilon * c * l;
    if (A < 0.0) return I0;  /* invalid parameters */
    if (A > 37.0) return 0.0;  /* underflow: 10^-37 ? 0 in double */
    return I0 * pow(10.0, -A);
}

double beer_lambert_intensity_natural(double I0, double sigma,
                                       double N, double l)
{
    /* I = I0 * exp(-sigma * N * l)
     * Used in physics for absorption cross-section ? [m^2]
     * and number density N [m^-3] */
    double tau = sigma * N * l;
    if (tau < 0.0) return I0;
    if (tau > 700.0) return 0.0;  /* exp(-700) underflows */
    return I0 * exp(-tau);
}

double absorbance(double epsilon, double c, double l)
{
    /* A = epsilon * c * l  (decadic absorbance, base-10)
     * Epsilon is molar attenuation coefficient [m^2/mol],
     * but commonly [L mol^-1 cm^-1]. Conversion:
     *   epsilon[m^2/mol] = epsilon[L/mol/cm] * 0.1 * ln(10)
     *   = epsilon[L/mol/cm] * 0.23026 */
    return epsilon * c * l;
}

double absorbance_from_intensity(double I0, double I_meas)
{
    /* A = log10(I0 / I)
     * Guard against I ? 0 or I > I0 */
    if (I_meas <= 0.0) return INFINITY;
    if (I_meas >= I0) return 0.0;
    return log10(I0 / I_meas);
}

double transmittance(double A)
{
    /* T = 10^(-A) */
    if (A < 0.0) return 1.0;
    if (A > 37.0) return 0.0;
    return pow(10.0, -A);
}

double optical_depth(double sigma, double N, double l)
{
    /* ? = sigma * N * l  (natural log optical depth)
     * Related to absorbance A: ? = A * ln(10) ? 2.3026 A */
    return sigma * N * l;
}

/* ============================================================
 * Einstein Relations (1917)
 *
 * Einstein derived the relationship between spontaneous emission (A),
 * stimulated emission/absorption (B), and blackbody radiation:
 *
 *   A21 / B21 = 8? h ?^3 / c^3
 *   g1 B12 = g2 B21
 * ============================================================ */

double einstein_A_from_B(double B21, double nu)
{
    /* A21 = B21 * (8? h ?^3 / c^3)
     * Einstein, Phys. Z. 18, 121 (1917), equation (7)
     * Dimensions: B21 [m^3 J^-1 s^-2], nu [Hz], A21 [s^-1] */
    double factor = 8.0 * M_PI * SPEC_H_PLANCK * nu * nu * nu
                    / (SPEC_C_LIGHT * SPEC_C_LIGHT * SPEC_C_LIGHT);
    return B21 * factor;
}

double einstein_B21_from_B12(double B12, int g1, int g2)
{
    /* g1 B12 = g2 B21 ? B21 = (g1/g2) B12
     * This follows from detailed balance with Boltzmann distribution */
    return B12 * ((double)g1 / (double)g2);
}

double einstein_B_from_A(double A21, double nu)
{
    /* Inverse of einstein_A_from_B:
     * B21 = A21 * c^3 / (8? h ?^3) */
    double factor = (SPEC_C_LIGHT * SPEC_C_LIGHT * SPEC_C_LIGHT)
                    / (8.0 * M_PI * SPEC_H_PLANCK * nu * nu * nu);
    return A21 * factor;
}

/* ============================================================
 * Oscillator Strength
 *
 * Dimensionless measure of transition strength.
 * For electric dipole transitions of one-electron atoms:
 *   ?_n f_nm = 1  (Thomas-Reiche-Kuhn sum rule)
 *
 * Conversion formulas:
 *   f_osc = (4 ? m_e ?_0 c / e^2) * (? / g1) * B12
 *   f_osc = (4 ?_0 m_e c / e^2) * (? / g1) * A21 * (c/?)^2
 *
 * Ref: Hilborn, Am. J. Phys. 50, 982 (1982)
 * ============================================================ */

double oscillator_strength_from_B12(double B12, double nu, int g1)
{
    /* f = (4? m_e ?_0 c / e^2) * (? / g1) * B12
     * Constants evaluated at CODATA 2018 */
    double const_factor = (4.0 * M_PI * SPEC_M_E * SPEC_EPSILON_0
                          * SPEC_C_LIGHT)
                          / (SPEC_E_CHARGE * SPEC_E_CHARGE);
    return const_factor * (nu / (double)g1) * B12;
}

double oscillator_strength_from_A21(double A21, double nu, int g1)
{
    /* f = (4?_0 m_e c / e^2) * (? / g1) * A21 * (c/?)^2
     * Alternative form useful when A21 is known from lifetime
     * ? = 1/A21 */
    double const_factor = (4.0 * SPEC_EPSILON_0 * SPEC_M_E * SPEC_C_LIGHT)
                          / (SPEC_E_CHARGE * SPEC_E_CHARGE);
    double c_over_nu = SPEC_C_LIGHT / nu;
    return const_factor * (M_PI / (double)g1) * A21
           * c_over_nu * c_over_nu;
}

double oscillator_strength_from_line_strength(double S_line,
                                               double nu, int g1)
{
    /* f = (8?^2 m_e ? / (3 e^2 h g1)) * S_line
     * S_line = |?_fi|^2 in [C^2 m^2] */
    double factor = (8.0 * M_PI * M_PI * SPEC_M_E * nu)
                    / (3.0 * SPEC_E_CHARGE * SPEC_E_CHARGE
                       * SPEC_H_PLANCK * (double)g1);
    return factor * S_line;
}

/* ============================================================
 * Line Strength and Transition Dipole
 * ============================================================ */

double line_strength_from_dipole(double mu_fi)
{
    /* S = |?_fi|^2
     * ?_fi = ?f|?|i? = ? ?_f* (-e r) ?_i d?r */
    return mu_fi * mu_fi;
}

double transition_rate_dipole(double S_line, double omega, double rho_rad)
{
    /* W_fi = (? ? / (3 ?_0 ?)) * S_line * ?_rad(?)
     * This is the stimulated absorption/emission rate per unit
     * spectral energy density. For spontaneous emission, replace
     * ?_rad with the vacuum mode density. */
    double prefactor = M_PI * omega / (3.0 * SPEC_EPSILON_0 * SPEC_HBAR);
    return prefactor * S_line * rho_rad;
}

/* ============================================================
 * Einstein Rate Equations
 *
 * For a two-level system interacting with a radiation field
 * of spectral energy density ?(?):
 *
 *   dN1/dt = -B12 ? N1 + B21 ? N2 + A21 N2
 *   dN2/dt = +B12 ? N1 - B21 ? N2 - A21 N2
 *
 * At steady state (dN/dt = 0):
 *   N2/N1 = B12 ? / (A21 + B21 ?)
 *
 * Using the Boltzmann distribution in thermal equilibrium
 * and Planck's law, the Einstein relations emerge naturally.
 * ============================================================ */

double einstein_steady_state_ratio(double rho_nu,
                                    double B12, double B21, double A21)
{
    /* N2/N1 at steady state
     * For thermal equilibrium at temperature T:
     *   ?(?) = blackbody_spectral_radiance(?, T)
     *   N2/N1 = (g2/g1) exp(-h?/kT)  (Boltzmann) */
    double denominator = A21 + B21 * rho_nu;
    if (denominator <= 0.0) return 0.0;
    return (B12 * rho_nu) / denominator;
}

double saturation_intensity(double nu, double A21, double B12)
{
    /* I_sat = (h ? A21) / (2 ?)
     * where ? = (h ? / c) B12 is the absorption cross-section
     *
     * Alternative: I_sat = (? h c ?) / (3 ?^3)
     *   = (2?^2 h c ?) / (3 ?^3)  for two-level atom
     *
     * At I = I_sat, the excited state population is 1/4 of
     * its maximum (1/2 for closed two-level system).
     */
    double sigma_abs = (SPEC_H_PLANCK * nu / SPEC_C_LIGHT) * B12;
    if (sigma_abs <= 0.0) return INFINITY;
    return (SPEC_H_PLANCK * nu * A21) / (2.0 * sigma_abs);
}

/* ============================================================
 * Blackbody Spectral Energy Density (Planck, 1900)
 *
 * ?(?,T) d? = (8? h ?^3 / c^3) * 1/(exp(h?/kT) - 1) d?   [J?s/m^3]
 *
 * In wavelength:
 * ?(?,T) d? = (8? h c / ?^5) * 1/(exp(hc/?kT) - 1) d?     [J/m^4]
 *
 * Wien displacement law: ?_max T = 2.898?10^-3 m?K
 * Stefan-Boltzmann: j = ?_SB T^4, ?_SB = (2?^5 k_B^4)/(15 h^3 c^2)
 * ============================================================ */

double blackbody_spectral_radiance(double nu, double T)
{
    /* ?_?(?,T) in [J?s/m^3]
     * If h? ? kT, Wien approximation: ? ? (8?h?^3/c^3) exp(-h?/kT)
     * If h? ? kT, Rayleigh-Jeans: ? ? (8??^2/c^3) kT */
    double x = SPEC_H_PLANCK * nu / (SPEC_K_B * T);

    /* Guard against x=0 for division in exp(x)-1 */
    if (x < 1e-10) {
        /* Rayleigh-Jeans limit */
        return (8.0 * M_PI * nu * nu / (SPEC_C_LIGHT * SPEC_C_LIGHT
                * SPEC_C_LIGHT)) * SPEC_K_B * T;
    }

    /* Guard against overflow in exp(x) */
    if (x > 700.0) {
        /* Wien approximation */
        return (8.0 * M_PI * SPEC_H_PLANCK * nu * nu * nu
                / (SPEC_C_LIGHT * SPEC_C_LIGHT * SPEC_C_LIGHT))
               * exp(-x);
    }

    double exp_x = exp(x);
    return (8.0 * M_PI * SPEC_H_PLANCK * nu * nu * nu
            / (SPEC_C_LIGHT * SPEC_C_LIGHT * SPEC_C_LIGHT))
           / (exp_x - 1.0);
}

double blackbody_spectral_radiance_wavelength(double lambda, double T)
{
    /* ?_?(?,T) in [J/m^4]
     * Derived from ?_? |d?/d?| = ?_? * c/?^2
     *
     * ?_? = (8? h c / ?^5) * 1/(exp(hc/?kT) - 1) */
    double x = SPEC_H_PLANCK * SPEC_C_LIGHT / (lambda * SPEC_K_B * T);

    if (x < 1e-10) {
        return (8.0 * M_PI * SPEC_K_B * T)
               / (lambda * lambda * lambda * lambda);
    }

    if (x > 700.0) {
        return (8.0 * M_PI * SPEC_H_PLANCK * SPEC_C_LIGHT
                / (lambda * lambda * lambda * lambda * lambda))
               * exp(-x);
    }

    double exp_x = exp(x);
    return (8.0 * M_PI * SPEC_H_PLANCK * SPEC_C_LIGHT
            / (lambda * lambda * lambda * lambda * lambda))
           / (exp_x - 1.0);
}
