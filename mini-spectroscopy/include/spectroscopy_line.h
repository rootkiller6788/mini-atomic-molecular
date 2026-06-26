/**
 * spectroscopy_line.h ? Line Shapes and Broadening Mechanisms
 *
 * Covers: L1 (line profile types), L3 (convolution math structure),
 *         L5 (numerical line shape computation)
 *
 * Reference: Demtr?der "Laser Spectroscopy" Vol.1 (2014)
 *            Corney "Atomic and Laser Spectroscopy" (1977, 2006)
 *            Whiting, JQSRT 8, 1379 (1968) ? Voigt profile
 */

#ifndef SPECTROSCOPY_LINE_H
#define SPECTROSCOPY_LINE_H

#include "spectroscopy_core.h"

/* ============================================================
 * L1: Line Shape Functions
 *
 * A spectral line is broadened by:
 *   1. Natural (lifetime) broadening ? Lorentzian
 *   2. Collisional (pressure) broadening ? Lorentzian
 *   3. Doppler broadening ? Gaussian
 *   4. Instrumental broadening ? Gaussian or slit function
 *
 * The Voigt profile is the convolution of Lorentzian + Gaussian,
 * relevant when Doppler and pressure broadening are comparable.
 * ============================================================ */

/**
 * lorentzian ? normalized Lorentzian profile
 * ? (nu): frequency [Hz]
 * ?0: center frequency [Hz]
 * ?: FWHM [Hz]
 * Returns: g_L(?) = (?/2?) / ((?-?0)^2 + (?/2)^2)
 *
 * ? g_L(?) d? = 1 (normalized)
 */
double lorentzian(double nu, double nu0, double Gamma);

/**
 * lorentzian_peak ? peak value at ? = ?0
 * g_L(?0) = 2/(? ?)
 */
double lorentzian_peak(double Gamma);

/**
 * gaussian ? normalized Gaussian (Doppler) profile
 * ?: frequency [Hz], ?0: center
 * ?: standard deviation [Hz] (related to Doppler width ??_D)
 * Returns: g_G(?) = 1/(??(2?)) * exp(-(?-?0)^2/(2?^2))
 *
 * ??_D (FWHM) = 2??(2ln2) ? 2.3548 ?
 */
double gaussian_profile(double nu, double nu0, double sigma);

/**
 * gaussian_peak ? peak value at ? = ?0
 * g_G(?0) = 1/(??(2?))
 */
double gaussian_peak(double sigma);

/* ============================================================
 * L3: Doppler Broadening ? Thermal Motion
 *
 * For a gas at temperature T with molecular mass m:
 *   ??_D = ?0 * sqrt(8 k_B T ln2 / (m c^2))
 *        = (?0/c) * sqrt(8 k_B T ln2 / m)
 *
 * The Maxwell-Boltzmann velocity distribution projects onto
 * the line-of-sight to give a Gaussian profile.
 * ============================================================ */

/**
 * doppler_width_fwhm ? FWHM of Doppler broadening
 * nu0: center frequency [Hz]
 * T: temperature [K]
 * m: mass of absorbing/emitting particle [kg]
 * Returns: ??_D (FWHM) [Hz]
 */
double doppler_width_fwhm(double nu0, double T, double m);

/**
 * doppler_width_sigma ? standard deviation of Doppler profile
 */
double doppler_width_sigma(double nu0, double T, double m);

/* ============================================================
 * L3: Collisional (Pressure) Broadening
 *
 * ?_coll = N ?_coll v_rel / ? ? (1/??_coll)
 * where N = number density, ? = collision cross-section,
 * v_rel = mean relative speed = sqrt(8kT/??)
 *
 * For atmospheric pressure at 300 K:
 *   ?_coll ~ 10^-10 s ? ?_coll ~ 3 GHz
 * ============================================================ */

/**
 * collisional_width ? pressure broadening FWHM
 * N: number density [m^-3]
 * sigma_cs: collision cross-section [m^2]
 * T: temperature [K]
 * reduced_mass: reduced mass of colliding pair [kg]
 * Returns: ?_coll (FWHM) [Hz]
 */
double collisional_width(double N, double sigma_cs, double T, double reduced_mass);

/**
 * natural_width_from_lifetime ? ?_nat = 1/(2? ?)
 * ?: lifetime [s]
 * Returns: ?_nat (FWHM) [Hz]
 */
double natural_width_from_lifetime(double tau);

/* ============================================================
 * L5: Voigt Profile ? Huml??ek Algorithm
 *
 * The Voigt profile V(x,y) is the real part of the Faddeeva
 * (complex error) function w(z):
 *
 *   V(x,y) = (y/?) ? exp(-t^2)/((x-t)^2+y^2) dt
 *          = Re[w(x+iy)] / (??(2?))
 *
 * where x = (?-?0)/?_D, y = ?_L/?_D (scaled coordinates).
 *
 * Huml??ek (JQSRT 27, 437, 1982): rational approximation,
 * relative error < 10^-4 for most of the (x,y) plane.
 * ============================================================ */

/**
 * humlicek_w4 ? Huml??ek w4 algorithm for the Faddeeva function
 * x: scaled frequency offset
 * y: scaled Lorentzian width
 * Returns: Re[w(x+iy)] for Voigt profile computation
 *
 * This implements the 12-point rational approximation from
 * Huml??ek, JQSRT 27, 437-444 (1982), region II (|x|+y > 15).
 * Combined with region I rational approximation for small |x|+y.
 */
double humlicek_w4(double x, double y);

/**
 * voigt_profile ? normalized Voigt profile value
 * nu: frequency [Hz]
 * nu0: center frequency [Hz]
 * Gamma_L: Lorentzian FWHM [Hz]
 * sigma_G: Gaussian standard deviation [Hz]
 * Returns: V(?) = ? g_L(?-?') g_G(?'-?0) d?'
 *
 * Uses Huml??ek algorithm internally.
 */
double voigt_profile(double nu, double nu0, double Gamma_L, double sigma_G);

/**
 * voigt_faddeeva ? compute Voigt profile from Faddeeva function
 * Direct interface for pre-computed scaled coordinates.
 * x: (nu-nu0)/sigma_G, y: Gamma_L/(2*sigma_G)
 * Returns: Re[w(x+iy)] / (sigma_G * sqrt(2*pi))
 */
double voigt_faddeeva(double x, double y);

/* ============================================================
 * L5: Convolution and Instrumental Broadening
 * ============================================================ */

/**
 * convolve_lorentzian_lorentzian ? convolution of two Lorentzians
 * Result: Lorentzian with ?_total = ?1 + ?2
 * g_L1 * g_L2 ? g_L(?=?1+?2)
 */
void convolve_ll(double Gamma1, double Gamma2, double *Gamma_total);

/**
 * convolve_gaussian_gaussian ? convolution of two Gaussians
 * Result: Gaussian with ?_total^2 = ?1^2 + ?2^2
 */
void convolve_gg(double sigma1, double sigma2, double *sigma_total);

/**
 * effective_width ? total effective width from multiple mechanisms
 * Voigt FWHM approximation (Olivero & Longbothum, JQSRT 17, 233, 1977):
 *   ??_V ? 0.5346 ??_L + sqrt(0.2166 ??_L^2 + ??_D^2)
 * accurate to 0.02%
 */
double effective_width_voigt(double Gamma_L, double Gamma_D_FWHM);

/**
 * generate_line_profile ? fill array with line profile values
 * nu_array: output frequencies [Hz] (caller-allocated)
 * vals: output profile values (caller-allocated)
 * n_points: number of points
 * nu0, Gamma_L, sigma_G, amplitude: profile parameters
 */
void generate_line_profile(double *nu_array, double *vals, int n_points,
                           double nu0, double Gamma_L, double sigma_G,
                           double amplitude);

#endif /* SPECTROSCOPY_LINE_H */
