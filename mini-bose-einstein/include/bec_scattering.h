#ifndef BEC_SCATTERING_H
#define BEC_SCATTERING_H

/**
 * bec_scattering.h - Scattering Theory for Cold Atoms
 *
 * References:
 *   - C.J. Joachain, "Quantum Collision Theory"
 *   - Pethick & Smith, Ch. 5 "The Scattering of Atoms at Ultralow Energies"
 *   - J. Dalibard, "Collisional dynamics of ultra-cold atomic gases" (Les Houches 1999)
 *
 * L1: s-wave scattering length, cross section
 * L3: Lippmann-Schwinger equation, T-matrix
 * L4: Effective range expansion, Feshbach resonances
 * L8: Efimov physics, universal relations
 */

#include "bec_core.h"

/* ============================================================
 * L1: Low-Energy Scattering
 * ============================================================ */

/**
 * s-wave scattering cross section in the low-energy limit:
 *   sigma = 4*pi*a_s^2
 *
 * Valid when k*a_s << 1 (Wigner threshold law).
 * This is the Born approximation result for s-wave.
 */
double bec_s_wave_cross_section(double a_s);

/**
 * Total elastic cross section including effective range r_e:
 *   sigma = 4*pi*a_s^2 / (1 + k^2*a_s^2*(1 - r_e/a_s))
 *
 * The effective range expansion of the s-wave phase shift:
 *   k*cot(delta_0) = -1/a_s + (1/2)*r_e*k^2 + O(k^4)
 *
 * @param k       relative wave number (1/m)
 * @param a_s     scattering length (m)
 * @param r_e     effective range (m)
 * @return        total cross section (m^2)
 */
double bec_effective_range_cross_section(double k, double a_s, double r_e);

/**
 * s-wave phase shift from scattering length:
 *   delta_0(k) = -atan(k*a_s)
 *
 * The low-energy phase shift is determined solely by a_s.
 */
double bec_s_wave_phase_shift(double k, double a_s);

/**
 * p-wave scattering cross section (first non-zero for identical fermions):
 *   sigma_p(k) = 12*pi*V_p^2*k^4 / (1 + k^6*V_p^2)
 *
 * where V_p is the p-wave scattering volume.
 */
double bec_p_wave_cross_section(double k, double V_p);

/* ============================================================
 * L3: Scattering Theory Fundamentals
 * ============================================================ */

/**
 * Born approximation for the scattering amplitude:
 *   f(k', k) = -(2*m/(4*pi*hbar^2)) * integral d^3r exp(-i*(k'-k)*r) V(r)
 *
 * For a contact potential V(r) = g*delta(r), f = -m*g/(2*pi*hbar^2) = -a_s.
 */
double complex bec_born_amplitude(double k, double theta,
                                   double (*V)(double), double mass);

/**
 * Born approximation for the differential cross section:
 *   d(sigma)/d(Omega) = |f(k', k)|^2
 */
double bec_born_cross_section_differential(double k, double theta,
                                            double (*V)(double), double mass);

/**
 * Partial wave expansion of the scattering amplitude:
 *   f(theta) = (1/(2i*k)) * sum_{l=0}^{inf} (2l+1)*(exp(2i*delta_l) - 1)*P_l(cos(theta))
 *
 * @param k          wave number
 * @param delta_l    array of phase shifts for l = 0, 1, ..., l_max
 * @param theta      scattering angle
 * @param l_max      maximum partial wave
 */
double complex bec_partial_wave_amplitude(double k, const double *delta_l,
                                           double theta, int l_max);

/**
 * Legendre polynomial P_n(x) via recurrence relation.
 */
double bec_legendre_p(int n, double x);

/* ============================================================
 * L1: Feshbach Resonances
 * ============================================================ */

/**
 * Scattering length near a magnetic Feshbach resonance:
 *   a_s(B) = a_bg * (1 - Delta/(B - B_0))
 *
 * where a_bg is the background scattering length, B_0 is the
 * resonance position, and Delta is the resonance width.
 *
 * Feshbach resonances allow experimental tuning of a_s over
 * several orders of magnitude, enabling access to the BEC-BCS
 * crossover and unitary regime.
 *
 * L6: Feshbach resonance is the key experimental tool for
 *     controlling interactions in ultracold gases.
 *
 * @param B      magnetic field (Gauss or Tesla)
 * @param a_bg   background scattering length (m)
 * @param Delta  resonance width (field units)
 * @param B0     resonance position (field units)
 * @return       scattering length a_s(B)
 */
double bec_feshbach_scattering_length(double B, double a_bg,
                                       double Delta, double B0);

/**
 * Feshbach resonance parameters for 87Rb at B0 ~ 1007.4 G.
 * Width Delta ~ 0.17 G (narrow resonance in the |1,1> state).
 */
int bec_feshbach_rb87_params(double *a_bg, double *Delta, double *B0);

/**
 * Feshbach resonance parameters for 6Li (broad resonance at ~832 G).
 * This broad resonance is the workhorse for BEC-BCS crossover studies.
 */
int bec_feshbach_li6_params(double *a_bg, double *Delta, double *B0);

/**
 * Two-channel model for the Feshbach resonance.
 * The scattering length and effective range near a Feshbach resonance:
 *   a_s(B) = a_bg * (1 - Delta/(B - B_0))
 *   r_e(B) = -2*hbar^2/(m*g_res*a_bg*Delta) * (1 - a_bg/a_s(B))^2
 *
 * @param B       magnetic field
 * @param params  Feshbach parameters (a_bg, Delta, B0, g_res)
 * @param a_s     output: scattering length
 * @param r_e     output: effective range
 */
int bec_two_channel_model(double B, const double *params,
                           double *a_s, double *r_e);

/* ============================================================
 * L8: Efimov Physics
 * ============================================================ */

/**
 * Efimov parameter (three-body parameter) for identical bosons.
 *
 * When a_s -> infinity (unitarity), an infinite series of
 * three-body bound states (Efimov trimers) appears with
 * universal scaling:
 *   E_{n+1} / E_n = exp(-2*pi/s_0) ~ 1/515
 *
 * s_0 ~ 1.00624 is the Efimov scaling parameter.
 */
double bec_efimov_scaling_factor(void);

/**
 * Estimate the three-body recombination rate near a Feshbach resonance.
 * K_3 ~ C * hbar * a_s^4 / m  for large a_s.
 */
double bec_three_body_recombination_rate(double a_s, double mass);

#endif /* BEC_SCATTERING_H */
