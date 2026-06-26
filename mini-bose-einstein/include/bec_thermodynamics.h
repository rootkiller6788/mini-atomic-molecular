#ifndef BEC_THERMODYNAMICS_H
#define BEC_THERMODYNAMICS_H

/**
 * bec_thermodynamics.h - Statistical Mechanics of Bose-Einstein Condensation
 *
 * References:
 *   - Pathria & Beale, "Statistical Mechanics", Ch. 7
 *   - K. Huang, "Statistical Mechanics", Ch. 12
 *   - Pethick & Smith, Ch. 2 "The Non-Interacting Bose Gas"
 *
 * L1: Bose-Einstein distribution, critical temperature, fugacity
 * L2: BEC as a phase transition in the ideal Bose gas
 * L4: Bose-Einstein statistics, thermodynamic identities
 * L6: Ideal Bose gas in harmonic trap, heat capacity, equation of state
 */

#include "bec_core.h"

/* ============================================================
 * L1/L4: Bose-Einstein Distribution and Critical Temperature
 * ============================================================ */

/**
 * Bose-Einstein distribution function at temperature T:
 *   n_i = 1 / (exp((eps_i - mu)/(k_B*T)) - 1)
 *
 * For T <= T_c, mu = 0 and the ground state (eps_0 = 0) is
 * macroscopically occupied: n_0 = k_B*T/(mu) diverges.
 *
 * @param epsilon  single-particle energy (J)
 * @param mu       chemical potential (J)
 * @param T        temperature (K)
 * @param k_B      Boltzmann constant
 * @return         occupation number
 */
double bec_bose_distribution(double epsilon, double mu, double T, double k_B);

/**
 * Critical temperature T_c for an ideal Bose gas in a 3D harmonic trap:
 *   k_B * T_c = hbar * omega_bar * (N / zeta(3))^(1/3)
 *
 * where omega_bar = (omega_x * omega_y * omega_z)^(1/3) is the
 * geometric mean trap frequency, and zeta(3) ~ 1.20206.
 *
 * This is the temperature below which macroscopic occupation of
 * the ground state occurs. The phase transition is sharp in the
 * thermodynamic limit (N -> infinity, omega_bar -> 0, N*omega_bar^3 fixed).
 *
 * L6: Critical temperature for harmonic trap - the original
 *     JILA (Anderson et al., 1995) BEC observation.
 */
double bec_critical_temperature_harmonic(double N, double omega_bar);

/**
 * Critical temperature T_c for an ideal Bose gas in a 3D box:
 *   k_B * T_c = (2*pi*hbar^2 / m) * (n / zeta(3/2))^(2/3)
 *
 * where n = N/V is the number density.
 * This is the classic Einstein (1925) result.
 */
double bec_critical_temperature_box(double n, double m, double k_B);

/**
 * Condensate fraction for the ideal Bose gas in a 3D harmonic trap:
 *   N_0/N = 1 - (T/T_c)^3      for T < T_c
 *   N_0/N = 0                   for T >= T_c
 *
 * The exponent 3 reflects the density of states in a 3D harmonic trap.
 * In a 3D box, the exponent is 3/2.
 */
double bec_condensate_fraction_ideal(double T, double Tc);

/* ============================================================
 * L3: Polylogarithm Functions for BEC Thermodynamics
 * ============================================================ */

/**
 * Polylogarithm (Jonquiere function) Li_s(z) = sum_{k=1}^{inf} z^k / k^s.
 *
 * Special values relevant for BEC:
 *   Li_{3/2}(1) = zeta(3/2) ~ 2.612  (3D box)
 *   Li_3(1) = zeta(3) ~ 1.202        (3D harmonic trap)
 *   Li_2(1) = zeta(2) = pi^2/6        (2D box)
 *
 * Implemented via series expansion for |z| < 1 and
 * asymptotic expansion for z close to 1.
 *
 * Used throughout BEC thermodynamics for computing densities,
 * pressures, and heat capacities of the thermal cloud.
 */
double bec_polylog(double z, double s, int max_terms);

/**
 * Bose function g_nu(z) used in BEC thermodynamics.
 * g_nu(z) = Li_nu(z) = sum_{k=1}^{inf} z^k / k^nu
 */
double bec_bose_function(double z, double nu, int max_terms);

/**
 * Critical fugacity for BEC in a harmonic trap (3D).
 * Fugacity z = exp(beta*mu), where mu -> 0^- as T -> T_c^+.
 *
 * For T > T_c, z < 1 determined by:
 *   N = sum_i 1/(exp(beta*(eps_i - mu)) - 1)
 */
double bec_fugacity_above_Tc(double T, double Tc);

/* ============================================================
 * L6: Thermodynamic Functions
 * ============================================================ */

/**
 * Total energy of the ideal Bose gas in a 3D harmonic trap:
 *   E/(N*k_B*T_c) = 3*zeta(4)/zeta(3) * (T/T_c)^4    for T < T_c
 *
 * L6: Heat capacity shows a cusp at T_c - the hallmark of the
 *     BEC phase transition.
 */
double bec_energy_harmonic(double T, double Tc, double N);

/**
 * Heat capacity C_V(T) for ideal Bose gas in 3D harmonic trap.
 * C_V = dE/dT shows a discontinuity in its derivative at T_c,
 * characteristic of a second-order phase transition.
 */
double bec_heat_capacity_harmonic(double T, double Tc, double N);

/**
 * Equation of state for the interacting Bose gas at T=0:
 *   P = (1/2) * g * n^2
 *
 * This follows from the GPE energy functional.
 */
double bec_pressure_t0(double n, double g);

/**
 * Mean-field shift of the critical temperature due to interactions:
 *   Delta T_c / T_c^0 = -1.33 * a_s / lambda_dB(T_c)
 *
 * Interactions suppress T_c relative to the ideal gas value.
 * L8: Interaction shift of T_c - beyond-mean-field effects
 */
double bec_tc_shift_interaction(double n, double a_s, double m, double k_B);

/* ============================================================
 * L1/L6: Density of States and Dimensionality Effects
 * ============================================================ */

/**
 * Density of states g(eps) in d dimensions for a power-law dispersion.
 *
 * For a 3D harmonic trap: g(eps) = eps^2 / (2 * (hbar*omega_bar)^3)
 * For a 3D box: g(eps) = (V/(4*pi^2)) * (2*m/hbar^2)^(3/2) * sqrt(eps)
 *
 * The density of states determines whether BEC can occur:
 * d=1 harmonic: BEC possible
 * d=1 box: no BEC (Hohenberg theorem)
 * d=2 box: no BEC in thermodynamic limit (Mermin-Wagner theorem)
 * d=2 harmonic: BEC possible
 */
double bec_density_of_states_harmonic(double epsilon, double omega_bar, int d);

/**
 * Check if BEC is possible in the given configuration.
 * Returns 1 if BEC possible, 0 otherwise.
 *
 * Incorporates the Hohenberg and Mermin-Wagner theorems
 * for lower-dimensional systems.
 */
int bec_is_possible(int dimension, int trap_type);

/**
 * Semiclassical approximation for the thermal cloud density:
 *   n_th(r) = Li_{3/2}(z*exp(-V_ext(r)/k_B*T)) / lambda_dB^3
 *
 * where lambda_dB = h/sqrt(2*pi*m*k_B*T) is the thermal de Broglie
 * wavelength.
 */
double bec_thermal_density_semiclassical(double V_ext, double mu,
                                          double T, double m, double k_B);

#endif /* BEC_THERMODYNAMICS_H */
