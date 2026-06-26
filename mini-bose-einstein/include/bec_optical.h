#ifndef BEC_OPTICAL_H
#define BEC_OPTICAL_H

/**
 * bec_optical.h - BEC in Optical Lattices and Advanced Topics
 *
 * References:
 *   - O. Morsch & M. Oberthaler, Rev. Mod. Phys. 78, 179 (2006)
 *   - I. Bloch et al., Rev. Mod. Phys. 80, 885 (2008)
 *   - D. Jaksch & P. Zoller, Ann. Phys. 315, 52 (2005)
 *
 * L2: Optical lattice potentials, Bloch bands
 * L3: Bose-Hubbard model, superfluid-Mott insulator transition
 * L8: BEC-BCS crossover, spinor condensates, dipolar BEC
 */

#include "bec_core.h"

/* ============================================================
 * L2: Optical Lattice Potentials
 * ============================================================ */

/**
 * Compute a 1D optical lattice potential:
 *   V_opt(x) = V_0 * sin^2(k_L * x) = V_0/2 * (1 - cos(2*k_L*x))
 *
 * where k_L = 2*pi/lambda_L is the laser wave number and
 * V_0 is the lattice depth in units of recoil energy E_R.
 *
 * The recoil energy: E_R = hbar^2 * k_L^2 / (2*m)
 *
 * @param x            position (m)
 * @param V0           lattice depth (J)
 * @param k_L          laser wave number (1/m)
 * @return             potential at x
 */
double bec_optical_lattice_1d(double x, double V0, double k_L);

/**
 * Compute a 2D optical lattice potential:
 *   V_opt(x,y) = V_0 * (sin^2(k_L*x) + sin^2(k_L*y))
 *
 * Creates a square lattice of potential wells.
 */
double bec_optical_lattice_2d(double x, double y, double V0, double k_L);

/**
 * Compute a 3D optical lattice potential:
 *   V_opt(r) = V_0 * (sin^2(k_L*x) + sin^2(k_L*y) + sin^2(k_L*z))
 */
double bec_optical_lattice_3d(double x, double y, double z,
                               double V0, double k_L);

/**
 * Recoil energy of an atom in an optical lattice:
 *   E_R = hbar^2 * k_L^2 / (2*m)
 */
double bec_recoil_energy(double k_L, double mass);

/* ============================================================
 * L3/L8: Bose-Hubbard Model
 * ============================================================ */

/**
 * Bose-Hubbard Hamiltonian parameters from microscopic BEC theory.
 *
 * The Bose-Hubbard model for atoms in an optical lattice:
 *   H = -J * sum_{<i,j>} (b_i^dag b_j + h.c.) + U/2 * sum_i n_i(n_i-1)
 *
 * The hopping J and on-site interaction U are derived from
 * overlap integrals of Wannier functions.
 *
 * @param V0       lattice depth (in units of E_R)
 * @param a_s      s-wave scattering length (m)
 * @param k_L      laser wave number (1/m)
 * @param mass     atomic mass (kg)
 * @param J        output: hopping matrix element (J)
 * @param U        output: on-site interaction energy (J)
 */
int bec_bose_hubbard_params(double V0, double a_s, double k_L, double mass,
                             double *J, double *U);

/**
 * Critical point for the superfluid-Mott insulator transition
 * at unit filling (n_i = 1) in the 3D Bose-Hubbard model.
 *
 * From quantum Monte Carlo (Capogrosso-Sansone et al., 2007):
 *   (U/J)_c ~ 29.34 for the first Mott lobe (n=1)
 *
 * When U/J > (U/J)_c, the ground state is a Mott insulator with
 * fixed atom number per site. When U/J < (U/J)_c, the ground
 * state is a superfluid with phase coherence across the lattice.
 *
 * L8: Quantum phase transition - SF-MI transition
 */
int bec_sf_mi_critical_ratio(double *U_over_J_c, int filling);

/**
 * Mean-field Gutzwiller ansatz for the superfluid order parameter
 * in the Bose-Hubbard model:
 *   psi = <b_i> = sqrt(n_i) in the superfluid phase
 *
 * @param J        hopping
 * @param U        on-site interaction
 * @param mu_chem  chemical potential
 * @param z        coordination number (6 for 3D cubic)
 * @param psi      output: superfluid order parameter
 */
int bec_gutzwiller_order_param(double J, double U, double mu_chem,
                                int z, double *psi);

/* ============================================================
 * L8: BEC-BCS Crossover
 * ============================================================ */

/**
 * Crossover parameter 1/(k_F*a_s) for the BEC-BCS crossover.
 *
 *   k_F = (3*pi^2*n)^{1/3}  (Fermi wave vector)
 *
 *   BEC regime:   1/(k_F*a_s) << -1  (tightly bound dimers)
 *   Unitarity:    1/(k_F*a_s) ~ 0   (strongly interacting)
 *   BCS regime:   1/(k_F*a_s) >> 1   (weakly paired fermions)
 *
 * L8: BEC-BCS crossover is a central topic in ultracold Fermi gases
 *     and relevant to high-Tc superconductivity.
 *
 * @param n    total density (1/m^3)
 * @param a_s  s-wave scattering length (m)
 * @return     crossover parameter
 */
double bec_bec_bcs_crossover_param(double n, double a_s);

/**
 * Condensate fraction in the BEC-BCS crossover.
 *
 * In the deep BEC limit, all fermions are paired into bosonic dimers,
 * and dimer condensate fraction approaches 1. In the BCS limit,
 * the condensate fraction is exponentially small.
 */
double bec_pair_condensate_fraction(double kF_a_inv);

/* ============================================================
 * L3: Band Structure in Optical Lattices
 * ============================================================ */

/**
 * Compute the lowest band dispersion in a 1D optical lattice:
 *   E_0(k) = min over Bloch states of the Mathieu equation
 *
 * For deep lattices (V_0 >> E_R), the tight-binding approximation:
 *   E_0(k) ~ -2*J*cos(k*d)  (d = lambda_L/2 = pi/k_L)
 *
 * @param k            crystal momentum (1/m)
 * @param V0_over_ER    lattice depth in recoil units
 * @param k_L           laser wave number
 * @return              band energy E_0(k) (J)
 */
double bec_band_energy_1d(double k, double V0_over_ER, double k_L, double mass);

/**
 * Bloch wave function at position x for crystal momentum k.
 * Uses the two-mode approximation valid for intermediate lattices.
 */
double complex bec_bloch_wave_1d(double x, double k, double V0_over_ER,
                                  double k_L, int band_index);

/**
 * Compute the band gap between lowest and first excited bands.
 * E_gap ~ 2*sqrt(V_0*E_R) for weak lattices.
 */
double bec_band_gap_1d(double V0_over_ER, double k_L, double mass);

/* ============================================================
 * L8: Spinor and Dipolar BEC
 * ============================================================ */

/**
 * Spinor condensate order parameter normalization.
 *
 * For an F=1 spinor BEC (e.g., 87Rb or 23Na), the order parameter
 * has 3 components: psi_{m_F} for m_F = -1, 0, 1.
 *
 * The spin-dependent interaction is characterized by c_2:
 *   c_0 = 4*pi*hbar^2*(a_0 + 2*a_2)/(3*m)
 *   c_2 = 4*pi*hbar^2*(a_2 - a_0)/(3*m)
 *
 * where a_F is the s-wave scattering length in total spin F channel.
 */
int bec_spinor_coupling(double mass, double a0, double a2,
                         double *c0, double *c2);

/**
 * Dipole-dipole interaction strength parameter:
 *   eps_dd = mu_0 * mu_m^2 / (3 * g)
 *
 * For magnetic dipoles: mu_m = g_Lande * mu_B * m_F
 * For electric dipoles: mu_e is the electric dipole moment.
 *
 * The dimensionless parameter eps_dd characterizes the relative
 * strength of dipolar vs contact interactions.
 *
 * @param mu_m    magnetic dipole moment (J/T or A*m^2)
 * @param g        contact coupling constant
 * @return         eps_dd
 */
double bec_dipolar_parameter(double mu_m, double g);

#endif /* BEC_OPTICAL_H */
