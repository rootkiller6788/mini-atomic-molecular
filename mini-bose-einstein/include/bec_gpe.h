#ifndef BEC_GPE_H
#define BEC_GPE_H

/**
 * bec_gpe.h ！ Gross-Pitaevskii Equation: Mean-field theory of BEC
 *
 * References:
 *   - E.P. Gross, Nuovo Cimento 20, 454 (1961)
 *   - L.P. Pitaevskii, Sov. Phys. JETP 13, 451 (1961)
 *   - Pethick & Smith, Ch. 7
 *
 * The time-dependent GPE at T = 0:
 *   ihbar dpsi/dt = [-hbar^2 nabla^2/(2m) + V_ext(r) + g|psi(r,t)|^2] psi(r,t)
 *
 * L2: Core concept of BEC mean-field theory
 * L4: Fundamental law ！ GPE as equation of motion for condensate
 * L5: Numerical methods for solving nonlinear Schrodinger equation
 */

#include "bec_core.h"

/* ============================================================
 * L4: GPE Fundamental Operators
 * ============================================================ */

/**
 * Evaluate the RHS of the time-dependent GPE:
 *   RHS[psi] = -(i/hbar) H_GP[psi]
 * where H_GP = -hbar^2 nabla^2/(2m) + V_ext + g|psi|^2
 *
 * @param psi_in   input wave function
 * @param psi_out  output: dpsi/dt
 * @param params   BEC parameters
 * @param V_ext    external potential array (size=N_grid)
 */
int bec_gpe_rhs(const BecOrderParameter *psi_in,
                 BecOrderParameter *psi_out,
                 const BecParameters *params,
                 const double *V_ext);

/**
 * Evaluate the kinetic term -hbar^2 nabla^2/(2m) using
 * 2nd-order central finite difference.
 */
int bec_gpe_kinetic(const BecOrderParameter *psi,
                     BecOrderParameter *kinetic,
                     const BecParameters *params);

/**
 * Evaluate the full GP Hamiltonian operating on the wave function:
 *   H_GP[psi] = -hbar^2 nabla^2 psi/(2m) + V_ext psi + g|psi|^2 psi
 * This is used for stationary state iteration.
 */
int bec_gpe_hamiltonian(const BecOrderParameter *psi,
                         BecOrderParameter *H_psi,
                         const BecParameters *params,
                         const double *V_ext);

/**
 * Compute the Gross-Pitaevskii energy functional:
 *   E[psi] = integral d^3r [ (hbar^2/(2m))|nabla psi|^2 + V_ext|psi|^2 + (g/2)|psi|^4 ]
 *
 * L4: The GPE energy functional whose minimization yields the
 *     time-independent GPE: mu*psi = -hbar^2 nabla^2 psi/(2m) + V_ext psi + g|psi|^2 psi
 */
double bec_gpe_energy_functional(const BecOrderParameter *psi,
                                  const BecParameters *params,
                                  const double *V_ext);

/**
 * Chemical potential from expectation value:
 *   mu = (1/N) integral psi* H_GP[psi] d^3r - (g/2N) integral |psi|^4 d^3r
 */
double bec_gpe_chemical_potential(const BecOrderParameter *psi,
                                   const BecParameters *params,
                                   const double *V_ext);

/* ============================================================
 * L5: Split-Step Fourier Method (standard GPE integrator)
 * ============================================================ */

/**
 * Split-step Fourier (SSF) method for real-time GPE evolution.
 *
 * Algorithm:
 *   psi(t+dt) ~ exp(-i V dt/(2hbar))
 *             * F^{-1}[ exp(-i k^2 hbar dt/(2m)) * F[ exp(-i V dt/(2hbar)) psi(t) ] ]
 *
 * Spectral accuracy for kinetic term; 2nd-order in time.
 *
 * References:
 *   - J.A.C. Weideman & B.M. Herbst, J. Comput. Phys. 69, 187 (1987)
 *   - W. Bao et al., J. Comput. Phys. 187, 318 (2003)
 */
int bec_gpe_step_ssf_real(BecOrderParameter *psi,
                           const BecParameters *params,
                           const double *V_ext,
                           double dt, int n_steps,
                           const double *kx, const double *ky,
                           const double *kz);

/**
 * Split-step Fourier method for imaginary time propagation.
 *
 * The substitution t -> -i tau transforms the GPE into a diffusion-like
 * equation. Ground state obtained by evolving in imaginary time
 * and renormalizing: psi converges to the lowest-energy eigenstate.
 *
 * L5: Imaginary time propagation ！ the standard method for finding
 *     the BEC ground state in a given external potential.
 *
 * @return final chemical potential
 */
double bec_gpe_imaginary_time_ground(BecOrderParameter *psi,
                                      const BecParameters *params,
                                      const double *V_ext,
                                      double dt, double tol,
                                      int max_iter,
                                      const double *kx, const double *ky,
                                      const double *kz);

/* ============================================================
 * L6: Thomas-Fermi Approximation
 * ============================================================ */

/**
 * Thomas-Fermi approximation: neglect kinetic energy for large N.
 *
 * mu = V_ext(r) + g n(r)  =>  n(r) = max(0, [mu - V_ext(r)]/g)
 *
 * Valid when N*a_s/a_ho >> 1 (large parameter regime).
 *
 * For harmonic trap V = (m/2)(omega_x^2 x^2 + omega_y^2 y^2 + omega_z^2 z^2):
 *   n(r) = n_0 * max(0, 1 - x^2/R_x^2 - y^2/R_y^2 - z^2/R_z^2)
 *   n_0 = mu/g
 *   R_i = sqrt(2*mu/(m*omega_i^2))
 *   mu = (15^(2/5)/2) * (N*a_s/a_ho)^(2/5) * hbar * omega_bar
 *
 * L6: Thomas-Fermi density profile for large N
 */
int bec_thomas_fermi_profile(const BecParameters *params,
                              double *n0, double *Rx, double *Ry,
                              double *Rz, double *mu);

/**
 * Compute Thomas-Fermi density at r=(x,y,z):
 * n(r) = max(0, n0*(1 - x^2/Rx^2 - y^2/Ry^2 - z^2/Rz^2))
 */
double bec_thomas_fermi_density(double x, double y, double z,
                                 double n0, double Rx, double Ry, double Rz);

/**
 * Fill the order parameter with Thomas-Fermi density.
 */
int bec_initialize_thomas_fermi(BecOrderParameter *psi,
                                 const BecParameters *params,
                                 const double *V_ext);

/* ============================================================
 * L6: Dynamics and Collective Excitations
 * ============================================================ */

/**
 * Simulate free expansion (time-of-flight) after trap release.
 * L6: Time-of-flight imaging ！ the primary experimental probe
 */
int bec_free_expansion(BecOrderParameter *psi,
                        const BecParameters *params,
                        double t_expand, double dt,
                        const double *kx, const double *ky,
                        const double *kz);

/**
 * Compute collective excitation frequencies using linear response.
 * For a BEC in a harmonic trap, the low-lying excitations are:
 *   omega(n_r, l) = omega_ho * (2*n_r^2 + 2*n_r*l + 3*n_r + l)^(1/2)
 *
 * L6: Collective modes of a trapped condensate.
 */
int bec_collective_mode_dispersion(const BecParameters *params,
                                    int n_r, int l, double *omega);

/**
 * Simulate a scissors mode: initial displacement of the condensate
 * along x axis followed by rotation about z.
 */
int bec_scissors_mode(BecOrderParameter *psi,
                       const BecParameters *params,
                       double theta_initial, double dt,
                       int n_steps);

/**
 * Evaluate density at a specific grid point.
 */
double bec_density_at(const BecOrderParameter *psi,
                       size_t i, size_t j, size_t k);

#endif /* BEC_GPE_H */
