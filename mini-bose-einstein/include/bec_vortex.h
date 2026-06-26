#ifndef BEC_VORTEX_H
#define BEC_VORTEX_H

/**
 * bec_vortex.h - Quantum Vortices and Topological Defects in BEC
 *
 * References:
 *   - A.L. Fetter, Rev. Mod. Phys. 81, 647 (2009)
 *   - Pethick & Smith, Ch. 9 "Rotating Condensates"
 *   - Pitaevskii & Stringari, Ch. 5 "Superfluidity"
 *
 * Quantum vortices are topological defects in the condensate phase field.
 * They carry quantized circulation and are the hallmark of superfluidity.
 *
 * L1: Quantized circulation, vortex core structure
 * L2: Topological defects, winding number
 * L3: Vortex lattice formation, Tkachenko modes
 * L6: Vortex in harmonic trap, vortex ring, Kelvin waves
 */

#include "bec_core.h"

/* ============================================================
 * L1/L6: Single Vortex Structure
 * ============================================================ */

/**
 * Imprint a single quantized vortex at position (x0, y0) in the x-y plane.
 * The phase winds by 2*pi*q around the vortex line, where q = +/-1, +/-2, ...
 * is the winding number (topological charge).
 *
 * psi_vortex(r) = psi_0(r) * exp(i * q * atan2(y-y0, x-x0))
 *
 * The density is suppressed to zero at the vortex core on the scale
 * of the healing length xi.
 *
 * @param psi   order parameter (modified in-place)
 * @param x0,y0 vortex line position in x-y plane
 * @param q     winding number (integer, typically +/-1)
 */
int bec_imprint_vortex_line(BecOrderParameter *psi, double x0, double y0,
                             int q);

/**
 * Imprint a vortex ring of radius R in the x-z plane at height y0.
 * Vortex rings are 3D topological excitations that propagate
 * at constant velocity in an unbounded BEC.
 */
int bec_imprint_vortex_ring(BecOrderParameter *psi, double R,
                             double y0, int q);

/**
 * Compute vortex core profile using the exact 2D vortex solution.
 *
 * The steady-state GPE for a straight vortex line reduces to:
 *   -xi^2 (1/r) d/dr (r d(chi)/dr) + chi + chi^3 - chi/r^2 = 0
 *
 * where chi(r) = f(r)/f_0 is the normalized amplitude, with boundary
 * conditions: chi(0)=0, chi(inf)=1.
 *
 * The Pad'e approximant (Pethick & Smith Eq. 9.53):
 *   chi(r) ~ r / sqrt(r^2 + 2*xi^2)
 *
 * @param r          radial distance from vortex core (m)
 * @param xi         healing length (m)
 * @return           normalized density amplitude chi(r)
 */
double bec_vortex_core_profile(double r, double xi);

/**
 * Compute the energy per unit length of a straight vortex line:
 *
 *   E_v/L = (pi * hbar^2 * n0 / m) * ln(1.464 * R_perp / xi)
 *
 * where R_perp is the transverse size of the condensate.
 * This logarithmic dependence is characteristic of 2D superfluids.
 *
 * @param n0       unperturbed condensate density (1/m^3)
 * @param m        atomic mass (kg)
 * @param R_perp   transverse condensate size (m)
 * @param xi       healing length (m)
 * @return         energy per unit length (J/m)
 */
double bec_vortex_energy_per_length(double n0, double m,
                                     double R_perp, double xi);

/* ============================================================
 * L1/L6: Quantized Circulation
 * ============================================================ */

/**
 * Quantized circulation around a closed contour:
 *   Gamma = oint v_s * dl = (h/m) * q
 *
 * where q is the integer winding number. This is the fundamental
 * quantization condition that follows from the single-valuedness
 * of the condensate wave function.
 *
 * L4: Circulation quantization - a direct consequence of the
 *     order parameter being a single-valued complex field.
 *
 * @param psi     order parameter
 * @param x0,y0   center of circular integration path
 * @param R       radius of integration path
 * @param params  BEC parameters
 * @return        circulation Gamma (m^2/s)
 */
double bec_quantized_circulation(const BecOrderParameter *psi,
                                  double x0, double y0, double R,
                                  const BecParameters *params);

/**
 * Detect vortices in the phase field by computing winding number
 * around each plaquette (smallest closed loop in the grid).
 * Returns the number of detected vortices.
 *
 * @param psi       order parameter with phase computed
 * @param vortices  2D array of winding numbers (size nx*ny)
 */
int bec_detect_vortices(const BecOrderParameter *psi, int *vortices);

/* ============================================================
 * L6: Vortex Lattice
 * ============================================================ */

/**
 * Generate a triangular (Abrikosov) vortex lattice.
 *
 * In a rotating BEC, vortices arrange in a triangular lattice
 * with lattice constant a_v determined by the rotation frequency Omega:
 *   a_v = sqrt(2*hbar/(sqrt(3)*m*Omega))
 *
 * This minimizes the free energy in the rotating frame and is
 * directly analogous to flux-line lattices in type-II superconductors.
 *
 * L6: Vortex lattice - key observable in rotating BEC experiments
 * L8: Melting of vortex lattice, vortex liquid phase
 *
 * @param psi           order parameter (modified in-place)
 * @param params        BEC parameters
 * @param n_vortices    number of vortices to place
 * @param omega_rot     rotation frequency (rad/s)
 */
int bec_vortex_lattice(BecOrderParameter *psi,
                        const BecParameters *params,
                        int n_vortices, double omega_rot);

/**
 * Compute Tkachenko mode frequency for a triangular vortex lattice.
 * The Tkachenko mode is a transverse elastic shear wave of the
 * vortex lattice:
 *   omega_T(k) ~ sqrt(Omega * hbar * k^2 / (2*m))
 *
 * @param k          wavenumber
 * @param omega_rot  rotation frequency
 * @param params     BEC parameters
 * @return           Tkachenko mode frequency
 */
double bec_tkachenko_frequency(double k, double omega_rot,
                                const BecParameters *params);

/* ============================================================
 * L6: Solitons in BEC
 * ============================================================ */

/**
 * Imprint a dark soliton at position x0 in a 1D or quasi-1D BEC.
 * Dark solitons are localized density depressions with a phase jump:
 *
 *   psi_s(x) = sqrt(n0) * [i*beta + gamma*tanh((x-x0)/(sqrt(2)*xi))]
 *
 * where beta = v/c_s, gamma = sqrt(1 - beta^2), v is the soliton velocity.
 * For a stationary (black) soliton: v=0, beta=0, phase jump = pi.
 *
 * L6: Dark soliton - the fundamental 1D nonlinear excitation
 *
 * @param psi   order parameter (1D, modified in-place)
 * @param x0    soliton position (m)
 * @param v     soliton velocity (m/s)
 * @param params BEC parameters (n0 derived from psi)
 */
int bec_imprint_dark_soliton(BecOrderParameter *psi, double x0, double v,
                              const BecParameters *params);

/**
 * Imprint a bright soliton in an attractive BEC (a_s < 0).
 * For g < 0, the nonlinearity is focusing, and the soliton is
 * a localized density peak:
 *
 *   psi_s(x) = sqrt(N_s/(2*xi_s)) * sech((x-x0)/xi_s)
 *
 * where xi_s = hbar^2/(m*|g|*N_s) is the soliton width.
 *
 * L6: Bright soliton - matter-wave soliton
 */
int bec_imprint_bright_soliton(BecOrderParameter *psi, double x0,
                                double N_s, const BecParameters *params);

/**
 * Compute the dark soliton energy in 1D:
 *   E_s = (4/3) * hbar * n0 * c_s * gamma^3
 *
 * The soliton behaves like a particle with negative effective mass
 * in the presence of a harmonic trap.
 */
double bec_dark_soliton_energy(double n0, double c_s, double v);

/**
 * Compute the soliton width (healing length for dark soliton):
 *   w_s = xi / gamma = xi / sqrt(1 - v^2/c_s^2)
 *
 * The soliton Lorentz-contracts as its velocity approaches c_s.
 */
double bec_soliton_width(double xi, double v, double c_s);

/**
 * Imprint a phase step (Josephson-like) across a barrier.
 * Used to study quantum tunneling and Josephson oscillations
 * in double-well potentials.
 *
 * @param psi      order parameter
 * @param x_barrier barrier position
 * @param delta_phi initial phase difference across barrier
 */
int bec_imprint_phase_step(BecOrderParameter *psi,
                            double x_barrier, double delta_phi);

#endif /* BEC_VORTEX_H */
