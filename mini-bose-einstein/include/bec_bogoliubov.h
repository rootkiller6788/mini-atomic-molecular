#ifndef BEC_BOGOLIUBOV_H
#define BEC_BOGOLIUBOV_H

#include "bec_core.h"

/**
 * bec_bogoliubov.h - Bogoliubov Theory of Elementary Excitations
 *
 * References:
 *   - N.N. Bogoliubov, J. Phys. (USSR) 11, 23 (1947)
 *   - Pethick & Smith, Ch. 8
 *   - Pitaevskii & Stringari, Ch. 6
 */

double bec_bogoliubov_dispersion(double k, double n0, double m, double g);
int bec_bogoliubov_amplitudes(double k, double n0, double m, double g,
                               double *u_k, double *v_k);
double bec_bogoliubov_sound_velocity(double n0, double m, double g);
double bec_landau_critical_velocity(double n0, double m, double g);
double bec_healing_length(double n0, double m, double g);
int bec_bdg_matrix(const BecOrderParameter *psi0,
                    const BecParameters *params,
                    const double *V_ext, double mu,
                    double *BdG, size_t N);
int bec_bdg_diagonalize(const double *BdG, size_t N,
                         double *energies, size_t n_modes, double tol);
double bec_quantum_depletion(double n0, double a_s);
double bec_lhy_chemical_potential(double n0, double g, double a_s);
int bec_dynamic_structure_factor(double k, double n0, double m, double g,
                                  double *Z_k, double *omega);
double bec_static_structure_factor(double k, double n0, double m, double g);
double bec_three_body_loss_rate(const BecOrderParameter *psi, double K3);

#endif /* BEC_BOGOLIUBOV_H */
