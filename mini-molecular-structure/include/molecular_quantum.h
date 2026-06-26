#ifndef MOLECULAR_QUANTUM_H
#define MOLECULAR_QUANTUM_H

#include <stddef.h>

/** @file molecular_quantum.h
 *  Quantum treatment of molecular vibrations and rotations.
 *  Born-Oppenheimer, harmonic/anharmonic oscillator, rigid rotor,
 *  Franck-Condon factors. */

/* ---- Born-Oppenheimer Approximation ---- */
void born_oppenheimer_energy(double E_el, double T_nuc, double *E_total);
int  bo_approximation_valid(double energy_gap, double vib_energy);

/* ---- Vibrational Quantum Mechanics ---- */
double harmonic_oscillator_energy(double omega_e, int v, double hbar);
double anharmonic_oscillator_energy(double we, double wexe, int v);
double birge_sponer_dissociation(double we, double wexe);
double harmonic_wavefunction(double x, int v, double alpha);
double hermite_polynomial(int n, double x);
double vibrational_partition_function(double theta_v, double T);

/* ---- Rotational Quantum Mechanics ---- */
double rigid_rotor_energy(double B, int J);
double centrifugal_distortion_energy(double B, double D, int J);
double rotational_constant_from_inertia(double I);
double rotational_partition_function(double B, double T, int sigma, int max_J);
int    most_populated_J(double B, double T);

/* ---- Franck-Condon Principle ---- */
double franck_condon_factor_harmonic(double S, int vpp, int vp);
double franck_condon_factor_numerical(
    double (*psi_a)(double, void*), void *pa,
    double (*psi_b)(double, void*), void *pb,
    double xmin, double xmax, int n);

/* ---- Two-Body Reduction ---- */
double reduced_mass(double m1, double m2);
double isotope_shift_frequency(double we_ref, double mu_ref, double mu_iso);

#endif
