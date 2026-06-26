#ifndef MOLECULAR_POTENTIAL_H
#define MOLECULAR_POTENTIAL_H

/** @file molecular_potential.h
 *  Analytical potential energy functions.
 *  Morse, Lennard-Jones, Buckingham, harmonic potentials.
 *  Ref: Morse, Phys. Rev. 34, 57 (1929);
 *       Lennard-Jones, Proc. R. Soc. A 106, 463 (1924) */

double morse_potential(double r, double D_e, double r_e, double a);
double morse_derivative(double r, double D_e, double r_e, double a);
double morse_second_derivative(double r, double D_e, double r_e, double a);
double morse_force_constant(double D_e, double a);
int    morse_bound_states(double D_e, double a, double mu);
double morse_parameter_from_spectroscopy(double omega_e, double D_e, double mu);
double lennard_jones_potential(double r, double epsilon, double sigma);
double buckingham_potential(double r, double A, double B, double C);
double harmonic_potential(double r, double r_e, double k);
double pauling_bond_length(double r_single, double n, double c);
void   lorentz_berthelot(double si, double sj, double ei, double ej, double *so, double *eo);
int    fit_morse_3point(double r1,double r2,double r3,double V1,double V2,double V3,double *De,double *re,double *a);
int    rkr_turning_points(double Ev, double De, double re, double a, double *ri, double *ro);
double potential_rmsd(const double *p1, const double *p2, int n);
#endif
