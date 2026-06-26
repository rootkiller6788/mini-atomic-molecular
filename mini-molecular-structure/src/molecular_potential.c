#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "molecular_potential.h"

#define PI 3.14159265358979323846
#define HBAR 1.054571817e-34
#define C_LIGHT 2.99792458e8
#define AMU_TO_KG 1.66053906660e-27

/* =========================================================================
 * L2: Morse Potential
 * V(r) = D_e * [1 - exp(-a*(r - r_e))]^2
 *
 * Properties:
 *   V(r_e) = 0 (minimum at equilibrium)
 *   V(infinity) = D_e (dissociation limit)
 *   V"(r_e) = 2*D_e*a^2 = k_e (harmonic force constant)
 *   V(3)(r_e) = -6*D_e*a^3 (cubic anharmonicity)
 *
 * The Morse potential is exactly solvable in 1D quantum mechanics.
 * Energy levels: E_v = hbar*omega*(v+1/2) - [hbar*omega*(v+1/2)]^2/(4*D_e)
 * where omega = a*sqrt(2*D_e/mu).
 *
 * Typical Morse parameters:
 *   H2:  D_e=38297 cm-1, r_e=0.741 A, a=1.95 A-1
 *   N2:  D_e=79845 cm-1, r_e=1.098 A, a=2.70 A-1
 *   O2:  D_e=42047 cm-1, r_e=1.208 A, a=2.66 A-1
 *   I2:  D_e=12547 cm-1, r_e=2.666 A, a=1.86 A-1
 * ========================================================================= */

double morse_potential(double r, double D_e, double r_e, double a)
{
    double dx = a * (r - r_e);
    double ex = exp(-dx);
    double bracket = 1.0 - ex;
    return D_e * bracket * bracket;
}

double morse_derivative(double r, double D_e, double r_e, double a)
{
    double dx = a * (r - r_e);
    double ex = exp(-dx);
    return 2.0 * a * D_e * ex * (1.0 - ex);
}

double morse_second_derivative(double r, double D_e, double r_e, double a)
{
    double dx = a * (r - r_e);
    double ex = exp(-dx);
    return 2.0 * a * a * D_e * ex * (2.0 * ex - 1.0);
}

double morse_force_constant(double D_e, double a)
{
    return 2.0 * D_e * a * a;
}

/* =========================================================================
 * L2: Number of Bound States in Morse Potential
 *
 * v_max = floor( sqrt(2*mu*D_e) / (a*hbar) - 1/2 )
 *
 * Unlike the harmonic oscillator (infinite bound states),
 * real anharmonic potentials support finite v_max.
 * This is the correct physical behavior.
 *
 * Example values:
 *   H2 (D_e=7.61e-19 J, a=1.95e10 m-1, mu=8.37e-28 kg): v_max = 14
 *   I2 (D_e=2.49e-19 J, a=1.86e10 m-1, mu=1.05e-25 kg): v_max = 170
 * ========================================================================= */

int morse_bound_states(double D_e, double a, double mu)
{
    if (D_e <= 0.0 || a <= 0.0 || mu <= 0.0) return 0;
    double sqrt_arg = sqrt(2.0 * mu * D_e);
    double vmax = sqrt_arg / (a * HBAR) - 0.5;
    if (vmax < 0.0) return 0;
    return (int)floor(vmax);
}

/* =========================================================================
 * L2: Morse Parameter from Spectroscopic Constants
 *
 * a = omega_e * sqrt( (2*pi^2*c*mu) / (D_e*h) )
 *   = 0.1218 * omega_e * sqrt(mu_amu / D_e_cm1)  [Angstrom^-1]
 *
 * Derivation: from omega_e = (a/pi)*sqrt(D_e/(2*mu)), solve for a.
 * ========================================================================= */

double morse_parameter_from_spectroscopy(double omega_e, double D_e, double mu)
{
    if (D_e <= 0.0 || mu <= 0.0) return 0.0;
    double factor = 2.0 * PI * PI * C_LIGHT * mu;
    double a = omega_e * sqrt(factor / (D_e * 6.62607015e-34));
    return a;
}

/* =========================================================================
 * L2: Lennard-Jones (12-6) Potential
 *
 * V(r) = 4*epsilon * [ (sigma/r)^12 - (sigma/r)^6 ]
 *
 * The r^{-6} term represents London dispersion (induced dipole-induced dipole).
 * The r^{-12} term is a mathematically convenient model for Pauli repulsion.
 * Minimum at r_min = 2^(1/6) * sigma = 1.12246 * sigma, V_min = -epsilon.
 *
 * Common LJ parameters for noble gases (epsilon in kJ/mol, sigma in A):
 *   He: epsilon=0.085, sigma=2.56
 *   Ne: epsilon=0.288, sigma=2.75
 *   Ar: epsilon=1.00,  sigma=3.40
 *   Kr: epsilon=1.39,  sigma=3.60
 *   Xe: epsilon=1.89,  sigma=4.10
 * ========================================================================= */

double lennard_jones_potential(double r, double epsilon, double sigma)
{
    if (r < 1e-30) return 1e100;
    double sr = sigma / r;
    double sr6 = sr * sr * sr * sr * sr * sr;
    double sr12 = sr6 * sr6;
    return 4.0 * epsilon * (sr12 - sr6);
}

/* =========================================================================
 * L2: Buckingham (exp-6) Potential
 *
 * V(r) = A*exp(-B*r) - C/r^6
 *
 * The exponential repulsion is physically more accurate than r^{-12}.
 * However, as r -> 0, V -> -infinity (dominated by -C/r^6).
 * In MD simulations, a safeguard (switch function or spline)
 * must prevent this unphysical behavior at very short distances.
 * ========================================================================= */

double buckingham_potential(double r, double A, double B, double C)
{
    if (r < 1e-30) return 1e100;
    double repulsion = A * exp(-B * r);
    double r6 = r * r * r * r * r * r;
    double dispersion = -C / r6;
    return repulsion + dispersion;
}

/* =========================================================================
 * L2: Harmonic Potential
 *
 * V(r) = (1/2) * k * (r - r_e)^2
 *
 * The simplest model. Exact for infinitesimal displacements.
 * Foundation of normal mode analysis and phonon theory.
 * ========================================================================= */

double harmonic_potential(double r, double r_e, double k)
{
    double dx = r - r_e;
    return 0.5 * k * dx * dx;
}

/* =========================================================================
 * L2: Pauling Bond Length - Bond Order Relationship
 *
 * r_n = r_1 - c * ln(n)
 *
 * Linus Pauling observed that bond length decreases logarithmically
 * with increasing bond order. The constant c depends on the row of
 * the periodic table: c ~ 0.3-0.4 A for first-row elements.
 *
 * Example: C-C single = 1.54 A, C=C double = 1.34 A, C#C triple = 1.20 A
 *          With c = 0.31 A: r_2 = 1.54 - 0.31*ln(2) = 1.33 A
 *                          r_3 = 1.54 - 0.31*ln(3) = 1.20 A
 * ========================================================================= */

double pauling_bond_length(double r_single, double n, double c)
{
    if (n <= 0.0) return r_single;
    return r_single - c * log(n);
}

/* =========================================================================
 * L2: Lorentz-Berthelot Combination Rules
 *
 * sigma_ij = (sigma_ii + sigma_jj) / 2     (arithmetic mean)
 * epsilon_ij = sqrt(epsilon_ii * epsilon_jj) (geometric mean)
 *
 * These are the default combination rules in AMBER, CHARMM, OPLS,
 * and most classical force fields. The geometric mean for epsilon
 * follows from the London dispersion formula E_disp ~ alpha_i*alpha_j/r^6.
 * ========================================================================= */

void lorentz_berthelot(double si, double sj, double ei, double ej,
                       double *sigma_out, double *epsilon_out)
{
    *sigma_out = 0.5 * (si + sj);
    *epsilon_out = sqrt(ei * ej);
}

/* =========================================================================
 * L5: Fit Morse Potential to 3 Ab Initio Points
 *
 * Given 3 energy-distance points, solve for D_e, r_e, a.
 * Method: From V = D_e*(1 - x)^2 where x = exp(-a*(r - r_e)),
 * rearrange to solve quadratic for D_e, then extract r_e and a.
 *
 * Requires: V(r2) is the minimum (V2 < V1 and V2 < V3).
 * ========================================================================= */

int fit_morse_3point(double r1, double r2, double r3,
                     double V1, double V2, double V3,
                     double *De_out, double *re_out, double *a_out)
{
    if (r1 >= r2 || r2 >= r3) return -1;
    if (V2 >= V1 || V2 >= V3) return -1;
    if (V1 <= 0.0 || V3 <= 0.0) return -1;
    *re_out = r2;
    double dr1 = r1 - r2;
    double dr3 = r3 - r2;
    double sqrtV1 = sqrt(V1);
    double sqrtV3 = sqrt(V3);
    double root_term = sqrt(0.5 * (V1 + V3 - 2.0 * sqrtV1 * sqrtV3));
    if (root_term < 1e-30) return -1;
    *De_out = V1 + root_term * root_term;
    if (*De_out < 1e-30) return -1;
    double x1 = sqrt(V1 / (*De_out));
    if (x1 >= 1.0 || x1 <= 0.0) return -1;
    *a_out = -log(1.0 - x1) / (-dr1);
    if (*a_out <= 0.0) return -1;
    return 0;
}

/* =========================================================================
 * L2: RKR Classical Turning Points from Morse Potential
 *
 * For a given vibrational energy E_v, the classical turning points
 * are the positions where V(r) = E_v, i.e., the nuclei momentarily
 * stop and reverse direction.
 *
 * From V(r) = D_e*(1 - exp(-a*(r - r_e)))^2 = E_v:
 *   r = r_e - (1/a)*ln(1 +/- sqrt(E_v/D_e))
 *
 * The inner turning point uses minus, outer uses plus.
 * Valid only for E_v < D_e (bound states).
 *
 * The RKR (Rydberg-Klein-Rees) inversion method generalizes this
 * to reconstruct the full potential curve from experimental
 * spectroscopic data (G(v) and B(v) values).
 * ========================================================================= */

int rkr_turning_points(double E_v, double D_e, double r_e, double a,
                       double *r_inner, double *r_outer)
{
    if (E_v <= 0.0 || E_v >= D_e) return -1;
    double sqrt_ratio = sqrt(E_v / D_e);
    double inner_log = 1.0 - sqrt_ratio;
    double outer_log = 1.0 + sqrt_ratio;
    if (inner_log <= 0.0) return -1;
    *r_inner = r_e - log(inner_log) / a;
    *r_outer = r_e - log(outer_log) / a;
    return 0;
}

/* =========================================================================
 * L5: RMS Difference Between Two Potential Curves
 *
 * RMSD = sqrt( (1/n) * sum_i (V1(r_i) - V2(r_i))^2 )
 *
 * Standard metric for assessing analytical potential fit quality
 * against ab initio electronic structure data. Values < 1 kcal/mol
 * (~350 cm-1) are considered excellent for most applications.
 * ========================================================================= */

double potential_rmsd(const double *pot1, const double *pot2, int n)
{
    if (n <= 0) return 0.0;
    double sum_sq = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = pot1[i] - pot2[i];
        sum_sq += diff * diff;
    }
    return sqrt(sum_sq / n);
}
