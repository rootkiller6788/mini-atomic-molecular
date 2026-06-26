/**
 * spectroscopy_vibronic.c ? Vibrational, Rotational, and Vibronic Spectroscopy
 *
 * Implementations: harmonic & Morse oscillator, rigid & non-rigid rotor,
 *                  rovibrational transitions, Franck-Condon factors.
 *
 * Reference: Herzberg Vol.I (1950), Bernath (2020), Hollas (2004)
 */

#include "spectroscopy_vibronic.h"
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Harmonic Oscillator
 * ============================================================ */

double harmonic_energy(int v, double nu_e)
{
    /* E_v = h ?_e (v + 1/2) */
    return SPEC_H_PLANCK * nu_e * ((double)v + 0.5);
}

double harmonic_wavenumber(int v, double nu_e_cm1)
{
    /* G(v) = ?_e (v + 1/2) [cm??]
     * ?_e = ?_e / c (in wavenumbers) */
    return nu_e_cm1 * ((double)v + 0.5);
}

double force_constant_from_frequency(double nu_e, double reduced_mass)
{
    /* k = (2? ?_e)? ?
     * For diatomic molecules:
     *   H?:  ?_e ? 1.32?10?? Hz (4401 cm??), k ? 575 N/m
     *   N?:  ?_e ? 7.07?10?? Hz (2359 cm??), k ? 2295 N/m
     *   I?:  ?_e ? 6.42?10?? Hz (214 cm??), k ? 172 N/m */
    double omega = 2.0 * M_PI * nu_e;
    return omega * omega * reduced_mass;
}

double transition_frequency_harmonic(int v_lower, int v_upper, double nu_e)
{
    /* ?E/h = (v_upper - v_lower) * ?_e
     * Harmonic selection rule: ?v = ?1 only for IR-active modes */
    int dv = v_upper - v_lower;
    return (double)dv * nu_e;
}

/* ============================================================
 * Morse Oscillator (Morse, 1929)
 *
 * V(R) = D_e [1 - exp(-?(R - R_e))]?
 *
 * The Schr?dinger equation for this potential is exactly solvable.
 * Energy eigenvalues:
 *   E_v = h ?_e (v + 1/2) - [h ?_e (v + 1/2)]? / (4 D_e)
 *        = h ?_e (v + 1/2) - h ?_e x_e (v + 1/2)?
 * where x_e = h ?_e / (4 D_e) is the anharmonicity constant.
 *
 * The maximum vibrational quantum number:
 *   v_max = floor(1/(2x_e) - 1/2)
 *
 * D_0 = D_e - E_0 = D_e - h?_e/2 + h?_e x_e/4
 * ============================================================ */

double morse_potential(double R, double De, double alpha, double Re)
{
    double arg = -alpha * (R - Re);
    double exp_term = exp(arg);
    double factor = 1.0 - exp_term;
    return De * factor * factor;
}

double morse_energy(int v, double nu_e, double xe)
{
    /* E_v = h ?_e (v + 1/2) - h ?_e x_e (v + 1/2)?
     * where xe = ?_e x_e / ?_e is dimensionless anharmonicity */
    double vph = (double)v + 0.5;
    return SPEC_H_PLANCK * nu_e * vph * (1.0 - xe * vph);
}

double morse_wavenumber(int v, double nu_e_cm1, double xe)
{
    double vph = (double)v + 0.5;
    return nu_e_cm1 * vph * (1.0 - xe * vph);
}

double morse_alpha(double De, double nu_e, double reduced_mass)
{
    /* ? = 2? ?_e ?(? / (2 D_e))
     * This is derived from matching the harmonic term in
     * the Taylor expansion of V(R) about Re:
     *   V''(Re) = 2 D_e ?? = k = (2? ?_e)? ?
     * ? ? = 2? ?_e ?(? / (2 D_e)) */
    double omega = 2.0 * M_PI * nu_e;
    return omega * sqrt(reduced_mass / (2.0 * De));
}

double morse_dissociation_energy(double nu_e, double xe)
{
    /* D_e = h ?_e / (4 x_e)
     * Derived from the condition E_{v_max+1} ? E_{v_max} */
    if (xe <= 0.0) return INFINITY;
    return SPEC_H_PLANCK * nu_e / (4.0 * xe);
}

int morse_v_max(double nu_e, double xe)
{
    (void)nu_e;  /* v_max depends only on anharmonicity x_e */
    /* Largest v such that E_{v+1} > E_v
     * v_max = floor(1/(2x_e) - 1/2) */
    if (xe <= 0.0) return 1000000;  /* harmonic limit */
    return (int)floor(0.5 / xe - 0.5);
}

double morse_transition_frequency(int v_lower, int v_upper,
                                   double nu_e, double xe)
{
    /* ?E = h ?_e [(v'-v) - x_e (v'(v'+1) - v(v+1))] */
    double E_lower = ((double)v_lower + 0.5)
                     * (1.0 - xe * ((double)v_lower + 0.5));
    double E_upper = ((double)v_upper + 0.5)
                     * (1.0 - xe * ((double)v_upper + 0.5));
    return nu_e * (E_upper - E_lower);
}

/* ============================================================
 * Rigid and Non-Rigid Rotor
 * ============================================================ */

double rotor_energy(int J, double B)
{
    /* E_J = B J (J+1)  where B = ??/(2I) */
    return B * (double)J * ((double)J + 1.0);
}

double rotor_wavenumber(int J, double B_cm1)
{
    return B_cm1 * (double)J * ((double)J + 1.0);
}

double rotor_nr_energy(int J, double B, double D_cent)
{
    /* Non-rigid: E_J = B J(J+1) - D J?(J+1)? */
    double jj1 = (double)J * ((double)J + 1.0);
    return B * jj1 - D_cent * jj1 * jj1;
}

double rotor_nr_wavenumber(int J, double B_cm1, double D_cm1)
{
    double jj1 = (double)J * ((double)J + 1.0);
    return B_cm1 * jj1 - D_cm1 * jj1 * jj1;
}

double rotor_constant_B(double reduced_mass, double bond_length)
{
    /* B = ?? / (2 I) = ?? / (2 ? R_e?)  [J] */
    double I_moment = reduced_mass * bond_length * bond_length;
    return (SPEC_HBAR * SPEC_HBAR) / (2.0 * I_moment);
}

double rotor_B_wavenumber(double reduced_mass, double bond_length)
{
    /* B? = h / (8?? c I)  [cm??]
     * Conversion: B[J] = 100 * h * c * B?[cm??] */
    double I_moment = reduced_mass * bond_length * bond_length;
    return SPEC_H_PLANCK / (8.0 * M_PI * M_PI * SPEC_C_LIGHT * I_moment
                            * 0.01);  /* divide by 100 to get cm?? */
}

double rotor_transition_frequency(int J_lower, double B)
{
    /* ?J = +1: ? = 2B (J_lower + 1) / h */
    return 2.0 * B * ((double)J_lower + 1.0) / SPEC_H_PLANCK;
}

double rotor_centrifugal_distortion(double B, double nu_e)
{
    /* D ? 4 B? / ?_e?  (for diatomic molecules)
     * More precisely: D = 4 B? / ?_e? (angular frequency)
     * where ?_e = 2? ?_e */
    double omega_e = 2.0 * M_PI * nu_e;
    return 4.0 * B * B * B / (omega_e * omega_e);
}

/* ============================================================
 * Rovibrational Transitions
 * ============================================================ */

double B_v(int v, double B_e, double alpha_e)
{
    /* B_v = B_e - ?_e (v + 1/2)
     * ?_e accounts for the change in average bond length
     * with vibrational excitation */
    return B_e - alpha_e * ((double)v + 0.5);
}

double rovibrational_energy(int v, int J, double nu_e, double xe,
                             double B_e, double alpha_e, double D_e_rot)
{
    double E_vib = morse_energy(v, nu_e, xe);
    double Bv = B_v(v, B_e, alpha_e);
    double E_rot = rotor_nr_energy(J, Bv, D_e_rot);
    return E_vib + E_rot;
}

double rovibrational_wavenumber(int v, int J,
                                 double nu_e_cm1, double xe,
                                 double B_e_cm1, double alpha_e_cm1,
                                 double D_cm1)
{
    double G_v = morse_wavenumber(v, nu_e_cm1, xe);
    double Bv = B_v(v, B_e_cm1, alpha_e_cm1);
    double F_J = rotor_nr_wavenumber(J, Bv, D_cm1);
    return G_v + F_J;
}

double rovibrational_r_branch(int v_lower, int J_lower, int v_upper,
                               double nu_e, double xe,
                               double B_e, double alpha_e, double D_e_rot)
{
    /* R-branch: (v', J'=J_lower+1) ? (v'', J_lower), ?J = +1 */
    int J_upper = J_lower + 1;
    double E_lower = rovibrational_energy(v_lower, J_lower,
                          nu_e, xe, B_e, alpha_e, D_e_rot);
    double E_upper = rovibrational_energy(v_upper, J_upper,
                          nu_e, xe, B_e, alpha_e, D_e_rot);
    return (E_upper - E_lower) / SPEC_H_PLANCK;
}

double rovibrational_p_branch(int v_lower, int J_lower, int v_upper,
                               double nu_e, double xe,
                               double B_e, double alpha_e, double D_e_rot)
{
    /* P-branch: (v', J'=J_lower-1) ? (v'', J_lower), ?J = -1 */
    int J_upper = J_lower - 1;
    if (J_upper < 0) return 0.0;  /* no P(0) line */
    double E_lower = rovibrational_energy(v_lower, J_lower,
                          nu_e, xe, B_e, alpha_e, D_e_rot);
    double E_upper = rovibrational_energy(v_upper, J_upper,
                          nu_e, xe, B_e, alpha_e, D_e_rot);
    return (E_upper - E_lower) / SPEC_H_PLANCK;
}

/* ============================================================
 * Franck-Condon Factors
 *
 * For two harmonic oscillators with the same frequency ? but
 * displaced equilibrium positions (?R_e), the FCF is:
 *
 *   |?v''|v'?|? = exp(-S) S^{?v} (v_</v_>!) [L_{v_<}^{?v}(S)]?
 *
 * where:
 *   S = ? ? (?R_e)? / (2?)  (Huang-Rhys factor, dimensionless)
 *   ?v = |v' - v''|
 *   v_< = min(v', v''), v_> = max(v', v'')
 *   L_n^k(x) = associated Laguerre polynomial
 *
 * This follows from the displacement operator:
 *   |v'? = exp(-S/2) ?_k (?S)^k/?k! |v'' + k?
 *
 * Ref: Iachello & Ibrahim, J. Phys. Chem. A 102, 9427 (1998)
 *      Hutchisson, Phys. Rev. 36, 410 (1930)
 * ============================================================ */

double huang_rhys_factor(double reduced_mass, double omega, double delta_Re)
{
    /* S = ? ? (?R_e)? / (2 ?)
     * S ? 1: weak electron-phonon coupling (sharp spectra)
     * S > 1: strong coupling (broad, phonon-sideband spectra) */
    return reduced_mass * omega * delta_Re * delta_Re
           / (2.0 * SPEC_HBAR);
}

/* ============================================================
 * Associated Laguerre Polynomials
 *
 * L_n(x) satisfies: x L_n'' + (1-x) L_n' + n L_n = 0
 * Recurrence: (n+1) L_{n+1} = (2n+1-x) L_n - n L_{n-1}
 *
 * Associated: L_n^k(x) = (-1)^k (d^k/dx^k) L_{n+k}(x)
 * For FCF, we need L_n^k where k = ?v for v_<?v_> transitions.
 *
 * Closed form: L_n^k(x) = ?_{m=0}^n (-1)^m (n+k)!/((n-m)!(k+m)!m!) x^m
 * ============================================================ */

double laguerre_n(int n, double x)
{
    if (n == 0) return 1.0;
    if (n == 1) return 1.0 - x;

    double L_nm2 = 1.0;          /* L_0 */
    double L_nm1 = 1.0 - x;      /* L_1 */
    double L_n = 1.0 - x;        /* initialized for safety (n=1) */

    for (int i = 2; i <= n; i++) {
        double ni = (double)i;
        /* (i) L_i = (2i-1-x) L_{i-1} - (i-1) L_{i-2} */
        L_n = ((2.0 * ni - 1.0 - x) * L_nm1 - (ni - 1.0) * L_nm2) / ni;
        L_nm2 = L_nm1;
        L_nm1 = L_n;
    }

    return L_n;
}

double assoc_laguerre(int n, int k, double x)
{
    /* L_n^k(x) = ?_{m=0}^n (-1)^m binom(n+k, n-m) x^m / m!
     *
     * For numerical stability with large n, use the sum over m.
     * binom(n+k, n-m) = (n+k)! / ((n-m)! (k+m)!) */

    double sum = 0.0;
    double term = 1.0;  /* m=0: binom(n+k, n) = (n+k)!/(n! k!) */

    /* Compute binom(n+k, n) = binom(n+k, k) for m=0 */
    double binom_nk_n = 1.0;
    /* binom(n+k, n) = ?_{i=1}^k (n+i)/i */
    for (int i = 1; i <= k; i++) {
        binom_nk_n *= (double)(n + i) / (double)i;
    }

    term = binom_nk_n;
    sum = term;

    for (int m = 1; m <= n; m++) {
        /* term(m) = term(m-1) * (-x) * (n-m+1) / (m * (k+m)) */
        term *= (-x) * (double)(n - m + 1)
                / ((double)m * (double)(k + m));
        sum += term;

        /* Early termination for large n (series convergence) */
        if (fabs(term) < 1e-15 * fabs(sum)) break;
    }

    return sum;
}

/* ============================================================
 * Franck-Condon Factor Computation
 * ============================================================ */

double franck_condon_factor(int v_lower, int v_upper, double S)
{
    /* |?v_lower|v_upper?|? for displaced harmonic oscillators */
    int v_min = (v_lower < v_upper) ? v_lower : v_upper;
    int v_max = (v_lower > v_upper) ? v_lower : v_upper;
    int dv = v_max - v_min;

    if (S == 0.0) {
        /* No displacement: FCF = ?_{v_lower, v_upper} */
        return (v_lower == v_upper) ? 1.0 : 0.0;
    }

    /* Compute ratio of factorials: v_min! / v_max! */
    double factorial_ratio = 1.0;
    for (int i = v_min + 1; i <= v_max; i++) {
        factorial_ratio /= (double)i;
    }

    /* Associated Laguerre: L_{v_min}^{dv}(S) */
    double L = assoc_laguerre(v_min, dv, S);

    /* FCF = exp(-S) * S^dv * (v_min! / v_max!) * [L_{v_min}^{dv}(S)]? */
    double exp_S = exp(-S);
    double S_pow = pow(S, (double)dv);

    return exp_S * S_pow * factorial_ratio * L * L;
}

void franck_condon_array(int v_max, double S, double *fcf)
{
    /* Compute FCF for v'' = 0 ? v' = 0..v_max
     * This is the most important case for absorption spectroscopy
     * from the ground vibrational state. */
    for (int vp = 0; vp <= v_max; vp++) {
        fcf[vp] = franck_condon_factor(0, vp, S);
    }
}
