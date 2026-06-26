/**
 * spectroscopy_vibronic.h ? Vibrational, Rotational, and Vibronic Spectroscopy
 *
 * Covers: L1 (vibrational modes, rotational levels, Franck-Condon),
 *         L2 (Born-Oppenheimer, normal modes),
 *         L6 (canonical systems: diatomic molecules, harmonic oscillator,
 *             Morse oscillator, rigid rotor)
 *
 * Reference: Herzberg "Molecular Spectra and Molecular Structure"
 *              Vol.I-III (1950, 1945, 1966)
 *            Bernath "Spectra of Atoms and Molecules" (2020)
 *            Hollas "Modern Spectroscopy" (2004) ?5-7
 */

#ifndef SPECTROSCOPY_VIBRONIC_H
#define SPECTROSCOPY_VIBRONIC_H

#include "spectroscopy_core.h"

/* ============================================================
 * L1/L6: Harmonic Oscillator
 *
 * Energy levels: E_v = h ?_e (v + 1/2)    [v = 0,1,2,...]
 * In wavenumbers: G(v) = ?_e (v + 1/2)    [cm^-1]
 *
 * ?_e = (1/2?) sqrt(k/?)
 * where k = force constant [N/m], ? = reduced mass [kg]
 * ============================================================ */

/**
 * harmonic_energy ? harmonic oscillator energy E_v
 * v: vibrational quantum number
 * nu_e: harmonic frequency [Hz]
 */
double harmonic_energy(int v, double nu_e);

/**
 * harmonic_wavenumber ? harmonic term value in cm^-1
 */
double harmonic_wavenumber(int v, double nu_e_cm1);

/**
 * force_constant_from_frequency ? k = (2? ?_e)^2 ?
 */
double force_constant_from_frequency(double nu_e, double reduced_mass);

/**
 * transition_frequency_harmonic ? ?E/h for v?v' transition [Hz]
 * Harmonic: ?E = (v'-v) h ?_e ? ? = (v'-v) ?_e
 * Selection rule: ?v = ?1 (fundamental), overtones ?v>1 forbidden
 *                 in harmonic approximation
 */
double transition_frequency_harmonic(int v_lower, int v_upper, double nu_e);

/* ============================================================
 * L6: Morse Oscillator (Anharmonic)
 *
 * V(R) = D_e [1 - e^{-?(R - R_e)}]^2
 * ? = ?_e sqrt(?/(2 D_e))  (inverse length)
 *
 * Energy levels (Morse 1929):
 *   E_v = h ?_e (v + 1/2) - h ?_e x_e (v + 1/2)^2
 * G(v) = ?_e (v + 1/2) - ?_e x_e (v + 1/2)^2   [cm^-1]
 *
 * Dissociation: maximum v_max where dE/dv ? 0
 *   v_max ? 1/(2 x_e) - 1/2
 *   D_0 = D_e - E_0 (dissociation from v=0)
 *
 * Ref: Morse, Phys. Rev. 34, 57 (1929)
 * ============================================================ */

/**
 * morse_potential ? V(R) [J]
 * R: internuclear distance [m]
 * De, alpha, Re: Morse parameters
 */
double morse_potential(double R, double De, double alpha, double Re);

/**
 * morse_energy ? E_v for Morse oscillator [J]
 * v: vibrational quantum number
 * nu_e: harmonic frequency [Hz]
 * xe: anharmonicity constant (dimensionless)
 * Note: xe = h ?_e / (4 D_e) for Morse oscillator
 */
double morse_energy(int v, double nu_e, double xe);

/**
 * morse_wavenumber ? G(v) in cm^-1
 */
double morse_wavenumber(int v, double nu_e_cm1, double xe);

/**
 * morse_alpha ? compute ? from D_e and ?_e
 */
double morse_alpha(double De, double nu_e, double reduced_mass);

/**
 * morse_dissociation_energy ? D_e from ?_e and x_e
 * D_e = h ?_e / (4 x_e) for Morse oscillator
 */
double morse_dissociation_energy(double nu_e, double xe);

/**
 * morse_v_max ? maximum vibrational quantum number
 * Largest integer v such that E_{v+1} > E_v (i.e., dE/dv > 0)
 */
int morse_v_max(double nu_e, double xe);

/**
 * morse_transition_frequency ? ?E/h for v?v' [Hz]
 * ?E = h?_e[(v'-v) - x_e(v'(v'+1) - v(v+1))]
 */
double morse_transition_frequency(int v_lower, int v_upper,
                                   double nu_e, double xe);

/* ============================================================
 * L1/L6: Rigid Rotor and Non-Rigid Rotor
 *
 * Rigid rotor:
 *   E_J = B J (J+1)      B = ?^2/(2I)    I = ? R_e^2
 *   F(J) = B? J (J+1)     B? = h/(8?^2 c I) [cm^-1]
 *   Selection rule: ?J = ?1
 *   Transition: ? = 2B (J+1)   for J ? J+1
 *
 * Non-rigid rotor (centrifugal distortion):
 *   E_J = B J(J+1) - D J^2 (J+1)^2
 *   F(J) = B? J(J+1) - D? J^2 (J+1)^2
 *
 * Centrifugal distortion constant D ? 4 B^3 / ?_e^2
 * ============================================================ */

/**
 * rotor_energy ? rigid rotor energy E_J [J]
 */
double rotor_energy(int J, double B);

/**
 * rotor_wavenumber ? F(J) in cm^-1
 */
double rotor_wavenumber(int J, double B_cm1);

/**
 * rotor_nr_energy ? non-rigid rotor energy E_J [J]
 */
double rotor_nr_energy(int J, double B, double D_cent);

/**
 * rotor_nr_wavenumber ? non-rigid rotor F(J) in cm^-1
 */
double rotor_nr_wavenumber(int J, double B_cm1, double D_cm1);

/**
 * rotor_constant_B ? rotational constant [J]
 * reduced_mass: [kg], bond_length: [m]
 * B = ?^2 / (2 ? R_e^2)
 */
double rotor_constant_B(double reduced_mass, double bond_length);

/**
 * rotor_B_wavenumber ? B in cm^-1
 */
double rotor_B_wavenumber(double reduced_mass, double bond_length);

/**
 * rotor_transition_frequency ? ? = 2B (J_lower+1) [Hz] for J?J+1 (rigid)
 */
double rotor_transition_frequency(int J_lower, double B);

/**
 * rotor_centrifugal_distortion ? D ? 4 B^3 / ?_e^2 [J]
 */
double rotor_centrifugal_distortion(double B, double nu_e);

/* ============================================================
 * L2/L6: Rovibrational Spectroscopy
 *
 * Combined vibration-rotation energy (Morse + non-rigid rotor):
 *   E_{vJ} = E_v + E_J = h?_e(v+1/2) + B_v J(J+1)
 *
 * where B_v depends on v because Re changes with vibration:
 *   B_v = B_e - ?_e (v + 1/2)
 *   B_e = ?^2/(2? R_e^2)
 *
 * R-branch: ?J = +1, ?_R = ?_0 + 2B(J+1)
 * P-branch: ?J = -1, ?_P = ?_0 - 2B J
 * Q-branch: ?J = 0,  ?_Q = ?_0 (if allowed)
 * ============================================================ */

/**
 * rovibrational_energy ? E(v,J) [J]
 * v: vibrational quantum number
 * J: rotational quantum number
 * nu_e, xe: vibrational parameters
 * B_e, alpha_e, D_e_rot: rotational parameters
 */
double rovibrational_energy(int v, int J, double nu_e, double xe,
                             double B_e, double alpha_e, double D_e_rot);

/**
 * rovibrational_wavenumber ? T(v,J) in cm^-1
 */
double rovibrational_wavenumber(int v, int J,
                                 double nu_e_cm1, double xe,
                                 double B_e_cm1, double alpha_e_cm1,
                                 double D_cm1);

/**
 * B_v ? rotational constant for vibrational level v
 * B_v = B_e - ?_e (v + 1/2)
 */
double B_v(int v, double B_e, double alpha_e);

/**
 * rovibrational_r_branch ? R-branch transition frequency [Hz]
 * (v',J+1) ? (v,J), ?J = +1
 */
double rovibrational_r_branch(int v_lower, int J_lower, int v_upper,
                               double nu_e, double xe,
                               double B_e, double alpha_e, double D_e_rot);

/**
 * rovibrational_p_branch ? P-branch transition frequency [Hz]
 * (v',J-1) ? (v,J), ?J = -1
 */
double rovibrational_p_branch(int v_lower, int J_lower, int v_upper,
                               double nu_e, double xe,
                               double B_e, double alpha_e, double D_e_rot);

/* ============================================================
 * L2: Franck-Condon Principle
 *
 * During an electronic transition, nuclear positions are nearly
 * unchanged (Born-Oppenheimer approximation). The transition
 * probability ? |??_v''|?_v'?|^2 ? the Franck-Condon factor.
 *
 * For displaced harmonic oscillators (same frequency):
 *   |?v''|v'?|^2 = e^{-S} S^{?v} v_<! / v_>! [L_{v_<}^{?v}(S)]^2
 * where S = ? ? (?R_e)^2 / (2?) is the Huang-Rhys factor
 * ?v = |v' - v''|
 * v_< = min(v', v''), v_> = max(v', v'')
 * ============================================================ */

/**
 * huang_rhys_factor ? S parameter for displaced oscillators
 * reduced_mass: [kg]
 * omega: vibrational frequency [rad/s]
 * delta_Re: displacement of equilibrium position [m]
 * Returns: S = ? ? (?R_e)^2 / (2?)
 */
double huang_rhys_factor(double reduced_mass, double omega, double delta_Re);

/**
 * franck_condon_factor ? |?v_lower|v_upper?|^2
 *
 * For harmonic oscillators with equal frequency but displaced origin:
 *   FCF = exp(-S) * S^?v * factorial(v_<) / factorial(v_>)
 *         * [Laguerre_poly(v_<, ?v, S)]^2
 *
 * v_lower, v_upper: vibrational quantum numbers
 * S: Huang-Rhys factor
 * Returns: Franck-Condon factor ? [0, 1]
 */
double franck_condon_factor(int v_lower, int v_upper, double S);

/**
 * franck_condon_array ? compute FCF array for v'' = 0 ? v' = 0..v_max
 * v_max: maximum upper vibrational level
 * S: Huang-Rhys factor
 * fcf: output array [v_max+1] caller-allocated
 */
void franck_condon_array(int v_max, double S, double *fcf);

/* ============================================================
 * L5: Associated Laguerre Polynomial (for FCF)
 * ============================================================ */

/**
 * laguerre_n ? Laguerre polynomial L_n(x)
 * Computed via recurrence: (n+1)L_{n+1} = (2n+1-x)L_n - n L_{n-1}
 */
double laguerre_n(int n, double x);

/**
 * assoc_laguerre ? associated Laguerre polynomial L_n^k(x)
 * Generalized to k?0 using closed form or recurrence.
 */
double assoc_laguerre(int n, int k, double x);

#endif /* SPECTROSCOPY_VIBRONIC_H */
