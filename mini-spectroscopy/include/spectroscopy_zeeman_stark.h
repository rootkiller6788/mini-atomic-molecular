/**
 * spectroscopy_zeeman_stark.h ? Zeeman and Stark Effects
 *
 * Covers: L1 (anomalous/normal Zeeman, linear/quadratic Stark),
 *         L4 (perturbation theory for external fields),
 *         L6 (canonical systems: H atom in B/E fields)
 *
 * Reference: Griffiths "Introduction to Quantum Mechanics" (2018) ?6.4, ?6.5
 *            Sobelman "Atomic Spectra and Radiative Transitions" (1996)
 *            Condon & Shortley "Theory of Atomic Spectra" (1935)
 */

#ifndef SPECTROSCOPY_ZEEMAN_STARK_H
#define SPECTROSCOPY_ZEEMAN_STARK_H

#include "spectroscopy_core.h"

/* ============================================================
 * L1: Zeeman Effect ? Splitting in Magnetic Field
 *
 * Hamiltonian: H_Z = ?_B (L + g_s S)?B / ?
 *
 * Normal Zeeman (S=0, singlet states):
 *   ?E = ?_B m_L B
 *
 * Anomalous Zeeman (S?0):
 *   ?E = g_J ?_B m_J B
 *   where g_J = 1 + [J(J+1) + S(S+1) - L(L+1)]/[2J(J+1)]
 *   (Land? g-factor)
 *
 * Paschen-Back regime (strong field, uncouples L and S):
 *   ?E = ?_B (m_L + g_s m_S) B
 *   g_s ? 2.002319304 (electron spin g-factor)
 * ============================================================ */

/**
 * lande_g_factor ? Land? g-factor for total angular momentum J
 * J, L, S: total, orbital, spin angular momentum quantum numbers
 * Returns: g_J dimensionless
 */
double lande_g_factor(double J, double L, double S);

/**
 * zeeman_shift_normal ? normal Zeeman shift [J]
 * m_L: magnetic quantum number (-L..L)
 * B: magnetic field [T]
 */
double zeeman_shift_normal(int m_L, double B);

/**
 * zeeman_shift_anomalous ? anomalous Zeeman shift [J]
 * g_J: Land? g-factor
 * m_J: magnetic quantum number
 * B: magnetic field [T]
 */
double zeeman_shift_anomalous(double g_J, double m_J, double B);

/**
 * zeeman_shift_paschen_back ? Paschen-Back shift [J]
 * m_L, m_S: magnetic quantum numbers
 * B: magnetic field [T]
 */
double zeeman_shift_paschen_back(int m_L, double m_S, double B);

/**
 * zeeman_splitting_voigt ? generate Zeeman multiplet frequencies
 * B: magnetic field [T]
 * L, S, J: quantum numbers of the term
 * shifts: output array [2J+1 values] caller-allocated
 * mJ_vals: output array of m_J values
 * Returns: number of components (2J+1)
 *
 * Ref: Condon & Shortley, Ch. XVI
 */
int zeeman_splitting_voigt(double B, double L, double S, double J,
                           double *shifts, int *mJ_vals);

/* ============================================================
 * L1/L4: Stark Effect ? Splitting in Electric Field
 *
 * Hamiltonian: H_S = -e E?r
 *
 * Linear Stark (degenerate states, e.g., H n=2):
 *   ?E = 3 e a0 n (n_1 - n_2) E / 2  (for hydrogen)
 *   in parabolic coordinates
 *
 * Quadratic Stark (non-degenerate):
 *   ?E = -(1/2) ? E^2
 *   where ? = atomic polarizability [C m^2 / V]
 *
 * Ref: Bethe & Salpeter "Quantum Mechanics of One- and Two-Electron
 *      Atoms" (1957) ?45, ?47
 * ============================================================ */

/**
 * stark_shift_linear_hydrogen ? linear Stark shift for H atom [J]
 * n: principal quantum number
 * n1, n2: parabolic quantum numbers (non-negative, n1+n2 ? n-1)
 *         Also n = n1 + n2 + |m| + 1
 * E_field: electric field [V/m]
 */
double stark_shift_linear_hydrogen(int n, int n1, int n2, double E_field);

/**
 * stark_shift_quadratic ? quadratic Stark shift [J]
 * alpha_pol: polarizability [C m^2 / V]
 * E_field: electric field [V/m]
 * Returns: ?E = -? E^2 / 2
 */
double stark_shift_quadratic(double alpha_pol, double E_field);

/**
 * atomic_polarizability_estimate ? estimate polarizability
 * For ground state hydrogen: ? ? (9/2) a0^3 ? 4? ?0 (in SI)
 * general: ? ? 4? ?0 ? const ? a0^3
 *
 * n: principal quantum number
 * Returns: polarizability [C m^2 / V]
 */
double atomic_polarizability_estimate(int n);

/* ============================================================
 * L6: Zeeman pattern ? intensity rules for ? and ?? transitions
 *
 * Selection rules for electric dipole transitions in B field:
 *   ?m = 0  ? ?-polarized (linear ? B)
 *   ?m = ?1 ? ??-polarized (circular, ? B)
 *   ?J = 0, ?1 (J=0?0 forbidden)
 *   ?L = 0, ?1 (L=0?0 forbidden for one-electron)
 *
 * Relative intensities from Wigner 3j symbols / Condon-Shortley.
 * ============================================================ */

/**
 * zeeman_transition_intensity ? relative intensity of Zeeman component
 * J_lower, m_lower: lower state quantum numbers
 * J_upper, m_upper: upper state quantum numbers
 * Returns: relative intensity (sum of all components = 1)
 *
 * Uses square of Clebsch-Gordan coefficient approximation.
 */
double zeeman_transition_intensity(double J_lower, double m_lower,
                                    double J_upper, double m_upper);

/**
 * zeeman_pattern_intensities ? compute all Zeeman component intensities
 * B: magnetic field (queries only selection rules, field-independent ratios)
 * J_lower, L_lower, S_lower, J_upper, L_upper, S_upper: term quantum numbers
 * n_comp: output number of components
 * frequencies: output frequencies [Hz]
 * intensities: output relative intensities
 * polarization: output char codes ('p'=?, '+'=?+, '-'=?-)
 * Returns: total number of components
 */
int zeeman_pattern_intensities(double B,
                               double J_lower, double L_lower, double S_lower,
                               double J_upper, double L_upper, double S_upper,
                               int *n_comp, double *frequencies,
                               double *intensities, char *polarization);

#endif /* SPECTROSCOPY_ZEEMAN_STARK_H */
