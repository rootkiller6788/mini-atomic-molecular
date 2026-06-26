/**
 * spectroscopy_zeeman_stark.c ? Zeeman and Stark effect spectroscopy
 *
 * Reference: Condon & Shortley (1935), Griffiths (2018),
 *            Bethe & Salpeter (1957)
 */

#include "spectroscopy_zeeman_stark.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Land? g-Factor
 *
 * g_J = 1 + [J(J+1) + S(S+1) - L(L+1)] / [2J(J+1)]
 *
 * Special cases:
 *   S = 0 ? g_J = 1 (normal Zeeman)
 *   L = 0 ? g_J = 2 (pure spin)
 *   J = 0 ? undefined (no magnetic moment)
 *
 * Ref: Land?, Z. Physik 5, 231 (1921)
 * ============================================================ */

double lande_g_factor(double J, double L, double S)
{
    if (J <= 0.0) return 0.0;  /* J=0 state has no magnetic moment */

    double jj1 = J * (J + 1.0);
    double numerator = jj1 + S * (S + 1.0) - L * (L + 1.0);

    return 1.0 + numerator / (2.0 * jj1);
}

/* ============================================================
 * Zeeman Shifts
 * ============================================================ */

double zeeman_shift_normal(int m_L, double B)
{
    /* ?E = ?_B m_L B
     * Normal Zeeman: singlet states (S=0)
     * m_L ? {-L, -L+1, ..., L}
     * Splitting ?E = ?_B B between adjacent m_L levels */
    return SPEC_MU_B * (double)m_L * B;
}

double zeeman_shift_anomalous(double g_J, double m_J, double B)
{
    /* ?E = g_J ?_B m_J B
     * Anomalous Zeeman: non-singlet states
     * g_J from Land? formula */
    return g_J * SPEC_MU_B * m_J * B;
}

double zeeman_shift_paschen_back(int m_L, double m_S, double B)
{
    /* Paschen-Back regime: L and S uncouple at high field
     * ?E = ?_B (m_L + g_s m_S) B
     * g_s ? 2.002319 (electron spin g-factor)
     *
     * Valid when ?_B B ? ? (spin-orbit coupling constant) */
    double g_s = 2.00231930436256;  /* CODATA 2018 */
    return SPEC_MU_B * ((double)m_L + g_s * m_S) * B;
}

/* ============================================================
 * Zeeman Pattern ? All Components for a Given Transition
 * ============================================================ */

int zeeman_splitting_voigt(double B, double L, double S, double J,
                           double *shifts, int *mJ_vals)
{
    /* For a given term (L,S,J), generate all m_J sublevels.
     * Number of components = 2*J+1 (integer or half-integer) */
    int n_comp = (int)(2.0 * J + 1.0);
    double g_J = lande_g_factor(J, L, S);

    /* Check: is J half-integer or integer? */
    double j2 = 2.0 * J;
    if (fabs(j2 - round(j2)) > 0.01) {
        /* Half-integer J: m_J = -J, -J+1, ..., J */
        /* Number: 2*J+1 = j2+1 */
        n_comp = (int)(j2) + 1;
    }

    for (int i = 0; i < n_comp; i++) {
        double m_J;
        if (fabs(j2 - round(j2)) < 0.01) {
            /* Integer J: m_J = -J + i */
            m_J = -J + (double)i;
        } else {
            /* Half-integer: m_J = -J + i */
            m_J = -J + (double)i;
        }
        mJ_vals[i] = (int)round(2.0 * m_J);  /* store 2*m_J */
        shifts[i] = zeeman_shift_anomalous(g_J, m_J, B);
    }

    return n_comp;
}

/* ============================================================
 * Stark Effect
 * ============================================================ */

double stark_shift_linear_hydrogen(int n, int n1, int n2, double E_field)
{
    /* Linear Stark shift for hydrogen:
     * ?E = (3/2) e a0 n (n1 - n2) E
     *
     * Valid for states with same n, different l (degenerate).
     * Parabolic quantum numbers: n = n1 + n2 + |m| + 1
     *
     * n1, n2 ? {0, 1, ..., n-1}
     *
     * Ref: Bethe & Salpeter ?47
     *      Griffiths ?6.4 */
    return 1.5 * SPEC_E_CHARGE * SPEC_A0 * (double)n
           * (double)(n1 - n2) * E_field;
}

double stark_shift_quadratic(double alpha_pol, double E_field)
{
    /* ?E = -? E? / 2
     * ? = atomic polarizability [C m? / V]
     *
     * For hydrogen ground state (1s):
     *   ? = (9/2) ? 4? ?_0 a_0? ? 8.34?10??? C m? / V
     *
     * For highly excited Rydberg states (n ? 1):
     *   ? ? n? (extremely large polarizability)
     *
     * Ref: Gallagher "Rydberg Atoms" (1994) */
    return -0.5 * alpha_pol * E_field * E_field;
}

double atomic_polarizability_estimate(int n)
{
    /* Approximate polarizability based on hydrogenic scaling
     * ?_n ? (9/2) n? (2n? + 1) ? 4? ?? a?? / 2
     *
     * Simplified: ? ? 4? ?? ? (9/2) n? a?? for large n
     *
     * For ground state (n=1): ? ? 4? ?? ? 9 a??/2 */
    double n2 = (double)(n * n);
    double n4 = n2 * n2;
    double n6 = n4 * n2;

    /* Use known ground state polarizability as anchor */
    double alpha_1s = 7.417 * 1e-41;  /* C m? / V, exact H 1s */

    /* Large-n scaling: ? ? n? approximately */
    return alpha_1s * n6;
}

/* ============================================================
 * Wigner 3j / Clebsch-Gordan for Zeeman Intensities
 *
 * The relative intensity of a Zeeman component (J?J', m?m')
 * for electric dipole radiation is proportional to:
 *
 *   |?J',m'| T_q^(1) |J,m?|? = (2J'+1) |(J 1 J'; m q -m')|?
 *
 * where q = -1 (??), 0 (?), +1 (??)
 *
 * We use the squared Clebsch-Gordan coefficient formulas
 * from Condon & Shortley, Ch. III ?14.
 * ============================================================ */

double zeeman_transition_intensity(double J_lower, double m_lower,
                                    double J_upper, double m_upper)
{
    /* Selection rule check */
    double dJ = J_upper - J_lower;
    if (fabs(dJ) > 1.0001) return 0.0;
    if (fabs(dJ) < 0.0001 && fabs(J_lower) < 0.0001) return 0.0; /* J=0?0 */

    double dm = m_upper - m_lower;
    if (fabs(dm) > 1.0001) return 0.0;

    /* Intensity ? |CG|? between (J_lower, m_lower) and (J_upper, m_upper; 1, dm)
     *
     * For J?J+1 (dJ=+1):
     *   |CG(J,1,J+1; m, q, m+q)|? = ((J+1)? - m?) / ((J+1)(2J+1))
     *     for q = 0 (?): = ((J+1)? - m?) / ((J+1)(2J+1))
     *     for q = ?1: = (J?m+1)(J?m+2) / (2(J+1)(2J+1))
     *
     * For J?J (dJ=0):
     *   |CG(J,1,J; m, q, m+q)|?
     *     for q = 0: = m? / (J(J+1))
     *     for q = ?1: = (J?m)(J?m+1) / (2J(J+1))
     *
     * For J?J-1 (dJ=-1):
     *   |CG(J,1,J-1; m, q, m+q)|?
     *     for q = 0: = (J? - m?) / (J(2J-1))
     *     for q = ?1: = (J?m)(J?m-1) / (2J(2J-1))
     */

    double J1 = J_lower;
    double m1 = m_lower;
    (void)J_upper;
    (void)m_upper;
    int dm_int = (int)round(dm);

    if (dm_int == 0 && fabs(dJ - 1.0) < 0.001) {
        /* J?J+1, ?: ((J1+1)? - m1?) / ((J1+1)(2J1+1)) */
        return ((J1+1.0)*(J1+1.0) - m1*m1) / ((J1+1.0)*(2.0*J1+1.0));
    } else if (dm_int == 0 && fabs(dJ) < 0.001) {
        /* J?J, ?: m? / (J(J+1)) */
        return m1*m1 / (J1*(J1+1.0));
    } else if (dm_int == 0 && fabs(dJ + 1.0) < 0.001) {
        /* J?J-1, ?: (J1? - m1?) / (J1(2J1-1)) */
        return (J1*J1 - m1*m1) / (J1*(2.0*J1-1.0));
    } else if (fabs(dJ - 1.0) < 0.001) {
        /* J?J+1, ?? */
        if (dm_int == 1) {
            return (J1+m1+1.0)*(J1+m1+2.0) / (2.0*(J1+1.0)*(2.0*J1+1.0));
        } else {
            return (J1-m1+1.0)*(J1-m1+2.0) / (2.0*(J1+1.0)*(2.0*J1+1.0));
        }
    } else if (fabs(dJ) < 0.001) {
        /* J?J, ?? */
        if (dm_int == 1) {
            return (J1-m1)*(J1+m1+1.0) / (2.0*J1*(J1+1.0));
        } else {
            return (J1+m1)*(J1-m1+1.0) / (2.0*J1*(J1+1.0));
        }
    } else {
        /* J?J-1, ?? */
        if (dm_int == 1) {
            return (J1-m1)*(J1-m1-1.0) / (2.0*J1*(2.0*J1-1.0));
        } else {
            return (J1+m1)*(J1+m1-1.0) / (2.0*J1*(2.0*J1-1.0));
        }
    }
}

int zeeman_pattern_intensities(double B,
                               double J_lower, double L_lower, double S_lower,
                               double J_upper, double L_upper, double S_upper,
                               int *n_comp, double *frequencies,
                               double *intensities, char *polarization)
{
    double g_lower = lande_g_factor(J_lower, L_lower, S_lower);
    double g_upper = lande_g_factor(J_upper, L_upper, S_upper);
    double dJ = J_upper - J_lower;

    /* Selection rule check */
    if (fabs(dJ) > 1.001) { *n_comp = 0; return 0; }
    if (fabs(dJ) < 0.001 && fabs(J_lower) < 0.001) {
        *n_comp = 0; return 0;
    }

    int n_lower = (int)(2.0 * J_lower) + 1;
    int n_upper = (int)(2.0 * J_upper) + 1;
    /* Adjust for half-integer */
    if (fabs(2.0*J_lower - round(2.0*J_lower)) > 0.01) n_lower++;
    if (fabs(2.0*J_upper - round(2.0*J_upper)) > 0.01) n_upper++;

    int idx = 0;
    for (int i = 0; i < n_lower; i++) {
        double m_lower = -J_lower + (double)i;
        for (int j = 0; j < n_upper; j++) {
            double m_upper = -J_upper + (double)j;
            double dm = m_upper - m_lower;

            /* Selection rule: ?m = 0, ?1 */
            if (fabs(dm) > 1.001) continue;

            double intensity = zeeman_transition_intensity(
                J_lower, m_lower, J_upper, m_upper);

            if (intensity < 1e-15) continue;

            double shift_lower = g_lower * SPEC_MU_B * m_lower * B;
            double shift_upper = g_upper * SPEC_MU_B * m_upper * B;

            /* Frequency shift relative to zero-field line */
            double delta_E = shift_upper - shift_lower;
            double delta_nu = delta_E / SPEC_H_PLANCK;

            frequencies[idx] = delta_nu;
            intensities[idx] = intensity;

            int dm_int = (int)round(dm);
            if (dm_int == 0) polarization[idx] = 'p';       /* ? */
            else if (dm_int == 1) polarization[idx] = '+';  /* ?+ */
            else polarization[idx] = '-';                   /* ?- */

            idx++;
        }
    }

    *n_comp = idx;

    /* Normalize intensities */
    double total = 0.0;
    for (int k = 0; k < idx; k++) total += intensities[k];
    if (total > 0.0) {
        for (int k = 0; k < idx; k++) intensities[k] /= total;
    }

    return idx;
}
