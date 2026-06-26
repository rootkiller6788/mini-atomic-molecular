/**
 * @file example_zeeman.c
 * @brief Zeeman and Stark Effects — External Field Splitting
 *
 * Demonstrates the interaction of atomic states with external magnetic fields
 * (Zeeman effect, normal and anomalous; Paschen-Back regime) and electric
 * fields (Stark effect, linear for hydrogen, quadratic for others).
 * Includes Landé g-factors, magnetic sublevel energies, polarizability,
 * and hydrogen Stark manifold diagonalization.
 */

#include "atomic_structure.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("===============================================================\n");
    printf("  Zeeman and Stark Effects — Atoms in External Fields\n");
    printf("===============================================================\n\n");

    /* ---- L4: Landé g-Factors ---- */
    printf("--- Landé g-Factors ---\n");
    printf("Term            L    S    J    g_J\n");
    printf("-------------------------------------\n");
    struct { const char *name; int two_L, two_S, two_J; } states[] = {
        {"¹S_0",          0, 0, 0},
        {"²S_{1/2}",      0, 1, 1},
        {"²P_{1/2}",      2, 1, 1},
        {"²P_{3/2}",      2, 1, 3},
        {"³P_0",          2, 2, 0},
        {"³P_1",          2, 2, 2},
        {"³P_2",          2, 2, 4},
        {"³D_1",          4, 2, 2},
        {"³D_2",          4, 2, 4},
        {"³D_3",          4, 2, 6},
    };
    for (int i = 0; i < 10; i++) {
        double g = as_lande_g_factor(states[i].two_L, states[i].two_S,
                                      states[i].two_J);
        printf("%-14s  %d/2  %d/2  %d/2  %8.4f\n",
               states[i].name,
               states[i].two_L, states[i].two_S,
               states[i].two_J, g);
    }

    /* ---- L6: Anomalous Zeeman Effect for Na D2 (²P_{3/2} → ²S_{1/2}) ---- */
    printf("\n--- Anomalous Zeeman: Na D2 Line (²P_{3/2} → ²S_{1/2}) at B=1T ---\n");

    double B = 1.0;  /* Tesla */
    as_zeeman_splitting *lower = as_zeeman_compute(0, 1, 1, B);  /* ²S_{1/2} */
    as_zeeman_splitting *upper = as_zeeman_compute(2, 1, 3, B);  /* ²P_{3/2} */

    if (lower) {
        printf("Lower state (²S_{1/2}, g=%.4f):\n", lower->g_Lande);
        for (int i = 0; i < lower->n_components; i++) {
            printf("  m_J = %+4.1f  ΔE = %+10.8f eV\n",
                   lower->m_J_values[i], lower->energy_shifts[i]);
        }
        as_zeeman_free(lower);
    }

    if (upper) {
        printf("Upper state (²P_{3/2}, g=%.4f):\n", upper->g_Lande);
        for (int i = 0; i < upper->n_components; i++) {
            printf("  m_J = %+4.1f  ΔE = %+10.8f eV\n",
                   upper->m_J_values[i], upper->energy_shifts[i]);
        }
        as_zeeman_free(upper);
    }

    /* Transition energies (Δm_J = -1, 0, +1) */
    printf("\nAllowed transitions (Δm_J):\n");
    double shifts_lower[2] = {0.0, 0.0}; /* ²S_{1/2}: m_J = ±1/2 */
    lower = as_zeeman_compute(0, 1, 1, B);
    if (lower) {
        shifts_lower[0] = lower->energy_shifts[0]; /* m_J = +1/2 */
        shifts_lower[1] = lower->energy_shifts[1]; /* m_J = -1/2 */
        as_zeeman_free(lower);
    }

    double shifts_upper[4] = {0, 0, 0, 0};
    upper = as_zeeman_compute(2, 1, 3, B);
    if (upper) {
        for (int i = 0; i < upper->n_components; i++) shifts_upper[i] = upper->energy_shifts[i];
        as_zeeman_free(upper);
    }

    printf("  Δm_J = +1 (σ⁺): %.8f eV\n",
           shifts_upper[0] - shifts_lower[0]);  /* m_J=-1/2 → m_J=-3/2? */
    printf("  Δm_J =  0 (π):  %.8f eV\n",
           shifts_upper[1] - shifts_lower[0]);
    printf("  Δm_J = -1 (σ⁻): %.8f eV\n",
           shifts_upper[2] - shifts_lower[0]);

    /* ---- L6: Normal Zeeman Effect ---- */
    printf("\n--- Normal Zeeman Triplet (B=1T) ---\n");
    double norm_shifts[3];
    as_normal_zeeman_triplet(B, norm_shifts);
    printf("σ⁻: ΔE = %+10.8f eV\n", norm_shifts[0]);
    printf("π:  ΔE = %+10.8f eV\n", norm_shifts[1]);
    printf("σ⁺: ΔE = %+10.8f eV\n", norm_shifts[2]);
    printf("Splitting: %.8f eV = %.2f cm⁻¹ = %.2f GHz\n",
           norm_shifts[2] - norm_shifts[0],
           (norm_shifts[2] - norm_shifts[0]) * 8065.544,
           (norm_shifts[2] - norm_shifts[0]) * AS_E_CHARGE / AS_H / 1e9);

    /* ---- L4: Paschen-Back Effect ---- */
    printf("\n--- Paschen-Back Effect (B=100T, strong field) ---\n");
    printf("State (m_L, m_S)    ΔE [eV]\n");
    printf("----------------------------\n");
    double zeta_2p = as_spin_orbit_constant(1, 2, 1);
    int m_L_vals[] = {-1, 0, 1};
    int m_S_vals[] = {-1, 1};  /* 2*m_S */
    for (int iml = 0; iml < 3; iml++) {
        for (int ims = 0; ims < 2; ims++) {
            double pb = as_paschen_back_shift(m_L_vals[iml], m_S_vals[ims],
                                               100.0, zeta_2p);
            printf("(%+d, %+d/2)         %+10.8f\n",
                   m_L_vals[iml], m_S_vals[ims], pb);
        }
    }

    /* ---- L6: Stark Effect — Polarizability ---- */
    printf("\n--- Atomic Polarizabilities (quadratic Stark effect) ---\n");
    printf("State      α [a.u.]\n");
    printf("--------------------\n");
    struct { int n, l; const char *name; } polar_states[] = {
        {1, 0, "H 1s"}, {2, 0, "H 2s"}, {2, 1, "H 2p"},
        {3, 0, "H 3s"}, {3, 1, "H 3p"}, {3, 2, "H 3d"},
        {4, 0, "H 4s"}, {5, 0, "H 5s"},
    };
    for (int i = 0; i < 8; i++) {
        double alpha = as_hydrogenic_polarizability(1, polar_states[i].n,
                                                      polar_states[i].l);
        printf("%-10s  %12.2f\n", polar_states[i].name, alpha);
    }
    printf("\n→ Polarizability grows rapidly with n (∝ n⁷ for high n)\n");

    /* Stark shift example */
    printf("\nStark shift for H 1s at E = 10⁷ V/m:\n");
    printf("  α(1s) ≈ 4.5 a.u.\n");
    double E_field = 1e7;
    double delta_E = as_quadratic_stark_shift(1, 0, E_field);
    printf("  ΔE = %.4e eV = %.2f cm⁻¹\n", delta_E,
           delta_E * 8065.544);

    /* ---- L6: Hydrogen Linear Stark Effect (n=2 manifold) ---- */
    printf("\n--- Hydrogen Linear Stark Effect (n=2, E=10⁷ V/m) ---\n");
    double stark_ev[16];
    int n_states = as_hydrogen_linear_stark(2, E_field, stark_ev, 16);
    printf("%d states in n=2 manifold:\n", n_states);
    for (int i = 0; i < n_states; i++) {
        printf("  E_%d = %+10.6f eV\n", i + 1, stark_ev[i]);
    }
    printf("\n→ Linear Stark splitting ∝ E (unlike quadratic ∝ E²)\n");
    printf("  Non-zero because n=2 has degenerate opposite-parity states (2s, 2p)\n");

    /* ---- n=3 manifold for comparison ---- */
    printf("\n--- Hydrogen Linear Stark Effect (n=3, E=10⁷ V/m) ---\n");
    n_states = as_hydrogen_linear_stark(3, E_field, stark_ev, 16);
    printf("%d states in n=3 manifold (9 non-zero, structure by |m| blocks):\n", n_states);
    for (int i = 0; i < n_states; i++) {
        printf("  E_%d = %+10.6f eV", i + 1, stark_ev[i]);
        if (i < n_states - 1)
            printf("  gap = %.6f eV", stark_ev[i] - stark_ev[i+1]);
        printf("\n");
    }

    printf("\n===============================================================\n");
    printf("  Zeeman/Stark effects example complete.\n");
    printf("===============================================================\n");
    return 0;
}
