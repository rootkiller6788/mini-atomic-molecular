/**
 * @example example_rabi.c
 * @brief Rabi Oscillations Simulation
 *
 * Demonstrates coherent two-level dynamics: resonant Rabi oscillations,
 * detuned excitation, and visualization of the Bloch vector evolution.
 *
 * L4 - Rabi formula, L6 - Two-level system, L7 - Coherent control
 */
#include "ultrafast.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf(" Example 1: Rabi Oscillations\n");
    printf("========================================\n\n");

    /* Physical parameters */
    double transition_dipole = 1.0;   /* Atomic units */
    double e_field = 0.1;              /* Atomic units */
    double omega_rabi = ud_rabi_frequency(transition_dipole, e_field);
    double t_rabi = 2.0 * M_PI / omega_rabi;

    printf("Transition dipole: %.3f au\n", transition_dipole);
    printf("Electric field:    %.3f au\n", e_field);
    printf("Rabi frequency:    %.4f au (%.2f THz in SI)\n",
           omega_rabi, omega_rabi / UD_T_ATOMIC / 1e12);
    printf("Rabi period:       %.4f au (%.2f fs)\n",
           t_rabi, ud_au_to_fs(t_rabi));

    printf("\n--- Resonant Rabi Oscillations ---\n");
    printf("  t/T_rabi    P_ground    P_excited\n");
    printf("  --------    --------    ---------\n");

    int n_points = 41;
    for (int i = 0; i < n_points; i++) {
        double t = t_rabi * i / (n_points - 1);
        double pe = ud_rabi_population_excited(t, omega_rabi, 0.0);
        double pg = 1.0 - pe;
        if (i % 4 == 0) {
            printf("  %8.3f   %8.4f    %8.4f\n", t / t_rabi, pg, pe);
        }
    }

    printf("\n--- Detuned Rabi Oscillations (delta = Omega_R) ---\n");
    double detuning = omega_rabi;
    double omega_eff = ud_rabi_effective_frequency(omega_rabi, detuning);
    double pe_max = (omega_rabi / omega_eff) * (omega_rabi / omega_eff);
    printf("Effective Rabi freq: %.4f au\n", omega_eff);
    printf("Maximum excitation:  %.4f (%.1f%%)\n", pe_max, pe_max * 100);
    printf("  t/T_eff     P_ground    P_excited\n");
    printf("  -------     --------    ---------\n");

    double t_eff = 2.0 * M_PI / omega_eff;
    for (int i = 0; i < n_points; i++) {
        double t = t_eff * i / (n_points - 1);
        double pe = ud_rabi_population_excited(t, omega_rabi, detuning);
        if (i % 4 == 0) {
            printf("  %8.3f    %8.4f    %8.4f\n", t / t_eff, 1.0 - pe, pe);
        }
    }

    printf("\n--- Bloch Vector at Key Points ---\n");
    /* pi/2 pulse */
    double t_pi2 = M_PI / (2.0 * omega_rabi);
    double pe_pi2 = ud_rabi_population_excited(t_pi2, omega_rabi, 0.0);
    ud_bloch_vector bv;
    ud_bloch_from_population_phase(pe_pi2, 0.0, &bv);
    printf("After pi/2 pulse: u=%.4f, v=%.4f, w=%.4f\n", bv.u, bv.v, bv.w);

    /* pi pulse */
    double t_pi = M_PI / omega_rabi;
    double pe_pi = ud_rabi_population_excited(t_pi, omega_rabi, 0.0);
    ud_bloch_from_population_phase(pe_pi, 0.0, &bv);
    printf("After pi pulse:   u=%.4f, v=%.4f, w=%.4f (fully inverted)\n",
           bv.u, bv.v, bv.w);

    printf("\n--- Adiabatic Rapid Passage ---\n");
    double t_total = 20.0;  /* Atomic units */
    double delta_i = 10.0 * omega_rabi;
    double delta_f = -10.0 * omega_rabi;
    double pe_arp = ud_adiabatic_rapid_passage(t_total, delta_i, delta_f,
                                                omega_rabi, 1000);
    printf("Final excited population: %.4f (%.1f%% inversion)\n",
           pe_arp, pe_arp * 100);

    printf("\n========================================\n");
    printf(" Example 1 Complete\n");
    printf("========================================\n");
    return 0;
}
