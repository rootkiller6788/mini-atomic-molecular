#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
/**
 * example_zeeman_hydrogen.c ? Zeeman Effect: Hydrogen Balmer-?
 *
 * Demonstrates L6 canonical system: H-? line (656.3 nm, n=3?2)
 * in a magnetic field with Zeeman splitting.
 *
 * This was historically crucial: the anomalous Zeeman effect
 * of hydrogen was one of the motivations for the discovery
 * of electron spin (Uhlenbeck & Goudsmit, 1925).
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/spectroscopy_core.h"
#include "../include/spectroscopy_zeeman_stark.h"

int main(void)
{
    printf("=== Zeeman Effect: Hydrogen Balmer-? (H-?, 656.3 nm) ===\n");
    printf("Historical context: Uhlenbeck & Goudsmit (1925) ? electron spin\n\n");

    /* H-? transition: n=3 ? n=2
     * In LS coupling, we consider the fine-structure components:
     *   3p ?P?/? ? 2s ?S?/?
     *   3p ?P?/? ? 2s ?S?/?
     *   3s ?S?/? ? 2p ?P?/?
     *   3s ?S?/? ? 2p ?P?/?
     *   3d ?D?/? ? 2p ?P?/?
     *   3d ?D?/? ? 2p ?P?/?
     *   3d ?D?/? ? 2p ?P?/?
     *
     * We focus on 3p ?P?/? ? 2s ?S?/? (strong dipole allowed).
     */

    /* Quantum numbers for the transition */
    /* Lower: 2s ?S?/? */
    double J_low = 0.5, L_low = 0.0, S_low = 0.5;
    /* Upper: 3p ?P?/? */
    double J_up = 1.5, L_up = 1.0, S_up = 0.5;

    double g_low = lande_g_factor(J_low, L_low, S_low);
    double g_up  = lande_g_factor(J_up,  L_up,  S_up);

    printf("Transition: 3p ?P?/? ? 2s ?S?/?\n");
    printf("  Lower: J=1/2, L=0, S=1/2  ? g_J = %.3f\n", g_low);
    printf("  Upper: J=3/2, L=1, S=1/2  ? g_J = %.3f\n", g_up);

    /* Zero-field transition frequency */
    double lambda0 = 656.3e-9;  /* m */
    double nu0 = SPEC_C_LIGHT / lambda0;
    printf("  Zero-field: ?? = %.2f nm, ?? = %.2f THz\n\n",
           lambda0 * 1e9, nu0 * 1e-12);

    /* Apply magnetic field */
    double B_tesla[] = {0.1, 0.5, 1.0, 5.0, 10.0};
    int nB = sizeof(B_tesla) / sizeof(B_tesla[0]);

    printf("Zeeman Pattern for varying B-field:\n");
    printf("=======================================================\n");

    for (int ib = 0; ib < nB; ib++) {
        double B = B_tesla[ib];

        int n_comp;
        double frequencies[50], intensities[50];
        char polarization[50];

        zeeman_pattern_intensities(B, J_low, L_low, S_low,
                                   J_up,  L_up,  S_up,
                                   &n_comp, frequencies,
                                   intensities, polarization);

        printf("\nB = %.1f T: %d Zeeman components\n", B, n_comp);
        printf("  %-4s %-14s %-14s %-10s\n",
               "Type", "?? [GHz]", "?? [pm]", "Rel. Int.");
        printf("  ----------------------------------------------\n");

        for (int i = 0; i < n_comp; i++) {
            double delta_nu = frequencies[i];  /* Hz */
            double delta_lambda = -(lambda0 * lambda0 / SPEC_C_LIGHT)
                                  * delta_nu;  /* ?? */
            const char *pol_str;
            if (polarization[i] == 'p') pol_str = "?  ";
            else if (polarization[i] == '+') pol_str = "?? ";
            else pol_str = "?? ";

            printf("  %-4s %-14.3f %-14.2f %-10.4f\n",
                   pol_str, delta_nu * 1e-9,
                   delta_lambda * 1e12, intensities[i]);
        }

        /* Check Paschen-Back criterion */
        /* Spin-orbit coupling for H n=3: ? ? 0.16 cm?? ? 4.8 GHz */
        double zeta_so = 4.8e9;  /* Hz */
        double zeeman_energy = SPEC_MU_B * B / SPEC_H_PLANCK;
        printf("  Zeeman splitting: %.2f GHz, SO coupling: %.2f GHz\n",
               zeeman_energy * 1e-9, zeta_so * 1e-9);
        if (zeeman_energy > zeta_so) {
            printf("  ? Paschen-Back regime (B > %.1f T)\n",
                   zeta_so * SPEC_H_PLANCK / SPEC_MU_B);
        } else {
            printf("  ? Anomalous Zeeman regime\n");
        }
    }

    printf("\nApplication: Astrophysical magnetometry (solar/stellar B-fields)\n");
    printf("Application: Magnetic confinement fusion diagnostics\n");

    return 0;
}
