#include <stdio.h>
#include <math.h>
#include "molecular_spectroscopy.h"
#include "molecular_quantum.h"

int main(void)
{
    printf("Molecular Spectroscopy Simulation\n");
    printf("=================================\n\n");

    printf("--- CO Ro-Vibrational Spectrum ---\n");
    double we = 2169.8, wexe = 13.29;
    double B0 = 1.931, B1 = 1.912;

    double nu0 = band_origin(we, wexe, 0, 1);
    printf("Band origin nu_0 = %.2f cm-1\n", nu0);

    printf("\nR-branch (Delta J = +1):\n");
    printf("  J   nu_R (cm-1)\n");
    for (int J = 0; J <= 10; J++) {
        double nuR = rovibrational_r_branch(nu0, B0, B1, J);
        printf("  %-3d  %.2f\n", J, nuR);
    }

    printf("\nP-branch (Delta J = -1):\n");
    printf("  J   nu_P (cm-1)\n");
    for (int J = 1; J <= 10; J++) {
        double nuP = rovibrational_p_branch(nu0, B0, B1, J);
        printf("  %-3d  %.2f\n", J, nuP);
    }

    printf("\n--- HCl Rotational Spectrum (far-IR) ---\n");
    double B_HCl = 10.59;
    printf("B = %.2f cm-1\n\n", B_HCl);
    printf("Transition  nu (cm-1)\n");
    printf("----------  ----------\n");
    for (int J = 0; J <= 5; J++) {
        double nu = rotational_transition_energy(B_HCl, J);
        printf("J=%d->%d      %.2f\n", J, J+1, nu);
    }

    printf("\n--- Franck-Condon Factors (v=0 progression) ---\n");
    double S = 1.5;
    printf("Huang-Rhys factor S = %.1f\n\n", S);
    double total_fc = 0.0;
    for (int vp = 0; vp <= 10; vp++) {
        double fc = franck_condon_factor_harmonic(S, 0, vp);
        total_fc += fc;
        printf("FC(0->%d) = %.6f\n", vp, fc);
    }
    printf("Sum of FC factors = %.6f (should be ~1.0)\n", total_fc);

    printf("\n--- Raman Shift Calculator ---\n");
    double laser = 20000.0;
    double vib = 1000.0;
    printf("Laser: %.1f cm-1\n", laser);
    printf("Vibrational mode: %.1f cm-1\n", vib);
    printf("Stokes shift: %.1f cm-1\n", raman_shift(laser, vib, 1));
    printf("Anti-Stokes shift: %.1f cm-1\n", raman_shift(laser, vib, 0));

    return 0;
}
