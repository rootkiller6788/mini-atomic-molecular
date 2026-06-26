#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
/**
 * example_rovibrational.c ? Rovibrational Spectroscopy of CO
 *
 * Demonstrates L6: diatomic molecule spectrum ? CO as a canonical system.
 *
 * CO is one of the most important astrophysical molecules,
 * used to trace molecular clouds and star formation regions.
 * Its rovibrational spectrum (?v=1, ?J=?1) at ~2143 cm?? (4.67 ?m)
 * is a key diagnostic in infrared astronomy.
 */

#include <stdio.h>
#include <math.h>
#include "../include/spectroscopy_core.h"
#include "../include/spectroscopy_vibronic.h"

int main(void)
{
    printf("=== Rovibrational Spectroscopy: Carbon Monoxide (CO) ===\n");
    printf("Astrophysical tracer of cold molecular gas\n\n");

    /* CO molecular constants (Herzberg, 1950; Huber & Herzberg, 1979)
     * Ground electronic state X??? */
    double nu_e_cm1 = 2169.81;       /* ?_e [cm??] */
    double nu_e = nu_e_cm1 * SPEC_C_LIGHT * 100.0;  /* Hz */
    double omega_xe_cm1 = 13.29;    /* ?_e x_e [cm??] */
    double xe = omega_xe_cm1 / nu_e_cm1;  /* dimensionless */
    double B_e_cm1 = 1.9313;        /* B_e [cm??] */
    double B_e = B_e_cm1 * 100.0 * SPEC_H_PLANCK * SPEC_C_LIGHT; /* J */
    double alpha_e_cm1 = 0.0175;    /* ?_e [cm??] */
    double alpha_e = alpha_e_cm1 * 100.0 * SPEC_H_PLANCK * SPEC_C_LIGHT; /* J */
    double D_cm1 = 6.12e-6;         /* D [cm??] */
    double D_e_rot = D_cm1 * 100.0 * SPEC_H_PLANCK * SPEC_C_LIGHT; /* J */
    double reduced_mass = 1.14e-26; /* kg (~6.86 amu for ??C??O) */
    double bond_length = 1.128e-10; /* m */

    printf("Molecular Constants (X??? ground state):\n");
    printf("  ?_e = %.2f cm??  (?_e = %.2f THz)\n", nu_e_cm1, nu_e*1e-12);
    printf("  ?_e x_e = %.3f cm??\n", omega_xe_cm1);
    printf("  B_e = %.4f cm??\n", B_e_cm1);
    printf("  ?_e = %.4f cm??\n", alpha_e_cm1);
    printf("  D = %.2e cm??\n", D_cm1);
    printf("  R_e = %.4f ?, ? = %.4f amu\n\n",
           bond_length*1e10, reduced_mass/1.66e-27);

    /* Vibrational energies */
    int vmax = morse_v_max(nu_e, xe);
    printf("Vibrational levels (Morse oscillator):\n");
    printf("  v_max ? %d (dissociation energy D? ? %.2f eV)\n\n",
           vmax, morse_dissociation_energy(nu_e, xe) / SPEC_E_CHARGE);

    printf("  %-4s %-16s %-16s\n", "v", "G(v) [cm??]", "E_v [eV]");
    printf("  --------------------------------------------------\n");
    for (int v = 0; v <= 10 && v <= vmax; v++) {
        double G = morse_wavenumber(v, nu_e_cm1, xe);
        double E = morse_energy(v, nu_e, xe);
        printf("  %-4d %-16.2f %-16.4f\n", v, G, E / SPEC_E_CHARGE);
    }

    /* Fundamental band: v=1?0, R and P branches */
    printf("\nFundamental Band: v=1?0 (?v=+1)\n");
    printf("R-branch (?J=+1) and P-branch (?J=-1)\n\n");

    printf("  %-8s %-8s %-18s %-16s\n",
           "Branch", "J''", "? [cm??]", "? [?m]");
    printf("  --------------------------------------------------\n");

    /* R-branch: J'' = 0, 1, 2, ... up to ~30 */
    for (int J = 0; J <= 30; J++) {
        double nu_R = rovibrational_r_branch(0, J, 1,
                            nu_e, xe, B_e, alpha_e, D_e_rot);
        double sigma_R = nu_R / (SPEC_C_LIGHT * 100.0);  /* cm?? */
        double lambda_R = 1.0 / (sigma_R * 100.0) * 1e6;  /* ?m */
        printf("  %-8s %-8d %-18.4f %-16.4f\n",
               "R", J, sigma_R, lambda_R);
    }

    /* P-branch: J'' = 1, 2, 3, ... up to ~30 */
    for (int J = 1; J <= 30; J++) {
        double nu_P = rovibrational_p_branch(0, J, 1,
                            nu_e, xe, B_e, alpha_e, D_e_rot);
        double sigma_P = nu_P / (SPEC_C_LIGHT * 100.0);  /* cm?? */
        double lambda_P = 1.0 / (sigma_P * 100.0) * 1e6;  /* ?m */
        printf("  %-8s %-8d %-18.4f %-16.4f\n",
               "P", J, sigma_P, lambda_P);
    }

    /* Rotational spectrum (pure rotation, v=0) */
    printf("\nPure Rotational Spectrum (v=0, ?J=+1):\n");
    printf("  %-8s %-18s %-16s %-16s\n",
           "J?J+1", "? [cm??]", "? [GHz]", "? [mm]");
    printf("  --------------------------------------------------\n");

    double B_v0 = B_v(0, B_e, alpha_e);
    for (int J = 0; J <= 10; J++) {
        double nu_rot = rotor_transition_frequency(J, B_v0);
        double sigma_rot = nu_rot / (SPEC_C_LIGHT * 100.0);
        double lambda_rot = SPEC_C_LIGHT / nu_rot * 1e3;  /* mm */
        printf("  %-8s %-18.4f %-16.2f %-16.3f\n",
               " ", sigma_rot, nu_rot*1e-9, lambda_rot);
    }

    printf("\nApplication: Radio astronomy ? CO rotational lines trace H?\n");
    printf("  CO(1?0) at 115 GHz: molecular cloud mapping\n");
    printf("  CO(2?1) at 230 GHz: dense core identification\n");
    printf("Application: IR spectroscopy ? atmospheric CO monitoring\n");
    printf("Application: Combustion diagnostics ? temperature via\n");
    printf("  Boltzmann plot of rotational line intensities\n");

    return 0;
}
