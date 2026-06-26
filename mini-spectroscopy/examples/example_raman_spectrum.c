#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
/**
 * example_raman_spectrum.c ? Raman Spectroscopy for Material ID
 *
 * Demonstrates L1 Raman shifts, L7 application: identifying
 * materials by their Raman fingerprints.
 *
 * Scenario: Identifying organic solvents by their C-H stretch
 * Raman bands, using 532 nm excitation laser.
 */

#include <stdio.h>
#include <math.h>
#include "../include/spectroscopy_core.h"
#include "../include/spectroscopy_raman.h"
#include "../include/spectroscopy_vibronic.h"

/* Material database entry */
typedef struct {
    const char *name;
    double raman_shifts[10];  /* cm?? */
    int n_shifts;
    const char *description;
} MaterialRaman;

int main(void)
{
    printf("=== Raman Spectroscopy: Material Identification ===\n\n");

    /* Excitation: 532 nm Nd:YAG laser */
    double lambda_exc = 532e-9;
    double nu_exc = SPEC_C_LIGHT / lambda_exc;
    printf("Excitation: %.0f nm (%.2f THz, %.0f cm??)\n\n",
           lambda_exc * 1e9, nu_exc * 1e-12,
           nu_exc / (SPEC_C_LIGHT * 100.0));

    /* Raman spectra of common solvents (fingerprint region) */
    MaterialRaman database[] = {
        {"Water",           {1640, 3200, 3400}, 3, "O-H bend, sym & asym stretch"},
        {"Ethanol",         {880, 1050, 1090, 1275, 1450, 2880, 2930, 2970}, 8,
         "C-C-O stretch, C-O stretch, CH?/CH? modes"},
        {"Acetone",         {530, 787, 1068, 1710, 2920}, 5,
         "C-C-C bend, C-C stretch, C=O stretch, CH? stretch"},
        {"Benzene",         {606, 850, 992, 1178, 1586, 3047, 3062}, 7,
         "Ring breathing, C-H bend, C=C stretch, C-H stretch"},
        {"Carbon tetrachloride", {218, 314, 459}, 3, "CCl? symmetric modes"},
        {"Toluene",         {521, 623, 786, 1003, 1031, 1212, 1605, 2920}, 8,
         "Ring modes, CH? modes, aromatic C-H"},
    };
    int n_mat = sizeof(database) / sizeof(database[0]);

    printf("Material Database (Raman Fingerprints):\n");
    printf("================================================\n");
    for (int m = 0; m < n_mat; m++) {
        printf("%s:\n  %s\n  Shifts [cm??]: ", database[m].name,
               database[m].description);
        for (int s = 0; s < database[m].n_shifts; s++) {
            printf("%.0f ", database[m].raman_shifts[s]);
        }
        printf("\n\n");
    }

    /* Calculate Stokes/Anti-Stokes positions for each material */
    printf("Stokes & Anti-Stokes Wavelengths (532 nm excitation, T=300 K):\n");
    printf("===============================================================\n");
    for (int m = 0; m < n_mat; m++) {
        printf("\n%s:\n", database[m].name);
        printf("  %-8s %-12s %-12s %-12s\n",
               "Shift", "?_Stokes", "?_a-Stokes", "I_AS/I_S");
        printf("  %-8s %-12s %-12s %-12s\n",
               "[cm??]", "[nm]", "[nm]", "ratio");

        for (int s = 0; s < database[m].n_shifts; s++) {
            double nu_vib = database[m].raman_shifts[s]
                            * SPEC_C_LIGHT * 100.0;  /* cm?? ? Hz */
            double nu_S = raman_stokes_shift(nu_exc, nu_vib);
            double nu_AS = raman_antistokes_shift(nu_exc, nu_vib);
            double lambda_S = SPEC_C_LIGHT / nu_S * 1e9;
            double lambda_AS = SPEC_C_LIGHT / nu_AS * 1e9;
            double ratio_as_s = raman_intensity_ratio(nu_exc, nu_vib, 300.0);

            printf("  %-8.0f %-12.1f %-12.1f %-12.4f\n",
                   database[m].raman_shifts[s],
                   lambda_S, lambda_AS, ratio_as_s);
        }
    }

    /* Temperature measurement via AS/S ratio */
    printf("\n--- Raman Thermometry ---\n");
    double nu_vib_CC = 1000.0 * SPEC_C_LIGHT * 100.0;  /* 1000 cm?? */
    double T_list[] = {100.0, 200.0, 300.0, 400.0, 500.0};
    int nT = sizeof(T_list) / sizeof(T_list[0]);

    printf("C-C stretch (~1000 cm??) AS/S ratio vs. T:\n");
    printf("%-12s %-12s %-12s\n", "T [K]", "I_AS/I_S", "T_meas [K]");
    printf("----------------------------------------\n");
    for (int i = 0; i < nT; i++) {
        double ratio_true = raman_intensity_ratio(nu_exc, nu_vib_CC, T_list[i]);
        double T_meas = raman_temperature_from_ratio(ratio_true, nu_exc,
                                                      nu_vib_CC);
        printf("%-12.1f %-12.4f %-12.1f\n",
               T_list[i], ratio_true, T_meas);
    }

    printf("\nApplication: Process analytical technology (PAT)\n");
    printf("Application: Combustion diagnostics via CARS thermometry\n");
    printf("Application: Pharmaceutical polymorph identification\n");

    return 0;
}
