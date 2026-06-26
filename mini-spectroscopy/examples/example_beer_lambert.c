/**
 * example_beer_lambert.c ? Absorption Spectroscopy for Concentration
 *
 * Demonstrates L1 Beer-Lambert law, L7 application:
 * quantitative analysis of solution concentration.
 *
 * Scenario: Measuring NADH concentration in a cuvette.
 * NADH absorbs at 340 nm with ? = 6220 M?? cm??.
 */

#include <stdio.h>
#include <math.h>
#include "../include/spectroscopy_core.h"

int main(void)
{
    printf("=== Beer-Lambert: NADH Concentration Measurement ===\n\n");

    /* NADH parameters
     * ? = 6220 L mol?? cm?? at 340 nm
     * Convert to SI: ? [m?/mol] = ? [L/mol/cm] * 0.1 * ln(10)
     * But we use the molar units directly in the formula. */
    double epsilon_L_mol_cm = 6220.0;
    double l_cm = 1.0;  /* 1 cm path length cuvette */

    double I0 = 1.0;  /* reference intensity */

    /* Simulate various concentrations */
    double concentrations[] = {0.0, 1e-4, 5e-4, 1e-3, 5e-3}; /* M */
    int n = sizeof(concentrations) / sizeof(concentrations[0]);

    printf("NADH ? = %.0f M?? cm?? at 340 nm, path = %.1f cm\n\n",
           epsilon_L_mol_cm, l_cm);
    printf("%-12s %-12s %-12s %-12s\n",
           "c [M]", "A (base 10)", "T = I/I0", "I_transmitted");
    printf("----------------------------------------------------\n");

    for (int i = 0; i < n; i++) {
        double c = concentrations[i];
        /* In SI units for our function: */
        double A = absorbance(epsilon_L_mol_cm * 100.0,  /* per m?/mol */
                              c * 1000.0,  /* mol/m? */
                              l_cm / 100.0);  /* path in m */
        double T = transmittance(A);
        double I = beer_lambert_intensity(I0,
                          epsilon_L_mol_cm * 100.0,
                          c * 1000.0, l_cm / 100.0);

        printf("%-12.2e %-12.4f %-12.4f %-12.4f\n",
               c, A, T, I);
    }

    /* Detectability: minimum detectable concentration at OD=0.001 */
    double OD_min = 0.001;
    double c_min = OD_min / (epsilon_L_mol_cm * 100.0 * l_cm / 100.0 * 0.001);
    printf("\nMinimum detectable concentration (A=%.3f): %.2e M\n",
           OD_min, c_min);

    printf("\nApplication: Clinical NADH assay, protein concentration\n");

    return 0;
}
