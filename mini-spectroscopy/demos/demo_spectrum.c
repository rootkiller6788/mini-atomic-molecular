#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
/**
 * demo_spectrum.c ? Generate and display a synthetic spectrum
 *
 * Demonstrates L3 (line shapes), L5 (Voigt profile computation),
 * L7 (spectral simulation).
 *
 * Generates a simulated absorption spectrum with multiple
 * Voigt-broadened lines and prints CSV data for plotting.
 */

#include <stdio.h>
#include <math.h>
#include "../include/spectroscopy_core.h"
#include "../include/spectroscopy_line.h"

/* A simulated spectral line */
typedef struct {
    double nu0;          /* center frequency [THz] */
    double amplitude;     /* relative intensity */
    double Gamma_L;       /* Lorentzian width [GHz] */
    double sigma_G;       /* Gaussian width [GHz] */
} SimLine;

int main(void)
{
    printf("# Synthetic Absorption Spectrum\n");
    printf("# Columns: frequency[THz], absorbance\n\n");

    /* Define a set of lines (simulating e.g. iodine B?X spectrum) */
    SimLine lines[] = {
        {380.0, 0.5, 1.5, 2.0},
        {381.0, 0.3, 1.2, 2.0},
        {382.5, 0.8, 1.5, 2.0},
        {384.0, 1.0, 1.5, 2.0},
        {385.5, 0.6, 1.2, 2.0},
        {387.0, 0.4, 1.5, 2.0},
        {389.0, 0.7, 1.2, 2.0},
        {391.0, 0.2, 1.5, 2.0},
        {393.0, 0.9, 1.5, 2.0},
        {395.0, 1.2, 1.2, 2.0},
    };
    int n_lines = sizeof(lines) / sizeof(lines[0]);

    /* Frequency grid: 375-400 THz, step 0.1 THz */
    double nu_start = 375.0;
    double nu_end   = 400.0;
    double dnu      = 0.1;
    int n_points    = (int)((nu_end - nu_start) / dnu) + 1;

    /* Convert to Hz for computation */
    double to_Hz = 1e12;  /* THz ? Hz */
    double Gamma_to_Hz = 1e9;  /* GHz ? Hz */

    /* Print header as comment */
    fprintf(stderr, "Generating %d points, %d lines...\n", n_points, n_lines);

    printf("# %d simulated Voigt lines, ??=%.2f THz\n", n_lines, dnu);
    printf("# %-12s %-14s\n", "freq[THz]", "absorbance");

    for (int i = 0; i < n_points; i++) {
        double nu_THz = nu_start + i * dnu;
        double nu_Hz = nu_THz * to_Hz;
        double total_absorbance = 0.0;

        for (int j = 0; j < n_lines; j++) {
            double nu0_Hz = lines[j].nu0 * to_Hz;
            double Gamma_L_Hz = lines[j].Gamma_L * Gamma_to_Hz;
            double sigma_G_Hz = lines[j].sigma_G * Gamma_to_Hz;

            double profile = voigt_profile(nu_Hz, nu0_Hz,
                                            Gamma_L_Hz, sigma_G_Hz);
            /* Normalize so that peak absorbance ~ amplitude */
            double peak = voigt_profile(nu0_Hz, nu0_Hz,
                                         Gamma_L_Hz, sigma_G_Hz);
            if (peak > 0.0) {
                total_absorbance += lines[j].amplitude * profile / peak;
            }
        }

        printf("%-12.1f %-14.6f\n", nu_THz, total_absorbance);
    }

    fprintf(stderr, "Done. Spectral simulation complete.\n");
    fprintf(stderr,
            "Plot with: gnuplot -e \"plot 'data.dat' with lines\"\n");

    return 0;
}
