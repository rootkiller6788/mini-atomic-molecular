/**
 * @example example_wavepacket.c
 * @brief Vibrational Wavepacket Dynamics
 *
 * Demonstrates molecular vibrational wavepacket propagation on harmonic
 * and Morse potentials, computing time-dependent observables for
 * spectroscopic analysis.
 *
 * L4 - TDSE, L5 - Split-operator propagation, L6 - Harmonic/Morse oscillator,
 * L7 - Pump-probe spectroscopy
 */
#include "ultrafast.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf(" Example 3: Wavepacket Dynamics\n");
    printf("========================================\n\n");

    /* Setup grid */
    int n_grid = 256;
    ud_grid_1d *grid = ud_grid_1d_alloc(n_grid, -5.0, 15.0);
    printf("Grid: %d points, x in [%.1f, %.1f], dx = %.4f au\n",
           n_grid, grid->x_min, grid->x_max, grid->dx);

    /* Setup potential: Morse oscillator (I2-like parameters) */
    ud_potential_1d *pot = ud_potential_1d_alloc(grid);
    double D_e_au = 1.555 / 27.211384;    /* 1.555 eV to au */
    double a_au = 1.864 * 0.529177;       /* 1.864 A^{-1} to au^{-1} */
    double R_e_au = 2.666 / 0.529177;     /* 2.666 A to au */
    double mass = 1.0;  /* Reduced mass in atomic units (simplified) */

    ud_potential_fill_morse(pot, grid, D_e_au, a_au, R_e_au);
    printf("Morse potential: D_e = %.4f au (%.2f eV), R_eq = %.2f au\n",
           D_e_au, 1.555, R_e_au);

    /* Compute harmonic frequency */
    double omega = a_au * sqrt(2.0 * D_e_au / mass);
    printf("Harmonic frequency omega_e = %.4f au = %.2f cm^-1\n",
           omega, omega * 219474.63);

    /* Setup initial wavepacket: displaced Gaussian */
    ud_wavefunction_1d *wf = ud_wavefunction_1d_alloc(grid, 1);
    double displacement = 0.3;  /* au */
    ud_wavefunction_displaced_gaussian(wf, R_e_au, displacement, omega, mass);

    printf("\nInitial wavepacket:\n");
    printf("  Center: %.3f au (R_eq + %.3f)\n", R_e_au + displacement, displacement);
    printf("  Norm: %.6f\n", ud_wavefunction_norm(wf));
    printf("  <x>: %.4f au\n", ud_expectation_x(wf));
    printf("  sigma_x: %.4f au\n", ud_uncertainty_x(wf));
    printf("  <T>: %.4f au\n", ud_expectation_kinetic(wf, mass));

    /* Propagation parameters */
    double dt = 0.05;       /* au */
    int n_steps = 400;      /* total time = 20 au ~ 0.48 fs */
    int save_every = 5;
    int n_save = n_steps / save_every + 1;

    /* Allocate observable storage */
    ud_observable *obs_x = ud_observable_alloc(n_save);
    ud_observable *obs_autocorr = ud_observable_alloc(n_save);
    ud_complex *autocorr_data = (ud_complex*)malloc((size_t)n_save * sizeof(ud_complex));

    /* Save initial wavefunction for autocorrelation */
    ud_wavefunction_1d *wf0 = ud_wavefunction_1d_alloc(grid, 1);
    for (int i = 0; i < grid->n_points; i++) {
        wf0->psi[i][0] = wf->psi[i][0];
        wf0->psi[i][1] = wf->psi[i][1];
    }

    /* TDSE config */
    ud_tdse_config config;
    config.t_start = 0.0;
    config.t_end = n_steps * dt;
    config.dt = dt;
    config.n_steps = n_steps;
    config.propagator = UD_PROP_SPLIT_OP;
    config.use_absorbing = 0;
    config.verbose = 0;

    printf("\n--- Time Evolution (Split-Operator, dt = %.3f au) ---\n", dt);
    printf("  Step    Time(fs)    <x>(au)      Norm       |C(t)|\n");
    printf("  ----    --------    -------      ----       ------\n");

    int save_idx = 0;
    for (int step = 0; step < n_steps; step++) {
        ud_tdse_split_step(wf, pot->values, dt, mass);

        if (step % save_every == 0) {
            double t = (step + 1) * dt;
            double ex = ud_expectation_x(wf);
            double norm = ud_wavefunction_norm(wf);

            ud_complex corr;
            ud_autocorrelation(wf0, wf, corr);
            double corr_mag = sqrt(ud_complex_norm2(corr));

            obs_x->time[save_idx] = t;
            obs_x->value[save_idx] = ex;

            autocorr_data[save_idx][0] = corr[0];
            autocorr_data[save_idx][1] = corr[1];
            obs_autocorr->time[save_idx] = t;

            if (step % (save_every * 4) == 0) {
                printf("  %4d    %8.3f    %9.4f    %8.6f   %8.6f\n",
                       step, ud_au_to_fs(t), ex, norm, corr_mag);
            }

            save_idx++;
        }
    }

    /* Predict classical period: T = 2*pi/omega */
    double t_classical = 2.0 * M_PI / omega;
    printf("\nClassical vibrational period: %.3f au (%.2f fs)\n",
           t_classical, ud_au_to_fs(t_classical));

    printf("\nFinal wavepacket:\n");
    printf("  <x>: %.4f au\n", ud_expectation_x(wf));
    printf("  Norm: %.6f (should be ~1)\n", ud_wavefunction_norm(wf));
    printf("  sigma_x: %.4f au\n", ud_uncertainty_x(wf));

    /* Check norm conservation */
    double final_norm = ud_wavefunction_norm(wf);
    printf("  Norm drift: %.2e\n", fabs(final_norm - 1.0));

    /* Cleanup */
    free(autocorr_data);
    ud_wavefunction_1d_free(wf0);
    ud_wavefunction_1d_free(wf);
    ud_potential_1d_free(pot);
    ud_grid_1d_free(grid);
    ud_observable_free(obs_x);
    ud_observable_free(obs_autocorr);

    printf("\n========================================\n");
    printf(" Example 3 Complete\n");
    printf("========================================\n");
    return 0;
}
