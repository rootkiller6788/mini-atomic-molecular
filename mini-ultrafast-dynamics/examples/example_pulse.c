/**
 * @example example_pulse.c
 * @brief Femtosecond Laser Pulse Characterization
 *
 * Demonstrates laser pulse generation, characterization (duration-bandwidth
 * product), strong-field parameters (ponderomotive energy, Keldysh parameter),
 * and HHG cutoff predictions.
 *
 * L2 - Transform-limited pulses, L4 - Ponderomotive energy,
 * L6 - HHG cutoff, L7 - Attosecond streaking, L8 - Strong-field physics
 */
#include "ultrafast.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf(" Example 2: Laser Pulse Characterization\n");
    printf("========================================\n\n");

    /* Ti:Sapphire laser: 800 nm, 30 fs, various intensities */
    ud_laser_pulse pulse;
    ud_pulse_init(&pulse, 800.0, 1e14, 30.0, 0.0, 0.0, UD_ENV_GAUSSIAN);

    printf("Pulse Parameters:\n");
    printf("  Wavelength:      %.1f nm\n", pulse.wavelength_nm);
    printf("  Duration (FWHM): 30 fs\n");
    printf("  Intensity:       1e14 W/cm^2\n");
    printf("  Number of cycles in FWHM: %d\n", pulse.n_cycle);
    printf("  omega (au):      %.4f\n", pulse.omega);
    printf("  E0 (au):         %.6f\n", pulse.e0);
    printf("  tau (au):        %.2f\n", pulse.tau);
    printf("  Fluence (au):    %.6e\n", pulse.fluence);

    printf("\n--- Transform-Limited Pulse ---\n");
    /* 30 fs Gaussian pulse bandwidth */
    double bw = ud_transform_limited_bandwidth(30.0, UD_ENV_GAUSSIAN);
    printf("Bandwidth (FWHM):   %.2f THz\n", bw / 1e12);
    printf("Bandwidth in nm:    %.2f nm\n",
           800.0 * 800.0 * bw / UD_C * 1e-9);  /* delta_lambda = lambda^2/c * delta_nu */

    double tb_product = 30e-15 * bw;
    printf("Time-bandwidth product: %.3f (minimum for Gaussian: %.3f)\n",
           tb_product, ud_time_bandwidth_product(UD_ENV_GAUSSIAN));

    printf("\n--- Pulse Envelope at Key Points ---\n");
    printf("  t (fs)    E(t)/E0     env(t)\n");
    printf("  ------    -------     ------\n");
    for (int i = -2; i <= 2; i++) {
        double t_fs = i * 15.0;  /* Step by half-FWHM */
        double t_au = ud_fs_to_au(t_fs + 150.0);  /* t0 ~ 150 fs */
        double env = ud_pulse_envelope(&pulse, t_au);
        double efield = ud_pulse_e_field(&pulse, t_au);
        printf("  %6.1f    %8.4f    %8.4f\n", t_fs, efield / pulse.e0, env);
    }

    printf("\n--- Strong-Field Parameters ---\n");
    /* Argon atom: I_p = 15.76 eV */
    double ip = 15.76;
    double up = ud_ponderomotive_energy_ev(1e14, 800.0);
    double gamma = ud_keldysh_parameter(ip, 1e14, 800.0);
    printf("Argon (I_p = %.2f eV):\n", ip);
    printf("  Ponderomotive energy U_p: %.2f eV\n", up);
    printf("  Keldysh parameter gamma:  %.3f\n", gamma);
    if (gamma < 1.0) {
        printf("  Regime: Tunneling ionization\n");
    } else if (gamma > 1.0) {
        printf("  Regime: Multi-photon ionization\n");
    }

    /* HHG cutoff */
    double ecut_ev = ud_hhg_cutoff_energy_ev(ip, 1e14, 800.0);
    double ecut_order = ud_hhg_cutoff_order(ip, 1e14, 800.0);
    printf("  HHG cutoff energy:  %.1f eV (%.0f nm)\n",
           ecut_ev, 1240.0 / ecut_ev);
    printf("  HHG cutoff order:   %.0f (odd harmonics up to ~%d)\n",
           ecut_order, (int)ecut_order);

    printf("\n--- Intensity Scaling ---\n");
    printf("  I (W/cm^2)    U_p (eV)    gamma     HHG cutoff (eV)\n");
    printf("  ----------    --------    -----     ----------------\n");
    for (int i = 0; i < 5; i++) {
        double I = 1e13 * pow(10.0, i * 0.5);
        double up_i = ud_ponderomotive_energy_ev(I, 800.0);
        double gamma_i = ud_keldysh_parameter(ip, I, 800.0);
        double ecut_i = ud_hhg_cutoff_energy_ev(ip, I, 800.0);
        printf("  %.1e    %8.2f     %7.3f     %8.1f\n",
               I, up_i, gamma_i, ecut_i);
    }

    printf("\n--- Attosecond Streaking ---\n");
    /* 750 nm, 5 fs pulse for streaking */
    ud_laser_pulse streak_pulse;
    ud_pulse_init(&streak_pulse, 750.0, 1e13, 5.0, 0.0, 0.0, UD_ENV_GAUSSIAN);
    printf("Streaking field: %.1f nm, %.0f fs\n", 750.0, 5.0);
    printf("IR period: %.2f fs\n", 750.0 / UD_C * 1e15);

    int n_delays = 21;
    double delay_range = 2.0 * M_PI / streak_pulse.omega;
    for (int i = 0; i < n_delays; i++) {
        double delay = -delay_range + 2.0 * delay_range * i / (n_delays - 1);
        double shift = ud_attosecond_streaking_shift(&streak_pulse, streak_pulse.t0 + delay);
        if (i % 4 == 0) {
            printf("  delay = %+.2f au, momentum shift = %+.4f au\n", delay, shift);
        }
    }

    printf("\n========================================\n");
    printf(" Example 2 Complete\n");
    printf("========================================\n");
    return 0;
}
