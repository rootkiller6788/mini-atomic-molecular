/**
 * bec_simulation.c — Bose-Einstein Condensation in a Harmonic Trap
 *
 * Demonstrates: BEC critical temperature, condensate fraction,
 * Thomas-Fermi profile, Bogoliubov spectrum, evaporative cooling
 * trajectory, and TOF expansion.
 *
 * Usage: make bec_simulation && ./bec_simulation
 */

#include "cold_atom.h"
#include <stdio.h>

int main(void) {
    printf("========================================\n");
    printf(" BEC in a Harmonic Trap (Rb-87)\n");
    printf("========================================\n\n");

    /* Trap parameters */
    double nu_x = 150.0, nu_y = 150.0, nu_z = 100.0;  /* Hz */
    double omega_x = 2.0 * CA_PI * nu_x;
    double omega_y = 2.0 * CA_PI * nu_y;
    double omega_z = 2.0 * CA_PI * nu_z;
    double omega_bar = pow(omega_x * omega_y * omega_z, 1.0/3.0);
    double nu_bar = omega_bar / (2.0 * CA_PI);

    double m = 87.0 * CA_AMU;
    double a_scat = 100.0 * CA_A0;
    double a_ho = harmonic_oscillator_length(m, omega_bar);
    double g = mean_field_interaction(a_scat, m);

    printf("=== Trap Parameters ===\n");
    printf("  Frequencies: ν_x=%.0f, ν_y=%.0f, ν_z=%.0f Hz\n", nu_x, nu_y, nu_z);
    printf("  Geometric mean: ν̄=%.1f Hz\n", nu_bar);
    printf("  Oscillator length a_ho = %.2f μm\n", a_ho * 1e6);
    printf("  Scattering length a_s = %.0f a₀\n", a_scat / CA_A0);
    printf("  Interaction g/h = %.2e Hz·μm³\n", g / (CA_HBAR * 1e-18));

    /* BEC critical temperature vs atom number */
    printf("\n=== Critical Temperature vs N ===\n");
    double N_values[] = {1e3, 1e4, 1e5, 1e6, 1e7};
    for (int i = 0; i < 5; i++) {
        double N = N_values[i];
        double Tc = bec_critical_temperature_harmonic(omega_bar, N);
        printf("  N = 1e%d: T_c = %.0f nK\n", (int)(i+3), Tc * 1e9);
    }

    /* Detailed BEC at N = 5×10⁵ */
    printf("\n=== Condensate at N = 5×10⁵ ===\n");
    double N = 5e5;
    double Tc = bec_critical_temperature_harmonic(omega_bar, N);
    printf("  T_c = %.1f nK\n", Tc * 1e9);

    double T = 20e-9;  /* 20 nK, well below T_c */
    double N0_frac = bec_condensate_fraction(T, Tc);
    printf("  At T=%.0f nK: N₀/N = %.2f%%\n", T*1e9, N0_frac*100.0);

    double N0 = N * N0_frac;
    printf("  Condensate number N₀ = %.1e\n", N0);

    /* Thomas-Fermi profile */
    double mu = thomas_fermi_chemical_potential(omega_bar, N0, a_scat, a_ho);
    printf("  Chemical potential μ/h = %.1f kHz\n",
           mu / (CA_HBAR * 1e3 * 2.0 * CA_PI));

    double Rx = thomas_fermi_radius(omega_x, omega_bar, N0, a_scat, a_ho);
    double Ry = thomas_fermi_radius(omega_y, omega_bar, N0, a_scat, a_ho);
    double Rz = thomas_fermi_radius(omega_z, omega_bar, N0, a_scat, a_ho);
    printf("  TF radii: R_x=%.1f, R_y=%.1f, R_z=%.1f μm\n",
           Rx*1e6, Ry*1e6, Rz*1e6);

    double n_peak = thomas_fermi_peak_density(mu, g);
    printf("  Peak density n₀ = %.2e cm⁻³\n", n_peak * 1e-6);

    /* Density profile along z */
    printf("\n=== Density Profile n(z) at x=y=0 ===\n");
    printf("  z [μm]    n [10¹⁴ cm⁻³]\n");
    for (int i = 0; i <= 10; i++) {
        double z = Rz * i / 10.0;
        double n_z = thomas_fermi_density_3d(0, 0, z, n_peak, Rx, Ry, Rz);
        printf("  %6.2f    %8.3f\n", z*1e6, n_z*1e-14);
    }

    /* Bogoliubov excitations */
    printf("\n=== Bogoliubov Spectrum ===\n");
    double xi = healing_length(n_peak, g, m);
    printf("  Healing length ξ = %.2f μm\n", xi*1e6);

    double c_s = bec_speed_of_sound(n_peak, g, m);
    printf("  Speed of sound c = %.1f mm/s\n", c_s*1e3);

    printf("  k [1/μm]    ω/2π [kHz]    Regime\n");
    for (int i = 0; i < 6; i++) {
        double k = (i - 2) * 0.5 / xi;
        if (k <= 0) k = 0.05 / xi;
        double Ek = bogoliubov_spectrum(k, n_peak, g, m);
        double nu = Ek / (2.0 * CA_PI * CA_HBAR);
        const char *regime = (k * xi < 0.5) ? "phonon" :
                             (k * xi < 3.0) ? "intermediate" : "particle";
        printf("  %8.3f   %10.2f     %s\n", k*1e-6, nu*1e-3, regime);
    }

    /* TOF expansion */
    printf("\n=== Time-of-Flight Expansion ===\n");
    printf("  t [ms]     R_z(t) [μm]    R_x(t) [μm]   Aspect Ratio\n");
    double t_values[] = {0.0, 0.005, 0.010, 0.015, 0.020, 0.025, 0.030};
    Rx = thomas_fermi_radius(omega_x, omega_bar, N0, a_scat, a_ho);
    Rz = thomas_fermi_radius(omega_z, omega_bar, N0, a_scat, a_ho);
    for (int i = 0; i < 7; i++) {
        double t = t_values[i];
        double Rxt, Ryt, Rzt;
        tof_thomas_fermi_radii(t, omega_x, omega_y, omega_z,
                                Rx, Ry, Rz, &Rxt, &Ryt, &Rzt);
        printf("  %6.1f     %10.1f       %10.1f     %8.2f\n",
               t*1e3, Rzt*1e6, Rxt*1e6, Rxt/(Rzt+1e-20));
    }

    /* Quantum depletion */
    double depletion = quantum_depletion(n_peak, a_scat);
    printf("\n  Quantum depletion: %.3f%%\n", depletion * 100.0);

    /* PSD and degeneracy */
    double lambda_dB = thermal_de_broglie_wavelength(T, m);
    double psd = phase_space_density(n_peak, T, m);
    printf("  λ_dB = %.2f μm\n", lambda_dB * 1e6);
    printf("  PSD = n λ_dB³ = %.2e\n", psd);
    printf("  PSD/PSD_c = %.1f (degenerate!)\n", psd / 2.612);

    printf("\n=== Summary ===\n");
    printf("  A BEC of %d Rb-87 atoms in a harmonic trap\n", (int)N);
    printf("  with ω̄=2π×%.0f Hz has T_c=%.0f nK,\n", nu_bar, Tc*1e9);
    printf("  TF radii ~%.0f μm, and Bogoliubov\n", Rx*1e6);
    printf("  phonon velocity c=%.0f mm/s.\n", c_s*1e3);

    return 0;
}
