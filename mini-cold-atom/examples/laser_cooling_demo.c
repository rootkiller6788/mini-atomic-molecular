/**
 * laser_cooling_demo.c — Laser Cooling of Rb-87 Atoms
 *
 * Demonstrates: Doppler cooling limit, optical molasses,
 * sub-Doppler cooling, and Zeeman slower design.
 *
 * Usage: make laser_cooling_demo && ./laser_cooling_demo
 */

#include "cold_atom.h"
#include <stdio.h>

int main(void) {
    printf("========================================\n");
    printf(" Laser Cooling of Rb-87 Atoms\n");
    printf("========================================\n\n");

    /* Initialize Rb-87 */
    atomic_species_init(&g_rb87, "Rb-87", 86.909180, 780.241, 6.0666);
    AtomicSpecies *at = &g_rb87;

    printf("=== Atomic Parameters (Rb-87 D2 line) ===\n");
    printf("  Wavelength λ      = %.1f nm\n", at->wavelength * 1e9);
    printf("  Linewidth Γ/2π    = %.2f MHz\n", at->gamma / (2.0 * CA_PI * 1e6));
    printf("  I_sat            = %.2f mW/cm²\n", at->i_sat * 1000.0 / 10000.0);
    printf("  Mass             = %.6f u\n", at->mass_amu);
    printf("  Recoil velocity  = %.2f mm/s\n", at->recoil_vel * 1000.0);

    /* Fundamental limits */
    printf("\n=== Cooling Limits ===\n");
    double T_D = doppler_cooling_limit(at->gamma);
    printf("  Doppler limit T_D = %.1f μK\n", T_D * 1e6);

    double k = 2.0 * CA_PI / at->wavelength;
    double T_R = recoil_temperature(k, at->mass_kg);
    printf("  Recoil limit  T_R = %.1f nK\n", T_R * 1e9);
    printf("  T_D / T_R         = %.0f\n", T_D / T_R);

    /* Optical Molasses */
    printf("\n=== Optical Molasses (1D, s=1, Δ=-2Γ) ===\n");
    double s = 1.0;
    double Delta = -2.0 * at->gamma;

    double alpha = molasses_damping_coefficient(k, at->gamma, s, Delta);
    printf("  Damping coeff α  = %.3e kg/s\n", alpha);

    double Teq = molasses_equilibrium_temperature(at->gamma, s, Delta);
    printf("  Equilibrium T    = %.1f μK\n", Teq * 1e6);

    /* Compare with sub-Doppler cooling */
    printf("\n=== Sub-Doppler (Sisyphus) Cooling ===\n");
    double Omega = 0.2 * at->gamma;
    double Delta_large = -10.0 * at->gamma;
    double T_sis = sisyphus_cooling_temperature(Omega, Delta_large);
    printf("  Sisyphus limit   = %.1f nK\n", T_sis * 1e9);

    double T_sub = sub_doppler_temperature_estimate(
        at->gamma, Omega, Delta_large, T_R);
    printf("  Sub-Doppler est. = %.1f nK\n", T_sub * 1e9);

    /* MOT properties */
    printf("\n=== Magneto-Optical Trap ===\n");
    double grad_B = 0.001;  /* 10 G/cm */
    double kappa = mot_spring_constant(k, at->gamma, s, Delta,
                                       grad_B, 1.0, 1.0);
    printf("  Spring constant κ = %.3e N/m\n", kappa);

    double omega_mot = mot_trap_frequency(kappa, at->mass_kg);
    printf("  Trap frequency ω  = %.1f Hz\n", omega_mot / (2.0 * CA_PI));

    double vc = mot_capture_velocity(k, at->gamma, s, Delta, at->mass_kg);
    printf("  Capture velocity  = %.1f m/s\n", vc);

    /* Zeeman Slower Design */
    printf("\n=== Zeeman Slower Design ===\n");
    double v_i = 300.0;  /* initial velocity 300 m/s */
    double a_max = zeeman_slower_max_deceleration(k, at->gamma, at->mass_kg);
    printf("  Max deceleration a_max = %.1f m/s²\n", a_max);

    double a_design = 0.6 * a_max;
    printf("  Design decel.    = %.1f m/s² (60%% of max)\n", a_design);

    double L = zeeman_slower_length(v_i, 30.0, a_design);
    printf("  Slower length L  = %.2f m\n", L);

    double mu_eff = CA_MU_B;  /* for cycling transition */
    double B_entrance = zeeman_slower_field(0, v_i, a_design, k,
                                            Delta, mu_eff);
    printf("  B at entrance    = %.0f G\n", B_entrance * 1e4);

    double v_final = zeeman_slower_final_velocity(v_i, a_design, L);
    printf("  Final velocity   = %.1f m/s\n", v_final);

    /* Photon budget */
    printf("\n=== Photon Budget ===\n");
    double delta_v = v_i - v_final;
    double N_photons = delta_v / at->recoil_vel;
    printf("  Photons required = %.0f\n", N_photons);
    printf("  Scattering time  = %.2f ms\n",
           N_photons * at->gamma / (at->gamma * at->gamma) * 1e3);

    printf("\n=== Summary ===\n");
    printf("  Rb-87 can be laser cooled from 300 K\n");
    printf("  to %.1f μK via Doppler cooling,\n", T_D * 1e6);
    printf("  and to ~%d nK via sub-Doppler methods.\n",
           (int)(T_sub * 1e9));

    return 0;
}
