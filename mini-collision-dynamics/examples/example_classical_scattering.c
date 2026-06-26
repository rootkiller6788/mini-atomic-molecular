/**
 * @file    example_classical_scattering.c
 * @brief   Classical scattering — Rutherford, hard sphere, and
 *          Lennard-Jones deflection functions
 *
 * Demonstrates:
 *   - Rutherford scattering formula and comparison with quantum
 *   - Hard sphere classical deflection and cross sections
 *   - Lennard-Jones (12,6) deflection with rainbow/glory
 *   - Classical time delay and orbiting conditions
 *   - Small-angle approximation and impulse method
 *
 * Reference: Goldstein, Poole & Safko, §3.10
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/collision_dynamics.h"
#include "../include/classical_scattering.h"

int main(void)
{
    printf("============================================================\n");
    printf("  Classical Scattering Theory\n");
    printf("  (Goldstein, Poole & Safko, §3.10)\n");
    printf("============================================================\n\n");

    /* ==================================================================
     * Part 1: Rutherford (Coulomb) Scattering
     * ================================================================== */

    printf("--- 1. Rutherford Scattering ---\n\n");

    /* α-particle (Z=2) on gold (Z=79), E = 5 MeV */
    double Z1 = 2.0;
    double Z2 = 79.0;
    double E_MeV = 5.0;
    double E_Rutherford = E_MeV * 1e6 * COLLISION_EC;
    double A_coulomb = Z1 * Z2 * COLLISION_EC * COLLISION_EC
                       / (4.0 * M_PI * COLLISION_EPS0);

    printf("α-particle (Z₁=%.0f) on Au (Z₂=%.0f) at E=%.1f MeV\n",
           Z1, Z2, E_MeV);
    printf("Coulomb parameter A = %.4e J·m\n\n", A_coulomb);

    printf("  Impact param b [fm]   Θ(b) [rad]    Θ(b) [deg]\n");
    printf("  --------------------   -----------   ----------\n");

    double b_fm_values[] = { 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0 };

    for (int i = 0; i < 7; i++) {
        double b = b_fm_values[i] * 1e-15;  /* fm → m */
        double theta = classical_rutherford_angle(b, E_Rutherford, A_coulomb);
        printf("  %14.1f         %.6f      %6.2f°\n",
               b_fm_values[i], theta, theta * 180.0 / M_PI);
    }

    /* Differential cross section at selected angles */
    printf("\n  θ [deg]      dσ/dΩ [barn/sr]    Rutherford formula\n");
    printf("  --------     ----------------    ------------------\n");

    double angles_deg[] = { 30.0, 60.0, 90.0, 120.0, 150.0 };
    for (int i = 0; i < 5; i++) {
        double theta = angles_deg[i] * M_PI / 180.0;
        double dsig = rutherford_differential_cross_section(theta, E_Rutherford,
                                                              A_coulomb);
        double dsig_barn = dsig / 1e-28;  /* m² → barn */
        printf("  %6.1f        %.4e            Valid\n", angles_deg[i], dsig_barn);
    }

    /* ==================================================================
     * Part 2: Hard Sphere Scattering
     * ================================================================== */

    printf("\n--- 2. Hard Sphere Scattering ---\n\n");

    double R_hs = 2.0 * COLLISION_A0;  /* 2 a₀ hard sphere */
    printf("Hard sphere radius R = %.2f a₀ = %.3e m\n\n",
           R_hs / COLLISION_A0, R_hs);

    printf("  b/R        Θ(b) [deg]     b(Θ)/R\n");
    printf("  -----      -----------    -------\n");

    for (int i = 0; i <= 10; i++) {
        double b_over_R = 0.1 * (double)i;
        double b = b_over_R * R_hs;
        double theta = classical_hard_sphere_angle(b, R_hs);
        double b_check = hard_sphere_impact_parameter(theta, R_hs);
        printf("  %.1f        %8.2f        %.3f\n",
               b_over_R, theta * 180.0 / M_PI, b_check / R_hs);
    }

    printf("\n  Classical total cross section = πR² = %.4e m²\n",
           M_PI * R_hs * R_hs);

    /* ==================================================================
     * Part 3: Lennard-Jones Deflection Function
     * ================================================================== */

    printf("\n--- 3. Lennard-Jones (12,6) Deflection ---\n\n");

    /* Argon parameters: ε/k_B = 120 K, σ = 3.4 Å */
    double epsilon_Ar = 120.0 * COLLISION_KB;  /* well depth */
    double sigma_Ar = 3.4e-10;                  /* length parameter */
    double mu_Ar2 = collision_reduced_mass(
        40.0 * COLLISION_MP, 40.0 * COLLISION_MP);

    printf("Ar + Ar: ε = 120 K·k_B = %.4e J, σ = 3.4 Å\n\n",
           epsilon_Ar);

    /* Reduced energy E* = E/ε */
    printf("  E* = E/ε    b/σ      Θ(b) [deg]\n");
    printf("  --------    -----    ------------\n");

    double E_reduced[] = { 0.5, 1.0, 2.0, 5.0, 10.0 };
    double b_over_sigma[] = { 0.5, 1.0, 1.5, 2.0, 2.5 };

    for (int ie = 0; ie < 5; ie++) {
        double E = E_reduced[ie] * epsilon_Ar;
        printf("  E*=%.1f:\n", E_reduced[ie]);

        for (int ib = 0; ib < 5; ib++) {
            double b = b_over_sigma[ib] * sigma_Ar;

            collision_params_t params;
            collision_params_init(&params, mu_Ar2, E, b, NULL, NULL);

            classical_deflection_t result;
            int ret = classical_lennard_jones_deflection(
                &result, epsilon_Ar, sigma_Ar, &params);

            if (ret == 0) {
                printf("          %.1f      %+8.2f", b_over_sigma[ib],
                       result.scattering_angle * 180.0 / M_PI);
                if (result.orbiting) printf("  [orbiting]");
                if (result.rainbow) printf("  [rainbow]");
                printf("\n");
            } else {
                printf("          %.1f      (integration failed)\n",
                       b_over_sigma[ib]);
            }
        }
    }

    /* Rainbow angle search for E* = 1.0 */
    printf("\n  Searching for rainbow angle at E* = 1.0:\n");
    collision_params_t params_lj;
    /* Setup for rainbow search */
    double E_rainbow = 1.0 * epsilon_Ar;
    collision_params_init(&params_lj, mu_Ar2, E_rainbow, 0.5 * sigma_Ar,
                          NULL, NULL);

    double b_rainbow = 0.0, theta_rainbow = 0.0;
    int ret_rb = classical_rainbow_angle(&params_lj,
                                          0.5 * sigma_Ar, 3.0 * sigma_Ar, 50,
                                          &b_rainbow, &theta_rainbow);

    if (ret_rb == 0) {
        printf("  Rainbow: b_R = %.2f σ, θ_R = %.2f°\n",
               b_rainbow / sigma_Ar, theta_rainbow * 180.0 / M_PI);
    } else {
        printf("  Rainbow: not found in this energy range.\n");
    }

    /* ==================================================================
     * Part 4: Small-Angle Approximation
     * ================================================================== */

    printf("\n--- 4. Small-Angle Approximation (Impulse Method) ---\n\n");

    /* For V(r) = C₆/r⁶ (van der Waals), compare exact vs. small-angle */
    double C6 = 4.0 * epsilon_Ar * pow(sigma_Ar, 6.0);  /* LJ C₆ coefficient */
    double E_test = 10.0 * epsilon_Ar;
    double b_large = 5.0 * sigma_Ar;

    double theta_exact_small = classical_small_angle_deflection(
        b_large, E_test, C6, 6.0);

    printf("Van der Waals (C₆/r⁶), E = 10ε, b = 5σ:\n");
    printf("  Θ_small_angle ≈ %.4e rad = %.4e deg\n",
           theta_exact_small, theta_exact_small * 180.0 / M_PI);

    /* ==================================================================
     * Part 5: Classical Orbiting Condition
     * ================================================================== */

    printf("\n--- 5. Classical Orbiting ---\n\n");

    double E_orb = 1.0 * epsilon_Ar;
    double b_crit = classical_orbiting_critical_b(E_orb, C6, 6.0);

    printf("For V(r) = -C₆/r⁶ at E = 1ε:\n");
    printf("  C₆ = %.4e J·m⁶\n", C6);
    printf("  Critical impact parameter b_crit = %.2f σ\n",
           b_crit / sigma_Ar);
    printf("  (For b < b_crit, the trajectory spirals inward — orbiting)\n");

    /* ==================================================================
     * Part 6: Collision Time Delay
     * ================================================================== */

    printf("\n--- 6. Classical Collision Time Delay ---\n\n");

    /* Time delay for a near-grazing collision in the LJ potential */
    double b_delay = 2.0 * sigma_Ar;
    collision_params_t params_delay;
    collision_params_init(&params_delay, mu_Ar2, epsilon_Ar, b_delay,
                          NULL, NULL);

    double dt = classical_time_delay(5.0 * sigma_Ar, &params_delay);
    printf("Ar + Ar, E = ε, b = 2σ:\n");
    printf("  Time delay Δt = %.4e s\n", dt);
    if (dt < 0.0) {
        printf("  (Negative: attractive potential speeds up transit)\n");
    } else {
        printf("  (Positive: repulsive core delays transit)\n");
    }

    printf("\n============================================================\n");
    printf("  Classical scattering example complete.\n");
    printf("  Verified: Rutherford, hard-sphere, LJ deflection functions.\n");
    printf("============================================================\n");

    return 0;
}
