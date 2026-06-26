/**
 * @file    example_resonance.c
 * @brief   Resonance scattering — Breit-Wigner, Fano, and Feshbach profiles
 *
 * Demonstrates:
 *   - Breit-Wigner cross section near a shape resonance
 *   - Fano asymmetric line shape for autoionizing states
 *   - Feshbach resonance tuning of scattering length with magnetic field
 *   - Comparison of resonance profiles
 *
 * This is relevant to ultracold atom experiments (MIT, JILA, Innsbruck)
 * where Feshbach resonances are used to tune interactions.
 *
 * Reference: Chin et al., Rev. Mod. Phys. 82, 1225 (2010)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "../include/collision_dynamics.h"
#include "../include/resonance_scattering.h"

int main(void)
{
    printf("============================================================\n");
    printf("  Resonance Scattering — Breit-Wigner, Fano, Feshbach\n");
    printf("  (Chin, Grimm, Julienne, Tiesinga, RMP 2010)\n");
    printf("============================================================\n\n");

    /* ==================================================================
     * Part 1: Isolated Breit-Wigner Resonance
     * ================================================================== */

    printf("--- 1. Breit-Wigner Resonance Profile ---\n\n");

    resonance_params_t bw_res;
    memset(&bw_res, 0, sizeof(bw_res));
    bw_res.resonance_energy = 1.0 * COLLISION_EC;  /* 1 eV */
    bw_res.width = 0.05 * COLLISION_EC;            /* 50 meV */
    bw_res.partial_width_elastic = bw_res.width;   /* pure elastic */
    bw_res.l = 0;
    bw_res.background_phase = 0.0;

    printf("Resonance parameters:\n");
    printf("  E_R  = %.4f eV\n", collision_joule_to_ev(bw_res.resonance_energy));
    printf("  Γ    = %.4f meV\n", collision_joule_to_ev(bw_res.width) * 1000.0);
    printf("  l    = %d\n", bw_res.l);
    printf("\n");

    printf("  Energy (eV)    δ(E) [rad]    σ/σ_max\n");
    printf("  ------------   -----------    -------\n");

    double E_R = bw_res.resonance_energy;
    double Gamma = bw_res.width;

    /* Scan across the resonance */
    double E_values[] = {
        E_R - 2.0 * Gamma,
        E_R - 1.0 * Gamma,
        E_R - 0.5 * Gamma,
        E_R - 0.1 * Gamma,
        E_R,
        E_R + 0.1 * Gamma,
        E_R + 0.5 * Gamma,
        E_R + 1.0 * Gamma,
        E_R + 2.0 * Gamma
    };
    int n_points = 9;
    double k = sqrt(2.0 * COLLISION_ME * E_R) / COLLISION_HBAR;
    double sigma_max = breit_wigner_peak_cross_section(&bw_res, k);

    for (int i = 0; i < n_points; i++) {
        double E = E_values[i];
        double delta = breit_wigner_phase_shift(&bw_res, E);
        cross_section_t sigma;
        breit_wigner_cross_section(&sigma, &bw_res, E);
        printf("  %+.4e    %+.4f       %.4f\n",
               collision_joule_to_ev(E), delta, sigma.total);
    }

    printf("\n  Peak cross section (unitarity limit): σ_max = %.4e m²\n\n", sigma_max);

    /* ==================================================================
     * Part 2: Fano Profile — Different q Values
     * ================================================================== */

    printf("--- 2. Fano Resonance Profiles ---\n\n");

    resonance_params_t fano_res;
    memset(&fano_res, 0, sizeof(fano_res));
    fano_res.resonance_energy = 5.0 * COLLISION_EC;  /* 5 eV */
    fano_res.width = 0.2 * COLLISION_EC;             /* 200 meV */
    fano_res.background_phase = 0.1;

    /* Three different q values: q = 0 (window), q = 1, q = ∞ (BW) */
    double q_values[] = { 0.0, 1.0, 1000.0 }; /* large q ≈ Breit-Wigner */
    const char *q_labels[] = { "q=0 (window)", "q=1 (asymmetric)", "q→∞ (BW limit)" };

    for (int iq = 0; iq < 3; iq++) {
        fano_res.q_parameter = q_values[iq];
        printf("  Fano profile: %s\n", q_labels[iq]);

        double E_min = fano_res.resonance_energy - 3.0 * fano_res.width;
        double E_max = fano_res.resonance_energy + 3.0 * fano_res.width;
        double dE = (E_max - E_min) / 10.0;

        printf("    Reduced energy ε   Cross section σ(ε)\n");
        printf("    ----------------   -------------------\n");

        for (int i = 0; i <= 10; i++) {
            double E = E_min + dE * (double)i;
            double epsilon = (E - fano_res.resonance_energy) / (fano_res.width / 2.0);
            double sigma = fano_profile_cross_section(E, &fano_res, 1.0, 0.0);
            double delta = fano_phase_shift(E, &fano_res);
            printf("    %+.3f              %.4f (δ=%.4f)\n", epsilon, sigma, delta);
        }
        printf("\n");
    }

    /* ==================================================================
     * Part 3: Feshbach Resonance — Magnetic Field Tuning
     * ================================================================== */

    printf("--- 3. Feshbach Resonance: Scattering Length vs B-Field ---\n\n");

    /* Typical parameters for ⁸⁷Rb Feshbach resonance near 1007 G */
    double B0 = 1007.4;               /* resonance position [G] */
    double delta_fb = -10.0;          /* width [G] */
    double a_bg = 100.5 * COLLISION_A0; /* background scattering length */
    double mu_rb2 = collision_reduced_mass(
        87.0 * COLLISION_MP, 87.0 * COLLISION_MP);

    printf("Parameters (⁸⁷Rb-like):\n");
    printf("  B₀   = %.1f G\n", B0);
    printf("  Δ    = %.1f G\n", delta_fb);
    printf("  a_bg = %.1f a₀ = %.2e m\n",
           a_bg / COLLISION_A0, a_bg);
    printf("\n");

    printf("  B [G]        a_s [a₀]        E_b [kHz]\n");
    printf("  ------       -----------      ---------\n");

    double B_values[] = {
        B0 - 20.0, B0 - 10.0, B0 - 5.0, B0 - 1.0,
        B0 - 0.1, B0 + 0.1, B0 + 1.0, B0 + 5.0, B0 + 10.0, B0 + 20.0
    };

    for (int i = 0; i < 10; i++) {
        double B = B_values[i];
        double a_s = feshbach_scattering_length(B, B0, delta_fb, a_bg);
        double E_b = feshbach_bound_state_energy(B, B0, delta_fb, a_bg, mu_rb2);

        /* Convert bound state energy to kHz (typical ultracold unit) */
        double E_b_kHz = E_b / (COLLISION_HBAR * 2.0 * M_PI * 1000.0);

        printf("  %+8.1f     %+12.1f     %+12.3f\n",
               B, a_s / COLLISION_A0, E_b_kHz);
    }

    /* Three-body recombination estimate */
    double a_s_near = feshbach_scattering_length(B0 + 0.5, B0, delta_fb, a_bg);
    double v_thermal = sqrt(8.0 * COLLISION_KB * 1e-6 / (M_PI * mu_rb2));
    double L3 = feshbach_three_body_rate(a_s_near, v_thermal, mu_rb2);

    printf("\n  Three-body recombination coefficient near resonance:\n");
    printf("  L₃ = %.4e m⁶/s\n", L3);

    /* ==================================================================
     * Part 4: Overlapping Resonances
     * ================================================================== */

    printf("\n--- 4. Overlapping Two-Resonance Cross Section ---\n\n");

    resonance_params_t r1, r2;
    memset(&r1, 0, sizeof(r1));
    memset(&r2, 0, sizeof(r2));
    r1.resonance_energy = 10.0 * COLLISION_EC;
    r1.width = 2.0 * COLLISION_EC;
    r1.l = 0;
    r2.resonance_energy = 12.0 * COLLISION_EC;
    r2.width = 2.0 * COLLISION_EC;
    r2.l = 0;

    double coupling = 1.0 * COLLISION_EC;
    double k2 = 5.0 / COLLISION_A0;

    printf("  Two overlapping s-wave resonances:\n");
    printf("  E₁ = %.1f eV, Γ₁ = %.1f eV\n",
           collision_joule_to_ev(r1.resonance_energy),
           collision_joule_to_ev(r1.width));
    printf("  E₂ = %.1f eV, Γ₂ = %.1f eV\n",
           collision_joule_to_ev(r2.resonance_energy),
           collision_joule_to_ev(r2.width));
    printf("  Coupling W = %.1f eV\n\n", collision_joule_to_ev(coupling));

    printf("  Energy [eV]    Cross Section\n");
    printf("  -----------    -------------\n");

    for (int i = 0; i <= 20; i++) {
        double E = 5.0 * COLLISION_EC
                   + (double)i * 1.0 * COLLISION_EC;
        cross_section_t sigma_ov;
        overlapping_resonances_cross_section(&sigma_ov, &r1, &r2, coupling, E, k2);
        printf("  %6.2f         %.4e\n",
               collision_joule_to_ev(E), sigma_ov.total);
    }

    printf("\n============================================================\n");
    printf("  Resonance scattering example complete.\n");
    printf("  Key physics: Feshbach resonance enables tunable interactions.\n");
    printf("============================================================\n");

    return 0;
}
