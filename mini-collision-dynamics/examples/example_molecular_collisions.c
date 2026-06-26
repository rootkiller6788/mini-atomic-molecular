/**
 * @file    example_molecular_collisions.c
 * @brief   Molecular collision processes — Penning ionization, Langevin
 *          capture, charge exchange, and temperature-dependent rates
 *
 * Demonstrates:
 *   - Penning ionization: cross section vs. energy, thermal rate
 *   - Langevin capture model for ion-molecule reactions
 *   - Charge exchange: resonant (Firsov) and non-resonant (Demkov)
 *   - Landau-Teller vibrational relaxation rates
 *   - Maxwell-Boltzmann thermal averaging of rate coefficients
 *
 * Applications: interstellar chemistry, plasma diagnostics,
 * ultracold molecule formation.
 *
 * References:
 *   - Hasted, "Physics of Atomic Collisions" (1972)
 *   - Smith, "Ion-Atom Collisions" (1989)
 *   - Levine, "Molecular Reaction Dynamics" (2005)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/collision_dynamics.h"
#include "../include/molecular_collisions.h"

/* --------------------------------------------------------------------------
 * Helper: cross section as function of E for thermal averaging demo
 * -------------------------------------------------------------------------- */
static double demo_sigma_fn(double E, const void *params)
{
    const double *p = (const double *)params;
    double alpha_pol = p[0];
    /* Langevin cross section: σ(E) = π √(2α/E) */
    return langevin_cross_section(E, alpha_pol);
}

int main(void)
{
    printf("============================================================\n");
    printf("  Molecular Collision Processes\n");
    printf("  (Penning, Langevin, Charge Exchange, Vibrational Relax.)\n");
    printf("============================================================\n\n");

    /* ==================================================================
     * Part 1: Penning Ionization
     * ================================================================== */

    printf("--- 1. Penning Ionization: He*(2³S) + Ar → He + Ar⁺ + e⁻ ---\n\n");

    /* He*(2³S) has excitation energy ~19.82 eV
     * Ar ionization potential = 15.76 eV
     * Reaction is exothermic by ~4.06 eV → Penning ionization occurs */
    double Gamma0 = 0.1 * COLLISION_EH;  /* autoionization width ~ 2.7 eV */
    double rho = 0.5 * COLLISION_A0;     /* range parameter */
    double mu_penning = collision_reduced_mass(
        4.0 * COLLISION_MP,  /* He */
        40.0 * COLLISION_MP  /* Ar */
    );

    printf("Reduced mass μ = %.2f amu\n", mu_penning / COLLISION_AMU);
    printf("Autoionization width Γ₀ = %.2f eV\n", collision_joule_to_ev(Gamma0));
    printf("Range parameter ρ = %.2f a₀\n\n", rho / COLLISION_A0);

    printf("  Energy [eV]    σ_Penning [m²]    v_rel [m/s]\n");
    printf("  ------------   ----------------   ------------\n");

    double E_eV_values[] = { 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0 };
    int n_energies = 7;

    for (int i = 0; i < n_energies; i++) {
        double E = E_eV_values[i] * COLLISION_EC;
        double sigma = penning_cross_section_exchange(E, mu_penning, Gamma0, rho);
        double v_rel = sqrt(2.0 * E / mu_penning);
        printf("  %7.2f        %.4e        %.2e\n",
               E_eV_values[i], sigma, v_rel);
    }

    /* Thermal rate constant at room temperature */
    double T_room = 300.0;
    double k_thermal = penning_rate_constant_thermal(T_room, mu_penning,
                                                      Gamma0, rho);
    printf("\n  Thermal rate constant at T=300 K:\n");
    printf("  k_P = %.4e m³/s = %.4e cm³/s\n",
           k_thermal, k_thermal * 1e6);
    printf("  (Typical experimental value: ~5×10⁻¹⁰ cm³/s)\n\n");

    /* ==================================================================
     * Part 2: Langevin Capture Model for Ion-Molecule Reactions
     * ================================================================== */

    printf("--- 2. Langevin Capture: He⁺ + H₂ → He + H₂⁺ ---\n\n");

    /* H₂ polarizability α ≈ 0.80 Å³ (experimental) */
    double alpha_H2 = 0.80e-30;  /* C·m²/V = F·m² (in SI: α' = α/(4πε₀) ≈ 0.80 Å³) */
    double mu_lang = collision_reduced_mass(
        4.0 * COLLISION_MP,  /* He⁺ */
        2.0 * COLLISION_MP   /* H₂ */
    );

    double k_L = langevin_capture_rate(alpha_H2, mu_lang);
    printf("Polarizability of H₂: α = 0.80 Å³\n");
    printf("Reduced mass: μ = %.2f amu\n", mu_lang / COLLISION_AMU);
    printf("\nLangevin rate constant:\n");
    printf("  k_L = %.4e m³/s = %.4e cm³/s\n", k_L, k_L * 1e6);
    printf("  (Temperature-independent — hallmark of ion-molecule reactions)\n\n");

    /* Energy-dependent cross section */
    printf("  Energy [eV]    σ_L [m²]        b_crit [a₀]\n");
    printf("  ------------   --------------   ------------\n");

    double E_lang_values[] = { 0.01, 0.1, 1.0, 10.0 };
    for (int i = 0; i < 4; i++) {
        double E = E_lang_values[i] * COLLISION_EC;
        double sigma = langevin_cross_section(E, alpha_H2);
        double b_c = langevin_critical_impact_parameter(E, alpha_H2);
        printf("  %7.2f        %.4e       %.1f\n",
               E_lang_values[i], sigma, b_c / COLLISION_A0);
    }

    /* Thermal averaging example */
    double T_values[] = { 10.0, 50.0, 100.0, 300.0, 1000.0 };
    printf("\n  Thermally averaged rate coefficients:\n");
    printf("  T [K]     k(T) [m³/s]          k_Q(T) [m³/s] (quantum)\n");
    printf("  ------    --------------       ------------------------\n");

    double alpha_data[1] = { alpha_H2 };
    for (int i = 0; i < 5; i++) {
        double k_T = thermal_rate_coefficient(T_values[i], mu_lang,
                                               demo_sigma_fn, alpha_data, 6);
        double k_QT = langevin_rate_thermal_quantum(T_values[i], alpha_H2, mu_lang);
        printf("  %6.1f    %.4e          %.4e\n", T_values[i], k_T, k_QT);
    }

    /* ==================================================================
     * Part 3: Charge Exchange
     * ================================================================== */

    printf("\n--- 3. Charge Exchange Processes ---\n\n");

    /* 3a: Resonant charge exchange (H⁺ + H → H + H⁺) */
    printf("  3a. Resonant: H⁺ + H → H + H⁺\n\n");

    double mu_H = collision_reduced_mass(COLLISION_MP, COLLISION_MP);
    double E_ref = 1000.0 * COLLISION_EC;  /* 1 keV reference */
    double f0 = 18.0;  /* Firsov parameters for H⁺ + H */
    double f1 = 2.0;

    printf("  Energy [keV]   σ_CE [m²]\n");
    printf("  ------------   ----------\n");

    double E_ce_values[] = { 0.1, 0.5, 1.0, 5.0, 10.0, 50.0, 100.0 };
    for (int i = 0; i < 7; i++) {
        double E = E_ce_values[i] * 1000.0 * COLLISION_EC;
        double sigma = charge_exchange_firsov(E, E_ref, f0, f1);
        printf("  %8.1f       %.4e\n", E_ce_values[i], sigma);
    }

    /* 3b: Rapp-Francis model for same system */
    printf("\n  3b. Rapp-Francis model comparison:\n");
    double I_H = 13.6 * COLLISION_EC;
    for (int i = 0; i < 5; i++) {
        double E = E_ce_values[i] * 1000.0 * COLLISION_EC;
        double sigma_rf = charge_exchange_rapp_francis(E, I_H, mu_H);
        printf("  E = %.1f keV: σ_RF = %.4e m²\n", E_ce_values[i], sigma_rf);
    }

    /* 3c: Non-resonant charge exchange (Demkov) */
    printf("\n  3c. Non-resonant: He⁺ + Ne → He + Ne⁺\n");
    printf("      (ΔE = I_He - I_Ne = 24.59 - 21.56 = 3.03 eV)\n\n");

    double delta_E = 3.03 * COLLISION_EC;
    double a_demkov = COLLISION_A0 * 3.0;
    double mu_demkov = collision_reduced_mass(
        4.0 * COLLISION_MP, 20.0 * COLLISION_MP);

    printf("  Energy [eV]    Massey ξ      σ_Demkov [m²]\n");
    printf("  ------------   ----------    --------------\n");

    for (int i = 0; i < 7; i++) {
        double E = E_eV_values[i] * COLLISION_EC;
        double v_rel = sqrt(2.0 * E / mu_demkov);
        double massey = a_demkov * fabs(delta_E) / (COLLISION_HBAR * v_rel);
        double sigma = charge_exchange_demkov(E, delta_E, mu_demkov, a_demkov);
        printf("  %7.2f        %6.2f         %.4e\n",
               E_eV_values[i], massey, sigma);
    }

    /* ==================================================================
     * Part 4: Vibrational Relaxation (Landau-Teller)
     * ================================================================== */

    printf("\n--- 4. Landau-Teller Vibrational Relaxation ---\n\n");

    /* N₂ vibrational relaxation in Ar bath gas
     * ħω ≈ 0.29 eV (N₂ stretch), well depth ~ 100 K, range ~ 0.3 Å */
    double omega_vib = 0.29 * COLLISION_EC / COLLISION_HBAR; /* rad/s */
    double T_theta_v = COLLISION_HBAR * omega_vib / COLLISION_KB;
    double well_depth = 100.0 * COLLISION_KB; /* ~100 K */
    double range = 0.3e-10; /* 0.3 Å */
    double mu_lt = collision_reduced_mass(
        28.0 * COLLISION_MP, 40.0 * COLLISION_MP);

    printf("N₂(v=1) + Ar → N₂(v=0) + Ar (V-T relaxation)\n");
    printf("θ_v = ħω/k_B = %.0f K\n", T_theta_v);
    printf("μ = %.1f amu\n\n", mu_lt / COLLISION_AMU);

    printf("  T [K]      k_{1→0} [m³/s]    Notes\n");
    printf("  ------     ----------------   ------------------\n");

    double T_lt[] = { 300.0, 1000.0, 2000.0, 5000.0, 10000.0 };
    for (int i = 0; i < 5; i++) {
        double k_vt = vibrational_relaxation_landau_teller(
            T_lt[i], omega_vib, mu_lt, well_depth, range);
        printf("  %6.0f     %.4e        ", T_lt[i], k_vt);
        if (T_lt[i] < T_theta_v) {
            printf("(deep cryogenic)\n");
        } else {
            printf("(thermal regime)\n");
        }
    }

    printf("\n  Note: Landau-Teller predicts k ∝ exp(-3(θ_v/T)^{1/3}).\n");
    printf("  At T ≪ θ_v, relaxation is exponentially suppressed.\n");

    /* ==================================================================
     * Part 5: Collision Rate Density Example (Application)
     * ================================================================== */

    printf("\n--- 5. Applications: Collision Rate Densities ---\n\n");

    /* Example: Interstellar cloud conditions
     * n_H2 ≈ 10⁴ cm⁻³ = 10¹⁰ m⁻³
     * T ≈ 10 K
     */
    double n_H2_cloud = 1e10;  /* m⁻³ */
    double n_ion_cloud = 1e4;  /* m⁻³ (ionisation fraction ~10⁻⁶) */
    double sigma_cloud = 1e-19; /* m² */
    double v_cloud = sqrt(8.0 * COLLISION_KB * 10.0
                          / (M_PI * COLLISION_MP));

    double R_cloud = two_body_collision_rate(n_ion_cloud, n_H2_cloud,
                                              sigma_cloud, v_cloud);
    printf("Interstellar cloud (T=10 K, n_H₂=10⁴ cm⁻³):\n");
    printf("  Ion-molecule reaction rate = %.4e m⁻³·s⁻¹\n", R_cloud);
    printf("  = %.4e cm⁻³·s⁻¹\n\n", R_cloud * 1e-6);

    /* Example: Laboratory plasma
     * n_e ≈ 10¹⁸ m⁻³, T ≈ 1 eV
     */
    double n_e_lab = 1e18;
    double E_lab = 1.0 * COLLISION_EC;
    double v_lab = sqrt(2.0 * E_lab / COLLISION_ME);
    double sigma_lab = M_PI * COLLISION_A0 * COLLISION_A0; /* ~π a₀² */
    double R_lab = two_body_collision_rate(n_e_lab, n_e_lab,
                                            sigma_lab, v_lab);
    printf("Laboratory plasma (T=1 eV, n_e=10¹⁸ m⁻³):\n");
    printf("  Electron-electron collision rate = %.4e m⁻³·s⁻¹\n", R_lab);

    printf("\n============================================================\n");
    printf("  Molecular collision processes example complete.\n");
    printf("  Key applications: astrochemistry, plasma physics, cold atoms.\n");
    printf("============================================================\n");

    return 0;
}
