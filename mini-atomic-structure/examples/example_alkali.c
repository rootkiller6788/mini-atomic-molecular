/**
 * @file example_alkali.c
 * @brief Alkali Atoms — Quantum Defect Theory, Rydberg Series, Doublet Splitting
 *
 * Demonstrates quantum defect theory for alkali atoms (Li, Na, K, Rb, Cs),
 * Rydberg-Ritz energy levels, principal and sharp spectral series,
 * fine-structure doublet splitting, and Boltzmann population ratios
 * relevant for astrophysical spectroscopy.
 */

#include "atomic_structure.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void)
{
    printf("===============================================================\n");
    printf("  Alkali Atoms — Quantum Defect Theory and Spectra\n");
    printf("===============================================================\n\n");

    /* ---- L6: Quantum Defect Parameters ---- */
    printf("--- Quantum Defect Parameters δ_l ---\n");
    printf("Element   δ_s      δ_p      δ_d      δ_f      IE [eV]\n");
    printf("---------------------------------------------------------\n");

    const char *alkalis[] = {"Li", "Na", "K", "Rb", "Cs"};
    for (int i = 0; i < 5; i++) {
        as_quantum_defect qd = as_alkali_quantum_defect(alkalis[i]);
        printf("%-8s  %7.4f  %7.4f  %7.4f  %7.4f  %8.4f\n",
               alkalis[i], qd.delta_s, qd.delta_p,
               qd.delta_d, qd.delta_f, qd.ionization_energy);
    }

    /* ---- L6: Effective Quantum Numbers for Sodium ---- */
    printf("\n--- Sodium (Na) Effective Quantum Numbers ---\n");
    as_quantum_defect qd_Na = as_alkali_quantum_defect("Na");
    printf("State    n    n*       E [cm⁻¹] (from g.s.)\n");
    printf("---------------------------------------------\n");

    for (int n = 3; n <= 8; n++) {
        double E = as_rydberg_ritz_energy(n, 0, &qd_Na);
        double n_star = as_effective_quantum_number(n, 0, &qd_Na);
        printf("ns       %-4d %-8.4f %10.2f\n", n, n_star, E);
    }

    printf("\nNa 3s → 3p (D-line doublet):\n");
    double E_3p = as_rydberg_ritz_energy(3, 1, &qd_Na);

    /* ---- L6: Alkali Doublet Splitting (Fine Structure) ---- */
    printf("\n--- Alkali Fine-Structure Doublets (²P_{3/2} - ²P_{1/2}) ---\n");
    printf("Element  n    Doublet [cm⁻¹]   D1 [nm]    D2 [nm]\n");
    printf("------------------------------------------------------\n");

    /* Known experimental values */
    struct { const char *sym; int n; double D1_nm; double D2_nm; double dx_cm1; } alk_data[] = {
        {"Li", 2, 670.791, 670.776, 0.336},
        {"Na", 3, 589.592, 588.995, 17.196},
        {"K",  4, 769.896, 766.490, 57.72},
        {"Rb", 5, 794.760, 780.027, 237.60},
        {"Cs", 6, 894.347, 852.110, 554.04},
    };

    for (int i = 0; i < 5; i++) {
        printf("%-7s %-4d %12.3f     %8.3f  %8.3f\n",
               alk_data[i].sym, alk_data[i].n,
               alk_data[i].dx_cm1,
               alk_data[i].D1_nm, alk_data[i].D2_nm);
    }

    printf("\n→ Doublet splitting increases ∝ Z⁴ (spin-orbit scaling)\n");

    /* ---- L6: Rydberg Series for Na (s, p, d) ---- */
    printf("\n--- Na s-Series (Sharp) from n=3 to n=10 ---\n");
    double s_energies[20];
    int n_s = as_rydberg_series(&qd_Na, 0, 3, 10, s_energies, 20);
    for (int i = 0; i < n_s; i++) {
        printf("n=%2d  E = %10.2f cm⁻¹\n", 3 + i, s_energies[i]);
    }

    printf("\n--- Na p-Series (Principal) from n=3 to n=8 ---\n");
    double p_energies[20];
    int n_p = as_rydberg_series(&qd_Na, 1, 3, 8, p_energies, 20);
    for (int i = 0; i < n_p; i++) {
        printf("n=%2d  E = %10.2f cm⁻¹\n", 3 + i, p_energies[i]);
    }

    /* ---- L7: Doppler Broadening for Na D lines ---- */
    printf("\n--- Doppler Broadening of Na D2 Line (589.0 nm) ---\n");
    double nu0 = AS_C / 589.0e-9;
    double T_values[] = {300.0, 500.0, 1000.0, 2000.0, 5000.0};

    for (int i = 0; i < 5; i++) {
        double T = T_values[i];
        double dw = as_doppler_width(nu0, T, 23.0 * AS_M_P);
        double dw_GHz = dw / 1e9;
        double dw_cm1 = dw / (AS_C * 100.0);
        printf("T = %6.0f K:  Δν_D = %8.3f GHz  = %8.4f cm⁻¹\n",
               T, dw_GHz, dw_cm1);
    }

    /* ---- L7: Voigt Profile at Na D2 Conditions ---- */
    printf("\n--- Voigt Profile at Na D2 Line Center ---\n");
    double T_demo = 500.0;
    double sigma_GHz = as_doppler_width(nu0, T_demo, 23.0 * AS_M_P) / 1e9;
    /* Natural linewidth of Na D2: A ~ 6.14×10⁷ s⁻¹ → Γ ~ 9.8 MHz */
    double gamma_GHz = 0.0098;  /* ~10 MHz in GHz */

    printf("At T = %.0f K:\n", T_demo);
    printf("  Gaussian width σ = %.4f GHz\n", sigma_GHz);
    printf("  Lorentzian HWHM = %.4f GHz (natural)\n", gamma_GHz);

    double peak = as_voigt_profile(0.0, sigma_GHz, gamma_GHz);
    printf("  Voigt peak V(0) = %.6f GHz⁻¹\n", peak);

    /* Width measurement: find HWHM */
    double half = 0.5 * peak;
    double x_hwhm = 0.0;
    for (double x = 0.0; x < 10.0 * sigma_GHz; x += 0.001) {
        if (as_voigt_profile(x, sigma_GHz, gamma_GHz) < half) {
            x_hwhm = x;
            break;
        }
    }
    printf("  Voigt HWHM ≈ %.4f GHz\n", x_hwhm);
    printf("  (Compare: Gaussian HWHM = %.4f GHz, Lorentzian HWHM = %.4f GHz)\n",
           sigma_GHz * sqrt(2.0 * log(2.0)), gamma_GHz);

    /* ---- L7: Boltzmann Population ---- */
    printf("\n--- Boltzmann Excitation Ratios for Na ---\n");
    double delta_E_Na_D = 2.104;  /* eV for 3s→3p */
    printf("ΔE = %.3f eV, g_u/g_l = 2\n", delta_E_Na_D);
    for (int logT = 2; logT <= 5; logT++) {
        double T = pow(10.0, logT);
        double ratio = as_boltzmann_ratio(4, 2, delta_E_Na_D, T);
        printf("T = %6.0f K: n_u/n_l = %12.4e\n", T, ratio);
    }

    printf("\n===============================================================\n");
    printf("  Alkali atom spectra example complete.\n");
    printf("===============================================================\n");
    return 0;
}
