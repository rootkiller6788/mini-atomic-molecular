/**
 * feshbach_lattice_demo.c — Feshbach Resonances & Optical Lattices
 *
 * Demonstrates: Magnetic Feshbach resonance tuning of scattering
 * length, optical lattice band structure computation,
 * Bose-Hubbard model parameters, and the superfluid-Mott
 * insulator quantum phase transition.
 *
 * Usage: make feshbach_lattice_demo && ./feshbach_lattice_demo
 */

#include "cold_atom.h"
#include <stdio.h>

int main(void) {
    printf("========================================\n");
    printf(" Feshbach Resonances & Optical Lattices\n");
    printf("========================================\n\n");

    /* ==========================================
     * Part 1: Feshbach Resonance
     * ========================================== */
    printf("=== Part 1: Rb-87 Feshbach Resonance at 1007.4 G ===\n");

    double B0 = 1007.40;
    double Delta = 0.21;
    double a_bg = 100.4 * CA_A0;

    printf("\n  a(B) = a_bg [1 - Δ/(B-B₀)]\n");
    printf("  B₀ = %.2f G,  Δ = %.2f G,  a_bg = %.1f a₀\n\n",
           B0, Delta, a_bg / CA_A0);

    /* Scan across the resonance */
    printf("  Magnetic Field [G]    a [a₀]         Regime\n");
    double B_values[] = {0.0, 500.0, 1000.0, 1007.0, 1007.35, 1007.45,
                         1007.60, 1007.80, 1010.0, 1020.0, 1500.0};
    for (int i = 0; i < 11; i++) {
        double B = B_values[i];
        double a = feshbach_scattering_length(B, B0, Delta, a_bg);
        const char *regime;
        if (a > 1000.0 * CA_A0) regime = "molecular (a ≫ a_bg)";
        else if (a < -1000.0 * CA_A0) regime = "unitary (a → -∞)";
        else if (a < 0) regime = "attractive (a < 0)";
        else regime = "repulsive (a > 0)";
        printf("  %12.2f    %12.1f     %s\n", B, a / CA_A0, regime);
    }

    /* Zero crossing and bound state */
    double B_zc = feshbach_zero_crossing(B0, Delta);
    printf("\n  Zero-crossing: B = %.2f G\n", B_zc);

    double a_pos = 500.0 * CA_A0;  /* molecular side */
    double Eb_h = -feshbach_bound_state_energy(a_pos, 87.0 * CA_AMU)
                 / (CA_KB * 1e-9);  /* in nK */
    printf("  Bound state at a=500 a₀: E_b/k_B = %.1f nK\n", Eb_h);

    /* Inverse field control */
    double a_target = 50.0 * CA_A0;
    double B_for_a50 = feshbach_inverse_field(a_target, B0, Delta, a_bg);
    printf("  B for a = 50 a₀: B = %.3f G\n", B_for_a50);

    /* Inelastic loss */
    printf("\n  Inelastic loss rate (normalized):\n");
    for (int i = 0; i < 20; i++) {
        double B = 1007.0 + i * 0.1;
        double loss = feshbach_inelastic_loss(B, B0, Delta, 1.0);
        if (i % 4 == 0)
            printf("    B=%.1f G: K₂/K₂_bg = %.3f\n", B, loss);
    }

    /* ==========================================
     * Part 2: Optical Lattice Band Structure
     * ========================================== */
    printf("\n=== Part 2: 1D Optical Lattice Band Structure ===\n");
    double lambda_L = 1064e-9;
    double kL = 2.0 * CA_PI / lambda_L;
    double m = 87.0 * CA_AMU;
    double ER = recoil_energy(kL, m);
    double d = lattice_constant(kL);

    printf("  Lattice laser λ_L = %.0f nm\n", lambda_L * 1e9);
    printf("  Recoil energy E_R/h = %.2f kHz\n",
           ER / (CA_HBAR * 1000.0));
    printf("  Lattice spacing d = %.0f nm\n", d * 1e9);

    /* Band structure for several V₀/E_R */
    double V0_ER_values[] = {1.0, 3.0, 5.0, 8.0, 12.0, 20.0};
    printf("\n  Band Gaps at zone edge (q=1, in units of E_R):\n");
    printf("  V₀/E_R    Gap₀₁     Gap₁₂     Gap₂₃\n");
    for (int iv = 0; iv < 6; iv++) {
        double v = V0_ER_values[iv];
        double g01 = band_gap_1d(v, 0);
        double g12 = band_gap_1d(v, 1);
        double g23 = band_gap_1d(v, 2);
        printf("  %6.1f   %8.3f   %8.3f   %8.3f\n", v, g01, g12, g23);
    }

    /* Full band structure at V₀ = 8 E_R */
    printf("\n  Full band structure at V₀ = 8 E_R:\n");
    printf("  q=k/kL    Band 0    Band 1    Band 2    Band 3\n");
    double V0_ER = 8.0;
    double energies[8];
    for (int iq = 0; iq <= 10; iq++) {
        double q = iq / 10.0;
        band_structure_1d(q, V0_ER, 6, energies);
        printf("  %5.2f    %8.3f   %8.3f   %8.3f   %8.3f\n",
               q, energies[0], energies[1], energies[2], energies[3]);
    }

    /* ==========================================
     * Part 3: Bose-Hubbard Parameters
     * ========================================== */
    printf("\n=== Part 3: Bose-Hubbard Model Parameters ===\n");

    double a_s = 100.0 * CA_A0;  /* Rb-87 scattering length */
    double kL_a = kL * a_s;

    printf("  V₀/E_R    J/E_R       U/E_R       U/J\n");
    for (int iv = 0; iv < 6; iv++) {
        double v = V0_ER_values[iv];
        double J, U;
        bose_hubbard_parameters(v, kL_a, &J, &U);
        printf("  %6.1f   %10.3e  %10.3e  %8.1f\n", v, J, U, U/(J+1e-30));
    }

    /* ==========================================
     * Part 4: Superfluid–Mott Insulator Transition
     * ========================================== */
    printf("\n=== Part 4: Superfluid–Mott Insulator Transition ===\n");

    printf("  Critical (U/J)_c for unit filling (n₀=1):\n");
    printf("    Mean-field prediction: (U/J)_c = %.2f\n",
           mott_insulator_critical_uj(1));
    printf("    QMC result (3D cubic): (U/J)_c ≈ 29.34\n");

    printf("\n  Mott lobes tip positions (U/J):\n");
    for (int n0 = 1; n0 <= 5; n0++) {
        double z = 6.0;  /* 3D cubic lattice coordination number */
        double J_over_U_tip, mu_minus, mu_plus;
        mott_lobe_boundary(n0, z, &J_over_U_tip, &mu_minus, &mu_plus);
        printf("    n₀=%d: (J/U)_tip = %.4f  (U/J)_tip = %.1f\n",
               n0, J_over_U_tip, 1.0/(J_over_U_tip + 1e-20));
    }

    /* Superfluid fraction near transition */
    double UJ_c = mott_insulator_critical_uj(1);
    printf("\n  Superfluid fraction vs U/J (mean-field):\n");
    for (int i = 0; i <= 10; i++) {
        double UJ = i * UJ_c / 10.0;
        double fs = superfluid_fraction_mf(UJ, UJ_c);
        printf("    U/J=%.1f: f_s = %.3f\n", UJ, fs);
    }

    /* ==========================================
     * Part 5: Tight-Binding Dispersion
     * ========================================== */
    printf("\n=== Part 5: Tight-Binding Dispersion ===\n");
    double J_tb = 0.1 * ER;  /* hopping for V₀≈6 E_R */
    printf("  J = %.2e E_R,  Bandwidth = 4J = %.2e E_R\n", J_tb, 4.0*J_tb);

    printf("  kd/π      E(k)/E_R      m*/m\n");
    for (int i = 0; i <= 10; i++) {
        double kd = CA_PI * i / 10.0;
        double k = kd / d;
        double E = tight_binding_dispersion(J_tb, k, d);
        double m_eff = tight_binding_effective_mass(J_tb, d, k);
        printf("  %5.2f    %10.3f    %8.2f\n", kd/CA_PI, E/ER, m_eff/m);
    }

    /* ==========================================
     * Part 6: Anderson Localization
     * ========================================== */
    printf("\n=== Part 6: Anderson Localization in 1D ===\n");
    printf("  Localization length vs disorder strength:\n");
    printf("  W/J        ξ_loc/d    Ioffe-Regel\n");
    for (int i = 0; i < 10; i++) {
        double W_over_J = 0.2 + i * 0.4;
        double xi = anderson_localization_length_1d(1.0, W_over_J);
        double mfp = mean_free_path_disorder_1d(1.0, W_over_J, d);
        double kF = CA_PI / d;  /* half-filling */
        double IR = ioffe_regel_parameter(kF, mfp);
        printf("  %5.1f      %8.1f      %8.2f%s\n",
               W_over_J, xi/d, IR, IR < 1.0 ? " (localized)" : "");
    }

    /* ==========================================
     * Part 7: Haldane Model — Topological Phase
     * ========================================== */
    printf("\n=== Part 7: Haldane Model (Topological Band) ===\n");
    printf("  Chern number C vs M (t₂=0.1, φ=π/2):\n");
    for (int i = 0; i <= 10; i++) {
        double M = -1.0 + i * 0.2;
        double C = haldane_chern_number(M, 0.1, 0.5 * CA_PI);
        printf("    M=%.1f: C = %.0f%s\n", M, C,
               fabs(C) > 0.1 ? " (topological!)" : "");
    }

    double DK, DKp;
    haldane_dirac_masses(0.0, 0.1, 0.5 * CA_PI, &DK, &DKp);
    printf("\n  Dirac masses at M=0: Δ_K=%.3f, Δ_K'=%.3f\n", DK, DKp);

    printf("\n=== Summary ===\n");
    printf("  Feshbach resonances provide tuneable interactions.\n");
    printf("  Optical lattices create band structures and enable\n");
    printf("  quantum simulation of Hubbard models.\n");
    printf("  The superfluid-Mott insulator transition is a\n");
    printf("  paradigm of quantum phase transitions.\n");

    return 0;
}
