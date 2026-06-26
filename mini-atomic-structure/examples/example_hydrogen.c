/**
 * @file example_hydrogen.c
 * @brief Hydrogen Atom — Energy Levels, Wavefunctions, Radiative Transitions
 *
 * Demonstrates the complete hydrogenic atom: Bohr energy levels,
 * radial wavefunctions, expectation values, radiative transition rates,
 * and the Rydberg formula for spectral series.
 *
 * Example output: Balmer series wavelengths, Lyman-alpha rate, 1s properties.
 */

#include "atomic_structure.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("===============================================================\n");
    printf("  Hydrogen Atom — Energy Levels and Radiative Properties\n");
    printf("===============================================================\n\n");

    /* ---- L2: Bohr Energy Levels ---- */
    printf("--- Hydrogen Energy Levels (Bohr Model) ---\n");
    printf("Quantum state         Energy [eV]    Comment\n");
    printf("----------------------------------------------------\n");
    for (int n = 1; n <= 6; n++) {
        double E = as_hydrogen_energy_ev(1, n);
        printf("n = %d                  %+8.4f", n, E);
        if (n == 1) printf("      Ground state");
        if (n == 2) printf("      First excited");
        printf("\n");
    }

    /* Ionization energy */
    printf("\nIonization energy: %.6f eV\n", -as_hydrogen_energy_ev(1, 1));

    /* ---- L2: Rydberg Formula — Balmer Series ---- */
    printf("\n--- Balmer Series (n1=2) ---\n");
    printf("Transition    Wavelength [nm]    Color\n");
    printf("----------------------------------------\n");
    const char *color_names[] = {"", "", "Red (Hα)", "Blue-green (Hβ)",
                                  "Violet (Hγ)", "Violet (Hδ)",
                                  "UV (Hε)", "UV"};
    for (int n2 = 3; n2 <= 7; n2++) {
        double sigma = as_rydberg_wavenumber(2, n2, AS_RY_INF);
        double lambda = 1.0 / sigma * 1e9;  /* Convert m^-1 → nm */
        printf("%d → 2          %8.3f          %s\n", n2, lambda,
               (n2 < 8) ? color_names[n2] : "UV");
    }

    /* ---- L3: Radial Wavefunctions ---- */
    printf("\n--- Hydrogen 1s Radial Wavefunction ---\n");
    printf("r [a0]    R_10(r)    r²|R|² (prob density)\n");
    printf("--------------------------------------------\n");
    double r_values[] = {0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0};
    for (int i = 0; i < 8; i++) {
        double r = r_values[i];
        double R = as_hydrogenic_radial_R(1, 0, 1, r);
        double prob = as_radial_probability_density(1, 0, 1, r);
        printf("%6.2f    %10.6f    %10.6f\n", r, R, prob);
    }

    /* Maximum of r²|R|² at r = a0 */
    printf("\n→ Maximum probability density at r = a0 (Bohr radius)\n");

    /* ---- L3: Expectation Values ---- */
    printf("\n--- Expectation Values ⟨r^k⟩ for H 1s ---\n");
    printf("k = -2: ⟨r^{-2}⟩ = %.6f a0^{-2}\n", as_hydrogenic_expectation_rk(1, 0, -2));
    printf("k = -1: ⟨r^{-1}⟩ = %.6f a0^{-1}\n", as_hydrogenic_expectation_rk(1, 0, -1));
    printf("k =  1: ⟨r⟩       = %.6f a0 (mean radius)\n", as_hydrogenic_expectation_rk(1, 0, 1));
    printf("k =  2: ⟨r²⟩      = %.6f a0²\n", as_hydrogenic_expectation_rk(1, 0, 2));

    /* ---- L4: Radiative Transitions ---- */
    printf("\n--- E1 Radiative Transitions ---\n");

    /* Lyman-alpha (2p → 1s) */
    double E_lyman = -as_hydrogen_energy_ev(1, 1) - (-as_hydrogen_energy_ev(1, 2));
    printf("Lyman-alpha (2p→1s): ΔE = %.4f eV\n", E_lyman);
    double radial_mat = as_radial_dipole_matrix(2, 1, 1, 0);
    printf("  Radial matrix element <1s|r|2p> = %.6f a0\n", radial_mat);
    double S = as_e1_line_strength(2, 1, 1, 0);
    printf("  Line strength S = %.6f a0²\n", S);
    double A_lyman = as_e1_transition_rate(E_lyman, S);
    printf("  Einstein A coefficient = %.3e s⁻¹\n", A_lyman);
    printf("  Lifetime τ = %.3e s\n", 1.0 / A_lyman);

    /* Balmer-alpha (3d → 2p) */
    double E_balmer = -as_hydrogen_energy_ev(1, 2) - (-as_hydrogen_energy_ev(1, 3));
    radial_mat = as_radial_dipole_matrix(3, 2, 2, 1);
    S = as_e1_line_strength(3, 2, 2, 1);
    double A_balmer = as_e1_transition_rate(E_balmer, S);
    printf("\nBalmer-alpha (3d→2p): ΔE = %.4f eV\n", E_balmer);
    printf("  Einstein A = %.3e s⁻¹\n", A_balmer);
    printf("  Lifetime τ = %.3e s\n", 1.0 / A_balmer);

    /* ---- L4: Fine Structure ---- */
    printf("\n--- Fine Structure of H n=2 ---\n");
    printf("State        SO [eV]     Rel [eV]    Darwin [eV]  Total [eV]\n");
    printf("------------------------------------------------------------\n");
    as_fine_structure *fs;

    fs = as_fine_structure_compute(1, 2, 0, 1.0);  /* 2s_{1/2} */
    printf("2s_{1/2}   %+10.6f  %+10.6f  %+10.6f  %+10.6f\n",
           fs->spin_orbit, fs->relativistic, fs->darwin, fs->total_fs);
    as_fine_structure_free(fs);

    fs = as_fine_structure_compute(1, 2, 1, 1.0);  /* 2p_{1/2} */
    printf("2p_{1/2}   %+10.6f  %+10.6f  %+10.6f  %+10.6f\n",
           fs->spin_orbit, fs->relativistic, fs->darwin, fs->total_fs);
    as_fine_structure_free(fs);

    fs = as_fine_structure_compute(1, 2, 1, 3.0);  /* 2p_{3/2} */
    printf("2p_{3/2}   %+10.6f  %+10.6f  %+10.6f  %+10.6f\n",
           fs->spin_orbit, fs->relativistic, fs->darwin, fs->total_fs);
    as_fine_structure_free(fs);

    printf("\n→ 2s_{1/2} and 2p_{1/2} are degenerate in Dirac theory.\n");
    printf("  Lamb shift (2s-2p splitting) ≈ %.6f eV (≈ %.2f MHz)\n",
           4.37489e-6, 4.37489e-6 * AS_E_CHARGE / AS_H / 1e6);

    /* ---- Reduced Mass Isotope Shift ---- */
    printf("\n--- Isotope Shift (Reduced Mass Effect) ---\n");
    double E_H_ground = as_hydrogen_energy_reduced_mass(1, 1, AS_M_P);
    double E_D_ground = as_hydrogen_energy_reduced_mass(1, 1, AS_M_P * 2.0);
    double shift_eV = fabs(E_D_ground - E_H_ground);
    printf("H  binding: %.6f eV\n", -E_H_ground);
    printf("D  binding: %.6f eV\n", -E_D_ground);
    printf("Isotope shift: %.6f eV (≈ %.2f cm⁻¹ ≈ %.2f GHz)\n",
           shift_eV,
           shift_eV / 1.239841984e-4,
           shift_eV * AS_E_CHARGE / AS_H / 1e9);

    printf("\n===============================================================\n");
    printf("  Hydrogen atom example complete.\n");
    printf("===============================================================\n");
    return 0;
}
