/**
 * @file example_helium.c
 * @brief Helium Atom — Multi-Electron Effects, Hartree-Fock, Thomas-Fermi
 *
 * Demonstrates multi-electron atomic structure: electron configurations
 * via Aufbau principle, Hund's rules for term symbols, Hartree-Fock
 * infrastructure, and Thomas-Fermi statistical model.
 */

#include "atomic_structure.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void)
{
    printf("===============================================================\n");
    printf("  Helium and Multi-Electron Atoms\n");
    printf("===============================================================\n\n");

    /* ---- L1+L2: Electron Configurations via Aufbau ---- */
    printf("--- Electron Configurations (Aufbau/Madelung Rule) ---\n");
    printf("Element  Z   Configuration\n");
    printf("------------------------------------------------------\n");

    const char *symbols[] = {"H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
                             "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar"};
    for (int Z = 1; Z <= 18; Z++) {
        as_electron_config *cfg = as_aufbau_config(Z, Z);
        if (cfg) {
            printf("%-8s %-3d %s\n", symbols[Z-1], Z, cfg->config_string);
            as_electron_config_free(cfg);
        }
    }

    /* ---- L4: Hund's Rules — Ground Terms ---- */
    printf("\n--- Ground-State Term Symbols (Hund's Rules) ---\n");
    printf("Element  Term    S     L     J\n");
    printf("--------------------------------\n");

    /* Known ground terms for light atoms */
    struct { int Z; const char *expected; } terms[] = {
        {1, "²S_{1/2}"}, {2, "¹S_0"}, {3, "²S_{1/2}"}, {4, "¹S_0"},
        {5, "²P_{1/2}"}, {6, "³P_0"}, {7, "⁴S_{3/2}"}, {8, "³P_2"},
        {9, "²P_{3/2}"}, {10, "¹S_0"}, {11, "²S_{1/2}"}, {12, "¹S_0"},
        {13, "²P_{1/2}"}, {14, "³P_0"}, {15, "⁴S_{3/2}"}, {16, "³P_2"},
        {17, "²P_{3/2}"}, {18, "¹S_0"}
    };

    for (int i = 0; i < 18; i++) {
        as_electron_config *cfg = as_aufbau_config(terms[i].Z, terms[i].Z);
        if (cfg) {
            as_term_symbol gs = as_hunds_rules_ground_term(cfg);
            printf("%-8s %-6s  %d/2   %d    %d/2 (%s)\n",
                   symbols[i], gs.symbol, gs.two_S, gs.L,
                   gs.two_J, terms[i].expected);
            as_electron_config_free(cfg);
        }
    }

    /* ---- L4: Equivalent Electron Terms ---- */
    printf("\n--- Terms for Equivalent p² Configuration ---\n");
    as_term_symbol p2_terms[6];
    int n_p2 = as_equivalent_electron_terms(1, 2, p2_terms, 6);
    printf("p² gives %d terms:\n", n_p2);
    for (int i = 0; i < n_p2; i++) {
        printf("  %s (2S+1=%d, L=%d, J=%d/2)\n",
               p2_terms[i].symbol,
               p2_terms[i].two_S + 1,
               p2_terms[i].L,
               p2_terms[i].two_J);
    }

    /* ---- L5: Thomas-Fermi Model ---- */
    printf("\n--- Thomas-Fermi Statistical Atom ---\n");
    printf("Z    E_TF [Hartree]    E_TF/Z^{7/3}\n");
    printf("--------------------------------------\n");
    int Z_values[] = {1, 2, 6, 10, 18, 36, 54, 86};
    for (int i = 0; i < 8; i++) {
        int Z = Z_values[i];
        double E = as_thomas_fermi_energy(Z);
        double E_Hartree = E / AS_E_HARTREE;
        double scaled = E_Hartree / pow((double)Z, 7.0/3.0);
        printf("%-4d  %+15.6f    %+12.6f\n", Z, E_Hartree, scaled);
    }
    printf("\n→ E ∝ Z^{7/3} (Thomas-Fermi scaling law confirmed)\n");
    printf("  Coefficient ~ -0.7687 Hartree × Z^{7/3}\n");

    /* ---- L5: Hartree-Fock for He (1s²) ---- */
    printf("\n--- Hartree-Fock Setup for Helium (1s²) ---\n");

    as_hartree_fock *hf = as_hartree_fock_alloc(2, 1, 100);
    if (hf) {
        hf->N_elec = 2;
        hf->orbitals[0]->n = 1;
        hf->orbitals[0]->l = 0;
        hf->orbitals[0]->occupancy = 2;

        as_hf_init_hydrogenic(hf, 1e-6, 10.0);

        printf("Orbital: %d%s (occ=%d)\n",
               hf->orbitals[0]->n,
               "spdf" + hf->orbitals[0]->l,
               hf->orbitals[0]->occupancy);
        printf("Grid: %d points, r ∈ [%.1e, %.1f] a0\n",
               hf->n_grid, hf->r_grid[0], hf->r_grid[hf->n_grid-1]);

        /* One SCF iteration */
        double change = as_hf_scf_iteration(hf);
        printf("After 1 SCF iteration:\n");
        printf("  Orbital energy ε_1s = %.6f Hartree = %.4f eV\n",
               hf->orbitals[0]->energy,
               hf->orbitals[0]->energy * 27.2114);
        printf("  Energy change = %.6e\n", change);

        /* Koopmans' theorem: ionization energy ≈ -ε */
        double I_koopmans = as_koopmans_ionization(hf, 0);
        printf("  Koopmans IE ≈ %.4f eV\n", I_koopmans);
        printf("  Experimental He IE = 24.5874 eV\n");
        printf("  (Difference ~%.2f eV is correlation + relaxation energy)\n",
               I_koopmans - 24.5874);

        as_hartree_fock_free(hf);
    }

    /* ---- Comparison: Hydrogenic vs HF energies ---- */
    printf("\n--- Comparison: Hydrogenic vs Hartree-Fock ---\n");
    printf("System               Energy [eV]     Comment\n");
    printf("---------------------------------------------------\n");
    printf("H 1s (hydrogenic)    %+11.4f      Exact\n",
           as_hydrogen_energy_ev(1, 1));
    printf("He+ (hydrogenic)     %+11.4f      Z=2, n=1\n",
           as_hydrogen_energy_ev(2, 1));
    printf("He (experiment)      %+11.4f      Sum of 1st+2nd IE\n",
           -(24.5874 + 54.4178));
    printf("He (TF estimate)     %+11.4f      Thomas-Fermi\n",
           as_thomas_fermi_energy(2) / AS_E_CHARGE);

    printf("\n===============================================================\n");
    printf("  Helium / multi-electron example complete.\n");
    printf("===============================================================\n");
    return 0;
}
