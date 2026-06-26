#include <stdio.h>
#include <math.h>
#include "molecular_huckel.h"
#include "molecular_basis.h"

#define PI 3.14159265358979323846

int main(void)
{
    printf("Huckel Molecular Orbital Theory Demo\n");
    printf("=====================================\n\n");

    printf("1. Benzene (C6H6): The Aromatic Prototype\n");
    printf("   Pi electrons: 6 (4n+2 with n=1)\n\n");

    HuckelSystem benzene;
    huckel_cyclic_polyene(&benzene, 6);
    huckel_diagonalize(&benzene, 100, 1e-10);

    printf("   Orbital energies (in units of beta):\n");
    for (int i = 0; i < 6; i++) {
        printf("   MO %d: eps = %+.4f\n", i+1, benzene.eigenvalues[i]);
    }

    double E_pi = huckel_pi_energy(&benzene, 6);
    double E_deloc = huckel_delocalization_energy(&benzene, 6);
    double gap = huckel_gap(&benzene, 6);

    printf("\n   Total pi energy: %.4f |beta|\n", fabs(E_pi));
    printf("   Delocalization energy: %.4f |beta|\n", fabs(E_deloc));
    printf("   HOMO-LUMO gap: %.4f |beta|\n", fabs(gap));
    printf("   Aromatic: %s\n", huckel_aromaticity_rule(6) == 1 ? "YES" : "NO");

    double charges[6];
    huckel_charge_density(&benzene, 6, charges);
    printf("\n   Pi charge densities:\n");
    for (int i = 0; i < 6; i++) {
        printf("   Atom %d: q = %.4f\n", i+1, charges[i]);
    }

    printf("\n2. Butadiene (C4H6): Linear Polyene\n");
    printf("   Pi electrons: 4\n\n");

    HuckelSystem butadiene;
    huckel_linear_polyene(&butadiene, 4);
    huckel_diagonalize(&butadiene, 100, 1e-10);

    printf("   Orbital energies (in units of beta):\n");
    for (int i = 0; i < 4; i++) {
        printf("   MO %d: eps = %+.4f  (analytic: %+.4f)\n",
               i+1, butadiene.eigenvalues[i],
               huckel_linear_energy(4, i+1, 0.0, -1.0));
    }

    double gap_but = huckel_gap(&butadiene, 4);
    printf("\n   HOMO-LUMO gap: %.4f |beta|\n", fabs(gap_but));

    printf("\n3. Frost-Musulin Circle for Annulenes:\n");
    for (int n = 3; n <= 8; n++) {
        printf("   C%dH%d: ", n, n);
        double energies[8];
        frost_musulin_energies(n, -1.0, energies);
        for (int k = 0; k < n; k++) {
            printf("%.2f ", energies[k]);
        }
        printf("  -> %s\n", huckel_aromaticity_rule(n) == 1 ? "aromatic" :
                              huckel_aromaticity_rule(n) == -1 ? "antiaromatic" : "nonaromatic");
    }

    return 0;
}
