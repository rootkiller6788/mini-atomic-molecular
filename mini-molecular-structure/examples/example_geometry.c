#include <stdio.h>
#include <math.h>
#include <string.h>
#include "molecular_basis.h"
#include "molecular_potential.h"
#include "molecular_symmetry.h"

int main(void)
{
    printf("Molecular Geometry and Symmetry Demo\n");
    printf("=====================================\n\n");

    printf("--- Water (H2O) Molecule ---\n");
    double h2o_pos[3][3] = {
        {0.000,  0.000,  0.117},
        {0.757,  0.000, -0.469},
        {-0.757, 0.000, -0.469}
    };
    int h2o_Z[] = {8, 1, 1};

    double OH1 = vec3_distance(h2o_pos[0], h2o_pos[1]);
    double OH2 = vec3_distance(h2o_pos[0], h2o_pos[2]);
    double angle = bond_angle(h2o_pos[1], h2o_pos[0], h2o_pos[2]);
    printf("O-H bond lengths: %.3f, %.3f Angstrom\n", OH1, OH2);
    printf("H-O-H bond angle: %.1f degrees\n", angle * 180.0 / 3.14159265358979323846);

    Molecule h2o = {0};
    h2o.num_atoms = 3;
    h2o.atoms[0] = (Atom){.atomic_number=8, .mass=15.999, .position={0,0,0.117}, .symbol="O"};
    h2o.atoms[1] = (Atom){.atomic_number=1, .mass=1.008, .position={0.757,0,-0.469}, .symbol="H"};
    h2o.atoms[2] = (Atom){.atomic_number=1, .mass=1.008, .position={-0.757,0,-0.469}, .symbol="H"};
    molecule_center_of_mass(&h2o);
    printf("Center of mass: (%.3f, %.3f, %.3f)\n", h2o.com[0], h2o.com[1], h2o.com[2]);
    printf("Total mass: %.3f amu\n", h2o.total_mass);

    InertiaTensor I = molecule_inertia_tensor(&h2o, 1);
    printf("\nInertia tensor (amu*A^2):\n");
    printf("  Ixx=%.3f  Iyy=%.3f  Izz=%.3f\n", I.xx, I.yy, I.zz);

    double I_princ[3];
    principal_moments(&I, I_princ);
    printf("Principal moments: %.3f, %.3f, %.3f\n", I_princ[0], I_princ[1], I_princ[2]);
    int rotor = rotor_classification(&I, 0.01);
    const char *rotor_names[] = {"Linear", "Spherical top", "Prolate symmetric top",
                                  "Oblate symmetric top", "Asymmetric top"};
    printf("Rotor type: %s\n", rotor_names[rotor]);

    char pg[16];
    determine_point_group((const double(*)[3])h2o_pos, 3, h2o_Z, pg);
    printf("Point group: %s\n", pg);

    int has_inv = has_inversion_center((const double(*)[3])h2o_pos, 3, h2o_Z, 0.1);
    printf("Inversion center: %s\n", has_inv ? "Yes" : "No");

    printf("\n--- Bond Detection ---\n");
    int nb = molecule_detect_bonds(&h2o);
    printf("Detected %d bonds\n", nb);
    for (int b = 0; b < nb; b++) {
        printf("  Bond %d: atom %d - atom %d, length=%.3f\n",
               b, h2o.bonds[b].atom_i, h2o.bonds[b].atom_j,
               h2o.bonds[b].equilibrium_len);
    }

    char formula[32];
    molecular_formula(&h2o, formula, sizeof(formula));
    printf("Molecular formula: %s\n", formula);

    printf("\n--- Pauling Bond Order Relationship ---\n");
    double r_single = 1.54;
    double c = 0.31;
    printf("C-C single: %.2f A\n", r_single);
    printf("C=C double: %.2f A (Pauling)\n", pauling_bond_length(r_single, 2.0, c));
    printf("C#C triple: %.2f A (Pauling)\n", pauling_bond_length(r_single, 3.0, c));

    return 0;
}
