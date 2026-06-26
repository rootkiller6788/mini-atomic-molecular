#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#include "molecular_basis.h"
#include "molecular_potential.h"
#include "molecular_quantum.h"
#include "molecular_spectroscopy.h"
#include "molecular_huckel.h"
#include "molecular_symmetry.h"
#include "molecular_dynamics.h"

#define EPS 1e-6
#define PI 3.14159265358979323846

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  %-50s", name); } while(0)
#define CHECK(cond) do { if (cond) { printf("PASS\n"); tests_passed++; } else { printf("FAIL at %d\n", __LINE__); tests_failed++; } } while(0)

int main(void)
{
    printf("mini-molecular-structure tests\n");
    printf("================================\n\n");

    printf("--- L1: Definitions ---\n");
    TEST("Atom struct creation");
    {
        Atom a = {.atomic_number=6, .mass=12.011, .position={0,0,0}, .charge=0.0};
        strcpy(a.symbol, "C");
        CHECK(a.atomic_number == 6 && fabs(a.mass - 12.011) < EPS);
    }
    TEST("Molecule struct creation");
    {
        Molecule mol = {0};
        mol.num_atoms = 2;
        mol.atoms[0] = (Atom){.atomic_number=1, .mass=1.008, .position={0,0,0}, .symbol="H"};
        mol.atoms[1] = (Atom){.atomic_number=1, .mass=1.008, .position={0.74,0,0}, .symbol="H"};
        CHECK(mol.num_atoms == 2);
    }
    TEST("Covalent radius lookup");
    {
        double rc_C = covalent_radius(6);
        double rc_H = covalent_radius(1);
        CHECK(rc_C > 0.5 && rc_C < 1.0 && rc_H > 0.2 && rc_H < 0.5);
    }

    printf("\n--- L2: Geometry ---\n");
    TEST("vec3_distance");
    {
        double a[3] = {0,0,0}, b[3] = {3,4,0};
        CHECK(fabs(vec3_distance(a,b) - 5.0) < EPS);
    }
    TEST("bond_angle 90 deg");
    {
        double ri[3]={1,0,0}, rj[3]={0,0,0}, rk[3]={0,1,0};
        CHECK(fabs(bond_angle(ri,rj,rk) - 1.57079632679) < EPS);
    }
    TEST("Center of mass");
    {
        Molecule mol = {0};
        mol.num_atoms = 2;
        mol.atoms[0] = (Atom){.mass=1.0, .position={0,0,0}};
        mol.atoms[1] = (Atom){.mass=1.0, .position={2,0,0}};
        molecule_center_of_mass(&mol);
        CHECK(fabs(mol.com[0]-1.0) < EPS);
    }
    TEST("Inertia tensor");
    {
        Molecule mol = {0};
        mol.num_atoms = 2;
        mol.atoms[0] = (Atom){.mass=1.0, .position={0,0,0}};
        mol.atoms[1] = (Atom){.mass=1.0, .position={1,0,0}};
        molecule_center_of_mass(&mol);
        InertiaTensor I = molecule_inertia_tensor(&mol, 1);
        CHECK(fabs(I.xx) < EPS && I.yy > 0 && I.zz > 0);
    }

    printf("\n--- L4: Potentials ---\n");
    TEST("Morse potential at r_e");
    CHECK(fabs(morse_potential(1.0, 100.0, 1.0, 2.0)) < EPS);
    TEST("Morse potential at infinity");
    CHECK(fabs(morse_potential(100.0, 100.0, 1.0, 2.0) - 100.0) < EPS);
    TEST("Harmonic potential");
    CHECK(fabs(harmonic_potential(2.0, 1.0, 10.0) - 5.0) < EPS);
    TEST("Lennard-Jones minimum");
    {
        double r_min = 3.4 * pow(2.0, 1.0/6.0);
        double V_min = lennard_jones_potential(r_min, 1.0, 3.4);
        CHECK(fabs(V_min + 1.0) < EPS);
    }
    TEST("Reduced mass");
    CHECK(fabs(reduced_mass(1.0, 1.0) - 0.5) < EPS);

    printf("\n--- L4: Quantum ---\n");
    TEST("Harmonic oscillator E_0");
    {
        double E0 = harmonic_oscillator_energy(100.0, 0, 1.0);
        CHECK(fabs(E0 - 50.0) < EPS);
    }
    TEST("Anharmonic correction");
    {
        double E1 = anharmonic_oscillator_energy(2169.8, 13.29, 1);
        CHECK(E1 > 3100.0 && E1 < 3300.0);
    }
    TEST("Rigid rotor E_J");
    CHECK(fabs(rigid_rotor_energy(2.0, 1) - 4.0) < EPS);
    TEST("Hermite polynomial H_2");
    CHECK(fabs(hermite_polynomial(2, 1.0) - 2.0) < EPS);

    printf("\n--- L4: Spectroscopy ---\n");
    TEST("Rotational transition R(0)");
    CHECK(fabs(rotational_transition_energy(2.0, 0) - 4.0) < EPS);
    TEST("Fundamental harmonic");
    CHECK(fabs(fundamental_transition_harmonic(1000.0) - 1000.0) < EPS);
    TEST("Fundamental anharmonic");
    CHECK(fabs(fundamental_transition_anharmonic(1000.0, 5.0) - 990.0) < EPS);
    TEST("Band origin");
    CHECK(band_origin(1000.0, 5.0, 0, 1) > 0);

    printf("\n--- L4: Huckel Theory ---\n");
    TEST("Huckel 4n+2 rule");
    {
        CHECK(huckel_aromaticity_rule(6) == 1);
        CHECK(huckel_aromaticity_rule(4) == -1);
    }
    TEST("Linear polyene analytical energy");
    {
        double e = huckel_linear_energy(4, 1, 0.0, -1.0);
        CHECK(fabs(e + 2.0*cos(PI/5.0)) < EPS);
    }
    TEST("Frost-Musulin circle");
    {
        double energies[6];
        frost_musulin_energies(6, -1.0, energies);
        CHECK(fabs(energies[0] + 2.0) < EPS);
    }
    TEST("Huckel diagonalization");
    {
        HuckelSystem sys;
        huckel_linear_polyene(&sys, 4);
        int ret = huckel_diagonalize(&sys, 100, 1e-10);
        CHECK(ret == 0);
    }

    printf("\n--- L3: Symmetry ---\n");
    TEST("Rotation operation");
    {
        double pt[3]={1,0,0}, ax[3]={0,0,1}, org[3]={0,0,0}, res[3];
        apply_rotation(pt, ax, org, 2, res);
        CHECK(fabs(res[0]+1.0) < EPS && fabs(res[1]) < EPS);
    }
    TEST("Inversion operation");
    {
        double pt[3]={1,2,3}, cen[3]={0,0,0}, res[3];
        apply_inversion(pt, cen, res);
        CHECK(fabs(res[0]+1.0) < EPS && fabs(res[1]+2.0) < EPS);
    }

    printf("\n");
    printf("================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("================================\n");
    return tests_failed > 0 ? 1 : 0;
}
