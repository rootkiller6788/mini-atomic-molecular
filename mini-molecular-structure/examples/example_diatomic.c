#include <stdio.h>
#include <math.h>
#include "molecular_potential.h"
#include "molecular_quantum.h"
#include "molecular_spectroscopy.h"
#include "molecular_basis.h"

#define PI 3.14159265358979323846

int main(void)
{
    printf("Diatomic Molecule Simulation\n");
    printf("=============================\n\n");

    double D_e = 38297.0;
    double r_e = 0.741;
    double a = 1.95;
    double mu = 0.5 * 1.66053906660e-27;

    printf("H2 Molecule (Morse parameters):\n");
    printf("  D_e = %.1f cm-1\n", D_e);
    printf("  r_e = %.3f Angstrom\n", r_e);
    printf("  a   = %.2f Angstrom^-1\n\n", a);

    printf("Potential curve scan:\n");
    printf("  r (A)    V(r) (cm-1)\n");
    printf("  ------   ------------\n");
    for (int i = 0; i <= 20; i++) {
        double r = 0.3 + i * 0.1;
        double V = morse_potential(r, D_e, r_e, a);
        printf("  %.2f     %.1f\n", r, V);
    }

    double k = morse_force_constant(D_e, a);
    printf("\nHarmonic force constant k = %.1f cm-1/A^2\n", k);

    int vmax = morse_bound_states(D_e*1.9863e-23, a*1e10, mu);
    printf("Bound vibrational states: v_max = %d\n\n", vmax);

    printf("Vibrational energy levels (anharmonic, cm-1):\n");
    double we = 4401.2;
    double wexe = 121.3;
    for (int v = 0; v <= 5 && v < vmax; v++) {
        double Ev = anharmonic_oscillator_energy(we, wexe, v);
        printf("  v=%d: E_v = %.1f cm-1\n", v, Ev);
    }

    double D_e_bs = birge_sponer_dissociation(we, wexe);
    printf("\nBirge-Sponer D_e = %.1f cm-1 (actual: %.1f)\n", D_e_bs, D_e);

    double B = 60.85;
    printf("\nRotational energy levels (B = %.2f cm-1):\n", B);
    for (int J = 0; J <= 5; J++) {
        printf("  J=%d: E_J = %.1f cm-1 (degeneracy %d)\n", J,
               rigid_rotor_energy(B, J), 2*J+1);
    }

    double T = 300.0;
    int Jmax = most_populated_J(B, T);
    printf("\nMost populated J at T=300K: J_max = %d\n", Jmax);

    printf("\nRotational spectrum (R-branch):\n");
    for (int J = 0; J <= 5; J++) {
        printf("  R(%d) = %.1f cm-1\n", J, rotational_r_branch(B, J));
    }

    return 0;
}
