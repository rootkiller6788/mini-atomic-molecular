#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "bec_core.h"
#include "bec_gpe.h"
#include "bec_bogoliubov.h"

int main(void) {
    printf("=== BEC Ground State in Harmonic Trap ===\n\n");
    BecParameters params;
    bec_init_params(&params, BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_A_S,
        100000.0, 2.0*M_PI*100.0, 2.0*M_PI*100.0, 2.0*M_PI*100.0);
    printf("Species: 87Rb, N=1e5 atoms\n");
    double a_ho = sqrt(BEC_HBAR/(params.mass*2.0*M_PI*100.0));
    printf("a_ho = %.2f um\n", a_ho*1e6);
    double n0, Rx, Ry, Rz, mu_val;
    bec_thomas_fermi_profile(&params, &n0, &Rx, &Ry, &Rz, &mu_val);
    printf("mu_TF = k_B * %.1f nK\n", mu_val/BEC_KB*1e9);
    printf("R_TF = %.2f um\n", Rx*1e6);
    double xi = bec_healing_length(n0, params.mass, params.coupling_const);
    printf("xi = %.2f um\n", xi*1e6);
    double cs = bec_bogoliubov_sound_velocity(n0, params.mass, params.coupling_const);
    printf("c_s = %.2f mm/s\n", cs*1000.0);
    return 0;
}
