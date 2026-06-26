#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "bec_core.h"
#include "bec_vortex.h"
#include "bec_bogoliubov.h"

int main(void) {
    printf("=== Quantum Vortices in BEC ===\n\n");
    BecParameters params;
    bec_init_params(&params, BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_A_S,
        50000.0, 2.0*M_PI*50.0, 2.0*M_PI*50.0, 2.0*M_PI*500.0);
    BecOrderParameter psi;
    bec_order_parameter_alloc(&psi, 64, 64, 1, 2e-8, 2e-8, 1e-6);
    bec_order_parameter_set_gaussian(&psi, &params, 0.2e-6, 0.2e-6, 0.2e-6);
    bec_compute_density(&psi);
    double n0_peak = psi.density[0];
    for (size_t i = 0; i < psi.nx*psi.ny; i++)
        if (psi.density[i] > n0_peak) n0_peak = psi.density[i];
    double xi = bec_healing_length(n0_peak, params.mass, params.coupling_const);
    printf("Healing length: %.1f nm\n", xi*1e9);
    double circ_q = 2.0*M_PI*BEC_HBAR/params.mass;
    printf("Circulation quantum: %.3e m^2/s\n", circ_q);
    bec_imprint_vortex_line(&psi, 0.0, 0.0, 1);
    printf("Imprinted q=+1 vortex\n");
    for (int i = 0; i <= 5; i++)
        printf("  chi(%.1f xi)=%.4f\n", i*0.5, bec_vortex_core_profile(i*0.5*xi, xi));
    double EvL = bec_vortex_energy_per_length(n0_peak, params.mass,
        bec_rms_radius(&psi), xi);
    printf("Vortex energy/length: %.3e J/m\n", EvL);
    bec_order_parameter_free(&psi);
    return 0;
}
