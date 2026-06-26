#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "bec_core.h"
#include "bec_gpe.h"
#include "bec_vortex.h"
#include "bec_bogoliubov.h"

int main(void) {
    printf("=== Matter-Wave Interference ===\n\n");
    BecParameters params;
    bec_init_params(&params, BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_A_S,
        10000.0, 2.0*M_PI*100.0, 2.0*M_PI*200.0, 2.0*M_PI*200.0);
    BecOrderParameter psi1, psi2, psi_sum;
    bec_order_parameter_alloc(&psi1, 128, 1, 1, 1e-8, 1e-6, 1e-6);
    bec_order_parameter_alloc(&psi2, 128, 1, 1, 1e-8, 1e-6, 1e-6);
    bec_order_parameter_alloc(&psi_sum, 128, 1, 1, 1e-8, 1e-6, 1e-6);
    double delta = M_PI / 3.0;
    for (size_t i = 0; i < 128; i++) {
        double x = (i - 63.5) * 1e-8;
        double sig = 2e-6;
        double amp = sqrt(params.particle_number)
            * exp(-pow(x + 5e-6, 2) / (2*sig*sig)) / sqrt(sig*sqrt(M_PI));
        psi1.re[i] = amp;
        psi1.im[i] = 0.0;
        psi2.re[i] = amp * cos(delta);
        psi2.im[i] = amp * sin(delta);
        psi_sum.re[i] = psi1.re[i] + psi2.re[i];
        psi_sum.im[i] = psi1.im[i] + psi2.im[i];
    }
    printf("Phase diff: %.1f deg\n", delta * 180.0 / M_PI);
    printf("Total N: %.2f\n", bec_total_particle_number(&psi_sum));
    double complex ov = bec_overlap(&psi1, &psi2);
    printf("Overlap fidelity: %.4f\n", cabs(ov) / params.particle_number);
    bec_order_parameter_free(&psi1);
    bec_order_parameter_free(&psi2);
    bec_order_parameter_free(&psi_sum);
    return 0;
}
