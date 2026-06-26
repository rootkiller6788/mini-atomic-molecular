#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "bec_core.h"
#include "bec_gpe.h"
#include "bec_bogoliubov.h"
#include "bec_numerical.h"

int main(void) {
    printf("=== BEC Ground State (Imaginary Time) ===\n\n");
    BecParameters params;
    bec_init_params(&params, BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_A_S,
        1000.0, 2.0*M_PI*200.0, 2.0*M_PI*1000.0, 2.0*M_PI*1000.0);
    size_t nx = 128;
    double Lx = 20e-6, dx = Lx / (nx - 1);
    BecOrderParameter psi;
    bec_order_parameter_alloc(&psi, nx, 1, 1, dx, 1e-6, 1e-6);
    double *V_ext = (double*)calloc(nx, sizeof(double));
    for (size_t i = 0; i < nx; i++) {
        double x = (i - (nx-1)/2.0) * dx;
        V_ext[i] = 0.5 * params.mass * params.omega_x * params.omega_x * x * x;
    }
    bec_order_parameter_set_gaussian(&psi, &params, 1e-6, 1e-6, 1e-6);
    double E0 = bec_gpe_energy_functional(&psi, &params, V_ext);
    printf("Initial energy: %.3e J\n", E0);
    double *kx = (double*)malloc(nx * sizeof(double));
    bec_generate_k_grid_1d(kx, nx, dx);
    double mu = bec_gpe_imaginary_time_ground(&psi, &params, V_ext,
        1e-9, 1e-6, 5000, kx, kx, kx);
    printf("mu = k_B * %.1f nK\n", mu / BEC_KB * 1e9);
    double Ef = bec_gpe_energy_functional(&psi, &params, V_ext);
    printf("Final energy: %.3e J\n", Ef);
    bec_order_parameter_free(&psi);
    free(V_ext);
    free(kx);
    return 0;
}
