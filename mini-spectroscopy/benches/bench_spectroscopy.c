#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
/**
 * bench_spectroscopy.c ? Performance benchmarks
 *
 * Benchmarks Voigt profile, Rabi RK4, and Franck-Condon factor computation.
 */

#include <stdio.h>
#include <math.h>
#include <time.h>
#include "../include/spectroscopy_core.h"
#include "../include/spectroscopy_line.h"
#include "../include/spectroscopy_light_matter.h"
#include "../include/spectroscopy_vibronic.h"
#include "../include/spectroscopy_fluorescence.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double wall_time(void)
{
    return (double)clock() / (double)CLOCKS_PER_SEC;
}

int main(void)
{
    printf("=== mini-spectroscopy Benchmarks ===\n\n");

    double t0, t1;
    int N = 100000;
    volatile double sum = 0.0;

    /* ---- Voigt Profile (Huml??ek) ---- */
    printf("Voigt profile (Huml??ek w4), %d evaluations:\n", N);
    t0 = wall_time();
    for (int i = 0; i < N; i++) {
        double x = (i - N/2) * 0.1;
        double y = 0.1 + (i % 10) * 0.1;
        double w = humlicek_w4(x, y);
        sum += w;
    }
    t1 = wall_time();
    printf("  Time: %.4f s  (%.1f ns/eval)\n",
           t1 - t0, (t1 - t0) / N * 1e9);

    /* ---- Franck-Condon Factors ---- */
    printf("Franck-Condon factors, %d evaluations:\n", N);
    t0 = wall_time();
    for (int i = 0; i < N; i++) {
        int vp = i % 15;
        double fcf = franck_condon_factor(0, vp, 2.0);
        sum += fcf;
    }
    t1 = wall_time();
    printf("  Time: %.4f s  (%.1f ?s/eval)\n",
           t1 - t0, (t1 - t0) / N * 1e6);

    /* ---- Beer-Lambert ---- */
    printf("Beer-Lambert, %d evaluations:\n", N);
    t0 = wall_time();
    for (int i = 0; i < N; i++) {
        double c = (i % 100) * 0.01;
        double I = beer_lambert_intensity(1.0, 100.0, c, 0.01);
        sum += I;
    }
    t1 = wall_time();
    printf("  Time: %.4f s  (%.1f ns/eval)\n",
           t1 - t0, (t1 - t0) / N * 1e9);

    /* ---- Rabi RK4 step ---- */
    printf("Rabi RK4 step, %d evaluations:\n", N/10);
    TwoLevelAtom atom = {
        .E_g = 0, .E_e = SPEC_HBAR * 5e14,
        .omega_0 = 5e14, .Omega_R = 1e8,
        .Gamma = 1e7, .gamma_deph = 0.0,
        .rho_gg = 1.0, .rho_ee = 0.0, .rho_ge = 0.0
    };
    t0 = wall_time();
    for (int i = 0; i < N/10; i++) {
        atom.rho_gg = 1.0; atom.rho_ee = 0.0; atom.rho_ge = 0.0;
        bloch_step_rk4(&atom, 0.0, 1e-11);
        sum += atom.rho_ee;
    }
    t1 = wall_time();
    printf("  Time: %.4f s  (%.1f ?s/eval)\n",
           t1 - t0, (t1 - t0) / (N/10) * 1e6);

    /* ---- Stern-Volmer ---- */
    printf("Stern-Volmer combined, %d evaluations:\n", N);
    t0 = wall_time();
    for (int i = 0; i < N; i++) {
        double Q = (i % 50) * 0.01;
        double sv = stern_volmer_combined(1e9, 1e-8, 10.0, Q);
        sum += sv;
    }
    t1 = wall_time();
    printf("  Time: %.4f s  (%.1f ns/eval)\n",
           t1 - t0, (t1 - t0) / N * 1e9);

    printf("\nDone. (sum=%g prevents dead-code elimination)\n", sum);
    return 0;
}
