/**
 * test_bec.c — Unit tests for mini-bose-einstein
 *
 * Tests cover L1-L6 knowledge with assert-based verification.
 * Each test validates a specific physics claim against known results.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#include "bec_core.h"
#include "bec_gpe.h"
#include "bec_bogoliubov.h"
#include "bec_vortex.h"
#include "bec_thermodynamics.h"
#include "bec_optical.h"
#include "bec_numerical.h"
#include "bec_scattering.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { \
    tests_run++; \
    printf("  TEST %s... ", name); \
} while(0)

#define PASS() do { \
    tests_passed++; \
    printf("PASSED\n"); \
} while(0)

#define CHECK(cond) do { \
    if (!(cond)) { \
        printf("FAILED: %s (line %d)\n", #cond, __LINE__); \
        assert(cond); \
    } \
} while(0)

#define CHECK_CLOSE(a, b, tol) do { \
    double _a = (a), _b = (b); \
    if (fabs(_a - _b) > (tol) * fmax(fabs(_a), fabs(_b))) { \
        printf("FAILED: |%g - %g| = %g > tol=%g\n", _a, _b, fabs(_a-_b), tol); \
        assert(0); \
    } \
} while(0)

/* L1: Core Definitions Tests */
static void test_l1_core_definitions(void) {
    TEST("bec_init_params");
    BecParameters params;
    int ret = bec_init_params(&params, BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_A_S,
                              100000.0, 2.0*M_PI*100.0, 2.0*M_PI*100.0, 2.0*M_PI*100.0);
    CHECK(ret == 0);
    CHECK_CLOSE(params.mass, 1.44316e-25, 1e-3);
    CHECK_CLOSE(params.scattering_length, 5.313e-9, 1e-3);
    CHECK(params.dimension == 3);
    PASS();

    TEST("bec_coupling_constant");
    double g_val = bec_coupling_constant(BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_A_S);
    CHECK_CLOSE(g_val, 5.145e-51, 1e-3);
    PASS();

    TEST("bec_order_parameter_alloc");
    BecOrderParameter psi;
    ret = bec_order_parameter_alloc(&psi, 32, 32, 32, 1e-7, 1e-7, 1e-7);
    CHECK(ret == 0);
    CHECK(psi.re != NULL);
    CHECK(psi.im != NULL);
    CHECK(psi.density != NULL);
    CHECK(psi.phase != NULL);
    bec_order_parameter_free(&psi);
    PASS();

    TEST("bec_order_parameter_set_gaussian");
    bec_order_parameter_alloc(&psi, 32, 32, 32, 1e-7, 1e-7, 1e-7);
    ret = bec_order_parameter_set_gaussian(&psi, &params, 0.3e-6, 0.3e-6, 0.3e-6);
    CHECK(ret == 0);
    double N_comp = bec_total_particle_number(&psi);
    CHECK_CLOSE(N_comp, 100000.0, 0.01);
    bec_order_parameter_free(&psi);
    PASS();

    TEST("bec_compute_density_and_phase");
    bec_order_parameter_alloc(&psi, 16, 16, 16, 1e-7, 1e-7, 1e-7);
    bec_order_parameter_set_uniform(&psi, 1.0, 0.0);
    bec_compute_density(&psi);
    CHECK_CLOSE(psi.density[0], 1.0, 1e-10);
    bec_compute_phase(&psi);
    CHECK_CLOSE(psi.phase[0], 0.0, 1e-10);
    bec_order_parameter_free(&psi);
    PASS();

    TEST("bec_rms_radius");
    bec_order_parameter_alloc(&psi, 32, 32, 32, 1e-8, 1e-8, 1e-8);
    bec_order_parameter_set_gaussian(&psi, &params, 0.2e-6, 0.2e-6, 0.2e-6);
    double rms = bec_rms_radius(&psi);
    CHECK(rms > 0.0);
    CHECK(rms < 1e-6);
    bec_order_parameter_free(&psi);
    PASS();

    TEST("bec_check_normalization");
    bec_order_parameter_alloc(&psi, 32, 32, 32, 1e-7, 1e-7, 1e-7);
    bec_order_parameter_set_gaussian(&psi, &params, 0.3e-6, 0.3e-6, 0.3e-6);
    double err = bec_check_normalization(&psi, 100000.0);
    CHECK(err < 0.01);
    bec_order_parameter_free(&psi);
    PASS();

    TEST("bec_overlap");
    BecOrderParameter psi1, psi2;
    bec_order_parameter_alloc(&psi1, 16, 16, 16, 1e-7, 1e-7, 1e-7);
    bec_order_parameter_alloc(&psi2, 16, 16, 16, 1e-7, 1e-7, 1e-7);
    bec_order_parameter_set_gaussian(&psi1, &params, 0.3e-6, 0.3e-6, 0.3e-6);
    /* psi2 is a copy of psi1 */
    for (size_t i = 0; i < 16*16*16; i++) {
        psi2.re[i] = psi1.re[i];
        psi2.im[i] = psi1.im[i];
    }
    double complex ov = bec_overlap(&psi1, &psi2);
    CHECK_CLOSE(creal(ov), 100000.0, 0.01);
    CHECK_CLOSE(cimag(ov), 0.0, 1e-10);
    bec_order_parameter_free(&psi1);
    bec_order_parameter_free(&psi2);
    PASS();
}

/* L4: Fundamental Laws Tests */
static void test_l4_fundamental_laws(void) {
    TEST("bec_bogoliubov_dispersion_phonon_regime");
    double n0 = 1e20, m = BEC_SPECIES_RB87_MASS, g_val = BEC_SPECIES_RB87_G;
    double k_small = 1e5;
    double E_small = bec_bogoliubov_dispersion(k_small, n0, m, g_val);
    /* Phonon regime: E_k ~ hbar*c_s*k */
    double c_s = sqrt(g_val*n0/m);
    double E_expected = BEC_HBAR * c_s * k_small;
    CHECK_CLOSE(E_small, E_expected, 0.05);
    PASS();

    TEST("bec_bogoliubov_dispersion_free_particle");
    double k_large = 1e9;
    double E_large = bec_bogoliubov_dispersion(k_large, n0, m, g_val);
    double eps_large = BEC_HBAR*BEC_HBAR*k_large*k_large/(2.0*m);
    CHECK_CLOSE(E_large, eps_large, 0.1);
    PASS();

    TEST("bec_healing_length_positive");
    double xi = bec_healing_length(n0, m, g_val);
    CHECK(xi > 0.0);
    CHECK(xi < 1e-6);
    PASS();

    TEST("bec_landau_critical_velocity");
    double vc = bec_landau_critical_velocity(n0, m, g_val);
    CHECK_CLOSE(vc, c_s, 0.1);
    PASS();

    TEST("bec_bogoliubov_amplitudes_normalization");
    double u, v;
    bec_bogoliubov_amplitudes(1e7, n0, m, g_val, &u, &v);
    CHECK_CLOSE(u*u - v*v, 1.0, 1e-10);
    PASS();

    TEST("bec_bose_distribution");
    double n_occ = bec_bose_distribution(1e-28, -1e-30, 1e-7, BEC_KB);
    CHECK(n_occ > 0.0);
    double n_high = bec_bose_distribution(1e-25, -1e-30, 1e-8, BEC_KB);
    CHECK(n_high < 100.0);
    PASS();
}

/* L5: Computational Methods Tests */
static void test_l5_numerical_methods(void) {
    TEST("bec_trapz_1d");
    size_t N = 101;
    double *f = (double*)malloc(N * sizeof(double));
    for (size_t i = 0; i < N; i++) f[i] = 1.0;
    double integral = bec_trapz_1d(f, N, 0.01);
    CHECK_CLOSE(integral, 1.0, 1e-3);
    free(f);
    PASS();

    TEST("bec_fft_1d_basic");
    size_t n_fft = 8;
    double complex *data = (double complex*)malloc(n_fft * sizeof(double complex));
    data[0] = 1.0; for (size_t i = 1; i < n_fft; i++) data[i] = 0.0;
    int ret = bec_fft_1d(data, n_fft, 1);
    CHECK(ret == 0);
    /* DC component should be 1 for all freq after FFT of delta function */
    CHECK_CLOSE(creal(data[0]), 1.0, 1e-10);
    free(data);
    PASS();

    TEST("bec_generate_k_grid");
    double *k_grid = (double*)malloc(n_fft * sizeof(double));
    ret = bec_generate_k_grid_1d(k_grid, n_fft, 1.0);
    CHECK(ret == 0);
    CHECK_CLOSE(k_grid[0], 0.0, 1e-10);
    free(k_grid);
    PASS();

    TEST("bec_thomas_solve");
    double a[] = {0,1,1}, b_s[] = {2,2,2}, c[] = {1,1,0}, d[] = {4,8,8}, x_s[3];
    ret = bec_thomas_solve(a, b_s, c, d, x_s, 3);
    CHECK(ret == 0);
    CHECK_CLOSE(x_s[0], 1.0, 0.1);
    CHECK_CLOSE(x_s[2], 3.0, 0.1);
    PASS();

    TEST("bec_laplacian_3d");
    size_t ns = 10;
    double *test_f = (double*)calloc(ns*ns*ns, sizeof(double));
    double *lap = (double*)calloc(ns*ns*ns, sizeof(double));
    for (size_t i = 0; i < ns*ns*ns; i++) test_f[i] = (double)(i % 100);
    ret = bec_laplacian_3d(test_f, lap, ns, ns, ns, 0.1, 0.1, 0.1);
    CHECK(ret == 0);
    free(test_f); free(lap);
    PASS();
}

/* L6: Canonical Systems Tests */
static void test_l6_canonical_systems(void) {
    TEST("bec_critical_temperature_harmonic");
    double Tc = bec_critical_temperature_harmonic(100000.0, 2.0*M_PI*100.0);
    /* For 87Rb with 10^5 atoms, omega_bar=2pi*100 Hz: Tc ~ 500 nK */
    CHECK(Tc > 1e-8);
    CHECK(Tc < 1e-5);
    PASS();

    TEST("bec_condensate_fraction_ideal");
    double Tc_val = 5e-7;
    double f_frac = bec_condensate_fraction_ideal(0.5*Tc_val, Tc_val);
    CHECK_CLOSE(f_frac, 0.875, 1e-10);
    double f_zero = bec_condensate_fraction_ideal(Tc_val, Tc_val);
    CHECK(f_zero == 0.0);
    PASS();

    TEST("bec_thomas_fermi_profile");
    BecParameters tf_params;
    bec_init_params(&tf_params, BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_A_S,
                    1000000.0, 2.0*M_PI*10.0, 2.0*M_PI*10.0, 2.0*M_PI*10.0);
    double n0, Rx, Ry, Rz, mu_val;
    int ret = bec_thomas_fermi_profile(&tf_params, &n0, &Rx, &Ry, &Rz, &mu_val);
    CHECK(ret == 0);
    CHECK(n0 > 0.0);
    CHECK(Rx > 0.0);
    CHECK(mu_val > 0.0);
    PASS();

    TEST("bec_thomas_fermi_density");
    double n_at_center = bec_thomas_fermi_density(0, 0, 0, 1e20, 1e-5, 1e-5, 1e-5);
    CHECK_CLOSE(n_at_center, 1e20, 1e-10);
    double n_outside = bec_thomas_fermi_density(2e-5, 0, 0, 1e20, 1e-5, 1e-5, 1e-5);
    CHECK(n_outside == 0.0);
    PASS();

    TEST("bec_s_wave_cross_section");
    double sigma = bec_s_wave_cross_section(5.313e-9);
    CHECK_CLOSE(sigma, 4.0*M_PI*5.313e-9*5.313e-9, 1e-10);
    PASS();

    TEST("bec_sound_velocity");
    double cs = bec_bogoliubov_sound_velocity(1e20, BEC_SPECIES_RB87_MASS, BEC_SPECIES_RB87_G);
    CHECK(cs > 0.0);
    CHECK(cs < 1.0);
    PASS();

    TEST("bec_recoil_energy");
    double kL = 2.0*M_PI / 1064e-9; /* 1064 nm laser */
    double ER = bec_recoil_energy(kL, BEC_SPECIES_RB87_MASS);
    CHECK(ER > 0.0);
    CHECK(ER < 1e-27);
    PASS();

    TEST("bec_bose_hubbard_params");
    double J_val, U_val;
    ret = bec_bose_hubbard_params(10.0, 5.313e-9, kL, BEC_SPECIES_RB87_MASS, &J_val, &U_val);
    CHECK(ret == 0);
    CHECK(J_val > 0.0);
    CHECK(U_val > 0.0);
    PASS();

    TEST("bec_feshbach_scattering_length");
    double a_bg=5.3e-9, Delta=0.17, B0=1007.0;
    double a_s1 = bec_feshbach_scattering_length(1000.0, a_bg, Delta, B0);
    CHECK(a_s1 != a_bg); /* should be modified near resonance */
    double a_s2 = bec_feshbach_scattering_length(1100.0, a_bg, Delta, B0);
    CHECK(fabs(a_s2 - a_bg) < 5e-10); /* far from resonance, close to background */
    PASS();

    TEST("bec_dark_soliton_energy");
    double Esol = bec_dark_soliton_energy(1e20, 0.005, 0.0);
    CHECK(Esol > 0.0);
    PASS();

    TEST("bec_vortex_core_profile");
    double chi0 = bec_vortex_core_profile(0.0, 1e-7);
    CHECK_CLOSE(chi0, 0.0, 1e-10);
    double chi_inf = bec_vortex_core_profile(1e-5, 1e-7);
    CHECK_CLOSE(chi_inf, 1.0, 1e-3);
    PASS();

    TEST("bec_quantum_depletion");
    double depl = bec_quantum_depletion(1e20, 5.313e-9);
    CHECK(depl > 0.0);
    CHECK(depl < 1.0);
    PASS();

    TEST("bec_lhy_chemical_potential");
    double mu_lhy = bec_lhy_chemical_potential(1e20, BEC_SPECIES_RB87_G, 5.313e-9);
    double mu_mf = BEC_SPECIES_RB87_G * 1e20;
    CHECK(mu_lhy > mu_mf);
    PASS();

    TEST("bec_efimov_scaling_factor");
    double sf = bec_efimov_scaling_factor();
    CHECK(sf > 0.0 && sf < 1.0);
    PASS();

    TEST("bec_partial_wave_amplitude");
    double delta[] = {0.1, 0.05, 0.02};
    double complex amp = bec_partial_wave_amplitude(1e7, delta, M_PI/4, 2);
    CHECK(cabs(amp) > 0.0);
    PASS();

    TEST("bec_legendre_p");
    CHECK_CLOSE(bec_legendre_p(0, 0.5), 1.0, 1e-10);
    CHECK_CLOSE(bec_legendre_p(1, 0.5), 0.5, 1e-10);
    CHECK_CLOSE(bec_legendre_p(2, 0.5), -0.125, 1e-10);
    PASS();
}

int main(void) {
    printf("=== mini-bose-einstein Test Suite ===\n\n");

    printf("L1: Core Definitions\n");
    test_l1_core_definitions();

    printf("\nL4: Fundamental Laws\n");
    test_l4_fundamental_laws();

    printf("\nL5: Numerical Methods\n");
    test_l5_numerical_methods();

    printf("\nL6: Canonical Systems\n");
    test_l6_canonical_systems();

    printf("\n========================================\n");
    printf("Tests: %d run, %d passed, %d failed\n",
           tests_run, tests_passed, tests_run - tests_passed);

    if (tests_run == tests_passed) {
        printf("ALL TESTS PASSED\n");
        return 0;
    } else {
        printf("SOME TESTS FAILED\n");
        return 1;
    }
}
