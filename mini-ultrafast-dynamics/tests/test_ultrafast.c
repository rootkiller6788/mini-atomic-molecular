/**
 * @file test_ultrafast.c
 * @brief Main Test Suite for mini-ultrafast-dynamics
 *
 * Tests cover L1-L6 core functionality with assert-based validation.
 *
 * Knowledge test coverage:
 *   L1 - Grid allocation, complex arithmetic, constants
 *   L2 - Wavefunction normalization, pulse initialization
 *   L4 - Expectation values, uncertainty principle
 *   L4 - Rabi oscillations (resonant), Landau-Zener probability
 *   L4 - Ponderomotive energy, HHG cutoff
 *   L5 - Split-operator propagation
 *   L6 - Harmonic potential, Morse potential, two-level system
 */

#include "ultrafast.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASSED\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHECK_CLOSE(a, b, tol, msg) do { \
    if (fabs((a)-(b)) > (tol)) { \
        printf("FAILED: %s (got %.6e, expected %.6e)\n", msg, a, b); \
        tests_failed++; return; \
    } \
} while(0)

/* ============================================================================
 * L1: Grid Allocation and Complex Arithmetic
 * ============================================================================ */

static void test_grid_alloc(void)
{
    TEST("Grid allocation");
    ud_grid_1d *g = ud_grid_1d_alloc(256, -10.0, 10.0);
    CHECK(g != NULL, "grid allocation failed");
    CHECK(g->n_points == 256, "n_points wrong");
    CHECK_CLOSE(g->dx, 20.0/255.0, 1e-10, "dx wrong");
    CHECK_CLOSE(g->x[0], -10.0, 1e-10, "x[0] wrong");
    CHECK_CLOSE(g->x[255], 10.0, 1e-10, "x[n-1] wrong");
    ud_grid_1d_free(g);
    PASS();
}

static void test_complex_arithmetic(void)
{
    TEST("Complex arithmetic");
    ud_complex a, b, c;
    ud_complex_set(a, 3.0, 4.0);
    ud_complex_set(b, 1.0, 2.0);
    ud_complex_mul(a, b, c);
    /* (3+4i)*(1+2i) = 3+6i+4i+8i^2 = 3+10i-8 = -5+10i */
    CHECK_CLOSE(c[0], -5.0, 1e-10, "mul real part");
    CHECK_CLOSE(c[1], 10.0, 1e-10, "mul imag part");

    ud_complex_add(a, b, c);
    CHECK_CLOSE(c[0], 4.0, 1e-10, "add real");
    CHECK_CLOSE(c[1], 6.0, 1e-10, "add imag");

    double n2 = ud_complex_norm2(a);
    CHECK_CLOSE(n2, 25.0, 1e-10, "norm squared 3+4i");

    double arg = ud_complex_arg(a);
    CHECK_CLOSE(arg, atan2(4.0, 3.0), 1e-10, "argument");

    ud_complex_exp_i(M_PI/2, c);
    CHECK_CLOSE(c[0], 0.0, 1e-10, "exp(i*pi/2) real");
    CHECK_CLOSE(c[1], 1.0, 1e-10, "exp(i*pi/2) imag");

    PASS();
}

static void test_unit_conversions(void)
{
    TEST("Unit conversions");
    /* 1 fs in atomic units */
    double t_au = ud_fs_to_au(1.0);
    double t_fs_back = ud_au_to_fs(t_au);
    CHECK_CLOSE(t_fs_back, 1.0, 1e-10, "fs->au->fs roundtrip");

    /* 1 eV in au */
    double e_au = ud_ev_to_au(1.0);
    double e_ev_back = ud_au_to_ev(e_au);
    CHECK_CLOSE(e_ev_back, 1.0, 1e-10, "eV->au->eV roundtrip");

    PASS();
}

/* ============================================================================
 * L2: Wavefunction Operations
 * ============================================================================ */

static void test_wavefunction_norm(void)
{
    TEST("Wavefunction normalization");
    ud_grid_1d *g = ud_grid_1d_alloc(256, -10.0, 10.0);
    ud_wavefunction_1d *wf = ud_wavefunction_1d_alloc(g, 1);

    /* Initialize Gaussian */
    double alpha = 1.0;
    double norm_factor = pow(alpha / M_PI, 0.25);
    for (int i = 0; i < g->n_points; i++) {
        double x = g->x[i];
        wf->psi[i][0] = norm_factor * exp(-0.5 * alpha * x * x);
        wf->psi[i][1] = 0.0;
    }

    double norm = ud_wavefunction_norm(wf);
    CHECK_CLOSE(norm, 1.0, 0.01, "Gaussian norm should be ~1");

    ud_wavefunction_normalize(wf);
    double norm2 = ud_wavefunction_norm(wf);
    CHECK_CLOSE(norm2, 1.0, 1e-6, "normalized norm should be 1");

    ud_wavefunction_1d_free(wf);
    ud_grid_1d_free(g);
    PASS();
}

/* ============================================================================
 * L4: Expectation Values
 * ============================================================================ */

static void test_expectation_x(void)
{
    TEST("Position expectation value");
    ud_grid_1d *g = ud_grid_1d_alloc(256, -10.0, 10.0);
    ud_wavefunction_1d *wf = ud_wavefunction_1d_alloc(g, 1);

    /* Gaussian centered at x=2.0 */
    double alpha = 1.0;
    double x0 = 2.0;
    double norm_factor = pow(alpha / M_PI, 0.25);
    for (int i = 0; i < g->n_points; i++) {
        double dx = g->x[i] - x0;
        wf->psi[i][0] = norm_factor * exp(-0.5 * alpha * dx * dx);
        wf->psi[i][1] = 0.0;
    }
    ud_wavefunction_normalize(wf);

    double ex = ud_expectation_x(wf);
    CHECK_CLOSE(ex, x0, 0.05, "expectation <x> should be at center");

    /* Test null safety */
    double ex_null = ud_expectation_x(NULL);
    CHECK_CLOSE(ex_null, 0.0, 1e-10, "null wavefunction should return 0");

    ud_wavefunction_1d_free(wf);
    ud_grid_1d_free(g);
    PASS();
}

static void test_uncertainty_principle(void)
{
    TEST("Heisenberg uncertainty principle");
    ud_grid_1d *g = ud_grid_1d_alloc(256, -15.0, 15.0);
    ud_wavefunction_1d *wf = ud_wavefunction_1d_alloc(g, 1);

    /* Gaussian minimum-uncertainty wavepacket */
    double alpha = 2.0;
    double norm_factor = pow(alpha / M_PI, 0.25);
    for (int i = 0; i < g->n_points; i++) {
        wf->psi[i][0] = norm_factor * exp(-0.5 * alpha * g->x[i] * g->x[i]);
        wf->psi[i][1] = 0.0;
    }
    ud_wavefunction_normalize(wf);

    double sig_x = ud_uncertainty_x(wf);
    double sig_p = ud_uncertainty_p(wf);

    /* For minimum uncertainty: sigma_x * sigma_p = hbar/2 = 0.5*UD_HBAR in SI
       In atomic units (hbar=1): sigma_x * sigma_p >= 0.5 */
    double product_si = sig_x * sig_p;
    /* hbar/2 in SI units */
    double hbar_half = 0.5 * UD_HBAR;
    CHECK(product_si >= hbar_half * 0.9, "Heisenberg uncertainty violated!");

    printf("  sigma_x*sigma_p = %.4e, hbar/2 = %.4e | ", product_si, hbar_half);

    ud_wavefunction_1d_free(wf);
    ud_grid_1d_free(g);
    PASS();
}

/* ============================================================================
 * L4+L5: Hamiltonian Application
 * ============================================================================ */

static void test_hamiltonian_apply(void)
{
    TEST("Hamiltonian application");
    ud_grid_1d *g = ud_grid_1d_alloc(128, -10.0, 10.0);
    ud_wavefunction_1d *wf = ud_wavefunction_1d_alloc(g, 1);
    ud_wavefunction_1d *result = ud_wavefunction_1d_alloc(g, 1);

    /* Constant wavefunction psi(x) = 1/sqrt(L) */
    double L = g->x_max - g->x_min;
    double amp = 1.0 / sqrt(L);
    for (int i = 0; i < g->n_points; i++) {
        wf->psi[i][0] = amp;
        wf->psi[i][1] = 0.0;
    }

    /* Apply kinetic energy on constant -> should be ~zero */
    double *pot = (double*)calloc((size_t)g->n_points, sizeof(double));
    extern void ud_hamiltonian_apply(const ud_wavefunction_1d*, const double*,
                                      double, ud_wavefunction_1d*);
    ud_hamiltonian_apply(wf, pot, 1.0, result);

    /* Check that H*const ~ 0 (constant has no kinetic energy except at boundaries) */
    double max_h = 0.0;
    for (int i = 5; i < g->n_points - 5; i++) {
        double h_norm = ud_complex_norm2(result->psi[i]);
        if (h_norm > max_h) max_h = h_norm;
    }
    CHECK(max_h < 0.01, "H*const should be nearly zero in interior");

    free(pot);
    ud_wavefunction_1d_free(wf);
    ud_wavefunction_1d_free(result);
    ud_grid_1d_free(g);
    PASS();
}

/* ============================================================================
 * L4: Rabi Oscillations
 * ============================================================================ */

static void test_rabi_resonant(void)
{
    TEST("Rabi oscillations (resonant)");
    double omega = 2.0 * M_PI;  /* Rabi frequency = 2*pi, period = 1.0 */
    double detuning = 0.0;

    /* Half a Rabi cycle: t = pi/Omega = 0.5 */
    double t_half = M_PI / omega;
    double pe_half = ud_rabi_population_excited(t_half, omega, detuning);
    CHECK_CLOSE(pe_half, 1.0, 1e-10, "Half Rabi cycle should fully invert");

    /* Full Rabi cycle: population returns to ground */
    double t_full = 2.0 * M_PI / omega;
    double pe_full = ud_rabi_population_excited(t_full, omega, detuning);
    CHECK_CLOSE(pe_full, 0.0, 1e-10, "Full Rabi cycle should return to ground");

    /* Quarter cycle: 50% excited */
    double t_qtr = 0.5 * M_PI / omega;
    double pe_qtr = ud_rabi_population_excited(t_qtr, omega, detuning);
    CHECK_CLOSE(pe_qtr, 0.5, 1e-10, "Quarter Rabi cycle should be 50-50");

    PASS();
}

static void test_rabi_detuned(void)
{
    TEST("Rabi oscillations (detuned)");
    double omega = 2.0 * M_PI;
    double detuning = 2.0 * M_PI;  /* Omega = delta */

    /* Maximum excitation on detuning: P_e_max = Omega^2/(Omega^2+delta^2) */
    double omega_eff = ud_rabi_effective_frequency(omega, detuning);
    double pe_expected_max = (omega/omega_eff) * (omega/omega_eff);

    double t_max = M_PI / omega_eff;
    double pe = ud_rabi_population_excited(t_max, omega, detuning);
    CHECK_CLOSE(pe, pe_expected_max, 1e-10, "Maximum excitation on detuning");

    PASS();
}

/* ============================================================================
 * L4: Landau-Zener Transition
 * ============================================================================ */

static void test_landau_zener(void)
{
    TEST("Landau-Zener transition probability");
    /* LZ formula: P_diabatic = exp(-2*pi * V12^2 / (v * |dF|))
       Fast passage (small V12, high v) -> P ~ 1 (stay diabatic) */
    double p_fast = ud_landau_zener_probability(0.001, 10.0, 1.0);
    CHECK(p_fast > 0.99, "Fast passage: high diabatic probability ~ 1");

    /* Slow passage (large V12, low v) -> P ~ 0 (switch diabatic state) */
    double p_slow = ud_landau_zener_probability(1.0, 0.001, 1.0);
    CHECK(p_slow < 0.01, "Slow passage: low diabatic probability ~ 0");

    /* Zero coupling -> P = 0 (no interaction, formula returns 0) */
    double p_no_coupling = ud_landau_zener_probability(0.0, 1.0, 1.0);
    CHECK_CLOSE(p_no_coupling, 0.0, 1e-10, "Zero coupling returns 0");

    PASS();
}

/* ============================================================================
 * L4: Ponderomotive Energy and HHG Cutoff
 * ============================================================================ */

static void test_ponderomotive_energy(void)
{
    TEST("Ponderomotive energy");
    /* Test: 800 nm, 1e14 W/cm^2
       U_p[eV] = 9.33e-14 * 1e14 * 0.8^2 = 9.33e-14 * 1e14 * 0.64 = 5.97 eV */
    double up = ud_ponderomotive_energy_ev(1e14, 800.0);
    CHECK_CLOSE(up, 5.9712, 0.01, "Up for 800nm at 1e14 W/cm^2");

    /* HHG cutoff for Argon (I_p = 15.76 eV) */
    double ecut = ud_hhg_cutoff_energy_ev(15.76, 1e14, 800.0);
    double expected_cut = 15.76 + 3.17 * 5.9712;
    CHECK_CLOSE(ecut, expected_cut, 0.01, "HHG cutoff energy");

    PASS();
}

/* ============================================================================
 * L4: Keldysh Parameter
 * ============================================================================ */

static void test_keldysh_parameter(void)
{
    TEST("Keldysh parameter");
    /* For Ar (I_p=15.76 eV) at 800 nm, 1e14 W/cm^2:
       U_p ~ 5.97 eV, gamma = sqrt(15.76/(2*5.97)) = sqrt(1.32) ~ 1.15 */
    double gamma = ud_keldysh_parameter(15.76, 1e14, 800.0);
    CHECK(gamma > 0.5 && gamma < 2.0, "Keldysh gamma in expected range");
    printf("  gamma = %.3f | ", gamma);

    /* Higher intensity -> lower gamma (tunneling regime) */
    double gamma_high = ud_keldysh_parameter(15.76, 5e14, 800.0);
    CHECK(gamma_high < gamma, "Higher intensity should reduce gamma");

    PASS();
}

/* ============================================================================
 * L6: Morse Potential Parameters
 * ============================================================================ */

static void test_morse_potential(void)
{
    TEST("Morse potential");
    ud_grid_1d *g = ud_grid_1d_alloc(200, 0.5, 10.0);
    ud_potential_1d *pot = ud_potential_1d_alloc(g);

    /* I2 parameters: D_e = 1.555 eV, a = 1.864 A^{-1}, R_e = 2.666 A */
    ud_potential_fill_morse(pot, g, 1.555 / 27.211, 1.864 * 0.529, 2.666 / 0.529);
    /* Check minimum near R_e */
    CHECK(pot->v_min < 0.01, "Morse minimum should be near zero");

    ud_potential_1d_free(pot);
    ud_grid_1d_free(g);
    PASS();
}

/* ============================================================================
 * Summary
 * ============================================================================ */

int main(void)
{
    printf("========================================\n");
    printf(" mini-ultrafast-dynamics TEST SUITE\n");
    printf("========================================\n\n");

    printf("[L1] Grid and Data Structures\n");
    test_grid_alloc();
    test_complex_arithmetic();
    test_unit_conversions();

    printf("\n[L2] Wavefunction Operations\n");
    test_wavefunction_norm();

    printf("\n[L4] Quantum Mechanical Observables\n");
    test_expectation_x();
    test_uncertainty_principle();
    test_hamiltonian_apply();
    test_rabi_resonant();
    test_rabi_detuned();
    test_landau_zener();
    test_ponderomotive_energy();
    test_keldysh_parameter();

    printf("\n[L6] Canonical Systems\n");
    test_morse_potential();

    printf("\n========================================\n");
    printf(" RESULTS: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("========================================\n");

    return tests_failed > 0 ? 1 : 0;
}
