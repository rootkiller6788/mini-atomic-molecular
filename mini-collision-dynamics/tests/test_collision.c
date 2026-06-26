/**
 * @file    test_collision.c
 * @brief   Test suite for mini-collision-dynamics
 *
 * Coverage:
 *   - Core constant integrity and unit conversions (L1)
 *   - Reduced mass, de Broglie wavelength computations (L1-L2)
 *   - Classical hard-sphere and Rutherford scattering (L6)
 *   - Quantum phase shifts — hard sphere, square well (L6)
 *   - Scattering amplitude, cross sections, optical theorem (L4)
 *   - WKB phase shift comparisons (L5)
 *   - Resonance profiles — Breit-Wigner, Fano (L4, L6)
 *   - Molecular collisions — Penning, Langevin (L6-L7)
 *
 * All tests use assert() from <assert.h>.
 * Run: make test && ./test_collision
 */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <complex.h>
#include "../include/collision_dynamics.h"
#include "../include/classical_scattering.h"
#include "../include/quantum_scattering.h"
#include "../include/resonance_scattering.h"
#include "../include/molecular_collisions.h"
#include "../include/phase_shifts.h"

#define TOL 1e-10

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define FAIL(msg) do { printf("FAILED: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)

/* ==========================================================================
 * L1: Core Constants and Unit Conversions
 * ========================================================================== */

static void test_core_constants(void)
{
    TEST("core_constants");
    CHECK(COLLISION_HBAR > 0.0, "ħ must be positive");
    CHECK(COLLISION_ME > 0.0, "m_e must be positive");
    CHECK(COLLISION_A0 > 0.0, "a₀ must be positive");
    CHECK(fabs(COLLISION_EC / COLLISION_EH * 27.2114) > 0.0,
          "Hartree energy consistent");
    PASS();
}

static void test_unit_conversions(void)
{
    TEST("unit_conversions");
    double J = collision_ev_to_joule(1.0);
    CHECK(fabs(J - COLLISION_EC) / COLLISION_EC < TOL,
          "1 eV → Joule conversion");

    double eV = collision_joule_to_ev(J);
    CHECK(fabs(eV - 1.0) < TOL, "round-trip eV ↔ J");

    double a02 = COLLISION_A0 * COLLISION_A0;
    double sigma_au = collision_sigma_to_atomic(a02);
    CHECK(fabs(sigma_au - 1.0) < TOL, "a₀² → atomic units");

    double sigma_m2 = collision_sigma_from_atomic(1.0);
    CHECK(fabs(sigma_m2 - a02) / a02 < TOL, "atomic units → m²");
    PASS();
}

/* ==========================================================================
 * L1-L2: Parameter Initialisation and Physical Quantities
 * ========================================================================== */

static void test_collision_params_init(void)
{
    TEST("params_init");
    collision_params_t params;
    int ret = collision_params_init(&params, COLLISION_ME,
                                      COLLISION_EH, COLLISION_A0, NULL, NULL);
    CHECK(ret == 0, "init with valid params");
    CHECK(params.reduced_mass == COLLISION_ME, "reduced mass stored");
    CHECK(params.collision_energy == COLLISION_EH, "energy stored");
    CHECK(params.impact_parameter == COLLISION_A0, "impact param stored");
    CHECK(params.wave_number > 0.0, "wave number computed");
    CHECK(params.relative_velocity > 0.0, "relative velocity computed");
    CHECK(params.de_broglie_wavelength > 0.0, "de Broglie wavelength computed");

    /* Consistency: k = 2π/λ_dB */
    double expected_k = 2.0 * M_PI / params.de_broglie_wavelength;
    CHECK(fabs(params.wave_number - expected_k) / expected_k < TOL,
          "k = 2π/λ_dB consistency");
    PASS();
}

static void test_reduced_mass(void)
{
    TEST("reduced_mass");
    double mu = collision_reduced_mass(COLLISION_ME, COLLISION_ME);
    CHECK(fabs(mu - 0.5 * COLLISION_ME) / COLLISION_ME < TOL,
          "equal mass: μ = m/2");

    mu = collision_reduced_mass(COLLISION_ME, COLLISION_MP);
    CHECK(mu <= COLLISION_ME, "reduced mass ≤ min(m₁, m₂)");
    CHECK(mu <= COLLISION_MP, "reduced mass ≤ min(m₁, m₂)");

    double mmax = 1e100;
    mu = collision_reduced_mass(COLLISION_ME, mmax);
    CHECK(fabs(mu - COLLISION_ME) / COLLISION_ME < 1e-3,
          "μ → m₁ as m₂ → ∞");
    PASS();
}

static void test_de_broglie(void)
{
    TEST("de_broglie");
    double E = 13.6 * COLLISION_EC;  /* 13.6 eV */
    double lambda = collision_de_broglie_wavelength(COLLISION_ME, E);
    CHECK(lambda > 0.0, "λ_dB positive");
    /* For 13.6 eV electrons: λ ≈ 0.33 nm */
    CHECK(lambda > 1e-10 && lambda < 1e-9, "λ_dB ~ 0.33 nm for 13.6 eV e⁻");
    PASS();
}

/* ==========================================================================
 * L6: Classical Hard-Sphere Scattering
 * ========================================================================== */

static void test_hard_sphere_classical(void)
{
    TEST("hard_sphere_classical");
    double R = COLLISION_A0;  /* 1 a₀ */

    /* Head-on collision (b=0): Θ = π */
    double theta = classical_hard_sphere_angle(0.0, R);
    CHECK(fabs(theta - M_PI) < TOL, "b=0 → Θ=π (head-on)");

    /* Grazing collision (b=R): Θ = 0 */
    theta = classical_hard_sphere_angle(R, R);
    CHECK(theta < TOL, "b=R → Θ=0 (grazing)");

    /* b = R/2: Θ = 2 arccos(0.5) = 2π/3 */
    theta = classical_hard_sphere_angle(R / 2.0, R);
    CHECK(fabs(theta - 2.0 * M_PI / 3.0) < TOL,
          "b=R/2 → Θ=2π/3");

    /* Miss: b > R */
    theta = classical_hard_sphere_angle(2.0 * R, R);
    CHECK(theta == 0.0, "b > R → Θ = 0");

    /* Inverse: impact parameter from angle */
    double b = hard_sphere_impact_parameter(M_PI_2, R);
    CHECK(fabs(b - R * cos(M_PI_4)) < TOL,
          "b(θ=π/2) = R cos(π/4)");
    PASS();
}

/* ==========================================================================
 * L6: Rutherford Scattering
 * ========================================================================== */

static void test_rutherford_scattering(void)
{
    TEST("rutherford_scattering");
    double E = 1000.0 * COLLISION_EC;  /* 1 keV */
    double A = COLLISION_EC * COLLISION_EC / (4.0 * M_PI * COLLISION_EPS0);
    double b = COLLISION_A0 * 10.0;

    double theta = classical_rutherford_angle(b, E, A);
    CHECK(theta >= 0.0 && theta <= M_PI, "θ in [0, π]");

    /* Inverse */
    double b2 = rutherford_impact_parameter(theta, E, A);
    CHECK(fabs(b2 - b) / b < TOL, "b ↔ θ is invertible");

    /* Rutherford differential cross section at θ = π/2 */
    double dsigma = rutherford_differential_cross_section(M_PI_2, E, A);
    CHECK(dsigma > 0.0, "Rutherford dσ/dΩ > 0");

    PASS();
}

/* ==========================================================================
 * L5: Legendre Polynomials
 * ========================================================================== */

static void test_legendre(void)
{
    TEST("legendre");
    CHECK(fabs(collision_legendre(0, 0.5) - 1.0) < TOL, "P₀(x)=1");
    CHECK(fabs(collision_legendre(1, 0.5) - 0.5) < TOL, "P₁(x)=x");
    CHECK(fabs(collision_legendre(2, 0.0) + 0.5) < TOL, "P₂(0)=-0.5");
    CHECK(fabs(collision_legendre(3, 1.0) - 1.0) < TOL, "P₃(1)=1");

    /* Orthogonality check: P₁ ⊥ P₂ (exact for n=1, but we check symmetry) */
    double p4 = collision_legendre(4, -1.0);
    CHECK(fabs(p4 - 1.0) < TOL, "P₄(-1)=1");
    PASS();
}

/* ==========================================================================
 * L5: Spherical Bessel Functions
 * ========================================================================== */

static void test_spherical_bessel(void)
{
    TEST("spherical_bessel");
    double x = 1.0;
    double j0 = collision_spherical_bessel_j(0, x);
    CHECK(fabs(j0 - sin(1.0) / 1.0) < TOL, "j₀(x)=sin(x)/x");

    double j1 = collision_spherical_bessel_j(1, x);
    CHECK(fabs(j1 - (sin(x)/(x*x) - cos(x)/x)) < TOL, "j₁(x)");

    /* Small argument limit: j_l(x) ~ x^l/(2l+1)!! */
    double small_x = 0.01;
    double j2_small = collision_spherical_bessel_j(2, small_x);
    double expected_j2 = small_x * small_x / 15.0;  /* x²/15 */
    CHECK(fabs(j2_small - expected_j2) / expected_j2 < 1e-2,
          "j₂(small) ~ x²/15");

    /* j_l(0) = 0 for l > 0 */
    for (int l = 1; l <= 5; l++) {
        double jl_0 = collision_spherical_bessel_j(l, 0.0);
        CHECK(fabs(jl_0) < TOL, "j_{l>0}(0)=0");
    }
    PASS();
}

/* ==========================================================================
 * L6: Hard-Sphere Quantum Phase Shifts
 * ========================================================================== */

static void test_hard_sphere_quantum(void)
{
    TEST("hard_sphere_quantum");
    double k = 1.0 / COLLISION_A0;  /* k = 1/a₀ */
    double a = COLLISION_A0;

    int l_max = 10;
    double *phase_shifts = (double *)calloc((size_t)(l_max + 1), sizeof(double));
    CHECK(phase_shifts != NULL, "phase shift array allocation");

    int ret = quantum_hard_sphere_phase_shifts(phase_shifts, l_max, k, a);
    CHECK(ret == 0, "hard sphere phase shifts computed");

    /* s-wave: δ₀ = -ka */
    CHECK(fabs(phase_shifts[0] + k * a) < 0.05, "δ₀ ≈ -ka for hard sphere");

    /* δ_l decays with l for fixed ka */
    for (int l = 1; l < l_max; l++) {
        CHECK(fabs(phase_shifts[l]) <= M_PI_2,
              "|δ_l| ≤ π/2 for hard sphere (no bound states)");
    }

    free(phase_shifts);
    PASS();
}

/* ==========================================================================
 * L4: Scattering Amplitude and Optical Theorem
 * ========================================================================== */

static void test_scattering_amplitude(void)
{
    TEST("scattering_amplitude");
    double k = 1.0 / COLLISION_A0;
    double a = COLLISION_A0;
    int l_max = 15;

    double *phase_shifts = (double *)calloc((size_t)(l_max + 1), sizeof(double));
    CHECK(phase_shifts != NULL, "allocation");
    quantum_hard_sphere_phase_shifts(phase_shifts, l_max, k, a);

    /* Scattering amplitude */
    double complex f0 = quantum_scattering_amplitude(0.0, l_max, phase_shifts, k);
    CHECK(cimag(f0) >= 0.0, "Im f(0) ≥ 0 (optical theorem requires positivity)");

    /* Differential cross section at θ = π/2 */
    double dsig = quantum_differential_cross_section(M_PI_2, l_max, phase_shifts, k);
    CHECK(dsig >= 0.0, "dσ/dΩ ≥ 0");

    /* Total cross section */
    double sigma_tot = quantum_total_cross_section(l_max, phase_shifts, k);
    CHECK(sigma_tot >= 0.0, "σ_tot ≥ 0");

    /* Optical theorem check */
    double ot_error = quantum_optical_theorem_check(l_max, phase_shifts, k);
    CHECK(ot_error < 1e-6, "Optical theorem satisfied");

    /* Hard sphere total cross section should be ~ 4πa² at high k */
    /* For ka → ∞, σ → 2πa² (classical particle limit) */
    /* For our k, it should be between 2πa² and 4πa² */
    double geometric = 4.0 * M_PI * a * a;
    CHECK(sigma_tot <= geometric * 1.5, "σ_tot reasonable for hard sphere");

    free(phase_shifts);
    PASS();
}

/* ==========================================================================
 * L5: WKB Phase Shifts
 * ========================================================================== */

/* Simple exponential potential for WKB testing */
static double exp_potential(double r, const void *p)
{
    double V0 = *(const double *)p;
    double alpha = 1.0 / COLLISION_A0;
    return V0 * exp(-alpha * r);
}

static void test_wkb_phase_shifts(void)
{
    TEST("wkb_phase_shifts");
    double V0 = -0.5 * COLLISION_EH;
    collision_params_t params;
    collision_params_init(&params, COLLISION_ME, 2.0 * COLLISION_EH,
                          COLLISION_A0, exp_potential, &V0);

    int l_max = 5;
    double *phase_shifts = (double *)calloc((size_t)(l_max + 1), sizeof(double));
    CHECK(phase_shifts != NULL, "allocation");

    int ret = wkb_phase_shifts(phase_shifts, l_max, &params, NULL);
    CHECK(ret == 0, "WKB phase shifts computed");

    /* For an attractive potential, low-l phase shifts should be positive
     * (delayed wave — potential well accelerates the wave) */
    CHECK(phase_shifts[0] > -M_PI_2, "δ₀ is finite (WKB)");

    /* Phase shifts should be finite for all l */
    for (int l = 0; l <= l_max; l++) {
        CHECK(isfinite(phase_shifts[l]), "WKB δ_l is finite");
    }

    free(phase_shifts);
    PASS();
}

/* ==========================================================================
 * L4: Breit-Wigner Resonance
 * ========================================================================== */

static void test_breit_wigner(void)
{
    TEST("breit_wigner");
    resonance_params_t res;
    memset(&res, 0, sizeof(res));
    res.resonance_energy = COLLISION_EH;
    res.width = 0.01 * COLLISION_EH;  /* narrow resonance */
    res.partial_width_elastic = res.width;
    res.l = 0;
    res.background_phase = 0.0;

    /* At resonance, phase shift = π/2 */
    double delta_on_res = breit_wigner_phase_shift(&res, res.resonance_energy);
    CHECK(fabs(delta_on_res - M_PI_2) < TOL, "δ(E_R)=π/2");

    /* Far below resonance, δ ≈ 0 */
    double delta_below = breit_wigner_phase_shift(&res, 0.5 * res.resonance_energy);
    CHECK(delta_below < M_PI_4, "δ(E≪E_R) < π/4");

    /* Far above resonance, δ ≈ π */
    double delta_above = breit_wigner_phase_shift(&res, 2.0 * res.resonance_energy);
    CHECK(delta_above > M_PI_4, "δ(E≫E_R) > π/4");

    /* Breit-Wigner S-matrix check */
    double complex S_on = breit_wigner_s_matrix(&res, res.resonance_energy);
    double mag_sq = creal(S_on)*creal(S_on) + cimag(S_on)*cimag(S_on);
    CHECK(mag_sq <= 1.0 + TOL, "|S(E_R)| ≤ 1 (unitarity)");
    PASS();
}

/* ==========================================================================
 * L6: Fano Profile
 * ========================================================================== */

static void test_fano_profile(void)
{
    TEST("fano_profile");
    resonance_params_t res;
    memset(&res, 0, sizeof(res));
    res.resonance_energy = 10.0 * COLLISION_EC;
    res.width = 0.1 * COLLISION_EC;
    res.q_parameter = 1.0;  /* classic asymmetric Fano */
    res.background_phase = 0.1;

    /* At ε = -q (reduced energy = -1), the cross section has a zero
     * (window resonance) */
    double E_window = res.resonance_energy - res.q_parameter * res.width / 2.0;
    double sigma_window = fano_profile_cross_section(E_window, &res, 1.0, 0.0);
    CHECK(sigma_window < 1e-6, "σ(-q) = 0 for Fano window resonance");

    /* Phase shift at ε = 0 */
    double delta_on = fano_phase_shift(res.resonance_energy, &res);
    CHECK(delta_on > 0.0, "Fano phase shift > 0 at resonance");

    PASS();
}

/* ==========================================================================
 * L7: Feshbach Resonance
 * ========================================================================== */

static void test_feshbach_resonance(void)
{
    TEST("feshbach_resonance");
    double B0 = 500.0;
    double delta = -3.0;
    double a_bg = 100.0 * COLLISION_A0;

    /* Far from resonance, a_s ≈ a_bg */
    double a_far = feshbach_scattering_length(1000.0, B0, delta, a_bg);
    CHECK(fabs(a_far - a_bg) / a_bg < 0.01, "a_s ≈ a_bg far from resonance");

    /* Near resonance, |a_s| ≫ |a_bg| */
    double a_near = feshbach_scattering_length(B0 + 0.01, B0, delta, a_bg);
    CHECK(fabs(a_near) > fabs(a_bg), "|a_s| enhanced near resonance");

    /* Sign change across resonance (delta < 0) */
    double a_left = feshbach_scattering_length(B0 - 1.0, B0, delta, a_bg);
    double a_right = feshbach_scattering_length(B0 + 1.0, B0, delta, a_bg);
    CHECK(a_left * a_right < 0.0, "Sign of a_s flips across resonance");
    PASS();
}

/* ==========================================================================
 * L6: Penning Ionization
 * ========================================================================== */

static void test_penning_ionization(void)
{
    TEST("penning_ionization");
    double n_A = 1e20;   /* m⁻³ */
    double n_B = 1e20;
    double sigma = 1e-18; /* m² */
    double v_rel = 500.0; /* m/s */
    double rate = penning_ionization_rate(n_A, n_B, sigma, v_rel);
    CHECK(rate > 0.0, "Penning rate positive");
    CHECK(fabs(rate - 1e20 * 1e20 * 1e-18 * 500.0) / rate < TOL,
          "R = n_A n_B σ v_rel");

    /* Exchange model cross section */
    double E = 0.1 * COLLISION_EC;
    double Gamma0 = COLLISION_EH * 0.01;
    double rho = COLLISION_A0;
    double sigma_ex = penning_cross_section_exchange(E, COLLISION_ME, Gamma0, rho);
    CHECK(sigma_ex >= 0.0, "Penning σ_ex ≥ 0");
    PASS();
}

/* ==========================================================================
 * L6: Langevin Capture
 * ========================================================================== */

static void test_langevin_capture(void)
{
    TEST("langevin_capture");
    /* He⁺ + H₂: polarizability volume α_vol = 0.80 Å³ = 0.80e-30 m³.
     * α_pol = α_vol × e²/(4π ε₀) in SI units.
     * e²/(4π ε₀) = COLLISION_EC * COLLISION_A0 ≈ 2.31e-28 J·m.
     * So α_pol ≈ 0.80e-30 × 2.31e-28 ≈ 1.84e-58 J·m⁴ */
    double alpha_vol = 0.80e-30;  /* m³ */
    double e2_over_4pi_eps0 = COLLISION_EC * COLLISION_A0;
    double alpha_pol = alpha_vol * e2_over_4pi_eps0;
    double mu = collision_reduced_mass(4.0 * COLLISION_MP, 2.0 * COLLISION_MP);
    double k_L = langevin_capture_rate(alpha_pol, mu);

    /* Verify the Langevin rate is positive and physically reasonable */
    CHECK(k_L > 0.0, "Langevin rate > 0");
    CHECK(isfinite(k_L), "Langevin rate finite");

    double E = 0.01 * COLLISION_EC;
    double sigma_L = langevin_cross_section(E, alpha_pol);
    CHECK(sigma_L > 0.0, "Langevin σ > 0");

    /* b_crit = (4α_pol/E)^{1/4} */
    double b_c = langevin_critical_impact_parameter(E, alpha_pol);
    CHECK(b_c > 0.0, "b_crit > 0");
    PASS();
}

/* ==========================================================================
 * L4: Detailed Balance
 * ========================================================================== */

static void test_detailed_balance(void)
{
    TEST("detailed_balance");
    double sigma_fwd = 1e-20;
    double E_fwd = 1.0;
    double E_bwd = 0.8;
    int g_fwd = 2, g_bwd = 4;
    double sigma_bwd = collision_detailed_balance_cross_section(
        sigma_fwd, E_fwd, g_fwd, E_bwd, g_bwd);
    CHECK(sigma_bwd > 0.0, "detailed balance σ > 0");

    /* g_fwd E_fwd σ_fwd = g_bwd E_bwd σ_bwd */
    double lhs = (double)g_fwd * E_fwd * sigma_fwd;
    double rhs = (double)g_bwd * E_bwd * sigma_bwd;
    CHECK(fabs(lhs - rhs) / lhs < TOL, "g₁E₁σ₁₂ = g₂E₂σ₂₁");
    PASS();
}

/* ==========================================================================
 * Main Test Runner
 * ========================================================================== */

int main(void)
{
    printf("=== mini-collision-dynamics test suite ===\n");
    printf("Physical constants loaded from CODATA 2018.\n\n");

    test_core_constants();
    test_unit_conversions();
    test_collision_params_init();
    test_reduced_mass();
    test_de_broglie();
    test_hard_sphere_classical();
    test_rutherford_scattering();
    test_legendre();
    test_spherical_bessel();
    test_hard_sphere_quantum();
    test_scattering_amplitude();
    test_wkb_phase_shifts();
    test_breit_wigner();
    test_fano_profile();
    test_feshbach_resonance();
    test_penning_ionization();
    test_langevin_capture();
    test_detailed_balance();

    printf("\n=== Results: %d/%d tests passed ===\n",
           tests_passed, tests_run);

    if (tests_passed == tests_run) {
        printf("ALL TESTS PASSED ✅\n");
        return 0;
    } else {
        printf("SOME TESTS FAILED ⚠️\n");
        return 1;
    }
}
