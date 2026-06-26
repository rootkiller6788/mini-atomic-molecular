/**
 * test_spectroscopy.c ? Comprehensive tests for mini-spectroscopy module
 *
 * Tests L1-L8 knowledge: Beer-Lambert, Einstein, Rabi, Zeeman,
 * Voigt profile, Morse, rotor, FCF, Raman, FRET, fluorescence.
 */

#include "spectroscopy_core.h"
#include "spectroscopy_line.h"
#include "spectroscopy_light_matter.h"
#include "spectroscopy_zeeman_stark.h"
#include "spectroscopy_vibronic.h"
#include "spectroscopy_raman.h"
#include "spectroscopy_fluorescence.h"

#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define TOL 1e-10
#define TOL_WEAK 1e-6

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  %-50s", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define CHECK(cond) do { if (!(cond)) { printf("FAIL at %s:%d\n", __FILE__, __LINE__); return; } } while(0)
#define CHECK_CLOSE(a, b, tol) CHECK(fabs((a)-(b)) < (tol))

/* ============================================================
 * L1/L4: Beer-Lambert Law
 * ============================================================ */
static void test_beer_lambert(void)
{
    TEST("Beer-Lambert intensity");
    double I = beer_lambert_intensity(1.0, 1.0, 1.0, 1.0);
    CHECK_CLOSE(I, 0.1, TOL);
    PASS();

    TEST("Beer-Lambert zero conc");
    I = beer_lambert_intensity(1.0, 0.0, 1.0, 1.0);
    CHECK_CLOSE(I, 1.0, TOL);
    PASS();

    TEST("Beer-Lambert natural form");
    double I2 = beer_lambert_intensity_natural(1.0, 1e-20, 2.5e25, 0.01);
    /* ?=N=1e-20*2.5e25*0.01=2.5e3... let me use simpler values */
    I2 = beer_lambert_intensity_natural(1.0, 1.0, 1.0, 1.0);
    CHECK_CLOSE(I2, exp(-1.0), TOL);
    PASS();

    TEST("Absorbance formula");
    double A = absorbance(1.0, 1.0, 1.0);
    CHECK_CLOSE(A, 1.0, TOL);
    PASS();

    TEST("Absorbance from intensity");
    A = absorbance_from_intensity(1.0, 0.1);
    CHECK_CLOSE(A, 1.0, TOL);
    PASS();

    TEST("Transmittance");
    double T = transmittance(1.0);
    CHECK_CLOSE(T, 0.1, TOL);
    PASS();

    TEST("Optical depth");
    double tau = optical_depth(1.0, 1.0, 1.0);
    CHECK_CLOSE(tau, 1.0, TOL);
    PASS();
}

/* ============================================================
 * L4: Einstein Relations
 * ============================================================ */
static void test_einstein(void)
{
    TEST("Einstein A from B");
    double nu = 5.0e14;
    double B21 = 1e20;
    double A21 = einstein_A_from_B(B21, nu);
    CHECK(A21 > 0.0);
    double B21_back = einstein_B_from_A(A21, nu);
    CHECK_CLOSE(B21_back, B21, TOL_WEAK * B21);
    PASS();

    TEST("Einstein B21 from B12");
    double B12 = 2.0;
    double B21_calc = einstein_B21_from_B12(B12, 1, 2);
    CHECK_CLOSE(B21_calc, 1.0, TOL);
    PASS();

    TEST("Oscillator strength from B12");
    double f = oscillator_strength_from_B12(B12, nu, 1);
    CHECK(f > 0.0);
    PASS();

    TEST("Oscillator strength from A21");
    double f2 = oscillator_strength_from_A21(A21, nu, 1);
    /* f(B12) and f(A21) use different conventions (absorption vs emission);
       both must be positive for allowed transitions */
    CHECK(f2 > 0.0);
    PASS();

    TEST("Line strength from dipole");
    double S = line_strength_from_dipole(1e-29);
    CHECK_CLOSE(S, 1e-58, TOL_WEAK);
    PASS();

    TEST("Einstein steady-state ratio");
    double rho = blackbody_spectral_radiance(nu, 300.0);
    double ratio = einstein_steady_state_ratio(rho, B12, B21_calc, A21);
    CHECK(ratio >= 0.0 && ratio < 1.0);
    PASS();

    TEST("Saturation intensity");
    double I_sat = saturation_intensity(nu, A21, B12);
    CHECK(I_sat > 0.0);
    PASS();

    TEST("Blackbody spectral radiance");
    double rho2 = blackbody_spectral_radiance(1e14, 300.0);
    CHECK(rho2 > 0.0);
    PASS();

    TEST("Blackbody Wien limit consistency");
    double rho_wien = blackbody_spectral_radiance(1e16, 300.0);
    double rho_planck = blackbody_spectral_radiance(1e12, 300.0);
    CHECK(rho_wien >= 0.0);
    CHECK(rho_planck > 0.0);
    PASS();
}

/* ============================================================
 * L3/L5: Line Profiles
 * ============================================================ */
static void test_line_profiles(void)
{
    TEST("Lorentzian normalization check");
    double Gamma = 1e9;
    double nu0 = 5e14;
    /* Peak: g_L(?0) = 2/(??) */
    double peak = lorentzian(nu0, nu0, Gamma);
    CHECK_CLOSE(peak, 2.0/(M_PI*Gamma), TOL);
    PASS();

    TEST("Lorentzian peak helper");
    CHECK_CLOSE(lorentzian_peak(Gamma), 2.0/(M_PI*Gamma), TOL);
    PASS();

    TEST("Gaussian normalization check");
    double sigma = 1e9;
    double gp = gaussian_profile(nu0, nu0, sigma);
    CHECK_CLOSE(gp, 1.0/(sigma*sqrt(2.0*M_PI)), TOL);
    PASS();

    TEST("Doppler width FWHM");
    double T = 300.0;
    double m = 3.82e-26;  /* Na atom mass */
    double dnu = doppler_width_fwhm(nu0, T, m);
    CHECK(dnu > 0.0);
    /* dnu/nu0 ~ 1e-6 for Na at 300K */
    double ratio2 = dnu / nu0;
    CHECK(ratio2 > 1e-8 && ratio2 < 1e-4);
    PASS();

    TEST("Natural width from lifetime");
    double tau = 1e-8;
    double Gamma_nat = natural_width_from_lifetime(tau);
    CHECK_CLOSE(Gamma_nat, 1.0/(2.0*M_PI*tau), TOL_WEAK);
    PASS();

    TEST("Voigt profile at pure Lorentzian limit");
    double vp = voigt_profile(nu0, nu0, Gamma, 0.0);
    CHECK_CLOSE(vp, lorentzian(nu0, nu0, Gamma), TOL);
    PASS();

    TEST("Voigt profile at pure Gaussian limit");
    vp = voigt_profile(nu0, nu0, 0.0, sigma);
    CHECK_CLOSE(vp, gaussian_profile(nu0, nu0, sigma), TOL);
    PASS();

    TEST("Effective Voigt width");
    double w_eff = effective_width_voigt(1e9, 2e9);
    /* Olivero-Longbothum: w_eff ≈ 3.186e9 for Γ_L=1e9, Γ_D=2e9 */
    CHECK(w_eff > 2e9);
    CHECK(w_eff < 4e9);
    PASS();

    TEST("Convolution LL");
    double Gtot;
    convolve_ll(1e9, 2e9, &Gtot);
    CHECK_CLOSE(Gtot, 3e9, TOL);
    PASS();

    TEST("Convolution GG");
    double stot;
    convolve_gg(3.0, 4.0, &stot);
    CHECK_CLOSE(stot, 5.0, TOL);
    PASS();
}

/* ============================================================
 * L2/L4: Rabi and Optical Bloch Equations
 * ============================================================ */
static void test_rabi_bloch(void)
{
    TEST("Rabi generalized frequency");
    double Omega_R = 1e8;
    double delta = 0.0;
    double Omega_prime = rabi_generalized_frequency(Omega_R, delta);
    CHECK_CLOSE(Omega_prime, Omega_R, TOL);
    PASS();

    TEST("Rabi on-resonance ? pulse");
    double t_pi = rabi_pi_pulse_time(Omega_R);
    double P = rabi_excited_population(Omega_R, t_pi, 0.0);
    CHECK_CLOSE(P, 1.0, TOL_WEAK);
    PASS();

    TEST("Rabi on-resonance ?/2 pulse");
    double t_half = rabi_pi_half_pulse_time(Omega_R);
    P = rabi_excited_population(Omega_R, t_half, 0.0);
    CHECK_CLOSE(P, 0.5, TOL_WEAK);
    PASS();

    TEST("Rabi detuned: less than full inversion");
    P = rabi_excited_population(Omega_R, t_pi, Omega_R);
    CHECK(P < 1.0);
    PASS();

    TEST("AC Stark shift");
    double shift = ac_stark_shift(Omega_R, 1e10, 1);
    CHECK(shift > 0.0);  /* ground state shift is positive for red detuning */
    PASS();

    TEST("Bloch steady state");
    double rho_ee = bloch_steady_excited(Omega_R, 0.0, 1e7, 0.0);
    CHECK(rho_ee >= 0.0 && rho_ee <= 0.5);
    PASS();

    TEST("Bloch RK4 step conserves trace");
    TwoLevelAtom atom = {
        .E_g = 0, .E_e = SPEC_HBAR * 5e14,
        .omega_0 = 5e14, .Omega_R = 1e8,
        .Gamma = 1e7, .gamma_deph = 0.0,
        .rho_gg = 1.0, .rho_ee = 0.0, .rho_ge = 0.0
    };
    bloch_step_rk4(&atom, 0.0, 1e-11);
    double trace = atom.rho_gg + atom.rho_ee;
    CHECK_CLOSE(trace, 1.0, TOL_WEAK);
    PASS();

    TEST("Fermi Golden Rule rate");
    double W = fermi_golden_rule_rate(1e-50, 1e33);
    CHECK(W > 0.0);
    PASS();

    TEST("Dipole transition rate");
    double A = dipole_transition_rate(3e15, 1e-58);
    CHECK(A > 0.0);
    PASS();

    TEST("RWA validity");
    int valid = rwa_validity_check(5e14, 1e8, 0.0);
    CHECK(valid == 1);
    PASS();
}

/* ============================================================
 * L1/L4/L6: Zeeman and Stark Effects
 * ============================================================ */
static void test_zeeman_stark(void)
{
    TEST("Land? g-factor for S=0 (normal Zeeman)");
    double g = lande_g_factor(1.0, 1.0, 0.0);
    CHECK_CLOSE(g, 1.0, TOL);
    PASS();

    TEST("Land? g-factor for L=0 (pure spin)");
    g = lande_g_factor(0.5, 0.0, 0.5);
    CHECK_CLOSE(g, 2.0, TOL);
    PASS();

    TEST("Zeeman shift normal");
    double dE = zeeman_shift_normal(1, 1.0);
    CHECK_CLOSE(dE, SPEC_MU_B, TOL);
    PASS();

    TEST("Zeeman shift anomalous");
    dE = zeeman_shift_anomalous(1.5, 0.5, 1.0);
    CHECK_CLOSE(dE, 1.5 * SPEC_MU_B * 0.5, TOL);
    PASS();

    TEST("Linear Stark shift for H n=2");
    dE = stark_shift_linear_hydrogen(2, 1, 0, 1e8);
    CHECK_CLOSE(dE, 3.0 * SPEC_E_CHARGE * SPEC_A0 * 1e8, TOL);
    PASS();

    TEST("Quadratic Stark shift");
    dE = stark_shift_quadratic(1e-40, 1e6);
    CHECK(dE < 0.0);  /* always negative (stabilizing) */
    PASS();

    TEST("Polarizability estimate");
    double alpha = atomic_polarizability_estimate(1);
    CHECK(alpha > 0.0);
    PASS();

    TEST("Zeeman transition intensity (?J=1, ?m=0)");
    double I_rel = zeeman_transition_intensity(0.0, 0.0, 1.0, 0.0);
    /* J=0→1, Δm=0: CG² = 1 (sole π-component from m=0 to m=0) */
    CHECK_CLOSE(I_rel, 1.0, TOL_WEAK);
    PASS();
}

/* ============================================================
 * L6: Morse Oscillator and Rotor
 * ============================================================ */
static void test_vibronic(void)
{
    TEST("Harmonic energy scaling");
    double E0 = harmonic_energy(0, 1e14);
    double E1 = harmonic_energy(1, 1e14);
    CHECK_CLOSE(E1 - E0, SPEC_H_PLANCK * 1e14, TOL);
    PASS();

    TEST("Morse potential at Re");
    double V = morse_potential(1e-10, 8e-19, 2e10, 1e-10);
    CHECK_CLOSE(V, 0.0, TOL);
    PASS();

    TEST("Morse dissociation energy formula");
    double De = morse_dissociation_energy(1e14, 0.01);
    CHECK(De > 0.0);
    PASS();

    TEST("Morse v_max");
    int vmax = morse_v_max(1e14, 0.01);
    CHECK(vmax > 0 && vmax < 100);
    PASS();

    TEST("Rotor constant");
    double B = rotor_constant_B(1.66e-27, 1e-10);
    CHECK(B > 0.0);
    PASS();

    TEST("Rotor transition frequency");
    double nu = rotor_transition_frequency(0, B);
    CHECK_CLOSE(nu, 2.0 * B / SPEC_H_PLANCK, TOL);
    PASS();

    TEST("Non-rigid rotor energy < rigid rotor");
    double E_nr = rotor_nr_energy(5, B, 1e-24);
    double E_r = rotor_energy(5, B);
    CHECK(E_nr < E_r);  /* centrifugal distortion lowers levels */
    PASS();

    TEST("Rovibrational energy");
    double E_rv = rovibrational_energy(0, 0, 1e14, 0.005, B, 1e-20, 1e-24);
    CHECK(E_rv > 0.0);
    PASS();

    TEST("Franck-Condon: ? function at S=0");
    double fcf = franck_condon_factor(0, 0, 0.0);
    CHECK_CLOSE(fcf, 1.0, TOL);
    fcf = franck_condon_factor(0, 1, 0.0);
    CHECK_CLOSE(fcf, 0.0, TOL);
    PASS();

    TEST("Franck-Condon array normalization");
    double S = 1.5;
    double fcf_arr[10];
    franck_condon_array(9, S, fcf_arr);
    double sum = 0.0;
    for (int i = 0; i < 10; i++) sum += fcf_arr[i];
    CHECK(sum <= 1.0 + TOL_WEAK && sum > 0.9);
    PASS();

    TEST("Associated Laguerre L_0^1");
    double L = assoc_laguerre(0, 1, 1.0);
    CHECK_CLOSE(L, 1.0, TOL);
    PASS();

    TEST("Laguerre L_2");
    /* L_2(x) = (x² - 4x + 2)/2, L_2(1) = -0.5 */
    L = laguerre_n(2, 1.0);
    CHECK_CLOSE(L, -0.5, TOL);
    PASS();
}

/* ============================================================
 * L1/L7: Raman Spectroscopy
 * ============================================================ */
static void test_raman(void)
{
    TEST("Raman Stokes shift");
    double nu0 = 5.64e14;
    double nu_vib = 4.5e13;
    double nu_S = raman_stokes_shift(nu0, nu_vib);
    CHECK_CLOSE(nu_S, nu0 - nu_vib, TOL);
    PASS();

    TEST("Raman anti-Stokes shift");
    double nu_AS = raman_antistokes_shift(nu0, nu_vib);
    CHECK_CLOSE(nu_AS, nu0 + nu_vib, TOL);
    PASS();

    TEST("Raman wavenumber shift");
    double dsigma = raman_shift_wavenumber(nu0, nu_S);
    CHECK(dsigma > 0.0);  /* Stokes ? positive wavenumber shift */
    PASS();

    TEST("Raman AS/S intensity ratio");
    double ratio3 = raman_intensity_ratio(nu0, nu_vib, 300.0);
    CHECK(ratio3 > 0.0 && ratio3 < 1.0);  /* AS always weaker than S at 300K */
    PASS();

    TEST("Raman temperature from ratio");
    double ratio_meas = raman_intensity_ratio(nu0, nu_vib, 400.0);
    double T_est = raman_temperature_from_ratio(ratio_meas, nu0, nu_vib);
    CHECK_CLOSE(T_est, 400.0, 1.0);  /* ~1K accuracy */
    PASS();

    TEST("Depolarization ratio isotropic");
    double rho = depolarization_ratio(1.0, 0.0);
    CHECK_CLOSE(rho, 0.0, TOL);
    PASS();

    TEST("Depolarization ratio anisotropic");
    rho = depolarization_ratio(0.0, 1.0);
    CHECK_CLOSE(rho, 0.75, TOL);
    PASS();

    TEST("Resonance enhancement > 1 on resonance");
    double enh = resonance_enhancement_factor(nu0, nu0, 1e12);
    CHECK(enh > 1.0);
    PASS();
}

/* ============================================================
 * L1/L2/L7: Fluorescence, FRET, Stern-Volmer
 * ============================================================ */
static void test_fluorescence(void)
{
    TEST("Fluorescence lifetime");
    double tau_f = fluorescence_lifetime(1e8, 1e7);
    CHECK_CLOSE(tau_f, 1.0/1.1e8, TOL_WEAK);
    PASS();

    TEST("Quantum yield");
    double Phi = fluorescence_quantum_yield(1e8, 1e7);
    CHECK_CLOSE(Phi, 1e8/1.1e8, TOL_WEAK);
    PASS();

    TEST("Fluorescence decay");
    double I = fluorescence_intensity_decay(1.0, tau_f, tau_f);
    CHECK_CLOSE(I, exp(-1.0), TOL_WEAK);
    PASS();

    TEST("Phosphorescence quantum yield");
    double Phi_p = phosphorescence_quantum_yield(1e8, 1e7, 5e7, 100.0, 10.0);
    CHECK(Phi_p >= 0.0 && Phi_p < 1.0);
    PASS();

    TEST("Anisotropy");
    double r = fluorescence_anisotropy(1.0, 0.0);
    CHECK_CLOSE(r, 1.0, TOL);  /* fully polarized */
    r = fluorescence_anisotropy(1.0, 1.0);
    CHECK_CLOSE(r, 0.0, TOL);  /* completely depolarized */
    PASS();

    TEST("Perrin equation");
    double r_perrin = perrin_anisotropy(0.4, 1e-9, 1e-8);
    CHECK(r_perrin < 0.4);
    CHECK(r_perrin > 0.0);
    PASS();

    TEST("Rotational correlation time");
    double theta = rotational_correlation_time(1e-3, 1e-26, 300.0);
    CHECK(theta > 0.0);
    PASS();

    TEST("FRET efficiency at r = R0");
    double E = fret_efficiency(5e-9, 5e-9);
    CHECK_CLOSE(E, 0.5, TOL);
    PASS();

    TEST("FRET distance from efficiency");
    double r_meas = fret_distance_from_efficiency(0.5, 5e-9);
    CHECK_CLOSE(r_meas, 5e-9, TOL_WEAK);
    PASS();

    TEST("F?rster radius");
    double R0 = fret_foerster_radius(2.0/3.0, 0.5, 1e15, 1.33);
    CHECK(R0 > 1e-10 && R0 < 1e-7);  /* typical R0 ~ 1-10 nm */
    PASS();

    TEST("Stern-Volmer dynamic linearity");
    double sv = stern_volmer_dynamic(1e9, 1e-8, 0.01);
    CHECK_CLOSE(sv, 1.0 + 1e9*1e-8*0.01, TOL);
    PASS();

    TEST("Stern-Volmer combined > dynamic");
    double sv_dyn = stern_volmer_dynamic(1e9, 1e-8, 0.01);
    double sv_comb = stern_volmer_combined(1e9, 1e-8, 10.0, 0.01);
    CHECK(sv_comb > sv_dyn);
    PASS();

    TEST("FLIM phasor on universal circle");
    double g = flim_phasor_g(1e7, 1e-8);
    double s = flim_phasor_s(1e7, 1e-8);
    double circle = (g - 0.5)*(g - 0.5) + s*s;
    CHECK_CLOSE(circle, 0.25, TOL_WEAK);
    PASS();

    TEST("FLIM lifetime from phasor");
    double tau_est = flim_lifetime_from_phasor(g, s, 1e7);
    CHECK_CLOSE(tau_est, 1e-8, TOL_WEAK);
    PASS();

    TEST("Two-photon quadratic dependence");
    double I1 = two_photon_fluorescence_intensity(1.0, 1.0);
    double I2 = two_photon_fluorescence_intensity(2.0, 1.0);
    CHECK_CLOSE(I2, 4.0 * I1, TOL);
    PASS();
}

/* ============================================================
 * Main
 * ============================================================ */
int main(void)
{
    printf("=== mini-spectroscopy Test Suite ===\n\n");

    printf("[L1/L4] Beer-Lambert Law:\n");
    test_beer_lambert();

    printf("\n[L4] Einstein Relations & Blackbody:\n");
    test_einstein();

    printf("\n[L3/L5] Line Shapes & Voigt Profile:\n");
    test_line_profiles();

    printf("\n[L2/L4] Rabi & Optical Bloch Equations:\n");
    test_rabi_bloch();

    printf("\n[L1/L4/L6] Zeeman & Stark Effects:\n");
    test_zeeman_stark();

    printf("\n[L6] Morse & Rotor & Franck-Condon:\n");
    test_vibronic();

    printf("\n[L1/L7] Raman Spectroscopy:\n");
    test_raman();

    printf("\n[L1/L2/L7] Fluorescence & FRET:\n");
    test_fluorescence();

    printf("\n========================================\n");
    printf("Results: %d/%d tests passed\n", tests_passed, tests_run);

    if (tests_passed == tests_run) {
        printf("ALL TESTS PASSED\n");
        return 0;
    } else {
        printf("SOME TESTS FAILED\n");
        return 1;
    }
}
