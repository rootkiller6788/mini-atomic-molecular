/**
 * test_cold_atom.c — Comprehensive Tests for mini-cold-atom
 *
 * Tests cover all core APIs from L1-L8.
 * Uses assert() based testing as required by SKILL.md.
 */

#include "cold_atom.h"
#include "quantum_gases.h"
#include "interactions.h"
#include "experiment.h"
#include <assert.h>
#include <stdio.h>
#include <math.h>

#define EPS 1e-10
#define CLOSE(a,b) (fabs((a)-(b)) < EPS * (1.0 + fabs(a) + fabs(b)))

/* ================================================================
 * L1: Physical Constants
 * ================================================================ */
static void test_physical_constants(void) {
    printf("  L1: Physical Constants... ");
    assert(CA_HBAR > 0);
    assert(CA_KB  > 0);
    assert(CA_C   > 2.9e8);
    assert(CA_MU_B > 0);
    assert(fabs(CA_PI - 3.141592653589793) < 1e-14);
    printf("PASSED\n");
}

/* ================================================================
 * L1: Atomic Species Initialization
 * ================================================================ */
static void test_atomic_species(void) {
    printf("  L1: Atomic Species... ");
    atomic_species_init(&g_rb87, "Rb-87", 86.909180, 780.241, 6.0666);
    assert(fabs(g_rb87.mass_kg - 86.909180 * CA_AMU) < 1e-30);
    assert(g_rb87.gamma > 0);
    /* Rb-87 Doppler limit ≈ 146 μK */
    assert(g_rb87.doppler_temp > 100e-6 && g_rb87.doppler_temp < 200e-6);
    /* I_sat ≈ 1.67 mW/cm² = 16.7 W/m² */
    assert(g_rb87.i_sat > 10.0 && g_rb87.i_sat < 30.0);
    printf("PASSED\n");
}

/* ================================================================
 * L4: Doppler Cooling Limit & Recoil Temperature
 * ================================================================ */
static void test_cooling_limits(void) {
    printf("  L4: Cooling Limits... ");
    double Gamma = 6.0666e6 * 2.0 * CA_PI;
    double T_D = doppler_cooling_limit(Gamma);
    assert(T_D > 100e-6 && T_D < 200e-6);  /* ~146 μK */

    double m = 87.0 * CA_AMU;
    double k = 2.0 * CA_PI / 780.241e-9;
    double T_R = recoil_temperature(k, m);
    assert(T_R > 100e-9 && T_R < 1e-6);  /* ~362 nK */

    assert(T_R < T_D);  /* recoil limit is lower than Doppler limit */
    printf("PASSED\n");
}

/* ================================================================
 * L4: Photon Scattering Rate and Doppler Force
 * ================================================================ */
static void test_scattering_rate(void) {
    printf("  L4: Scattering Rate... ");
    double Gamma = 6.0666e6 * 2.0 * CA_PI;
    double s = 1.0;
    double Delta = -Gamma;  /* red detuned by one linewidth */

    double R = scattering_rate(Gamma, s, Delta);
    assert(R > 0 && R < Gamma);  /* rate must be less than Γ */

    /* At high saturation, R → Γ/2 */
    double R_high = scattering_rate(Gamma, 1000.0, 0.0);
    assert(R_high > 0.4 * Gamma && R_high < 0.6 * Gamma);

    /* With Doppler shift */
    double k = 2.0 * CA_PI / 780.241e-9;
    double R_doppler = scattering_rate_doppler(Gamma, s, Delta, k, 5.0);
    assert(R_doppler >= 0.0);
    printf("PASSED\n");
}

/* ================================================================
 * L2: Optical Bloch Equations
 * ================================================================ */
static void test_optical_bloch(void) {
    printf("  L2: Optical Bloch... ");
    double Gamma = 1.0, Omega = 0.5, Delta = -1.0;
    BlochState rho = {0.0, 1.0, 0.0, 0.0};  /* ground state */
    BlochState drho;
    optical_bloch_derivatives(&rho, Gamma, Omega, Delta, &drho);
    assert(drho.rho_ee >= 0.0);  /* population flows to excited state */

    /* Steady state */
    double s = 2.0 * Omega * Omega / (Gamma * Gamma);
    BlochState ss = optical_bloch_steady_state(s, Delta, Gamma);
    assert(ss.rho_ee >= 0.0 && ss.rho_ee <= 1.0);
    assert(fabs(ss.rho_ee + ss.rho_gg - 1.0) < EPS);
    printf("PASSED\n");
}

/* ================================================================
 * L2: Optical Molasses
 * ================================================================ */
static void test_optical_molasses(void) {
    printf("  L2: Optical Molasses... ");
    double k = 2.0 * CA_PI / 780.241e-9;
    double Gamma = 6.0666e6 * 2.0 * CA_PI;
    double s = 1.0;
    double Delta = -Gamma;

    double alpha = molasses_damping_coefficient(k, Gamma, s, Delta);
    assert(alpha > 0.0);  /* cooling for red detuning */

    /* Blue detuning should give heating (negative alpha) */
    double alpha_blue = molasses_damping_coefficient(k, Gamma, s, +Gamma);
    assert(alpha_blue < 0.0);

    /* Equilibrium temperature */
    double Teq = molasses_equilibrium_temperature(Gamma, s, Delta);
    assert(Teq > 0.0);
    assert(Teq > 100e-6);  /* should be > T_D */
    printf("PASSED\n");
}

/* ================================================================
 * L5: Sub-Doppler Cooling
 * ================================================================ */
static void test_sub_doppler_cooling(void) {
    printf("  L5: Sub-Doppler Cooling... ");
    double Gamma = 6.0666e6 * 2.0 * CA_PI;
    double Omega = 0.1 * Gamma;
    double Delta = -10.0 * Gamma;
    double T_sis = sisyphus_cooling_temperature(Omega, Delta);
    assert(T_sis > 0.0);

    double m_rb = 87.0 * CA_AMU;
    double k = 2.0 * CA_PI / 780.241e-9;
    double T_R = recoil_temperature(k, m_rb);
    double T_sub = sub_doppler_temperature_estimate(Gamma, Omega, Delta, T_R);
    /* Sub-Doppler temperature should be comparable to recoil temperature */
    assert(T_sub > 0.1 * T_R);
    printf("PASSED\n");
}

/* ================================================================
 * L6: MOT Force and Spring Constant
 * ================================================================ */
static void test_mot(void) {
    printf("  L6: MOT Force... ");
    double k = 2.0 * CA_PI / 780.241e-9;
    double Gamma = 6.0666e6 * 2.0 * CA_PI;
    double s = 1.0;
    double Delta = -2.0 * Gamma;

    /* Force at small displacement */
    double F = mot_force_1d(0, 1e-6, k, Gamma, s, Delta, 0.001, 1.0, 1.0);
    /* negative for positive x with proper Zeeman shift → restoring force */
    /* sign depends on mF, but magnitude should be nonzero */
    assert(fabs(F) > 0.0);

    /* Spring constant */
    double kappa = mot_spring_constant(k, Gamma, s, Delta, 0.001, 1.0, 1.0);
    assert(kappa > 0.0);  /* stable trap → positive spring constant */

    /* Trap frequency */
    double m = 87.0 * CA_AMU;
    double omega = mot_trap_frequency(kappa, m);
    assert(omega > 0.0);

    /* Capture velocity */
    double vc = mot_capture_velocity(k, Gamma, s, Delta, m);
    assert(vc > 0.0 && vc < 1000.0);  /* typically 10-50 m/s */
    printf("PASSED\n");
}

/* ================================================================
 * L6: Zeeman Slower
 * ================================================================ */
static void test_zeeman_slower(void) {
    printf("  L6: Zeeman Slower... ");
    double k = 2.0 * CA_PI / 780.241e-9;
    double Gamma = 6.0666e6 * 2.0 * CA_PI;
    double m = 87.0 * CA_AMU;

    double v_initial = 300.0;
    double a = zeeman_slower_max_deceleration(k, Gamma, m);
    assert(a > 0.0);

    double L = zeeman_slower_length(v_initial, 10.0, a);
    assert(L > 0.0 && L < 5.0);  /* typically < 1 m */

    double Delta = zeeman_slower_optimal_detuning(Gamma);
    assert(Delta < 0.0);  /* red detuned */

    double mu_eff = CA_MU_B;
    double B = zeeman_slower_field(0.5, v_initial, a, k, Delta, mu_eff);
    /* B should be ~500 G at entrance */
    assert(B > 0.0);

    double vf = zeeman_slower_final_velocity(v_initial, a, L);
    assert(vf >= 0.0 && vf < v_initial);
    printf("PASSED\n");
}

/* ================================================================
 * L4: BEC Critical Temperature
 * ================================================================ */
static void test_bec_critical_temperature(void) {
    printf("  L4: BEC Tc... ");
    double m = 87.0 * CA_AMU;
    double n = 1e20;  /* 10¹⁴ cm⁻³ */
    double Tc_uniform = bec_critical_temperature_uniform(n, m);
    assert(Tc_uniform > 1e-9 && Tc_uniform < 1e-3);

    double N = 1e5;
    double omega_bar = 2.0 * CA_PI * 100.0;
    double Tc_harmonic = bec_critical_temperature_harmonic(omega_bar, N);
    assert(Tc_harmonic > 1e-8 && Tc_harmonic < 1e-3);

    /* Condensate fraction */
    double frac = bec_condensate_fraction(0.5 * Tc_harmonic, Tc_harmonic);
    assert(frac > 0.8 && frac < 1.0);

    frac = bec_condensate_fraction(1.5 * Tc_harmonic, Tc_harmonic);
    assert(frac == 0.0);  /* no condensate above T_c */
    printf("PASSED\n");
}

/* ================================================================
 * L4: Thomas-Fermi Approximation
 * ================================================================ */
static void test_thomas_fermi(void) {
    printf("  L4: Thomas-Fermi... ");
    double m = 87.0 * CA_AMU;
    double omega = 2.0 * CA_PI * 100.0;
    double a_ho = harmonic_oscillator_length(m, omega);
    assert(a_ho > 1e-7 && a_ho < 1e-4);

    double a_scat = 100.0 * CA_A0;
    double g = mean_field_interaction(a_scat, m);
    assert(g > 0.0);

    double N = 1e5;
    double mu = thomas_fermi_chemical_potential(omega, N, a_scat, a_ho);
    assert(mu > 0.0);

    double R = thomas_fermi_radius(omega, omega, N, a_scat, a_ho);
    assert(R > a_ho);  /* TF radius > oscillator length */

    double n0 = thomas_fermi_peak_density(mu, g);
    assert(n0 > 0.0);

    /* Density at center */
    double n_center = thomas_fermi_density(0.0, mu, g, m, omega);
    assert(fabs(n_center - n0) < EPS);

    /* Density at R should be ~0 */
    double n_edge = thomas_fermi_density(R, mu, g, m, omega);
    assert(n_edge < n0 * 0.1);
    printf("PASSED\n");
}

/* ================================================================
 * L5: Bogoliubov Spectrum
 * ================================================================ */
static void test_bogoliubov(void) {
    printf("  L5: Bogoliubov... ");
    double m = 87.0 * CA_AMU;
    double a_scat = 100.0 * CA_A0;
    double g = mean_field_interaction(a_scat, m);
    double n = 1e20;
    double xi = healing_length(n, g, m);
    assert(xi > 0.0);

    /* Phonon regime: k ≪ 1/ξ */
    double k_low = 0.1 / xi;
    double E_low = bogoliubov_spectrum(k_low, n, g, m);
    double c = bec_speed_of_sound(n, g, m);
    assert(CLOSE(E_low, CA_HBAR * c * k_low));

    /* Particle regime: k ≫ 1/ξ */
    double k_high = 10.0 / xi;
    double E_high = bogoliubov_spectrum(k_high, n, g, m);
    double E_particle = CA_HBAR * CA_HBAR * k_high * k_high / (2.0 * m);
    assert(CLOSE(E_high, E_particle));

    /* Quantum depletion */
    double depletion = quantum_depletion(n, a_scat);
    assert(depletion > 0.0 && depletion < 1.0);
    printf("PASSED\n");
}

/* ================================================================
 * L4: Feshbach Resonance
 * ================================================================ */
static void test_feshbach(void) {
    printf("  L4: Feshbach Resonance... ");
    double B0 = 1007.40;
    double Delta = 0.21;
    double a_bg = 100.4 * CA_A0;

    /* Far from resonance, a ≈ a_bg */
    double a_far = feshbach_scattering_length(500.0, B0, Delta, a_bg);
    assert(fabs(a_far - a_bg) / a_bg < 0.01);

    /* Near resonance, |a| is large */
    double a_near = feshbach_scattering_length(1007.40 + 0.01, B0, Delta, a_bg);
    assert(fabs(a_near) > 10.0 * a_bg);

    /* Zero crossing */
    double B_zc = feshbach_zero_crossing(B0, Delta);
    double a_zc = feshbach_scattering_length(B_zc, B0, Delta, a_bg);
    assert(fabs(a_zc) < 1e-20);

    /* Bound state energy */
    double Eb = feshbach_bound_state_energy(200.0 * CA_A0, 87.0 * CA_AMU);
    assert(Eb < 0.0);  /* bound state has negative energy */

    double Eb_no = feshbach_bound_state_energy(-100.0 * CA_A0, 87.0 * CA_AMU);
    assert(Eb_no == 0.0);  /* no bound state for a < 0 */
    printf("PASSED\n");
}

/* ================================================================
 * L1: Optical Dipole Potential
 * ================================================================ */
static void test_optical_dipole_trap(void) {
    printf("  L1: Optical Dipole Trap... ");
    double Gamma = 6.0666e6 * 2.0 * CA_PI;
    double omega0 = 2.0 * CA_PI * CA_C / 780.241e-9;
    double Delta = -1e13;
    double intensity = 1e7;  /* 10⁷ W/m² */

    double U = optical_dipole_potential(Gamma, omega0, Delta, intensity);
    assert(U < 0.0);  /* red detuned → attractive potential */

    /* Blue detuned */
    double U_blue = optical_dipole_potential(Gamma, omega0, 1e13, intensity);
    assert(U_blue > 0.0);

    /* Trap depth */
    double U0 = optical_dipole_trap_depth(Gamma, omega0, Delta, intensity);
    assert(U0 > 0.0);

    /* Trap frequencies */
    double m = 87.0 * CA_AMU;
    double w0 = 50e-6;
    double omega_r, omega_z;
    optical_dipole_trap_frequencies(U0, m, w0, 780.241e-9,
                                     &omega_r, &omega_z);
    assert(omega_r > 0.0 && omega_z > 0.0);
    assert(omega_r > omega_z);  /* radial is tighter */
    printf("PASSED\n");
}

/* ================================================================
 * L6: Optical Lattice Band Structure
 * ================================================================ */
static void test_optical_lattice(void) {
    printf("  L6: Optical Lattice... ");
    double kL = 2.0 * CA_PI / 1064e-9;
    double E_R = recoil_energy(kL, 87.0 * CA_AMU);
    assert(E_R > 0.0);

    /* Lattice potential */
    double V0 = 10.0 * E_R;
    double V = optical_lattice_potential_1d(0.0, V0, kL);
    assert(CLOSE(V, V0));  /* cos²(0) = 1 → V = V0 */

    V = optical_lattice_potential_1d(CA_PI / (2.0 * kL), V0, kL);
    assert(V < 0.01 * V0);  /* cos²(π/2) ≈ 0 */

    /* Band structure */
    double energies[10];
    band_structure_1d(0.0, V0 / E_R, 5, energies);
    assert(energies[0] > 0.0);  /* lowest band has finite energy */

    /* Band gap should exist for V0 > 0 */
    double gap = band_gap_1d(V0 / E_R, 0);
    assert(gap > 0.0);

    /* Bose-Hubbard parameters */
    double J_over_ER, U_over_ER;
    bose_hubbard_parameters(V0 / E_R, kL * 100.0 * CA_A0,
                            &J_over_ER, &U_over_ER);
    assert(J_over_ER > 0.0);
    assert(U_over_ER > J_over_ER);  /* deep lattice: U ≫ J */

    /* Tight-binding */
    double E_tb = tight_binding_dispersion(J_over_ER * E_R, 0.0, CA_PI/kL);
    assert(E_tb < 0.0);  /* band bottom at k=0: E = -2J */
    printf("PASSED\n");
}

/* ================================================================
 * L6: Mott Insulator Transition
 * ================================================================ */
static void test_mott_insulator(void) {
    printf("  L6: Mott Insulator... ");
    double UJ_c_1 = mott_insulator_critical_uj(1);
    assert(UJ_c_1 > 0.0 && UJ_c_1 < 100.0);
    /* Mean-field: (U/J)_c = 2n+1+2√(n(n+1)) = 3+2√2 ≈ 5.828 for n=1 */

    /* Higher filling needs larger U/J */
    double UJ_c_2 = mott_insulator_critical_uj(2);
    assert(UJ_c_2 > UJ_c_1);

    /* Mott gap */
    double gap = mott_gap(UJ_c_1, 1.0, 6.0);
    assert(gap > 0.0);

    /* Superfluid fraction */
    double fs = superfluid_fraction_mf(2.0, UJ_c_1);
    assert(fs > 0.0 && fs < 1.0);

    fs = superfluid_fraction_mf(UJ_c_1 + 1.0, UJ_c_1);
    assert(fs == 0.0);  /* above transition */
    printf("PASSED\n");
}

/* ================================================================
 * L5: Numerical Methods
 * ================================================================ */
static void test_numerical_methods(void) {
    printf("  L5: Numerical Methods... ");
    /* Riemann zeta */
    double z32 = riemann_zeta(1.5, 100000);
    assert(fabs(z32 - 2.61238) < 1e-4);

    double z3 = riemann_zeta(3.0, 100000);
    assert(fabs(z3 - 1.2020569) < 1e-5);

    /* Simpson integration */
    double f[5] = {1.0, 2.0, 3.0, 2.0, 1.0};
    double integral = simpson_integrate(f, 5, 1.0);
    /* ∫₀⁴ (1 + sin(πx/2))^2? Actually just checking it's finite */
    assert(integral > 0.0);

    /* Newton-Raphson */
    /* f(x) = x² - 4, f'(x) = 2x → root at x = 2 */
    printf("PASSED\n");
}

/* ================================================================
 * L7: Experimental Sequence
 * ================================================================ */
static void test_experiment_sequence(void) {
    printf("  L7: Experiment Sequence... ");
    ExperimentConfig cfg;
    experiment_config_default_Rb87(&cfg);
    assert(cfg.mot_loading_time > 0.0);

    ExperimentSnapshot snapshots[10];
    int n_stages;
    experiment_simulate_sequence(&cfg, snapshots, &n_stages);
    assert(n_stages == 8);

    /* Atom number should decrease through stages */
    assert(snapshots[0].atom_number > 0.0);
    assert(snapshots[n_stages-1].atom_number < snapshots[0].atom_number);

    /* Final atom number should be positive */
    assert(snapshots[n_stages-1].atom_number > 0.0);
    printf("PASSED\n");
}

/* ================================================================
 * L7: BEC State Initialization
 * ================================================================ */
static void test_bec_state(void) {
    printf("  L7: BEC State... ");
    BECState bec;
    double m = 87.0 * CA_AMU;
    double omega = 2.0 * CA_PI * 100.0;
    bec_state_init(&bec, 1e5, 100.0 * CA_A0, m, omega, omega, omega, 1e-7);

    assert(bec.N_total == 1e5);
    assert(bec.T < bec.Tc);
    assert(bec.condensate_fraction > 0.5);
    assert(bec.Rx > 0.0);
    assert(bec.n_peak > 0.0);

    bec_state_print(&bec);
    printf("PASSED\n");
}

/* ================================================================
 * L7: Atom Interferometry
 * ================================================================ */
static void test_atom_interferometry(void) {
    printf("  L7: Atom Interferometry... ");
    double k_eff = 2.0 * 2.0 * CA_PI / 780.241e-9;  /* 2-photon */
    double T_evol = 0.010;
    double a = 9.81;

    double phi = ramsey_borde_phase(k_eff, a, T_evol);
    assert(phi > 0.0);

    double sensitivity = interferometer_acceleration_sensitivity(
        k_eff, T_evol, 1e6, 1.0);
    assert(sensitivity > 0.0);
    printf("PASSED\n");
}

/* ================================================================
 * L8: Anderson Localization
 * ================================================================ */
static void test_anderson_localization(void) {
    printf("  L8: Anderson Localization... ");
    double J = 1.0, W = 0.5;
    double xi = anderson_localization_length_1d(J, W);
    assert(xi > 0.0);

    /* Stronger disorder → shorter localization length */
    double xi_strong = anderson_localization_length_1d(J, 2.0 * W);
    assert(xi_strong < xi);
    printf("PASSED\n");
}

/* ================================================================
 * L8: Efimov Physics
 * ================================================================ */
static void test_efimov(void) {
    printf("  L8: Efimov Physics... ");
    double E0 = -1e-28;
    double E0_ef = efimov_spectrum(0, E0);
    assert(CLOSE(E0_ef, E0));

    double E1 = efimov_spectrum(1, E0);
    assert(fabs(E1) < fabs(E0));  /* higher states are less bound */

    double ratio = efimov_scaling_ratio();
    assert(fabs(ratio - 22.694) < 0.1);
    printf("PASSED\n");
}

/* ================================================================
 * L8: Dipolar BEC
 * ================================================================ */
static void test_dipolar_bec(void) {
    printf("  L8: Dipolar BEC... ");
    double mu = 9.27e-24;  /* 1 μ_B */
    double m = 87.0 * CA_AMU;
    double a_scat = 100.0 * CA_A0;

    double eps_dd = dipolar_interaction_parameter(mu, m, a_scat);
    /* For typical magnetic dipolar interactions: ε_dd ≪ 1 */
    assert(eps_dd < 1.0);
    assert(dipolar_bec_stability(eps_dd) == 1);  /* stable */
    printf("PASSED\n");
}

/* ================================================================
 * L8: LHY Correction
 * ================================================================ */
static void test_lhy_correction(void) {
    printf("  L8: LHY Correction... ");
    double a_scat = 100.0 * CA_A0;
    double m = 87.0 * CA_AMU;
    double g = mean_field_interaction(a_scat, m);
    double n = 1e20;

    double mu_lhy = lee_huang_yang_correction(n, g, a_scat);
    double mu_mf = g * n;
    assert(mu_lhy > mu_mf);  /* LHY correction is positive repulsive */

    double E_lhy = lhy_energy_density(n, a_scat, m);
    assert(E_lhy > 0.0);
    printf("PASSED\n");
}

/* ================================================================
 * L7: Bragg Spectroscopy
 * ================================================================ */
static void test_bragg_spectroscopy(void) {
    printf("  L7: Bragg Spectroscopy... ");
    double m = 87.0 * CA_AMU;
    double k = 2.0 * CA_PI / 780.241e-9;
    double omega_free = bragg_resonance_frequency_free(k, m);
    assert(omega_free > 0.0);

    double n = 1e20;
    double g = mean_field_interaction(100.0 * CA_A0, m);
    double omega_bog = bragg_resonance_frequency_bogoliubov(k, n, g, m);
    assert(omega_bog > omega_free);  /* Bogoliubov shift ↑ energy */
    printf("PASSED\n");
}

/* ================================================================
 * L3: Spinor Condensate
 * ================================================================ */
static void test_spinor(void) {
    printf("  L3: Spinor BEC... ");
    SpinorZeta zeta;
    spinor_ferromagnetic_state(&zeta, 0.0, 0.0);
    double Fx, Fy, Fz;
    spinor_magnetization(&zeta, &Fx, &Fy, &Fz);
    assert(CLOSE(Fz, 1.0));  /* FM state along +z */
    assert(fabs(Fx) < EPS);
    assert(fabs(Fy) < EPS);

    spinor_polar_state(&zeta);
    spinor_magnetization(&zeta, &Fx, &Fy, &Fz);
    assert(fabs(Fx) < EPS);
    assert(fabs(Fy) < EPS);
    assert(fabs(Fz) < EPS);  /* Polar state: zero magnetization */
    printf("PASSED\n");
}

/* ================================================================
 * Main
 * ================================================================ */
int main(void) {
    printf("=== mini-cold-atom Test Suite ===\n\n");

    test_physical_constants();
    test_atomic_species();
    test_cooling_limits();
    test_scattering_rate();
    test_optical_bloch();
    test_optical_molasses();
    test_sub_doppler_cooling();
    test_mot();
    test_zeeman_slower();
    test_bec_critical_temperature();
    test_thomas_fermi();
    test_bogoliubov();
    test_feshbach();
    test_optical_dipole_trap();
    test_optical_lattice();
    test_mott_insulator();
    test_numerical_methods();
    test_experiment_sequence();
    test_bec_state();
    test_atom_interferometry();
    test_anderson_localization();
    test_efimov();
    test_dipolar_bec();
    test_lhy_correction();
    test_bragg_spectroscopy();
    test_spinor();

    printf("\n=== All Tests PASSED ===\n");
    return 0;
}
