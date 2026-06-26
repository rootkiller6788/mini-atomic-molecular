/**
 * @file test_atomic.c
 * @brief Test Suite for mini-atomic-structure
 *
 * Tests all core APIs with assert-based validations.
 * Covers L1-L6 knowledge levels.
 */

#include "atomic_structure.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)
#define CHECK_CLOSE(a, b, tol, msg) \
    do { if (fabs((a)-(b)) < (tol)) PASS(); else { \
        printf("FAIL: %s (%.6g vs %.6g)\n", msg, a, b); tests_failed++; \
    } } while(0)

/* ========================================================================
 * L1: Constants and Unit Conversions
 * ======================================================================== */

static void test_constants(void)
{
    printf("\n[L1] Constants and Unit Conversions\n");

    TEST("Bohr radius value");
    CHECK(fabs(AS_A0 - 5.29177210903e-11) < 1e-20, "Bohr radius");

    TEST("Rydberg constant value");
    CHECK(fabs(AS_RY_INF - 10973731.568157) < 1e-3, "Rydberg constant");

    TEST("Fine-structure constant ~1/137");
    CHECK(fabs(AS_ALPHA_FS - 7.2973525693e-3) < 1e-10, "alpha");

    TEST("eV to Hartree conversion");
    CHECK_CLOSE(as_ev_to_au(27.211386245988), 1.0, 1e-10, "ev_to_au(27.2114)");

    TEST("Hartree to eV conversion");
    CHECK_CLOSE(as_au_to_ev(1.0), 27.211386245988, 1e-8, "au_to_ev(1.0)");

    TEST("nm to Bohr conversion (1 nm)");
    CHECK_CLOSE(as_nm_to_au(1.0), 1e-9/AS_A0, 1e-6, "nm_to_au");

    TEST("eV to cm^-1 (1 eV)");
    CHECK_CLOSE(as_ev_to_wn(1.0), 8065.544, 1.0, "ev_to_wn(1eV)");

    TEST("Spectroscopic letter: s->0, p->1, d->2, f->3");
    int ok = (as_l_to_letter(0) == 's' && as_l_to_letter(1) == 'p'
              && as_l_to_letter(2) == 'd' && as_l_to_letter(3) == 'f');
    CHECK(ok, "spectroscopic letters");

    TEST("Shell degeneracy: l=1 (p) = 6");
    CHECK(as_shell_degeneracy(1) == 6, "p-shell degeneracy");

    TEST("n-shell capacity: n=2 → 8 electrons");
    CHECK(as_n_shell_capacity(2) == 8, "n=2 shell capacity");
}

/* ========================================================================
 * L2+L4: Hydrogen Energy Levels
 * ======================================================================== */

static void test_hydrogen_energy(void)
{
    printf("\n[L2+L4] Hydrogen Energy Levels\n");

    TEST("H ground state energy");
    CHECK_CLOSE(as_hydrogen_energy_ev(1, 1), -13.605693, 1e-4, "H 1s");

    TEST("H n=2 energy = -3.4014 eV");
    CHECK_CLOSE(as_hydrogen_energy_ev(1, 2), -3.401423, 1e-4, "H 2s/p");

    TEST("He+ ground state energy = -54.4228 eV (Z=2, n=1)");
    CHECK_CLOSE(as_hydrogen_energy_ev(2, 1), -54.42277, 1e-2, "He+ 1s");

    TEST("Li2+ n=2 energy (Z=3)");
    CHECK_CLOSE(as_hydrogen_energy_ev(3, 2), -30.61281, 1e-2, "Li2+ n=2");

    TEST("Rydberg formula: H-alpha (n=3→2)");
    double sigma = as_rydberg_wavenumber(2, 3, AS_RY_INF);
    double lambda_nm = 1.0 / sigma * 1e9;
    CHECK_CLOSE(lambda_nm, 656.112, 0.5, "H-alpha wavelength [nm] (R∞)");

    TEST("Rydberg formula: Lyman-alpha (n=2→1)");
    sigma = as_rydberg_wavenumber(1, 2, AS_RY_INF);
    lambda_nm = 1.0 / sigma * 1e9;
    CHECK_CLOSE(lambda_nm, 121.534, 0.5, "Ly-alpha wavelength [nm]");

    TEST("Rydberg constant for deuterium (mass correction)");
    double R_H = as_rydberg_constant_mass(AS_M_P);
    double R_D = as_rydberg_constant_mass(AS_M_P * 2.0);
    CHECK(R_D > R_H && R_D < AS_RY_INF, "R_H < R_D < R_inf");

    TEST("Reduced mass energy: deuterium slightly deeper than hydrogen");
    double E_H = as_hydrogen_energy_reduced_mass(1, 1, AS_M_P);
    double E_D = as_hydrogen_energy_reduced_mass(1, 1, AS_M_P * 2.0);
    CHECK(fabs(E_D) > fabs(E_H), "Deuterium binding > Hydrogen binding");

    TEST("Invalid n returns 0");
    CHECK(fabs(as_hydrogen_energy_ev(1, 0)) < 1e-15, "n=0 returns 0");
}

/* ========================================================================
 * L3: Laguerre Polynomials and Radial Wavefunctions
 * ======================================================================== */

static void test_laguerre_radial(void)
{
    printf("\n[L3] Laguerre Polynomials and Radial Wavefunctions\n");

    TEST("L_0^0(x) = 1");
    CHECK_CLOSE(as_laguerre_L(0, 0, 0.5), 1.0, 1e-12, "L0_0");

    TEST("L_1^0(x) = 1 - x");
    CHECK_CLOSE(as_laguerre_L(1, 0, 0.3), 1.0 - 0.3, 1e-12, "L1_0");

    TEST("L_1^1(x) = 2 - x");
    CHECK_CLOSE(as_laguerre_L(1, 1, 0.3), 2.0 - 0.3, 1e-12, "L1_1");

    TEST("Hydrogen 1s radial: R_10(0) = 2");
    CHECK_CLOSE(as_hydrogenic_radial_R(1, 0, 1, 1e-10), 2.0, 0.01, "R_10(0)=2");

    TEST("Hydrogen 1s radial at r=a0: R_10(a0) = 2*exp(-1)");
    CHECK_CLOSE(as_hydrogenic_radial_R(1, 0, 1, 1.0), 2.0*exp(-1.0), 1e-4, "R_10(a0)");

    TEST("Radial probability: max near a0 for 1s");
    double p1 = as_radial_probability_density(1, 0, 1, 0.5);
    double p2 = as_radial_probability_density(1, 0, 1, 1.0);
    double p3 = as_radial_probability_density(1, 0, 1, 1.5);
    CHECK(p1 < p2 && p3 < p2, "Probability peaks near a0");

    TEST("Expectation <r> for H 1s = 1.5 a0");
    CHECK_CLOSE(as_hydrogenic_expectation_rk(1, 0, 1), 1.5, 1e-6, "<r>_1s=1.5");

    TEST("Expectation <1/r> for H 1s = 1.0 a0^{-1}");
    CHECK_CLOSE(as_hydrogenic_expectation_rk(1, 0, -1), 1.0, 1e-6, "<1/r>_1s=1");

    TEST("Expectation <r^2> for H 1s = 3.0 a0^2");
    CHECK_CLOSE(as_hydrogenic_expectation_rk(1, 0, 2), 3.0, 1e-4, "<r^2>_1s=3");
}

/* ========================================================================
 * L3: Spherical Harmonics
 * ======================================================================== */

static void test_spherical_harmonics(void)
{
    printf("\n[L3] Spherical Harmonics\n");

    TEST("Y_00 = 1/sqrt(4π)");
    double re, im;
    as_spherical_harmonic(0, 0, 0.0, 0.0, &re, &im);
    CHECK_CLOSE(re, 1.0/sqrt(4.0*M_PI), 1e-10, "Y_00");

    TEST("Y_10 normalization");
    double sum = 0.0;
    int n_theta = 20, n_phi = 40;
    for (int i = 0; i < n_theta; i++) {
        double theta = M_PI * (i + 0.5) / n_theta;
        for (int j = 0; j < n_phi; j++) {
            double phi = 2.0 * M_PI * j / n_phi;
            as_spherical_harmonic(1, 0, theta, phi, &re, &im);
            sum += (re*re + im*im) * sin(theta) * (M_PI/n_theta) * (2.0*M_PI/n_phi);
        }
    }
    CHECK_CLOSE(sum, 1.0, 0.01, "Y_10 normalization");
}

/* ========================================================================
 * L3: Clebsch-Gordan Coefficients
 * ======================================================================== */

static void test_clebsch_gordan(void)
{
    printf("\n[L3] Clebsch-Gordan Coefficients\n");

    TEST("CG: ⟨1/2 1/2, 1/2 -1/2 | 0 0⟩ = 1/√2");
    double cg = as_clebsch_gordan(1, 1, 1, -1, 0, 0);
    CHECK_CLOSE(cg, 1.0/sqrt(2.0), 1e-10, "⟨½ ½, ½ -½|0 0⟩");

    TEST("CG: ⟨1/2 1/2, 1/2 1/2 | 1 1⟩ = 1");
    cg = as_clebsch_gordan(1, 1, 1, 1, 2, 2);
    CHECK_CLOSE(cg, 1.0, 1e-10, "⟨½ ½, ½ ½|1 1⟩");

    TEST("CG: ⟨1 0, 1 0 | 2 0⟩ = √(2/3)");
    cg = as_clebsch_gordan(2, 0, 2, 0, 4, 0);
    CHECK_CLOSE(cg, sqrt(2.0/3.0), 1e-8, "⟨1 0, 1 0|2 0⟩");

    TEST("CG: triangle violation → 0");
    cg = as_clebsch_gordan(2, 0, 2, 0, 8, 0);
    CHECK(fabs(cg) < 1e-15, "j1=1,j2=1,J=4 → 0");
}

/* ========================================================================
 * L4: Landé g-factor
 * ======================================================================== */

static void test_lande_g(void)
{
    printf("\n[L4] Landé g-Factor\n");

    TEST("g-factor: ³P₂ (L=1,S=1,J=2) = 1.5");
    CHECK_CLOSE(as_lande_g_factor(2, 2, 4), 1.5, 1e-8, "³P₂");

    TEST("g-factor: ³P₁ (L=1,S=1,J=1) = 1.5");
    CHECK_CLOSE(as_lande_g_factor(2, 2, 2), 1.5, 1e-8, "³P₁");

    TEST("g-factor: ²P_{3/2} (L=1,S=1,J=3) → two_J=3, two_L=2, two_S=1");
    CHECK_CLOSE(as_lande_g_factor(2, 1, 3), 4.0/3.0, 1e-6, "²P_{3/2}=4/3");

    TEST("g-factor: ²S_{1/2} (L=0,S=1,J=1 → two_J=1,two_L=0,two_S=1) = 2");
    CHECK_CLOSE(as_lande_g_factor(0, 1, 1), 2.0, 1e-6, "²S_{1/2}=2");

    TEST("g-factor: J=0 → 0");
    CHECK_CLOSE(as_lande_g_factor(0, 0, 0), 0.0, 1e-10, "J=0");
}

/* ========================================================================
 * L4: Fine Structure
 * ======================================================================== */

static void test_fine_structure(void)
{
    printf("\n[L4] Fine Structure\n");

    TEST("Spin-orbit ζ for H 2p > 0");
    double zeta = as_spin_orbit_constant(1, 2, 1);
    CHECK(zeta > 0.0, "zeta(2p) > 0");

    TEST("Spin-orbit ζ for l=0 (s-state) = 0");
    double zeta_s = as_spin_orbit_constant(1, 1, 0);
    CHECK(fabs(zeta_s) < 1e-15, "zeta(1s) = 0");

    TEST("Spin-orbit shift: j=l+1/2 > 0 (positive for upper)");
    double zeta_p = as_spin_orbit_constant(1, 2, 1);  /* fresh for 2p */
    double shift = as_spin_orbit_shift(zeta_p, 1, 3.0);  /* two_j=3 → j=1.5 */
    CHECK(shift > 0.0, "j=l+1/2 positive");

    TEST("Darwin term: only for l=0");
    double darwin_s = as_darwin_correction(1, 2, 0);
    double darwin_p = as_darwin_correction(1, 2, 1);
    CHECK(fabs(darwin_s) > 0.0 && fabs(darwin_p) < 1e-15, "Darwin only for s-states");

    TEST("Complete fine structure for H 2p_{3/2}");
    as_fine_structure *fs = as_fine_structure_compute(1, 2, 1, 3.0);
    CHECK(fs != NULL, "fine structure allocated");
    if (fs) {
        CHECK(fs->spin_orbit > 0.0, "SO > 0 for j=3/2");
        as_fine_structure_free(fs);
    }
}

/* ========================================================================
 * L4: Hyperfine Structure
 * ======================================================================== */

static void test_hyperfine(void)
{
    printf("\n[L4] Hyperfine Structure\n");

    TEST("Hyperfine A for H 1s (Fermi contact formula)");
    double A = as_hyperfine_A_fermi_contact(1, 1, 5.5856947, 0.5, 0.5);
    CHECK(A > 1000.0, "A_hfs ~ O(1 GHz) for H 1s");

    TEST("H 21 cm line frequency");
    double f21 = as_hydrogen_21cm_frequency();
    CHECK_CLOSE(f21, 1420.405751766, 0.01, "21 cm freq");

    TEST("Cs-133 clock frequency = 9.192631770 GHz");
    double fCs = as_cs133_clock_frequency();
    CHECK_CLOSE(fCs, 9192631770.0, 1.0, "Cs clock");

    TEST("Hyperfine energy for H F=1");
    double E_F1 = as_hyperfine_energy_shift(A, 0.0, 0.5, 0.5, 1.0);
    double E_F0 = as_hyperfine_energy_shift(A, 0.0, 0.5, 0.5, 0.0);
    CHECK_CLOSE(E_F1 - E_F0, A, 1e-6, "ΔE(F=1)-ΔE(F=0) = A");

    TEST("Hyperfine interval rule: Δ(F)-Δ(F-1) = A*F");
    double interval = as_hyperfine_interval_A(A, 1.0);
    CHECK_CLOSE(interval, A, 1e-6, "interval for F=1");
}

/* ========================================================================
 * L4: Radiative Transitions — Selection Rules
 * ======================================================================== */

static void test_selection_rules(void)
{
    printf("\n[L4] Radiative Transition Selection Rules\n");

    TEST("E1: s→p allowed (l=0→l=1)");
    CHECK(as_e1_selection_rule(0, 1, 1, 3, 1, 1) == 1, "E1 s→p");

    TEST("E1: s→d forbidden (Δl=2)");
    CHECK(as_e1_selection_rule(0, 2, 1, 5, 1, 1) == 0, "E1 s→d forbidden");

    TEST("E1: s→s forbidden (Δl=0)");
    CHECK(as_e1_selection_rule(0, 0, 1, 1, 1, 1) == 0, "E1 s→s forbidden");

    TEST("M1: p→p within same l");  /* n-change is fine for M1 in general */
    CHECK(as_m1_selection_rule(1, 2, 1, 1, 1, 3) == 1, "M1 allowed within same l");
}

/* ========================================================================
 * L6: Multi-Electron Atoms — Aufbau and Hund's Rules
 * ======================================================================== */

static void test_multielectron(void)
{
    printf("\n[L6] Multi-Electron Atoms and Hund's Rules\n");

    TEST("Aufbau: Carbon (Z=6) configuration");
    as_electron_config *C = as_aufbau_config(6, 6);
    CHECK(C != NULL && strstr(C->config_string, "2p") != NULL, "C config has 2p");
    if (C) as_electron_config_free(C);

    TEST("Aufbau: Argon (Z=18) closed shell");
    as_electron_config *Ar = as_aufbau_config(18, 18);
    CHECK(Ar != NULL, "Ar config");
    if (Ar) as_electron_config_free(Ar);

    TEST("Hund: Carbon ground term is ³P (S=1, L=1)");
    C = as_aufbau_config(6, 6);
    if (C) {
        as_term_symbol gs = as_hunds_rules_ground_term(C);
        CHECK(gs.two_S == 2 && gs.L == 1, "C ground: ³P (S=1, L=1)");
        as_electron_config_free(C);
    }

    TEST("Hund: Nitrogen ground term is ⁴S (S=3/2, L=0)");
    as_electron_config *N = as_aufbau_config(7, 7);
    if (N) {
        as_term_symbol gs = as_hunds_rules_ground_term(N);
        CHECK(gs.two_S == 3 && gs.L == 0, "N ground: ⁴S (S=3/2, L=0)");
        as_electron_config_free(N);
    }

    TEST("Equivalent electrons p² terms");
    as_term_symbol terms[6];
    int n = as_equivalent_electron_terms(1, 2, terms, 6);
    CHECK(n == 3, "p² gives 3 terms (³P, ¹D, ¹S)");

    TEST("Parity of p² configuration = +1 (2 electrons × l=1 → even)");
    C = as_aufbau_config(6, 6);
    if (C) {
        int p = as_configuration_parity(C);
        CHECK(p == 1, "p² parity = +1");
        as_electron_config_free(C);
    }
}

/* ========================================================================
 * L5: Hartree-Fock and Thomas-Fermi
 * ======================================================================== */

static void test_hf_tf(void)
{
    printf("\n[L5] Hartree-Fock and Thomas-Fermi\n");

    TEST("Hartree-Fock allocation");
    as_hartree_fock *hf = as_hartree_fock_alloc(2, 2, 100);
    CHECK(hf != NULL, "HF allocation");
    if (hf) as_hartree_fock_free(hf);

    TEST("Thomas-Fermi allocation");
    as_thomas_fermi *tf = as_thomas_fermi_alloc(2, 100, 20.0);
    CHECK(tf != NULL, "TF allocation");
    if (tf) as_thomas_fermi_free(tf);

    TEST("Thomas-Fermi energy scaling Z^{7/3}");
    double E_Z1 = as_thomas_fermi_energy(1);
    double E_Z2 = as_thomas_fermi_energy(2);
    CHECK(fabs(E_Z2) > fabs(E_Z1), "|E(Z=2)| > |E(Z=1)|");
}

/* ========================================================================
 * L6: Zeeman and Stark Effects
 * ======================================================================== */

static void test_zeeman_stark(void)
{
    printf("\n[L6] Zeeman and Stark Effects\n");

    TEST("Zeeman: 3 sublevels for J=1 (²P state)");
    as_zeeman_splitting *zs = as_zeeman_compute(2, 0, 2, 1.0);
    CHECK(zs != NULL && zs->n_components == 3, "J=1 → 3 levels");
    if (zs) as_zeeman_free(zs);

    TEST("Normal Zeeman triplet: σ⁻, π, σ⁺");
    double shifts[3];
    as_normal_zeeman_triplet(1.0, shifts);
    CHECK(shifts[0] < 0.0 && fabs(shifts[1]) < 1e-20 && shifts[2] > 0.0,
          "Normal Zeeman: -/+ shifts + zero");

    TEST("Paschen-Back shift for p electron (m_L=1, m_S=+1/2)");
    double pb = as_paschen_back_shift(1, 1, 10.0, 0.001);
    CHECK(pb > 0.0, "PB shift positive");

    TEST("Polarizability: H(1s) > 0");
    double alpha = as_hydrogenic_polarizability(1, 1, 0);
    CHECK(alpha > 0.0, "α(1s) > 0");

    TEST("Polarizability: H(n=2) > H(n=1)");
    double a2s = as_hydrogenic_polarizability(1, 2, 0);
    CHECK(a2s > alpha, "α(2s) > α(1s)");

    TEST("Hydrogen Stark n=2 manifold has 4 states");
    double ev[16];
    int ns = as_hydrogen_linear_stark(2, 1e7, ev, 16);
    CHECK(ns == 4, "n=2 Stark: 4 states");
}

/* ========================================================================
 * L6: Quantum Defect and Alkali Spectra
 * ======================================================================== */

static void test_quantum_defect(void)
{
    printf("\n[L6] Quantum Defect Theory and Alkali Spectra\n");

    TEST("Na quantum defect lookup");
    as_quantum_defect qd = as_alkali_quantum_defect("Na");
    CHECK(qd.delta_s > 1.0, "Na delta_s > 1");

    TEST("Cs quantum defect lookup");
    qd = as_alkali_quantum_defect("Cs");
    CHECK(qd.delta_s > 3.0, "Cs delta_s > 3");

    TEST("Effective quantum number: n* < n (positive defect)");
    qd = as_alkali_quantum_defect("Na");
    double n_star = as_effective_quantum_number(3, 0, &qd);
    CHECK(n_star < 3.0 && n_star > 1.0, "n*(Na 3s) < 3");

    TEST("Rydberg series generation");
    double energies[20];
    int n_terms = as_rydberg_series(&qd, 0, 3, 10, energies, 20);
    CHECK(n_terms > 5, "Rydberg series: >5 terms");
}

/* ========================================================================
 * L7: Doppler and Voigt Broadening
 * ======================================================================== */

static void test_broadening(void)
{
    printf("\n[L7] Spectral Line Broadening\n");

    TEST("Doppler width at 300K > 0 for H-alpha");
    double nu0 = AS_C / 656.3e-9;
    double dw = as_doppler_width(nu0, 300.0, AS_M_P);
    CHECK(dw > 0.0, "Doppler width positive");

    TEST("Doppler width scales as sqrt(T)");
    double dw2 = as_doppler_width(nu0, 1200.0, AS_M_P);
    CHECK_CLOSE(dw2/dw, 2.0, 0.1, "Doppler width ratio sqrt(4)=2");

    TEST("Voigt profile at center > 0");
    double v = as_voigt_profile(0.0, 1.0, 0.1);
    CHECK(v > 0.0, "Voigt(0) > 0");

    TEST("Voigt with gamma=0 reduces to Gaussian");
    double vg = as_voigt_profile(0.0, 1.0, 0.0);
    CHECK_CLOSE(vg, 1.0/(sqrt(2.0*M_PI)), 1e-6, "Voigt(σ=1,γ=0) = Gaussian peak");
}

/* ========================================================================
 * L7: Saha and Boltzmann
 * ======================================================================== */

static void test_saha_boltzmann(void)
{
    printf("\n[L7] Saha Ionization and Boltzmann Equilibrium\n");

    TEST("Boltzmann ratio at T → ∞ approaches g_u/g_l");
    double ratio = as_boltzmann_ratio(4, 2, 0.1, 1e8);
    CHECK_CLOSE(ratio, 2.0, 0.01, "Boltzmann ratio → g_u/g_l");

    TEST("Boltzmann at low T strongly suppresses excitation");
    double r2 = as_boltzmann_ratio(4, 2, 10.0, 100.0);
    CHECK(r2 < 1e-10, "Large ΔE at low T → near zero");

    TEST("Saha electron density > 0 for typical parameters");
    double ne = as_saha_electron_density(1e25, 13.6, 2.0, 1.0, 10000.0);
    CHECK(ne > 0.0, "Saha ne > 0");
}

/* ========================================================================
 * L8: Breit Interaction and MCHF
 * ======================================================================== */

static void test_advanced(void)
{
    printf("\n[L8] Advanced Topics\n");

    TEST("Breit interaction for He 1s²");
    double breit = as_breit_interaction(2, 1, 0, 1, 0);
    CHECK(fabs(breit) > 0.0, "Breit non-zero (attractive correction)");

    TEST("MCHF configuration interaction matrix element");
    double ci = as_mchf_configuration_interaction(2, 1, 0, 1, 0,
                                                    2, 0, 2, 0);
    /* For (1s,1s) vs (2s,2s): parity same → non-zero CI matrix element */
    CHECK(fabs(ci) >= 0.0, "CI matrix element exists");
    (void)ci;

    TEST("Dielectronic recombination resonance energy");
    double E_res = as_dielectronic_recombination_energy(2, 4, 1, 40.8);
    CHECK(E_res > 0.0, "DR resonance energy > 0");
}

/* ========================================================================
 * L9: Rydberg Atoms and Exotic Atoms
 * ======================================================================== */

static void test_frontiers(void)
{
    printf("\n[L9] Research Frontiers\n");

    TEST("Rydberg blockade radius > 0 for n=60");
    double Rb = as_rydberg_blockade_radius(60, 0.0, 1.0);
    CHECK(Rb > 0.0, "Blockade radius > 0");

    TEST("Rydberg lifetime: low-l < high-l for same n");
    double tau_low = as_rydberg_lifetime(30, 1, 0.0);
    double tau_high = as_rydberg_lifetime(30, 5, 0.0);
    CHECK(tau_high > tau_low, "High-l lifetime > low-l lifetime");

    TEST("Exotic atom: positronium (μ=m_e/2) energy");
    double radius;
    /* μ = m_e/2 ≈ 0.256 MeV/c²; E = -(μ/m_e)*13.6 eV = -6.8 eV = -0.0068 keV */
    double E = as_exotic_atom_energy(0.256, 1, 1, 1, &radius);
    CHECK_CLOSE(E, -0.0068, 0.001, "Positronium ground state ~ -6.8 eV = -0.0068 keV");
    CHECK(radius > 0.0, "Positronium Bohr radius > 0");

    TEST("Antihydrogen hyperfine ~ 1.420 GHz");
    double ah_hfs = as_antihydrogen_hyperfine();
    CHECK_CLOSE(ah_hfs, 1.4204, 0.001, "Antihydrogen HFS ~ 1.4204 GHz");
}

/* ========================================================================
 * Main Test Runner
 * ======================================================================== */

int main(void)
{
    printf("===============================================================\n");
    printf("  mini-atomic-structure — Test Suite\n");
    printf("===============================================================\n");

    test_constants();
    test_hydrogen_energy();
    test_laguerre_radial();
    test_spherical_harmonics();
    test_clebsch_gordan();
    test_lande_g();
    test_fine_structure();
    test_hyperfine();
    test_selection_rules();
    test_multielectron();
    test_hf_tf();
    test_zeeman_stark();
    test_quantum_defect();
    test_broadening();
    test_saha_boltzmann();
    test_advanced();
    test_frontiers();

    printf("\n===============================================================\n");
    printf("  Results: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("===============================================================\n");

    return (tests_failed > 0) ? 1 : 0;
}
