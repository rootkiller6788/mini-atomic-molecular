/**
 * quantum_gases.c — Quantum Gas State Management
 *
 * Implements BEC state initialization, Fermi gas properties,
 * BEC-BCS crossover, quantum mixtures, spinor condensates,
 * and atom interferometry.
 */

#include "cold_atom.h"
#include "quantum_gases.h"
#include <stdio.h>

/* ================================================================
 * L1: BEC State Initialization
 * ================================================================ */

void bec_state_init(BECState *bec, double N, double a_scat, double m,
                    double omega_x, double omega_y, double omega_z,
                    double T) {
    bec->N_total  = N;
    bec->a_scat   = a_scat;
    bec->omega_x  = omega_x;
    bec->omega_y  = omega_y;
    bec->omega_z  = omega_z;
    bec->T        = T;
    bec->M        = N * m;

    /* Geometric mean trap frequency */
    bec->omega_bar = pow(omega_x * omega_y * omega_z, 1.0/3.0);

    /* Harmonic oscillator length */
    bec->a_ho = harmonic_oscillator_length(m, bec->omega_bar);

    /* Interaction parameter */
    bec->g = mean_field_interaction(a_scat, m);

    /* Critical temperature */
    bec->Tc = bec_critical_temperature_harmonic(bec->omega_bar, N);

    /* Condensate fraction */
    bec->condensate_fraction = bec_condensate_fraction(T, bec->Tc);
    bec->N_condensate = N * bec->condensate_fraction;

    /* Thomas-Fermi quantities (valid if N a / a_ho ≫ 1) */
    if (bec->condensate_fraction > 0.01) {
        bec->mu = thomas_fermi_chemical_potential(bec->omega_bar,
                    bec->N_condensate, a_scat, bec->a_ho);
        bec->Rx = thomas_fermi_radius(omega_x, bec->omega_bar,
                    bec->N_condensate, a_scat, bec->a_ho);
        bec->Ry = thomas_fermi_radius(omega_y, bec->omega_bar,
                    bec->N_condensate, a_scat, bec->a_ho);
        bec->Rz = thomas_fermi_radius(omega_z, bec->omega_bar,
                    bec->N_condensate, a_scat, bec->a_ho);
        bec->n_peak = thomas_fermi_peak_density(bec->mu, bec->g);
    } else {
        bec->mu = 0.0;
        bec->Rx = bec->Ry = bec->Rz = bec->a_ho;
        bec->n_peak = N / (CA_PI * sqrt(CA_PI) * bec->a_ho*bec->a_ho*bec->a_ho);
    }

    /* Phase-space density */
    bec->PSD = phase_space_density(bec->n_peak, T, m);
}

void bec_state_print(const BECState *bec) {
    printf("=== BEC State ===\n");
    printf("  N_total          = %.3e\n", bec->N_total);
    printf("  N_condensate     = %.3e\n", bec->N_condensate);
    printf("  Condensate frac. = %.4f\n", bec->condensate_fraction);
    printf("  T                = %.3e K\n", bec->T);
    printf("  T_c              = %.3e K\n", bec->Tc);
    printf("  mu/k_B           = %.3e K\n", bec->mu / CA_KB);
    printf("  n_peak           = %.3e m^-3\n", bec->n_peak);
    printf("  omega_bar        = %.1f Hz\n", bec->omega_bar / (2.0*CA_PI));
    printf("  a_ho             = %.3e m\n", bec->a_ho);
    printf("  R_x, R_y, R_z    = %.1e, %.1e, %.1e um\n",
           bec->Rx * 1e6, bec->Ry * 1e6, bec->Rz * 1e6);
    printf("  PSD              = %.3e\n", bec->PSD);
}

/* ================================================================
 * L1: Fermi Gas
 * ================================================================ */

void fermi_gas_init(FermiGasState *fg, double N, double m,
                    double omega_x, double omega_y, double omega_z,
                    double T) {
    fg->N = N;
    fg->m = m;
    fg->omega_x = omega_x;
    fg->omega_y = omega_y;
    fg->omega_z = omega_z;
    fg->omega_bar = pow(omega_x * omega_y * omega_z, 1.0/3.0);
    fg->T = T;
    fg->spin = 1;

    /* Fermi energy: E_F = ℏ ω̄ (6N)^(1/3) for spin-1/2 */
    fg->E_F = CA_HBAR * fg->omega_bar * pow(6.0 * N, 1.0/3.0);
    fg->T_F = fg->E_F / CA_KB;
    fg->T_over_TF = T / fg->T_F;
    fg->k_F = sqrt(2.0 * m * fg->E_F) / CA_HBAR;
}

double fermi_energy_harmonic(double N, double omega_bar) {
    return CA_HBAR * omega_bar * pow(6.0 * N, 1.0/3.0);
}

double fermi_temperature_harmonic(double N, double omega_bar) {
    return fermi_energy_harmonic(N, omega_bar) / CA_KB;
}

double dos_fermi_surface(double E_F, double omega_bar) {
    double hbar_omega = CA_HBAR * omega_bar;
    return E_F * E_F / (2.0 * hbar_omega * hbar_omega * hbar_omega);
}

/* ================================================================
 * L8: BEC-BCS Crossover
 * ================================================================ */

void crossover_regime(BECBCSCrossover *cs) {
    double x = cs->one_over_kFa;
    if (x > 1.0) {
        cs->regime = 'B';  /* BEC */
    } else if (x < -1.0) {
        cs->regime = 'S';  /* BCS */
    } else {
        cs->regime = 'U';  /* Unitary */
    }
}

double crossover_critical_temperature(double kF, double a_scat) {
    /* Simple interpolation formula (approximate):
     * T_c/T_F ≈ 0.218 for unitary (1/kF a = 0)
     * T_c/T_F → 0.518 / (k_F a)² for BEC side
     * T_c/T_F → 0.277 for BCS side (weak coupling) */
    double x = 1.0 / (kF * a_scat);
    if (fabs(x) < 0.1) {
        return 0.218;  /* unitary */
    } else if (x > 0) {
        /* BEC side: T_c/T_F = 0.518 / (k_F a)² */
        double kFa = kF * a_scat;
        return 0.518 / (kFa * kFa);
    } else {
        /* BCS side: exponentially small in weak coupling */
        double kFa = kF * fabs(a_scat);
        if (kFa < 0.01) return 0.277;
        return 0.277 * exp(-CA_PI / (2.0 * kFa));
    }
}

/* ================================================================
 * L2: Binary BEC Miscibility
 * ================================================================ */

int bose_bose_miscibility(const BECState *bec1, const BECState *bec2,
                          double a_12) {
    double g12 = 2.0 * CA_PI * CA_HBAR * CA_HBAR * a_12
               * (1.0/bec1->M + 1.0/bec2->M) * (bec1->N_total + bec2->N_total);
    /* Simpler: g12 = 2πℏ² a_12 / μ_reduced */
    double mu_red = bec1->M * bec2->M / (bec1->M + bec2->M);
    g12 = 2.0 * CA_PI * CA_HBAR * CA_HBAR * a_12 / mu_red;

    double Delta = bec1->g * bec2->g - g12 * g12;
    return (Delta > 0) ? 1 : 0;
}

double bose_bose_interface_tension(const BECState *bec1,
                                   const BECState *bec2, double a_12) {
    double mu_red = bec1->M * bec2->M / (bec1->M + bec2->M);
    double g12 = 2.0 * CA_PI * CA_HBAR * CA_HBAR * a_12 / mu_red;
    double Delta = bec1->g * bec2->g - g12 * g12;
    if (Delta >= 0) return 0.0;  /* miscible → no interface */

    /* Approximate tension (Timmermans, PRL 81, 5718, 1998) */
    double n_avg = 0.5 * (bec1->n_peak + bec2->n_peak);
    double xi = CA_HBAR / sqrt(2.0 * mu_red * fabs(Delta) * n_avg);
    return 2.0 * CA_HBAR * CA_HBAR * pow(n_avg, 1.5) / (mu_red * xi);
}

/* ================================================================
 * L7: Atom Interferometry
 * ================================================================ */

double ramsey_borde_phase(double k_eff, double a, double T) {
    return k_eff * a * T * T;
}

double sagnac_phase(double m, double A, double Omega) {
    return (4.0 * CA_PI * m * A / (2.0 * CA_PI * CA_HBAR)) * Omega;
}

double interferometer_acceleration_sensitivity(double k_eff, double T,
                                                double N_atoms,
                                                double T_cycle) {
    /* Shot-noise limit: δa = 1 / (k_eff T² √(N/cycle_rate)) */
    double rate = 1.0 / T_cycle;  /* measurement rate */
    return 1.0 / (k_eff * T * T * sqrt(N_atoms * rate));
}

/* ================================================================
 * L8: Spinor BEC
 * ================================================================ */

void spinor_normalize(SpinorZeta *zeta) {
    double norm_sq = creal(zeta->zeta_p * conj(zeta->zeta_p))
                   + creal(zeta->zeta_0 * conj(zeta->zeta_0))
                   + creal(zeta->zeta_m * conj(zeta->zeta_m));
    double inv_norm = 1.0 / sqrt(norm_sq);
    zeta->zeta_p *= inv_norm;
    zeta->zeta_0 *= inv_norm;
    zeta->zeta_m *= inv_norm;
}

void spinor_magnetization(const SpinorZeta *zeta,
                          double *Fx, double *Fy, double *Fz) {
    double zp = zeta->zeta_p;
    double z0 = zeta->zeta_0;
    double zm = zeta->zeta_m;

    *Fx = sqrt(2.0) * (creal(zp) * creal(z0) + cimag(zp) * cimag(z0)
                     + creal(z0) * creal(zm) + cimag(z0) * cimag(zm));
    *Fy = sqrt(2.0) * (creal(zp) * cimag(z0) - cimag(zp) * creal(z0)
                     + creal(z0) * cimag(zm) - cimag(z0) * creal(zm));
    *Fz = creal(zp * conj(zp)) - creal(zm * conj(zm));
}

void spinor_ferromagnetic_state(SpinorZeta *zeta, double theta, double phi) {
    /* Rotated FM state: ζ = (e^{-iφ} cos²(θ/2), sin(θ)/√2, e^{iφ} sin²(θ/2))^T */
    /* Simplified: maximum spin projection along direction (θ,φ) */
    zeta->zeta_p = cos(theta/2.0) * cos(theta/2.0) * cexp(-I * phi);
    zeta->zeta_0 = sin(theta) / sqrt(2.0);
    zeta->zeta_m = sin(theta/2.0) * sin(theta/2.0) * cexp(I * phi);
}

void spinor_polar_state(SpinorZeta *zeta) {
    /* Polar state: all atoms in m_F = 0 */
    zeta->zeta_p = 0.0;
    zeta->zeta_0 = 1.0;
    zeta->zeta_m = 0.0;
}
