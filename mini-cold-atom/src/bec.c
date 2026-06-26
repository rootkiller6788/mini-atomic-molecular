/**
 * bec.c — Bose-Einstein Condensation Theory
 *
 * Implements: Critical temperature, condensate fraction,
 * Thomas-Fermi approximation, hydrodynamic equations,
 * Bogoliubov excitations, and Lee-Huang-Yang corrections.
 *
 * Course Mapping:
 *   MIT 8.422 — Atomic and Optical Physics II, Ch. 4-6
 *   Cambridge Part III — Quantum Gases
 *   ETH 402-0841 — Quantum Mechanics II, Ultracold Atoms
 *
 * L1: BEC order parameter, condensate wavefunction
 * L2: Spontaneous symmetry breaking, off-diagonal long-range order
 * L4: Gross-Pitaevskii equation, Thomas-Fermi limit
 * L5: Bogoliubov diagonalization
 * L6: Harmonic trap BEC, interference between condensates
 * L7: Time-of-flight expansion, absorption imaging analysis
 * L8: Lee-Huang-Yang corrections, dipolar BEC
 */

#include "cold_atom.h"
#include <stdio.h>

/* ================================================================
 * L4: Ideal Bose Gas — Critical Temperature
 * ================================================================ */

/** Riemann zeta function ζ(3/2) — computed once for efficiency */
static double zeta_3_2(void) {
    /* Using series: ζ(3/2) = Σ 1/n^(3/2) */
    double sum = 0.0;
    for (int n = 1; n <= 100000; n++) {
        sum += 1.0 / pow((double)n, 1.5);
    }
    /* Euler-Maclaurin correction: ∫_{N+1}^∞ x^{-3/2} dx = 2/√(N+1) */
    sum += 2.0 / sqrt(100001.0);
    return sum;  /* ≈ 2.61238 */
}

/** BEC critical temperature for a uniform ideal Bose gas:
 *
 *  k_B T_c = (2πℏ²/m) · (n/ζ(3/2))^(2/3)
 *
 *  This is the temperature below which the ground state
 *  becomes macroscopically occupied. Derived from the
 *  condition that the total number of thermal atoms
 *  equals the total atom number.
 *
 *  Reference: Bose (1924), Einstein (1925),
 *            Pethick & Smith (2008), Eq. 2.20
 */
double bec_critical_temperature_uniform(double n, double m) {
    double lambda = 2.0 * CA_PI * CA_HBAR * CA_HBAR / m;
    double z32 = zeta_3_2();
    return lambda * pow(n / z32, 2.0/3.0) / CA_KB;
}

/** BEC critical temperature in a 3D harmonic trap:
 *
 *  k_B T_c ≈ ℏ ω̄ (N / ζ(3))^(1/3)   (large N limit)
 *
 *  More precisely (including finite-N shift):
 *  k_B T_c = ℏ ω̄ N^(1/3) / ζ(3)^(1/3) [1 - ζ(2)/(2ζ(3)^(2/3)) N^(-1/3)]
 *
 *  where ω̄ = (ω_x ω_y ω_z)^(1/3) is the geometric mean trap frequency.
 *
 *  For practical use, the Thomas-Fermi approximation gives:
 *    T_c ≈ 0.94 ℏ ω̄ N^(1/3) / k_B
 *
 *  Reference: Giorgini, Pitaevskii, Stringari, RMP 80, 1215 (2008)
 */
double bec_critical_temperature_harmonic(double omega_bar, double N) {
    /* ζ(3) ≈ 1.2020569 */
    double zeta3 = 1.2020569;
    double T_c_bulk = CA_HBAR * omega_bar
                      * pow(N / zeta3, 1.0/3.0) / CA_KB;
    return 0.94 * T_c_bulk;  /* finite-N correction */
}

/** Condensate fraction for an ideal Bose gas in a harmonic trap:
 *
 *  N₀/N = max(0, 1 - (T/T_c)³)
 *
 *  This is exact for an ideal Bose gas in a 3D harmonic trap.
 *  For a uniform gas, the exponent is 3/2 instead of 3.
 *
 *  Reference: Dalfovo et al., RMP 71, 463 (1999), Eq. 1
 */
double bec_condensate_fraction(double T, double Tc) {
    if (T >= Tc) return 0.0;
    double ratio = T / Tc;
    double N0_N = 1.0 - ratio * ratio * ratio;
    return (N0_N > 0.0) ? N0_N : 0.0;
}

/** Total atom number in thermal cloud at temperature T:
 *
 *  N_th(T) = N (T/T_c)³  for harmonic trap, T < T_c
 */
double thermal_atom_number(double N_total, double T, double Tc) {
    if (T >= Tc) return N_total;
    double ratio = T / Tc;
    return N_total * ratio * ratio * ratio;
}

/* ================================================================
 * L4: Thomas-Fermi Approximation
 * ================================================================ */

/** Harmonic oscillator length:
 *
 *  a_ho = √(ℏ/(m ω))
 *
 *  Natural length scale for a harmonically trapped BEC.
 *  For Rb-87 at ω = 2π × 100 Hz: a_ho ≈ 1.08 μm
 */
double harmonic_oscillator_length(double m, double omega) {
    return sqrt(CA_HBAR / (m * omega));
}

/** Mean-field interaction parameter:
 *
 *  g = 4πℏ² a / m
 *
 *  where a is the s-wave scattering length.
 *  For Rb-87: a ≈ 100 a₀, g/k_B ≈ 4.67 × 10⁻³⁸ J·m³ → ≈ ℏ × 6.6 × 10⁻¹¹ Hz·cm³
 *
 *  Reference: Dalfovo et al., RMP 71, 463 (1999), §III
 */
double mean_field_interaction(double a_scat, double m) {
    return 4.0 * CA_PI * CA_HBAR * CA_HBAR * a_scat / m;
}

/** Thomas-Fermi chemical potential:
 *
 *  μ = (ℏ ω̄ / 2) (15 N a / a_ho)^(2/5)
 *
 *  Derived from the Thomas-Fermi condition:
 *    μ = g · n(0),  with ∫ n(r) d³r = N
 *
 *  Valid when N a / a_ho ≫ 1 (interaction-dominated regime).
 *
 *  Reference: Baym & Pethick, PRL 76, 6 (1996)
 */
double thomas_fermi_chemical_potential(double omega_bar, double N,
                                       double a_scat, double a_ho) {
    double param = 15.0 * N * a_scat / a_ho;
    return 0.5 * CA_HBAR * omega_bar * pow(param, 0.4);
}

/** Thomas-Fermi radius in direction i:
 *
 *  R_i = a_ho (15 N a / a_ho)^(1/5) · (ω̄ / ω_i)
 *
 *  The condensate shape is an inverted parabola.
 *  For spherical trap (ω_i = ω̄): R = a_ho (15 N a / a_ho)^(1/5)
 *
 *  Typical Rb-87 BEC with N=10⁵, ω=2π×100 Hz: R ≈ 5 μm
 */
double thomas_fermi_radius(double omega_i, double omega_bar, double N,
                           double a_scat, double a_ho) {
    double param = 15.0 * N * a_scat / a_ho;
    return a_ho * pow(param, 0.2) * (omega_bar / omega_i);
}

/** Thomas-Fermi density profile (inverted parabola):
 *
 *  n(r) = max(0, (μ - V(r)) / g)
 *
 *  For harmonic trap V(r) = ½ m Σ ω_i² r_i²:
 *    n(r) = n₀ (1 - Σ (r_i/R_i)²)
 *
 *  where n₀ = μ/g is the peak density.
 */
double thomas_fermi_density(double r, double mu, double g,
                            double m, double omega) {
    double V = 0.5 * m * omega * omega * r * r;
    if (V >= mu) return 0.0;
    return (mu - V) / g;
}

/** Peak density in Thomas-Fermi limit:
 *
 *  n₀ = μ / g
 *
 *  For Rb-87 BEC typical: n₀ ~ 10¹⁴ - 10¹⁵ cm⁻³
 */
double thomas_fermi_peak_density(double mu, double g) {
    return mu / g;
}

/** Thomas-Fermi density profile in anisotropic harmonic trap:
 *
 *  n(x, y, z) = n₀ (1 - (x/R_x)² - (y/R_y)² - (z/R_z)²)
 *              for regions where the expression is positive
 */
double thomas_fermi_density_3d(double x, double y, double z,
                               double n0, double Rx, double Ry, double Rz) {
    double rho = (x/Rx)*(x/Rx) + (y/Ry)*(y/Ry) + (z/Rz)*(z/Rz);
    if (rho >= 1.0) return 0.0;
    return n0 * (1.0 - rho);
}

/* ================================================================
 * L5: Bogoliubov Excitation Spectrum
 * ================================================================ */

/** Bogoliubov excitation spectrum for a uniform BEC:
 *
 *  E(k) = √[ (ℏ²k²/2m) (ℏ²k²/2m + 2gn) ]
 *
 *  Two regimes:
 *  - Phonon:   kξ ≪ 1 → E(k) ≈ ℏ c k,   c = √(gn/m)
 *  - Particle: kξ ≫ 1 → E(k) ≈ ℏ²k²/2m + gn
 *
 *  ξ = ℏ/√(2mgn) is the healing length.
 *
 *  Reference: Bogoliubov, J. Phys. (USSR) 11, 23 (1947)
 *            Pitaevskii & Stringari, "BEC" (2003), Ch. 4
 */
double bogoliubov_spectrum(double k, double n, double g, double m) {
    double e_kin = CA_HBAR * CA_HBAR * k * k / (2.0 * m);
    double e_int = 2.0 * g * n;
    return sqrt(e_kin * (e_kin + e_int));
}

/** Speed of sound in a BEC (Bogoliubov phonon velocity):
 *
 *  c = √(gn/m)
 *
 *  For Rb-87 BEC with n = 10¹⁴ cm⁻³: c ≈ 5 mm/s
 *  Measured via density perturbation propagation.
 *
 *  Reference: Andrews et al., PRL 79, 553 (1997)
 */
double bec_speed_of_sound(double n, double g, double m) {
    return sqrt(g * n / m);
}

/** Healing length:
 *
 *  ξ = ℏ / √(2mgn)
 *
 *  Characteristic length scale over which the condensate
 *  wavefunction "heals" back to its bulk value near a
 *  perturbation (e.g., a vortex core or wall).
 *
 *  Alternative form: ξ = 1/√(8π n a)
 */
double healing_length(double n, double g, double m) {
    return CA_HBAR / sqrt(2.0 * m * g * n);
}

/** Bogoliubov u_k and v_k amplitudes for mode k:
 *
 *  |u_k|² = (ℏ²k²/2m + gn) / (2E_k) + 1/2
 *  |v_k|² = (ℏ²k²/2m + gn) / (2E_k) - 1/2
 *
 *  Normalization: |u_k|² - |v_k|² = 1
 */
void bogoliubov_amplitudes(double k, double n, double g, double m,
                           double *u_sq, double *v_sq) {
    double e_kin = CA_HBAR * CA_HBAR * k * k / (2.0 * m);
    double Ek = bogoliubov_spectrum(k, n, g, m);
    double term = (e_kin + g * n) / (2.0 * Ek);
    *u_sq = term + 0.5;
    *v_sq = term - 0.5;
}

/** Quantum depletion of the condensate:
 *
 *  n_ex/n = (8/3√π) √(n a³)
 *
 *  This is the fraction of atoms not in the condensate
 *  due to quantum fluctuations (zero-temperature depletion).
 *  For Rb-87: n_ex/n ~ 0.01 (1% depletion).
 *
 *  Reference: Pitaevskii & Stringari (2003), Eq. 4.46
 */
double quantum_depletion(double n, double a_scat) {
    return (8.0 / (3.0 * sqrt(CA_PI))) * sqrt(n * a_scat * a_scat * a_scat);
}

/* ================================================================
 * L4: Time-of-Flight Expansion (TOF)
 * ================================================================ */

/** Free expansion of a BEC released from a harmonic trap:
 *
 *  The condensate expands due to mean-field repulsion.
 *
 *  Thomas-Fermi radii after time t:
 *    R_i(t) = R_i(0) b_i(t)
 *    b̈_i = ω_i²(0) / (b_i b_x b_y b_z)
 *
 *  For anisotropic traps, the expansion is fastest in the
 *  most tightly confined direction.
 *
 *  Reference: Castin & Dum, PRL 77, 5315 (1996)
 */
void tof_thomas_fermi_radii(double t, double omega_x, double omega_y,
                            double omega_z, double Rx0, double Ry0,
                            double Rz0, double *Rxt, double *Ryt,
                            double *Rzt) {
    /* For large t (t ≫ 1/ω_i): b_i(t) ≈ ω_i t / √2 */
    double bx = sqrt(1.0 + omega_x * omega_x * t * t);
    double by = sqrt(1.0 + omega_y * omega_y * t * t);
    double bz = sqrt(1.0 + omega_z * omega_z * t * t);
    *Rxt = Rx0 * bx;
    *Ryt = Ry0 * by;
    *Rzt = Rz0 * bz;
}

/** Aspect ratio inversion during TOF:
 *
 *  For a cigar-shaped trap (ω_x = ω_y ≫ ω_z):
 *    R_x(0)/R_z(0) = ω_z/ω_x ≪ 1  →  R_x(t)/R_z(t) → ω_x/ω_z ≫ 1
 *
 *  The aspect ratio inverts! This is a hallmark of BEC
 *  and hydrodynamic expansion.
 */
double tof_aspect_ratio(double Rx_t, double Rz_t) {
    return Rx_t / Rz_t;
}

/** Thermal cloud TOF expansion (ballistic, Gaussian):
 *
 *  σ_i(t) = √(σ_i(0)² + (k_B T/m) t²)
 *
 *  Unlike BEC, thermal cloud expands isotropically after
 *  long expansion time.
 */
double tof_thermal_size(double sigma0, double T, double m, double t) {
    return sqrt(sigma0 * sigma0 + CA_KB * T * t * t / m);
}

/* ================================================================
 * L8: Lee-Huang-Yang (LHY) Correction
 * ================================================================ */

/** Lee-Huang-Yang correction to the chemical potential:
 *
 *  μ = g n [1 + (32/3√π) √(n a³)]
 *
 *  This is the first-order beyond-mean-field correction arising
 *  from quantum fluctuations. Important for:
 *  - Dipolar BECs near instability
 *  - Quantum droplets (Petrov, PRL 115, 155302, 2015)
 *
 *  Reference: Lee, Huang, Yang, Phys. Rev. 106, 1135 (1957)
 */
double lee_huang_yang_correction(double n, double g, double a_scat) {
    double mf = g * n;
    double correction = (32.0 / (3.0 * sqrt(CA_PI)))
                       * sqrt(n * a_scat * a_scat * a_scat);
    return mf * (1.0 + correction);
}

/** LHY energy density:
 *
 *  E_LHY/V = (2πℏ² a n² / m) [1 + (128/15√π) √(n a³)]
 */
double lhy_energy_density(double n, double a_scat, double m) {
    double mf = 2.0 * CA_PI * CA_HBAR * CA_HBAR * a_scat * n * n / m;
    double correction = (128.0 / (15.0 * sqrt(CA_PI)))
                       * sqrt(n * a_scat * a_scat * a_scat);
    return mf * (1.0 + correction);
}

/* ================================================================
 * L7: Absorption Imaging Analysis
 * ================================================================ */

/** Atom number from absorption imaging (Beer-Lambert law):
 *
 *  N_atoms = (A_pixel / σ₀) Σ_{ij} ln(I₀_ij / I₁_ij)
 *
 *  where σ₀ = 3λ²/2π is the resonant scattering cross section
 *  for the imaging transition.
 *
 *  Reference: Ketterle et al., "Making, probing and understanding
 *            Bose-Einstein condensates" (1999), §III.A
 */
double atom_number_from_absorption(double A_pixel, double sigma0,
                                   const double *i0,
                                   const double *i1,
                                   int nx, int ny) {
    double optical_density_sum = 0.0;
    for (int i = 0; i < nx * ny; i++) {
        if (i1[i] > 0 && i0[i] > i1[i]) {
            optical_density_sum += log(i0[i] / i1[i]);
        }
    }
    return (A_pixel / sigma0) * optical_density_sum;
}

/** Resonant optical cross section:
 *
 *  σ₀ = 3λ² / (2π)  (for σ⁺/σ⁻ cycling transition)
 */
double resonant_cross_section(double wavelength) {
    return 3.0 * wavelength * wavelength / (2.0 * CA_PI);
}

/** Column density from absorption image:
 *
 *  n_col(x,y) = (1/σ₀) ln(I₀(x,y) / I₁(x,y))
 */
double column_density_from_od(double od, double sigma0) {
    return od / sigma0;
}

/** Temperature from time-of-flight expansion:
 *
 *  σ²(t) = σ₀² + (k_B T / m) t²
 *
 *  Mean square width of thermal cloud vs expansion time.
 *  Fit to determine temperature.
 */
double temperature_from_tof(double sigma_tof, double sigma0,
                            double t_tof, double m) {
    double sigma_sq_diff = sigma_tof * sigma_tof - sigma0 * sigma0;
    if (sigma_sq_diff <= 0 || t_tof <= 0) return 0.0;
    return m * sigma_sq_diff / (CA_KB * t_tof * t_tof);
}

/* ================================================================
 * L2: Phase-Space Density and BEC Criterion
 * ================================================================ */

/** Thermal de Broglie wavelength:
 *
 *  λ_dB = √(2π ℏ² / (m k_B T))
 *
 *  BEC occurs when λ_dB ~ n^(-1/3), i.e., when the de Broglie
 *  wavelength becomes comparable to the inter-particle spacing.
 */
double thermal_de_broglie_wavelength(double T, double m) {
    if (T <= 0) return 1e100;
    return sqrt(2.0 * CA_PI * CA_HBAR * CA_HBAR / (m * CA_KB * T));
}

/** Phase-space density (PSD):
 *
 *  PSD = n λ_dB³
 *
 *  BEC transition occurs at PSD ≈ 2.612 (uniform gas)
 *  or PSD ≈ 1.202 (harmonic trap).
 */
double phase_space_density(double n, double T, double m) {
    double lambda = thermal_de_broglie_wavelength(T, m);
    return n * lambda * lambda * lambda;
}

/** Degeneracy parameter: N₀/N = f(PSD/PSD_c) */
double degeneracy_parameter(double PSD, double PSD_c) {
    return PSD / PSD_c;
}

/* ================================================================
 * L8: Dipolar BEC
 * ================================================================ */

/** Dipolar interaction parameter:
 *
 *  ε_dd = μ₀ μ² m / (12π ℏ² a)
 *
 *  where μ is the magnetic dipole moment.
 *  ε_dd < 1: contact interaction dominates (stable)
 *  ε_dd > 1: dipolar interaction dominates (can be unstable)
 *  ε_dd ≈ 1: roton minimum appears in excitation spectrum
 *
 *  Reference: Lahaye et al., RPP 72, 126401 (2009)
 */
double dipolar_interaction_parameter(double mu_magnetic, double m,
                                     double a_scat) {
    double C_dd = CA_MU0 * mu_magnetic * mu_magnetic / (3.0 * CA_PI);
    double C_c  = 4.0 * CA_PI * CA_HBAR * CA_HBAR * a_scat / m;
    return C_dd / C_c;
}

/** Dipolar mean-field potential (for polarized dipoles along z):
 *
 *  U_dd(r) = (μ₀ μ² / (4π)) (1 - 3cos²θ) / r³
 *
 *  where θ is the angle between r and the dipole axis.
 */
double dipolar_potential(double r, double cos_theta,
                         double mu_magnetic) {
    double prefactor = CA_MU0 * mu_magnetic * mu_magnetic
                      / (4.0 * CA_PI);
    return prefactor * (1.0 - 3.0 * cos_theta * cos_theta)
           / (r * r * r);
}

/* ================================================================
 * L8: Efimov Physics — Three-Body Universality
 * ================================================================ */

/** Efimov spectrum: infinite series of three-body bound states
 *  with geometric scaling near a Feshbach resonance.
 *
 *  E_n = E₀ exp(-2π n / s₀)  with s₀ ≈ 1.00624 for identical bosons
 *
 *  Reference: Efimov, Phys. Lett. B 33, 563 (1970)
 *            Kraemer et al., Nature 440, 315 (2006)
 */
double efimov_spectrum(int n, double E0) {
    const double s0 = 1.00624;  /* universal scaling factor for identical bosons */
    return E0 * exp(-2.0 * CA_PI * n / s0);
}

/** Efimov scaling ratio:
 *
 *  a_n^(-) / a_{n+1}^(-) = exp(π/s₀) ≈ 22.7
 *
 *  where a_n^(-) are the scattering lengths at which Efimov
 *  states merge with the continuum.
 */
double efimov_scaling_ratio(void) {
    return exp(CA_PI / 1.00624);
}

/* ================================================================
 * L7: Superfluid Hydrodynamics
 * ================================================================ */

/** Superfluid velocity from condensate phase:
 *
 *  v_s = (ℏ/m) ∇φ  where ψ = √n e^{iφ}
 *
 *  Superfluid flow is irrotational: ∇ × v_s = 0
 */
void superfluid_velocity_from_phase(double hbar_over_m,
                                    const double *phase,
                                    double dx, int N,
                                    double *velocity) {
    for (int i = 1; i < N - 1; i++) {
        velocity[i] = hbar_over_m
                     * (phase[i+1] - phase[i-1]) / (2.0 * dx);
    }
    velocity[0]   = 0.0;
    velocity[N-1] = 0.0;
}

/** Quantized circulation:
 *
 *  ∮ v_s · dl = n · h/m  (n ∈ ℤ)
 *
 *  Each vortex carries one quantum of circulation h/m.
 */
double vortex_circulation_quantum(double m) {
    return 2.0 * CA_PI * CA_HBAR / m;  /* = h/m */
}

/** Vortex core size (healing length scale):
 *
 *  r_core ≈ ξ = ℏ/√(2mgn)
 */
double vortex_core_size(double n, double g, double m) {
    return healing_length(n, g, m);
}

/** Vortex energy per unit length (for a single straight vortex):
 *
 *  E_v/L = (πℏ² n / m) ln(R/ξ)
 *
 *  where R is the system size and ξ is the core size.
 */
double vortex_energy_per_length(double n, double m, double R, double xi) {
    return CA_PI * CA_HBAR * CA_HBAR * n * log(R / xi) / m;
}
