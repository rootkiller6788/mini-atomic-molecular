/**
 * trapping.c — Atom Trapping: Magnetic, Optical Dipole, and Hybrid Traps
 *
 * Implements: Quadrupole trap, Ioffe-Pritchard trap, TOP trap,
 * optical dipole trap (ODT), hybrid traps, and trap loss mechanisms.
 *
 * Course Mapping:
 *   MIT 8.421 — Ch. 9: Magnetic Trapping, Ch. 10: Optical Trapping
 *   Oxford CMT — Magnetic and Optical Traps
 *   Berkeley PHYS 221 — Ultracold Atoms in Traps
 *
 * L1: Trap depth, trap frequencies, aspect ratio
 * L2: Majorana losses, evaporative cooling geometry
 * L4: Maxwell's equations → magnetic multipole expansion
 * L5: Numerical trap field computation
 * L6: Ioffe-Pritchard minimum, TOP time-averaging
 */

#include "cold_atom.h"
#include <stdio.h>

/* ================================================================
 * L6: Magnetic Quadrupole Trap
 * ================================================================ */

/** Quadrupole trap field vector at position (x, y, z):
 *
 *  B(r) = B' (x, y, -2z)
 *
 *  This field satisfies ∇·B = 0 and ∇×B = 0 (in current-free
 *  region). The gradient B' is set by the anti-Helmholtz coil
 *  current.
 *
 *  Reference: Migdall et al., Phys. Rev. Lett. 54, 2596 (1985)
 */
void quadrupole_field_vector(double grad_B, double x, double y, double z,
                             double *Bx, double *By, double *Bz) {
    *Bx =  grad_B * x;
    *By =  grad_B * y;
    *Bz = -2.0 * grad_B * z;
}

/** Quadrupole trap depth (for low-field seeking states):
 *
 *  U_trap = μ_B g_F m_F |B_max - B_min|
 *
 *  Since |B| = 0 at center for pure quadrupole, trap depth
 *  is limited by the field at the coil position.
 *  For practical traps: U_trap/k_B ~ 1-100 mK
 */
double quadrupole_trap_depth(double grad_B, double r_coil,
                             double gF, double mF) {
    double B_at_coil = grad_B * r_coil;
    return CA_MU_B * gF * mF * B_at_coil;
}

/** Quadrupole trap frequencies at trap center (harmonic approximation):
 *
 *  For |m_F g_F| = 1 atoms in low-field seeking state:
 *    ω_x = ω_y = √(μ_B g_F m_F B' / (m r₀))
 *
 *  However, the quadrupole potential is linear near center:
 *    U(r) ≈ μ B' r  (not harmonic!)
 *
 *  Harmonic approximation is valid only for large clouds.
 */
void quadrupole_trap_frequencies(double grad_B, double m, double gF,
                                 double mF, double *omega_x,
                                 double *omega_y, double *omega_z) {
    /* For a cloud of size σ, effective frequency = √(μ B' / (m σ)) */
    double mu = CA_MU_B * gF * mF;  /* absolute value */
    if (mu < 0) mu = -mu;
    /* The quadrupole is NOT harmonic — these are only rough estimates
     * for cloud of size 100 μm */
    double sigma = 100e-6;
    double omega_eff = sqrt(mu * grad_B / (m * sigma));
    *omega_x = omega_eff;
    *omega_y = omega_eff;
    *omega_z = 2.0 * omega_eff;  /* gradient is 2× steeper in z */
}

/* ================================================================
 * L6: Ioffe-Pritchard (IP) Magnetic Trap
 * ================================================================ */

/** Ioffe-Pritchard trap field:
 *
 *  B(r) = B₀ ẑ + B' (x ẑ - y ŷ) + (B''/2)(x² ẑ + y² ŷ - 4z² ẑ)
 *
 *  Expanding near origin: |B(r)| ≈ B₀ + (B'²/(2B₀) - B''/4)(x²+y²) + (B''/2)z²
 *
 *  Harmonic for small displacements. B₀ ≠ 0 eliminates Majorana hole.
 *
 *  Reference: Pritchard, Phys. Rev. Lett. 51, 1336 (1983)
 */
void ioffe_pritchard_field(double B0, double Bprime, double Bpp,
                           double x, double y, double z,
                           double *Bx, double *By, double *Bz) {
    *Bx = Bprime * x;
    *By = -Bprime * y;
    *Bz = B0 + 0.5 * Bpp * (z*z - 0.5*(x*x + y*y));
}

/** IP trap harmonic frequencies:
 *
 *  ω_rad = √(μ/m · (B'²/B₀ - B''/2))
 *  ω_ax  = √(μ B''/m)
 *
 *  where μ = μ_B g_F m_F is the effective magnetic moment.
 */
void ioffe_pritchard_frequencies(double B0, double Bprime, double Bpp,
                                 double m, double gF, double mF,
                                 double *omega_radial, double *omega_axial) {
    double mu = CA_MU_B * gF * mF;
    *omega_radial = sqrt(mu * (Bprime*Bprime/B0 - 0.5*Bpp) / m);
    *omega_axial  = sqrt(mu * Bpp / m);
}

/** IP trap depth:
 *
 *  U_depth = μ (B_wall - B₀)
 *
 *  where B_wall is the field at the trap edge (determined by
 *  the bias coils).
 */
double ioffe_pritchard_trap_depth(double B0, double B_wall,
                                  double gF, double mF) {
    return CA_MU_B * gF * mF * (B_wall - B0);
}

/** Majorana loss rate estimate for quadrupole trap:
 *
 *  Γ_Majorana ≈ (ℏ/m)(1/λ_dB²) exp(-2ζ/λ_dB)
 *
 *  where ζ is the distance from the zero-field point.
 *  This exponential loss limits quadrupole trap lifetime
 *  at low temperature — motivates IP (B₀ > 0) traps.
 *
 *  Reference: Petrich et al., Phys. Rev. Lett. 74, 3352 (1995)
 */
double majorana_loss_rate(double m, double T, double B0, double grad_B) {
    /* If B₀ > 0 (IP trap), Majorana losses are suppressed */
    if (B0 > 1e-10) return 0.0;
    /* For quadrupole, estimate using thermal cloud size */
    double lambda_dB = thermal_de_broglie_wavelength(T, m);
    double zeta = sqrt(CA_KB * T / (CA_MU_B * grad_B)); /* characteristic distance */
    double rate = (CA_HBAR / (m * lambda_dB * lambda_dB))
                 * exp(-2.0 * zeta / lambda_dB);
    return rate;
}

/* ================================================================
 * L6: TOP Trap (Time-Orbiting Potential)
 * ================================================================ */

/** TOP trap: A rotating bias field added to a quadrupole trap
 *  creates a time-averaged harmonic potential.
 *
 *  B_TOP(r,t) = B' (x, y, -2z) + B_bias (cos ωt, sin ωt, 0)
 *
 *  Time-averaged potential: ⟨|B|⟩_t ≈ B_bias + (B'²/(4B_bias))(x²+y²+8z²)
 *
 *  This eliminates the zero-field Majorana hole.
 *
 *  Reference: Petrich et al., Phys. Rev. Lett. 74, 3352 (1995)
 */
void top_trap_potential(double grad_B, double B_bias, double x, double y,
                        double z, double *U, double *omega_x,
                        double *omega_y, double *omega_z, double m,
                        double gF, double mF) {
    double mu = CA_MU_B * gF * mF;
    /* Time-averaged |B| */
    double B_avg = B_bias
        + (grad_B*grad_B/(4.0*B_bias)) * (x*x + y*y + 8.0*z*z);
    *U = mu * B_avg;

    /* Effective frequencies */
    *omega_x = sqrt(mu * grad_B * grad_B / (2.0 * m * B_bias));
    *omega_y = *omega_x;
    *omega_z = sqrt(mu * 4.0 * grad_B * grad_B / (2.0 * m * B_bias));
}

/* ================================================================
 * L2: Optical Dipole Trap (ODT) — AC Stark Shift
 * ================================================================ */

/** Optical dipole potential (AC Stark shift) for a two-level atom:
 *
 *  U_dip(r) = (3πc²/2ω₀³) (Γ/Δ) I(r)
 *
 *  for large detuning |Δ| ≫ Γ, where Δ = ω_L - ω₀.
 *
 *  Red-detuned (Δ < 0):  Γ/Δ < 0 → U_dip < 0 → atoms attracted to intensity max
 *  Blue-detuned (Δ > 0): Γ/Δ > 0 → U_dip > 0 → atoms repelled from intensity max
 *
 *  Reference: Grimm et al., Adv. At. Mol. Opt. Phys. 42, 95 (2000), Eq. 10
 */
double optical_dipole_potential(double Gamma, double omega0,
                                double Delta, double intensity) {
    double prefactor = 3.0 * CA_PI * CA_C * CA_C
                      / (2.0 * omega0 * omega0 * omega0);
    return prefactor * (Gamma / Delta) * intensity;
}

/** Photon scattering rate in ODT:
 *
 *  R_sc(r) = (3πc²/2ℏω₀³) (Γ/Δ)² I(r)
 *
 *  Scattering leads to heating; for ODT a large detuning
 *  is used so U_dip ∝ 1/Δ dominates over R_sc ∝ 1/Δ².
 */
double optical_dipole_scattering_rate(double Gamma, double omega0,
                                      double Delta, double intensity) {
    double prefactor = 3.0 * CA_PI * CA_C * CA_C
                      / (2.0 * CA_HBAR * omega0 * omega0 * omega0);
    double ratio = Gamma / Delta;
    return prefactor * ratio * ratio * intensity;
}

/** Optical dipole trap depth:
 *
 *  U₀ = |U_dip| at the focus (r = 0) where I = I_peak
 */
double optical_dipole_trap_depth(double Gamma, double omega0,
                                 double Delta, double I_peak) {
    return fabs(optical_dipole_potential(Gamma, omega0, Delta, I_peak));
}

/** Trap frequencies in a single-beam Gaussian ODT:
 *
 *  ω_r = √(4|U₀| / (m w₀²))  — radial frequency
 *  ω_z = √(2|U₀| / (m z_R²))  — axial frequency
 *
 *  where z_R = π w₀² / λ is the Rayleigh range.
 *
 *  Reference: Kuga et al., Phys. Rev. Lett. 78, 4713 (1997)
 */
void optical_dipole_trap_frequencies(double U0, double m, double w0,
                                     double lambda, double *omega_r,
                                     double *omega_z) {
    double z_R = CA_PI * w0 * w0 / lambda;
    *omega_r = sqrt(4.0 * fabs(U0) / (m * w0 * w0));
    *omega_z = sqrt(2.0 * fabs(U0) / (m * z_R * z_R));
}

/** Gaussian beam intensity profile:
 *
 *  I(r,z) = I₀ (w₀/w(z))² exp(-2r²/w(z)²)
 *  w(z) = w₀ √(1 + (z/z_R)²)
 */
double gaussian_beam_intensity(double I0, double r, double z,
                               double w0, double wavelength) {
    double z_R = CA_PI * w0 * w0 / wavelength;
    double wz = w0 * sqrt(1.0 + (z/z_R)*(z/z_R));
    return I0 * (w0/wz)*(w0/wz) * exp(-2.0*r*r/(wz*wz));
}

/** Optical dipole potential in a focused Gaussian beam */
double optical_dipole_potential_gaussian(double r, double z,
                                         double P, double w0,
                                         double wavelength,
                                         double Gamma, double omega0,
                                         double Delta) {
    double I_peak = 2.0 * P / (CA_PI * w0 * w0);
    double I_rz = gaussian_beam_intensity(I_peak, r, z, w0, wavelength);
    return optical_dipole_potential(Gamma, omega0, Delta, I_rz);
}

/* ================================================================
 * L2: Crossed-Beam ODT
 * ================================================================ */

/** Crossed-beam optical dipole trap:
 *
 *  Two beams intersect at angle θ, creating a localized trap.
 *
 *  U(r) = U₁(r) + U₂(r)
 *
 *  where U₁ and U₂ are single-beam dipole potentials with
 *  different propagation axes.
 *
 *  For orthogonal beams (θ = 90°):
 *    ω_x = √(ω₁ᵧ² + ω₂ₓ²)  etc.
 */
void crossed_beam_trap_frequencies(double omega1_x, double omega1_y,
                                   double omega1_z, double omega2_x,
                                   double omega2_y, double omega2_z,
                                   double *omega_x, double *omega_y,
                                   double *omega_z) {
    *omega_x = sqrt(omega1_x*omega1_x + omega2_x*omega2_x);
    *omega_y = sqrt(omega1_y*omega1_y + omega2_y*omega2_y);
    *omega_z = sqrt(omega1_z*omega1_z + omega2_z*omega2_z);
}

/** Crossed-beam trap depth: U_total = |U₁| + |U₂| */
double crossed_beam_trap_depth(double U1, double U2) {
    return fabs(U1) + fabs(U2);
}

/* ================================================================
 * L5: Evaporative Cooling Analysis
 * ================================================================ */

/** Evaporative cooling: truncation parameter
 *
 *  η = U_trap / (k_B T)
 *
 *  This dimensionless parameter determines the evaporation rate.
 *  η ~ 10 is typical for efficient evaporation.
 *
 *  Reference: Ketterle & van Druten, Adv. At. Mol. Opt. Phys. 37, 181 (1996)
 */
double truncation_parameter(double U_trap, double T) {
    return U_trap / (CA_KB * T);
}

/** Evaporation rate per atom for a truncated Boltzmann distribution:
 *
 *  Γ_ev = n₀ σ v̄ η exp(-η)
 *
 *  where σ = 8πa² is the elastic collision cross section,
 *  v̄ = √(8k_B T / πm) is the mean thermal velocity.
 */
double evaporation_rate(double n0, double a_scat, double T, double m,
                        double eta) {
    double sigma = 8.0 * CA_PI * a_scat * a_scat;
    double v_bar = sqrt(8.0 * CA_KB * T / (CA_PI * m));
    return n0 * sigma * v_bar * eta * exp(-eta);
}

/** Runaway evaporation condition:
 *
 *  α = d(ln τ_el) / d(ln N) > α_crit
 *
 *  where τ_el ∝ 1/(n σ v̄) is the elastic collision time.
 *  For efficient evaporation in a 3D harmonic trap, α_crit ≈ 3.
 *
 *  If α > α_crit (or equivalently γ = -d ln N/d ln T > γ_crit),
 *  the evaporation accelerates as T drops — leading to BEC.
 */
int runaway_evaporation_condition(double alpha, double alpha_crit) {
    return (alpha > alpha_crit) ? 1 : 0;
}

/** Temperature evolution during evaporative cooling:
 *
 *  dT/dt = -(Γ_ev/3)(η + κ - 3) T
 *
 *  where κ ≈ (η - 5)/(η - 4) for a 3D harmonic trap.
 */
double evaporation_cooling_rate(double T, double Gamma_ev,
                                double eta) {
    double kappa = (eta - 5.0) / (eta - 4.0);
    return -(Gamma_ev / 3.0) * (eta + kappa - 3.0) * T;
}

/** Phase-space density evolution in evaporation:
 *
 *  d ln(PSD) / d ln(N) = -γ
 *
 *  γ > 3 needed for efficient evaporation.
 *  For Rb-87 in harmonic trap: γ_typical ~ 3.5-4.0
 */
double evaporation_efficiency_parameter(double d_ln_PSD, double d_ln_N) {
    return -d_ln_PSD / d_ln_N;
}

/* ================================================================
 * L5: Trap Loss Mechanisms
 * ================================================================ */

/** One-body loss (background gas collisions):
 *
 *  dN/dt = -Γ₁ N
 *
 *  Γ₁ ~ p · σ_bg · v̄ / (k_B T_room)
 *  where p is the background pressure.
 */
double one_body_loss_rate(double pressure, double sigma_bg, double T_room) {
    double v_bar = sqrt(8.0 * CA_KB * T_room / (CA_PI * 28.0 * CA_AMU)); /* N₂ mass */
    return pressure * sigma_bg * v_bar / (CA_KB * T_room);
}

/** Two-body loss (cold collisions with exothermic channels):
 *
 *  dN/dt = -β₂ ∫ n²(r) d³r
 *
 *  For a thermal cloud: dN/dt = -β₂ N² / V_eff
 */
double two_body_loss_rate(double beta2, double N, double V_eff) {
    return beta2 * N * N / V_eff;
}

/** Three-body recombination loss:
 *
 *  dN/dt = -L₃ ∫ n³(r) d³r
 *
 *  Dominant loss mechanism for BECs at high density.
 *  L₃ ≈ 10⁻²⁹ — 10⁻²⁷ cm⁶/s for typical alkalis.
 */
double three_body_loss_rate(double L3, double N, double V_eff) {
    return L3 * N * N * N / (V_eff * V_eff);
}

/** Total atom number evolution including all losses */
double total_loss_rate(double Gamma1, double beta2, double L3,
                       double N, double V_eff) {
    double dN_dt = -Gamma1 * N;
    dN_dt -= beta2 * N * N / V_eff;
    dN_dt -= L3 * N * N * N / (V_eff * V_eff);
    return dN_dt;
}

/* ================================================================
 * L2: Hybrid Magnetic-Optical Trap
 * ================================================================ */

/** Hybrid trap potential: magnetic + optical dipole
 *
 *  U_total(r) = U_mag(r) + U_opt(r)
 *
 *  Used for species-specific trapping and for creating
 *  trapping potentials that cannot be achieved with either
 *  alone (e.g., shell traps, ring traps).
 */
double hybrid_trap_potential(double U_mag, double U_opt) {
    return U_mag + U_opt;
}

/** Plugged quadrupole trap: blue-detuned laser beam through the
 *  center of a quadrupole magnetic trap to plug the Majorana hole.
 *
 *  Reference: Davis et al., Phys. Rev. Lett. 75, 3969 (1995)
 */
double plugged_quadrupole_potential(double r, double z, double grad_B,
                                    double gF, double mF, double P_plug,
                                    double w0_plug, double Delta_plug) {
    double mu = CA_MU_B * gF * mF;
    double B_quad = grad_B * sqrt(r*r + 4.0*z*z);
    double U_mag  = mu * B_quad;
    /* Repulsive blue-detuned plug beam */
    double I_plug = 2.0 * P_plug / (CA_PI * w0_plug * w0_plug)
                   * exp(-2.0*r*r/(w0_plug*w0_plug));
    double U_plug = fabs(optical_dipole_potential(
        6.0666e6*2.0*CA_PI, 2.0*CA_PI*CA_C/(780.241e-9),
        Delta_plug, I_plug));
    return U_mag + U_plug;
}
