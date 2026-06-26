/**
 * cooling.c — Laser Cooling of Neutral Atoms
 *
 * Implements: Doppler cooling, sub-Doppler (Sisyphus) cooling,
 * optical molasses, Zeeman slower, and related concepts.
 *
 * Course Mapping:
 *   MIT 8.421 — Atomic and Optical Physics I, Ch. 6-8
 *   Oxford CMT — Laser Cooling, Ch. 4
 *   ENS — Cohen-Tannoudji, "Atom-Photon Interactions" (1992)
 *
 * L1: Doppler limit, recoil temperature, saturation parameter
 * L2: Optical molasses, polarization gradient cooling
 * L4: Photon scattering rate, radiation pressure force
 * L5: Multi-level master equation → 2-level reduction
 * L6: Zeeman slower design, MOT capture
 */

#include "cold_atom.h"
#include <stdio.h>
#include <string.h>

/* ================================================================
 * L1: Atomic Species Initialization
 * ================================================================ */

/** Global atomic species — initialised at program start */
AtomicSpecies g_rb87, g_rb85, g_cs133, g_na23, g_k40, g_k39,
            g_li6, g_li7;

void atomic_species_init(AtomicSpecies *sp, const char *name,
                         double mass_amu, double wavelength_nm,
                         double gamma_MHz) {
    sp->name       = name;
    sp->mass_amu   = mass_amu;
    sp->mass_kg    = mass_amu * CA_AMU;
    sp->wavelength = wavelength_nm * 1e-9;
    sp->gamma      = gamma_MHz * 1e6 * 2.0 * CA_PI;  /* Γ = 2π × Δν */
    sp->i_sat      = (2.0 * CA_PI * CA_PI * CA_HBAR * CA_C * sp->gamma)
                     / (3.0 * sp->wavelength * sp->wavelength * sp->wavelength);
    /* I_sat = π h c Γ / (3λ³) = 2π² ℏ c Γ / (3λ³)  (for D2 line, σ⁺ polarized) */

    double k_val   = 2.0 * CA_PI / sp->wavelength;
    sp->recoil_vel = CA_HBAR * k_val / sp->mass_kg;
    sp->doppler_temp = CA_HBAR * sp->gamma / (2.0 * CA_KB);
    sp->recoil_temp  = CA_HBAR * CA_HBAR * k_val * k_val
                       / (sp->mass_kg * CA_KB);
}

static int species_initialized = 0;

/** Initialise all common alkali species */
void cold_atom_default_species(void) {
    if (species_initialized) return;
    /* D2 line parameters from Steck's Alkali Data (revision 2.3, 2019) */
    atomic_species_init(&g_rb87, "Rb-87", 86.909180, 780.241, 6.0666);
    atomic_species_init(&g_rb85, "Rb-85", 84.911789, 780.241, 5.7500);
    atomic_species_init(&g_cs133,"Cs-133",132.905451, 852.347, 5.2340);
    atomic_species_init(&g_na23, "Na-23", 22.989769, 589.158, 9.7946);
    atomic_species_init(&g_k40,  "K-40",  39.963998, 766.701, 6.0330);
    atomic_species_init(&g_k39,  "K-39",  38.963706, 766.701, 6.0330);
    atomic_species_init(&g_li6,  "Li-6",   6.015122, 670.977, 5.8724);
    atomic_species_init(&g_li7,  "Li-7",   7.016003, 670.977, 5.8724);
    species_initialized = 1;
}

/* ================================================================
 * L1: Laser Beam Initialization
 * ================================================================ */

void laser_beam_init(LaserBeam *lb, double wavelength_nm, double power_W,
                     double waist_um, double detuning_MHz, int pol) {
    lb->wavelength   = wavelength_nm * 1e-9;
    lb->k            = 2.0 * CA_PI / lb->wavelength;
    lb->power        = power_W;
    lb->waist        = waist_um * 1e-6;
    lb->intensity    = 2.0 * power_W / (CA_PI * lb->waist * lb->waist);
    lb->detuning     = detuning_MHz * 1e6 * 2.0 * CA_PI;
    lb->polarization = pol;
}

/* ================================================================
 * L2: Optical Bloch Equations — Two-Level Atom
 * ================================================================ */

/** Density matrix evolution for a two-level atom interacting with
 *  a classical monochromatic field in the rotating-wave approximation.
 *
 *  Equations (rotating frame, Δ = ω_L - ω_A):
 *    dρ_ee/dt = -Γ ρ_ee + (Ω/2) Im(ρ_eg)
 *    dρ_gg/dt = +Γ ρ_ee - (Ω/2) Im(ρ_eg)  [trivially: ρ_gg = 1 - ρ_ee]
 *    dρ_eg/dt = -(Γ/2 - iΔ) ρ_eg + i(Ω/2)(ρ_gg - ρ_ee)
 *
 *  Reference: Cohen-Tannoudji, "Atom-Photon Interactions" (1992), §V.B.2
 */
void optical_bloch_derivatives(const BlochState *rho, double Gamma,
                               double Omega, double Delta,
                               BlochState *drho_dt) {
    double rho_gg = 1.0 - rho->rho_ee;  /* trace = 1 */
    double w = rho_gg - rho->rho_ee;     /* population inversion */

    drho_dt->rho_ee    = -Gamma * rho->rho_ee
                        + 0.5 * Omega * rho->rho_eg_im;
    drho_dt->rho_gg    =  Gamma * rho->rho_ee
                        - 0.5 * Omega * rho->rho_eg_im;
    drho_dt->rho_eg_re = -0.5 * Gamma * rho->rho_eg_re
                        - Delta * rho->rho_eg_im
                        - 0.5 * Omega * rho->rho_eg_im;  /* wait, check sign */
    /* More carefully:
     * ρ_eg = u + i v, then:
     * du/dt = -(Γ/2) u - Δ v + (Ω/2) v ? No...
     *
     * d(u+iv)/dt = -(Γ/2 - iΔ)(u+iv) + i(Ω/2) w
     *            = -(Γ/2)u - i(Γ/2)v + iΔ u - Δ v + i(Ω/2) w
     *            = [-(Γ/2)u - Δ v] + i[Δ u - (Γ/2)v + (Ω/2)w]
     *
     * So:  du/dt = -(Γ/2)u - Δ v
     *      dv/dt = Δ u - (Γ/2)v + (Ω/2)w
     *
     * where ρ_eg_re = u, ρ_eg_im = v
     */
    drho_dt->rho_eg_re = -0.5 * Gamma * rho->rho_eg_re
                         - Delta * rho->rho_eg_im;
    drho_dt->rho_eg_im =  Delta * rho->rho_eg_re
                         - 0.5 * Gamma * rho->rho_eg_im
                         + 0.5 * Omega * w;
}

/** Steady-state solution of Optical Bloch Equations.
 *
 *  ρ_ee = (Ω²/2) / (Γ²/4 + Δ² + Ω²/2)
 *       = (s/2) / (1 + s + (2Δ/Γ)²)
 *
 *  where s = I/I_sat = 2Ω²/Γ² is the saturation parameter.
 *
 *  Reference: Foot, "Atomic Physics" (2005), §1.8
 */
BlochState optical_bloch_steady_state(double s, double Delta, double Gamma) {
    BlochState rho;
    double denom = 1.0 + s + (2.0 * Delta / Gamma) * (2.0 * Delta / Gamma);
    rho.rho_ee    = 0.5 * s / denom;
    rho.rho_gg    = 1.0 - rho.rho_ee;
    /* Coherence in steady state: */
    double Omega_sq = 0.5 * s * Gamma * Gamma;  /* Ω² = s Γ²/2 */
    double Omega   = sqrt(Omega_sq);
    double w       = rho.rho_gg - rho.rho_ee;
    /* ρ_eg = i(Ω/2) w / (Γ/2 - iΔ) */
    double denom_c = 0.25 * Gamma * Gamma + Delta * Delta;
    rho.rho_eg_re = (Omega * Delta * w) / (4.0 * denom_c);
    rho.rho_eg_im = (Omega * 0.5 * Gamma * w) / (4.0 * denom_c);
    return rho;
}

/* ================================================================
 * L4: Doppler Cooling — Fundamental Limits
 * ================================================================ */

/** Doppler cooling limit temperature:
 *
 *  T_D = ℏ Γ / (2 k_B)
 *
 *  This is the minimum temperature achievable by Doppler cooling,
 *  reached when the cooling rate equals the heating rate from
 *  photon recoil fluctuations.
 *
 *  For Rb-87 (Γ = 2π × 6.07 MHz): T_D ≈ 146 μK
 *  For Na-23 (Γ = 2π × 9.79 MHz): T_D ≈ 235 μK
 *
 *  Reference: Hänsch & Schawlow, Opt. Commun. 13, 68 (1975)
 *            Wineland & Itano, Phys. Rev. A 20, 1521 (1979)
 */
double doppler_cooling_limit(double Gamma) {
    return CA_HBAR * Gamma / (2.0 * CA_KB);
}

/** Recoil temperature:
 *
 *  T_R = ℏ² k² / (m k_B)
 *
 *  Energy gained by an atom when it emits/absorbs one photon.
 *  This sets the fundamental quantum limit to laser cooling.
 *
 *  For Rb-87 on D2 line: T_R ≈ 362 nK
 *
 *  Reference: Lett et al., Phys. Rev. Lett. 61, 169 (1988)
 */
double recoil_temperature(double k, double m) {
    double hk = CA_HBAR * k;
    return hk * hk / (m * CA_KB);
}

/* ================================================================
 * L4: Photon Scattering and Radiation Pressure
 * ================================================================ */

/** Photon scattering rate for a two-level atom:
 *
 *  R_sc = (Γ/2) · s / (1 + s + (2Δ/Γ)²)
 *
 *  This is the rate at which photons are scattered from the
 *  laser beam, each imparting momentum ℏk to the atom.
 *
 *  Reference: Metcalf & van der Straten (1999), Eq. 4.26
 */
double scattering_rate(double Gamma, double s, double Delta) {
    return 0.5 * Gamma * s
           / (1.0 + s + (2.0 * Delta / Gamma) * (2.0 * Delta / Gamma));
}

/** Radiation pressure force (Doppler force) on a stationary atom:
 *
 *  F = ℏ k · R_sc
 *
 *  This is the force exerted by a laser beam due to photon momentum
 *  transfer. For a moving atom, replace Δ → Δ - k·v (Doppler shift).
 *
 *  Reference: Ashkin, Phys. Rev. Lett. 24, 156 (1970)
 */
double doppler_force(double k, double Gamma, double s, double Delta) {
    return CA_HBAR * k * scattering_rate(Gamma, s, Delta);
}

/** Scattering rate with Doppler shift for atom moving at velocity v:
 *
 *  R_sc(v) = (Γ/2) · s / (1 + s + (2(Δ - k·v)/Γ)²)
 */
double scattering_rate_doppler(double Gamma, double s, double Delta,
                               double k, double v) {
    double Delta_eff = Delta - k * v;
    return scattering_rate(Gamma, s, Delta_eff);
}

/* ================================================================
 * L2: Optical Molasses
 * ================================================================ */

/** Optical molasses damping coefficient (1D):
 *
 *  α = -dF/dv|_{v=0}
 *
 *  For counterpropagating σ⁺/σ⁻ beams (each with saturation s₀):
 *    F = ℏk (R_+(v) - R_-(v))
 *    R_±(v) = (Γ/2) s / (1 + 2s + (2(Δ ∓ kv)/Γ)²)
 *
 *  Taylor expanding around v=0:
 *    α = 8 ℏ k² s (-Δ/Γ) / (1 + 2s + (2Δ/Γ)²)²
 *
 *  For Δ < 0 (red detuning): α > 0 → cooling
 *  For Δ > 0 (blue detuning): α < 0 → heating
 *
 *  Reference: Lett et al., J. Opt. Soc. Am. B 6, 2084 (1989)
 */
double molasses_damping_coefficient(double k, double Gamma, double s,
                                    double Delta) {
    double x = 2.0 * Delta / Gamma;
    double denom = 1.0 + 2.0 * s + x * x;
    return 8.0 * CA_HBAR * k * k * s * (-x)
           / (Gamma * denom * denom);
}

/** Optical molasses equilibrium temperature (Doppler theory):
 *
 *  k_B T_eq = ℏ Γ (1 + 2s + (2Δ/Γ)²) / (8 |Δ|/Γ)
 *
 *  Minimized at Δ = -Γ/2, s → 0: T_min = T_D
 *
 *  Note: sub-Doppler cooling can achieve temperatures below T_D
 *  due to polarization gradient (Sisyphus) cooling.
 */
double molasses_equilibrium_temperature(double Gamma, double s, double Delta) {
    double x = 2.0 * Delta / Gamma;
    double num = 1.0 + 2.0 * s + x * x;
    double den = 8.0 * fabs(x);
    if (den < 1e-15) return 1e300;  /* no cooling at zero detuning */
    return CA_HBAR * Gamma * num / (CA_KB * den);
}

/* ================================================================
 * L5: Sisyphus Cooling — Sub-Doppler Limit
 * ================================================================ */

/** Sisyphus (polarization gradient) cooling limit:
 *
 *  k_B T_sis = ℏ Ω² / |Δ|  (for Δ ≫ Γ, Ω)
 *
 *  This arises from light shifts in σ⁺/σ⁻ standing waves.
 *  The atom repeatedly climbs potential hills and is optically
 *  pumped to lower energy states.
 *
 *  Achievable temperatures: T_sis ~ few × T_R
 *
 *  Reference: Dalibard & Cohen-Tannoudji, JOSA B 6, 2023 (1989)
 */
double sisyphus_cooling_temperature(double Omega, double Delta) {
    /* For large detuning regime |Δ| ≫ Γ, Ω */
    return CA_HBAR * Omega * Omega / (fabs(Delta) * CA_KB);
}

/** Sub-Doppler cooling equilibrium temperature:
 *
 *  For σ⁺/σ⁻ polarization gradient (Sisyphus) cooling:
 *    k_B T_sis ≈ ℏ Ω² / |Δ|   (for |Δ| ≫ Γ, Ω)
 *
 *  This is the correct low-intensity limit from
 *  Dalibard & Cohen-Tannoudji, JOSA B 6, 2023 (1989).
 *  Achievable temperatures are typically a few T_R.
 */
double sub_doppler_temperature_estimate(double Gamma, double Omega,
                                        double Delta, double T_R) {
    (void)Gamma; (void)T_R;  /* retain for interface compatibility */
    /* k_B T_sis = ℏ Ω² / |Δ|  (low-intensity limit) */
    return CA_HBAR * Omega * Omega / (fabs(Delta) * CA_KB);
}

/* ================================================================
 * L2: Magneto-Optical Trap Force (1D model)
 * ================================================================ */

/** MOT force along x-axis:
 *
 *  F_MOT = F_σ⁺(x) + F_σ⁻(x)
 *
 *  where F_±(x) = ± ℏk (Γ/2) s / (1 + s + (2(Δ ∓ k·v ∓ β x)/Γ)²)
 *  and β = (g_F m_F μ_B / ℏ) · ∂B/∂x = μ_eff B' / ℏ
 *
 *  For small v, x:
 *    F_MOT ≈ -α v - κ x
 *
 *  with α = -dF/dv|_{0,0}, κ = -dF/dx|_{0,0}
 */
double mot_force_1d(double v, double x, double k, double Gamma,
                    double s, double Delta, double grad_B,
                    double gF, double mF) {
    /* Zeeman shift parameter: β = μ_B g_F m_F B' / ℏ */
    double beta = CA_MU_B * gF * mF * grad_B / CA_HBAR;

    /* σ⁺ (from -x, pushes +x) sees Δ - kv - βx (Zeeman at +x reduces |Δ|)
     * σ⁻ (from +x, pushes -x) sees Δ + kv + βx (Zeeman at +x increases |Δ|)
     * For red detuning (Δ<0), this creates a restoring force toward x=0.
     */
    double Delta_plus  = Delta - k * v - beta * x;  /* σ⁺ beam */
    double Delta_minus = Delta + k * v + beta * x;  /* σ⁻ beam */

    double R_plus  = scattering_rate(Gamma, s, Delta_plus);
    double R_minus = scattering_rate(Gamma, s, Delta_minus);

    return CA_HBAR * k * (R_plus - R_minus);
}

/** MOT spring constant κ (trap stiffness):
 *
 *  κ = -∂F/∂x|_{v=0,x=0}
 *
 *  Evaluated numerically via finite difference.
 */
double mot_spring_constant(double k, double Gamma, double s,
                           double Delta, double grad_B,
                           double gF, double mF) {
    double dx = 1e-7;  /* small displacement [m] */
    double F_plus  = mot_force_1d(0,  dx, k, Gamma, s, Delta,
                                   grad_B, gF, mF);
    double F_minus = mot_force_1d(0, -dx, k, Gamma, s, Delta,
                                   grad_B, gF, mF);
    return -(F_plus - F_minus) / (2.0 * dx);
}

/** MOT trap frequency: ω = √(κ/m) */
double mot_trap_frequency(double kappa, double m) {
    return sqrt(kappa / m);
}

/** MOT capture velocity:
 *
 *  v_c ≈ Γ / k  (maximum velocity for which the atom can be
 *                decelerated within the MOT beam diameter)
 *
 *  More precise: v_c = √(2 a_max D), where a_max = ℏkΓ/(2m) and
 *  D is the MOT beam diameter.
 */
double mot_capture_velocity(double k, double Gamma, double s,
                            double Delta, double m) {
    (void)s; (void)Delta;  /* parameters reserved for future refinement */
    double a_max = CA_HBAR * k * Gamma / (2.0 * m);
    /* Typically the MOT beam is ~1 cm, but we use a conservative estimate */
    double D = 0.01;  /* typical MOT beam diameter [m] */
    double v_c = sqrt(2.0 * a_max * D);
    return v_c;
}

/** MOT loading rate equation: dN/dt = L - γ N - β N²/V
 *
 *  Steady-state: L = γ N + β N²/V
 *
 *  Solution: N = (V/(2β))[-γ + √(γ² + 4βL/V)]
 */
double mot_loading_rate(double L, double gamma_loss, double beta,
                        double N) {
    /* Returns dN/dt for given N */
    double V = 0.001 * 0.001 * 0.001;  /* 1 cm³ trapping volume [m³] */
    return L - gamma_loss * N - beta * N * N / V;
}

/** MOT steady-state atom number */
double mot_steady_state_number(double L, double gamma_loss,
                               double beta, double V) {
    double disc = gamma_loss * gamma_loss + 4.0 * beta * L / V;
    return (V / (2.0 * beta)) * (sqrt(disc) - gamma_loss);
}

/* ================================================================
 * L6: Zeeman Slower
 * ================================================================ */

/** Zeeman slower: a tapered solenoid that compensates the changing
 *  Doppler shift as the atom decelerates, keeping it on resonance.
 *
 *  Field profile for constant deceleration a:
 *
 *    v(z) = √(v_i² - 2a z)
 *    Δ - k v(z) + (μ_eff / ℏ) B(z) = 0
 *    → B(z) = (ℏ/μ_eff)(k v(z) - Δ) + B_bias
 *
 *  where μ_eff = (g_e m_e - g_g m_g) μ_B is the effective magnetic
 *  moment of the cycling transition.
 *
 *  Reference: Phillips & Metcalf, Phys. Rev. Lett. 48, 596 (1982)
 */

double zeeman_slower_field(double z, double v_initial, double a,
                           double k, double Delta, double mu_eff) {
    if (z < 0) z = 0;
    /* v(z) = √(v_i² - 2a z), but not below zero */
    double v_sq = v_initial * v_initial - 2.0 * a * z;
    if (v_sq < 0) v_sq = 0;
    double v = sqrt(v_sq);

    /* Resonance condition: k v(z) - Δ + (μ_eff/ℏ) B(z) = 0 */
    double B = (CA_HBAR / mu_eff) * (k * v - Delta);
    return B;
}

/** Final velocity after passing through Zeeman slower of length L */
double zeeman_slower_final_velocity(double v_initial, double a,
                                    double L_slower) {
    double vf_sq = v_initial * v_initial - 2.0 * a * L_slower;
    if (vf_sq < 0) return 0.0;
    return sqrt(vf_sq);
}

/** Maximum deceleration from radiation pressure:
 *  a_max = ℏkΓ/(2m) (for s → ∞, optimal detuning)
 */
double zeeman_slower_max_deceleration(double k, double Gamma, double m) {
    return CA_HBAR * k * Gamma / (2.0 * m);
}

/** Zeeman slower length required for given initial and final velocities */
double zeeman_slower_length(double v_initial, double v_final,
                            double a) {
    return (v_initial * v_initial - v_final * v_final) / (2.0 * a);
}

/** Optimal Zeeman slower detuning for maximum capture efficiency */
double zeeman_slower_optimal_detuning(double Gamma) {
    return -0.5 * Gamma;  /* red-detuned by Γ/2 for Doppler cooling */
}

/* ================================================================
 * L1: Magnetic Field — Quadrupole Configuration
 * ================================================================ */

/** Magnetic field magnitude for a quadrupole trap:
 *
 *  B = B' (x, y, -2z)  →  |B| = B' √(x² + y² + 4z²)
 *
 *  Quadrupole traps have zero field at the center, causing
 *  Majorana spin-flip losses at low temperature.
 */
double magnetic_field_magnitude(const MagneticField *mf,
                                double x, double y, double z) {
    switch (mf->type) {
    case 'q': { /* Quadrupole */
        double Bx =  mf->grad_B * x;
        double By =  mf->grad_B * y;
        double Bz = -2.0 * mf->grad_B * z;
        return sqrt(Bx*Bx + By*By + Bz*Bz) + mf->bias_B;
    }
    case 'i': { /* Ioffe-Pritchard: B = B₀ (0,0,1) + B' (x, -y, 0) + B''/2 (x²+y²-4z²) */
        double Bx =  mf->grad_B * x;
        double By = -mf->grad_B * y;
        double Bz =  mf->bias_B;
        return sqrt(Bx*Bx + By*By + Bz*Bz);
    }
    default:
        return mf->bias_B;
    }
}

/* ================================================================
 * L5: Multi-level Scattering Rate
 * ================================================================ */

/** Effective saturation intensity for multi-level atom:
 *
 *  I_sat_eff = I_sat_0 · C_ij²
 *
 *  where C_ij is the Clebsch-Gordan coefficient for the
 *  |F=i, mF⟩ → |F'=j, mF'⟩ transition.
 *
 *  For cycling transition (e.g., |F=2,mF=±2⟩ → |F'=3,mF'=±3⟩
 *  in Rb-87): C_ij = 1.
 */
double effective_saturation_intensity(double I_sat_0, double CG_coeff) {
    return I_sat_0 / (CG_coeff * CG_coeff);
}

/** Scattering rate including optical pumping between ground states:
 *
 *  R = (Γ/2) s_eff / (1 + s_eff + (2Δ/Γ)²)
 *
 *  where s_eff = I_beam/I_sat_eff accounts for dark state effects.
 */
double scattering_rate_multilevel(double Gamma, double intensity,
                                  double I_sat_0, double CG_coeff,
                                  double Delta) {
    double I_sat_eff = effective_saturation_intensity(I_sat_0, CG_coeff);
    double s_eff = intensity / I_sat_eff;
    return scattering_rate(Gamma, s_eff, Delta);
}
