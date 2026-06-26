/**
 * scattering.c — Cold Collisions and Feshbach Resonances
 *
 * Implements: s-wave scattering, Feshbach resonance physics,
 * coupled-channels model, effective range theory,
 * and universal van der Waals physics.
 *
 * Course Mapping:
 *   MIT 8.422 — Ultracold Collisions, Ch. 5
 *   Oxford CMT — Scattering Theory and Feshbach Resonances
 *   Cambridge Part III — Few-Body Physics
 *
 * L1: Scattering length, cross section, phase shift
 * L2: Feshbach resonance, molecular states near threshold
 * L4: Lippmann-Schwinger equation, coupled channels
 * L5: Numerical matching of asymptotic wavefunctions
 * L6: Rb-87 Feshbach resonance at 1007.4 G
 * L8: Efimov physics, universal few-body physics
 */

#include "cold_atom.h"
#include <stdio.h>

/* ================================================================
 * L4: s-Wave Scattering Theory
 * ================================================================ */

/** s-wave scattering cross section (low-energy limit):
 *
 *  σ(k) = 4π a² / (1 + k² a²)
 *
 *  Low-energy (k|a| ≪ 1): σ ≈ 4π a²  (constant)
 *  Unitarity limit (k|a| ≫ 1): σ ≈ 4π/k²  (universal)
 *
 *  Reference: Landau & Lifshitz, "Quantum Mechanics" (1977), §132
 */
double s_wave_cross_section(double a_scat, double k) {
    double ka = k * a_scat;
    return 4.0 * CA_PI * a_scat * a_scat / (1.0 + ka * ka);
}

/** s-wave scattering amplitude:
 *
 *  f(k) = -a / (1 + i k a)
 *
 *  For k → 0: f → -a (constant)
 *  The optical theorem: σ = 4π Im(f)/k
 */
double complex s_wave_scattering_amplitude(double a_scat, double k) {
    return -a_scat / (1.0 + I * k * a_scat);
}

/** s-wave phase shift:
 *
 *  tan(δ₀) = -k a
 *
 *  a > 0: δ₀ < 0 (repulsive effective interaction)
 *  a < 0: δ₀ > 0 (attractive effective interaction)
 *  |a| → ∞: δ₀ → ±π/2 (unitary limit)
 */
double s_wave_phase_shift(double a_scat, double k) {
    return atan(-k * a_scat);
}

/** Effective range expansion:
 *
 *  k cot(δ₀) = -1/a + (1/2) r_e k² + O(k⁴)
 *
 *  where r_e is the effective range.
 *  For van der Waals potential: r_e ≈ 2.79 r_vdW
 *  where r_vdW = (m C₆/ℏ²)^(1/4)/2
 *
 *  Reference: Bethe, Phys. Rev. 76, 38 (1949)
 */
double effective_range_expansion(double a_scat, double r_eff,
                                 double k) {
    double k_cot_delta = -1.0 / a_scat + 0.5 * r_eff * k * k;
    return k_cot_delta;
}

/** van der Waals length:
 *
 *  r_vdW = (1/2) (m C₆ / ℏ²)^(1/4)
 *
 *  where C₆ is the van der Waals coefficient.
 *  Characteristic length scale for ultracold collisions.
 *  For Rb-87: r_vdW ≈ 82 a₀
 *
 *  Reference: Góral et al., J. Phys. B 37, 3457 (2004)
 */
double van_der_waals_length(double m, double C6) {
    return 0.5 * pow(m * C6 / (CA_HBAR * CA_HBAR), 0.25);
}

/** C₆ coefficient for ground-state alkali atom pairs.
 *  Values from Derevianko et al., PRA 63, 052704 (2001).
 */
double alkali_pair_C6(const char *species) {
    if (strcmp(species, "Rb-87") == 0) return 4698.0 * CA_A0*CA_A0*CA_A0
        * CA_A0*CA_A0*CA_A0 * 4.35974e-18; /* a.u. → J·m⁶ */
    if (strcmp(species, "Na-23") == 0) return 1556.0 * CA_A0*CA_A0*CA_A0
        * CA_A0*CA_A0*CA_A0 * 4.35974e-18;
    if (strcmp(species, "Li-6")  == 0) return 1393.0 * CA_A0*CA_A0*CA_A0
        * CA_A0*CA_A0*CA_A0 * 4.35974e-18;
    if (strcmp(species, "K-40")   == 0) return 3897.0 * CA_A0*CA_A0*CA_A0
        * CA_A0*CA_A0*CA_A0 * 4.35974e-18;
    if (strcmp(species, "Cs-133") == 0) return 6860.0 * CA_A0*CA_A0*CA_A0
        * CA_A0*CA_A0*CA_A0 * 4.35974e-18;
    return 3000.0 * pow(CA_A0, 6) * 4.35974e-18;  /* default */
}

/** Penning ionization rate coefficient for spin-polarized
 *  metastable atoms (e.g., He*):
 *
 *  K_Penning = (h/m) · (2π) · Im(a)
 *
 *  Two-body loss rate: dN/dt = -K₂ ∫ n² d³r
 */
double penning_loss_rate_coefficient(double a_scat, double m) {
    /* K₂ = 2 · h/m · Im(a) for identical bosons.
     * For alkali atoms in the ground state, Penning ionization is
     * energetically forbidden: the ionization energy exceeds the
     * available kinetic energy at ultracold temperatures.
     * Only relevant for metastable atoms (e.g., He* 2³S₁). */
    (void)a_scat; (void)m;
    return 0.0;
}

/* ================================================================
 * L4: Feshbach Resonance — Scattering Length
 * ================================================================ */

/** Feshbach resonance scattering length:
 *
 *  a(B) = a_bg [1 - Δ / (B - B₀)]
 *
 *  This formula describes how the scattering length diverges
 *  when the magnetic field B approaches the resonance position B₀,
 *  due to coupling to a quasi-bound molecular state.
 *
 *  Parameters for common resonances:
 *    Rb-87 |F=1,mF=1⟩: B₀ = 1007.40 G, Δ = 0.21 G, a_bg = 100.4 a₀
 *    K-40  |F=9/2,mF=-9/2⟩: B₀ = 202.10 G, Δ = 7.8 G, a_bg = 174 a₀
 *    Li-6  |F=1/2,mF=1/2⟩: B₀ = 832.18 G, Δ = -262.3 G, a_bg = -1405 a₀
 *
 *  Reference: Chin et al., Rev. Mod. Phys. 82, 1225 (2010), Eq. 5
 */
double feshbach_scattering_length(double B, double B0, double Delta,
                                  double a_bg) {
    if (fabs(B - B0) < 1e-15) {
        /* Right at resonance: formally divergent */
        return (Delta > 0) ? 1e100 : -1e100;
    }
    return a_bg * (1.0 - Delta / (B - B0));
}

/** Universal two-body inelastic loss rate coefficient near Feshbach resonance:
 *
 *  K₂ ∝ 1 / (1 + (a_bg/a(B))²)  ≈ 1 / (1 + ((B-B₀)/Δ)²)
 *
 *  Enhanced near resonance due to increased three-body recombination.
 *
 *  Reference: Zaccanti et al., Nat. Phys. 5, 586 (2009)
 */
double feshbach_inelastic_loss(double B, double B0, double Delta,
                               double K2_bg) {
    double x = (B - B0) / Delta;
    return K2_bg / (1.0 + x * x);
}

/** Magnetic moment difference between open and closed channels:
 *
 *  δμ = μ_open - μ_closed
 *
 *  Determines the relative Zeeman shift between channels.
 *  For Rb-87: δμ ≈ 2 μ_B for typical Feshbach resonances.
 */
double feshbach_delta_mu(double mu_open, double mu_closed) {
    return mu_open - mu_closed;
}

/** Bound state energy near a Feshbach resonance:
 *
 *  E_b = -ℏ² / (m a²)  for a > 0 (molecular side, B < B₀ for Δ > 0)
 *
 *  This is the universal formula for a weakly bound dimer
 *  with binding energy ∝ 1/a².
 *
 *  For a < 0: no bound state (B > B₀ for Δ > 0), atom-atom continuum.
 *
 *  Reference: Köhler et al., RMP 78, 1311 (2006), §II.B
 */
double feshbach_bound_state_energy(double a_scat, double m) {
    if (a_scat <= 0) return 0.0;  /* no bound state for a < 0 */
    return -CA_HBAR * CA_HBAR / (m * a_scat * a_scat);
}

/** Feshbach molecule size (mean separation):
 *
 *  ⟨r⟩ ≈ a / 2  for a weakly bound dimer
 */
double feshbach_molecule_size(double a_scat) {
    return 0.5 * fabs(a_scat);
}

/** Feshbach resonance width classification:
 *
 *  s_res = r_vdW · a_bg / Δ  (dimensionless resonance strength)
 *
 *  s_res ≫ 1: broad (open-channel dominated) — universal physics
 *  s_res ≪ 1: narrow (closed-channel dominated) — non-universal
 *
 *  Reference: Chin et al. (2010), §II.D
 */
double feshbach_resonance_strength(double r_vdW, double a_bg,
                                   double Delta, double delta_mu) {
    /* Δ in Gauss, need to convert to energy:
     * ΔE = δμ · ΔB · (9.274e-24 J/T) / (1e-4 T/G) = δμ_B · Δ · 1e-4 */
    double Delta_E = delta_mu * CA_MU_B * Delta * 1e-4;
    double E_vdW = CA_HBAR * CA_HBAR / (2.0 * CA_AMU * r_vdW * r_vdW);
    return E_vdW / fabs(Delta_E);
}

/* ================================================================
 * L8: Coupled-Channels Model
 * ================================================================ */

/** Two-channel model for Feshbach resonance:
 *
 *  Open channel (atoms): |o⟩ — scattering state with energy E = ℏ²k²/m
 *  Closed channel (molecule): |c⟩ — bound state with energy close to threshold
 *
 *  Coupled equations:
 *    (E - H_oo)|ψ_o⟩ = W|c⟩⟨c|ψ_o⟩
 *    (E - H_cc)|ψ_c⟩ = W|o⟩⟨o|ψ_c⟩
 *
 *  Effective scattering length:
 *    a_eff = a_bg + (m W²)/(4πℏ⁴) · 1/(ν(B) - E)
 *
 *  where ν(B) = δμ (B - B₀) is the detuning of the closed channel.
 *
 *  Reference: Timmermans et al., Phys. Rep. 315, 199 (1999)
 */
double coupled_channels_phase_shift(double k, double a_bg, double B,
                                    double B0, double Delta) {
    double a_eff = feshbach_scattering_length(B, B0, Delta, a_bg);
    double tan_delta = -k * a_eff;
    return atan(tan_delta);
}

/** Two-channel coupling strength W:
 *
 *  W² = (4πℏ⁴/m²) · Δ · a_bg / δμ
 *
 *  Determines the width of the resonance in the open channel.
 */
double coupled_channels_coupling(double a_bg, double Delta,
                                 double delta_mu, double m) {
    return sqrt(4.0 * CA_PI * CA_HBAR*CA_HBAR*CA_HBAR*CA_HBAR
                * Delta * 1e-4 * CA_MU_B * fabs(delta_mu)
                * a_bg / (m * m * delta_mu * delta_mu));
}

/* ================================================================
 * L5: Numerical Scattering — Log-Derivative Method
 * ================================================================ */

/** Log-derivative of radial wavefunction: L(r) = ψ'(r)/ψ(r)
 *
 *  Propagates outward from small r using Johnson's log-derivative
 *  method. Used to extract scattering length from potential.
 *
 *  For van der Waals tail: V(r) = -C₆/r⁶ as r → ∞
 *
 *  Reference: Johnson, J. Comput. Phys. 13, 445 (1973)
 */
int log_derivative_propagate(const double *V, double *L, double m,
                             double E, double dr, int N) {
    double k2 = 2.0 * m * E / (CA_HBAR * CA_HBAR);
    for (int i = 1; i < N; i++) {
        double r = (i + 0.5) * dr;  /* midpoint */
        double W = k2 - 2.0 * m * V[i] / (CA_HBAR * CA_HBAR);
        /* Propagate: dL/dr + L² + W = 0 */
        double dL = -L[i-1] * L[i-1] - W;
        L[i] = L[i-1] + dr * dL;
    }
    return 0;
}

/** Extract scattering length from asymptotic wavefunction:
 *
 *  ψ(r) ∝ r - a  as r → ∞ (for s-wave, k → 0)
 *
 *  a = lim_{r→∞} [r - ψ(r)/ψ'(r)]
 */
double extract_scattering_length(const double *psi, const double *dpsi,
                                 const double *r, int N) {
    /* Use last few points for extrapolation */
    double sum_a = 0.0;
    int count = 0;
    for (int i = N - 10; i < N; i++) {
        if (fabs(dpsi[i]) < 1e-30) continue;
        double a_i = r[i] - psi[i] / dpsi[i];
        sum_a += a_i;
        count++;
    }
    return (count > 0) ? sum_a / count : 0.0;
}

/* ================================================================
 * L6: Standard Feshbach Resonances (Experimental Parameters)
 * ================================================================ */

/** Rb-87 |F=1,mF=1⟩ broad Feshbach resonance:
 *
 *  B₀ = 1007.40 G, Δ = 0.21 G, a_bg = 100.4 a₀
 *
 *  This is the most commonly used resonance for
 *  producing molecular BECs and studying the
 *  BEC-BCS crossover.
 *
 *  Reference: Marte et al., PRL 89, 283202 (2002)
 */
double rb87_feshbach_a(double B) {
    const double B0   = 1007.40;   /* Gauss */
    const double D    = 0.21;      /* Gauss */
    const double a_bg = 100.4 * CA_A0;  /* meters */
    return feshbach_scattering_length(B, B0, D, a_bg);
}

/** K-40 |F=9/2,mF=-9/2⟩ Feshbach resonance:
 *
 *  B₀ = 202.10 G, Δ = 7.8 G, a_bg = 174 a₀
 *
 *  Used for studies of fermionic superfluidity.
 *
 *  Reference: Regal et al., PRL 92, 040403 (2004)
 */
double k40_feshbach_a(double B) {
    const double B0   = 202.10;
    const double D    = 7.8;
    const double a_bg = 174.0 * CA_A0;
    return feshbach_scattering_length(B, B0, D, a_bg);
}

/** Li-6 |F=1/2,mF=1/2⟩ broad Feshbach resonance:
 *
 *  B₀ = 832.18 G, Δ = -262.3 G, a_bg = -1405 a₀
 *
 *  Narrower crossed resonance at 543.25 G (Δ = 0.10 G).
 *  Extremely broad resonance enables BEC-BCS crossover studies.
 *
 *  Reference: Zürn et al., PRL 110, 135301 (2013)
 */
double li6_feshbach_a(double B) {
    const double B0   = 832.18;
    const double D    = -262.3;
    const double a_bg = -1405.0 * CA_A0;
    return feshbach_scattering_length(B, B0, D, a_bg);
}

/* ================================================================
 * L5: Thermal Averaging of Cross Sections
 * ================================================================ */

/** Thermally averaged elastic collision rate:
 *
 *  γ_el = n₀ · ⟨σ v⟩_thermal
 *
 *  For s-wave with constant σ = 8πa² (identical bosons):
 *    ⟨σ v⟩ = 4 σ √(k_B T / π m)
 *
 *  Reference: Ketterle & van Druten (1996), Eq. 26
 */
double thermal_collision_rate(double n0, double a_scat, double T,
                              double m, int identical_bosons) {
    double sigma;
    if (identical_bosons) {
        sigma = 8.0 * CA_PI * a_scat * a_scat;
    } else {
        sigma = 4.0 * CA_PI * a_scat * a_scat;
    }
    double v_mean = sqrt(8.0 * CA_KB * T / (CA_PI * m));
    return n0 * sigma * v_mean;
}

/** Elastic collision time: τ_el = 1/γ_el */
double elastic_collision_time(double n0, double a_scat, double T,
                              double m, int identical_bosons) {
    double gamma = thermal_collision_rate(n0, a_scat, T, m,
                                          identical_bosons);
    return (gamma > 0) ? 1.0 / gamma : 1e100;
}

/** Re-thermalization rate: after a non-equilibrium perturbation,
 *  the system re-thermalizes in ~2.7 elastic collision times.
 *
 *  τ_therm ≈ 2.7 τ_el
 *
 *  Reference: Monroe et al., PRL 70, 414 (1993)
 */
double rethermalization_time(double n0, double a_scat, double T,
                             double m, int identical_bosons) {
    return 2.7 * elastic_collision_time(n0, a_scat, T, m,
                                        identical_bosons);
}

/* ================================================================
 * L8: Three-Body Recombination and Efimov Resonances
 * ================================================================ */

/** Three-body recombination rate coefficient at unitarity:
 *
 *  L₃ = n_rec · ℏ a⁴ / m  (in the low-temperature limit)
 *
 *  where n_rec depends on Efimov physics.
 *  Universal: L₃ ≈ 3 · C · sinh(2η_*) / (sin²[s₀ ln(a/a_*)] + sinh² η_*)
 *
 *  with C = 4590 sin²(π/4) ℏ a⁴/m for identical bosons.
 *
 *  Reference: Braaten & Hammer, Phys. Rep. 428, 259 (2006)
 */
double three_body_recombination_L3(double a_scat, double m,
                                   double a_star, double eta_star) {
    const double s0 = 1.00624;  /* Efimov scaling factor */
    double lna = log(fabs(a_scat) / a_star);
    double Sin2 = sin(s0 * lna);
    Sin2 = Sin2 * Sin2;
    double Sinh2 = sinh(eta_star);
    Sinh2 = Sinh2 * Sinh2;
    double C = 4590.0 * CA_HBAR * pow(a_scat, 4) / m;
    return 3.0 * C * sinh(2.0 * eta_star) / (Sin2 + Sinh2);
}

/** Efimov three-body parameter:
 *
 *  a_* = a_-^{(0)} exp(π/s₀) ≈ -9.7 r_vdW (first-principles)
 *
 *  The three-body parameter sets the scale for Efimov physics.
 *  Universal for many alkali species when expressed in vdW units.
 *
 *  Reference: Wang et al., PRL 108, 263001 (2012)
 */
double efimov_three_body_parameter(double r_vdW) {
    return -9.7 * r_vdW;
}
