/**
 * @file    resonance_scattering.c
 * @brief   Resonance scattering — Breit-Wigner, Fano profiles, Feshbach resonances
 *
 * Knowledge coverage:
 *   L4: Breit-Wigner from S-matrix pole, analytic continuation
 *   L6: Fano profile for autoionizing states, shape resonances
 *   L7: Feshbach resonances for ultracold atoms (magnetic tuning)
 *   L8: Multi-channel resonance interference
 *
 * References:
 *   - Breit & Wigner, Phys. Rev. 49, 519 (1936)
 *   - Fano, Phys. Rev. 124, 1866 (1961)
 *   - Chin et al., Rev. Mod. Phys. 82, 1225 (2010)
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include "../include/collision_dynamics.h"
#include "../include/resonance_scattering.h"

/* ==========================================================================
 * L4: Breit-Wigner Cross Section
 * ==========================================================================
 *
 * The Breit-Wigner formula arises from a simple pole of the S-matrix
 * at complex energy E = E_R - iΓ/2.  Near this pole, the cross section
 * is Lorentzian:
 *
 *   σ_l(E) = (4π/k²)(2l+1) Γ²/4 / [(E - E_R)² + Γ²/4]   (elastic)
 *
 *   σ_el(E)  = (4π/k²)(2l+1) Γ_e²/4 / [(E - E_R)² + Γ²/4]
 *   σ_inel(E) = (4π/k²)(2l+1) Γ_e Γ_i /4 / [(E - E_R)² + Γ²/4]
 *
 * where Γ = Γ_e + Γ_i is the total width.
 *
 * The unitarity constraint is automatically satisfied:
 *   σ_el,max ≤ (4π/k²)(2l+1)
 *
 * Equality holds when Γ_e = Γ (pure elastic resonance).
 */

int breit_wigner_cross_section(cross_section_t *sigma,
                               const resonance_params_t *res, double E)
{
    if (sigma == NULL || res == NULL) return -1;
    if (res->width <= 0.0) return -1;

    double E_R = res->resonance_energy;
    double Gamma = res->width;
    double Gamma_e = res->partial_width_elastic;
    double Gamma_i = res->partial_width_inelastic;

    if (Gamma_e < 0.0) Gamma_e = Gamma;  /* default: all elastic */
    if (Gamma_i < 0.0) Gamma_i = Gamma - Gamma_e;
    if (Gamma_i < 0.0) Gamma_i = 0.0;

    double de = E - E_R;
    double denom = de * de + Gamma * Gamma / 4.0;

    /* The wave number k should be provided by the caller.
     * The shape (relative cross section) is computed; absolute
     * magnitude requires multiplying by (4π/k²)(2l+1). */

    memset(sigma, 0, sizeof(cross_section_t));

    /* Store the resonant part only; factor k dependence into caller */
    sigma->total_elastic   = Gamma_e * Gamma_e / 4.0 / denom;
    sigma->total_inelastic = Gamma_e * Gamma_i / 4.0 / denom;
    sigma->total           = sigma->total_elastic + sigma->total_inelastic;

    /* Phase shift at this energy */
    double delta_res = atan2(Gamma / 2.0, E_R - E);
    double delta = res->background_phase + delta_res;
    sigma->scatt_amplitude = cos(delta) + sin(delta) * I;
    sigma->angle_of_diff = 0.0;

    return 0;
}

/* ==========================================================================
 * L4: Breit-Wigner Phase Shift
 * ========================================================================== */

double breit_wigner_phase_shift(const resonance_params_t *res, double E)
{
    if (res == NULL) return 0.0;

    double delta_res = atan2(res->width / 2.0, res->resonance_energy - E);
    return res->background_phase + delta_res;
}

/* ==========================================================================
 * L4: Breit-Wigner S-Matrix Element
 * ==========================================================================
 *
 * S_l(E) = e^{2iδ_bg} · [E - E_R - i(Γ_e - Γ_i)/2] / [E - E_R + iΓ/2]
 *
 * This satisfies unitarity: |S_l|² ≤ 1 (with equality for Γ_e = Γ).
 */

double complex breit_wigner_s_matrix(const resonance_params_t *res, double E)
{
    if (res == NULL) return 1.0;

    double Gamma = res->width;
    double Gamma_e = res->partial_width_elastic;
    double Gamma_i = res->partial_width_inelastic;

    if (Gamma_e < 0.0) Gamma_e = Gamma;
    if (Gamma_i < 0.0) Gamma_i = Gamma - Gamma_e;

    double de = E - res->resonance_energy;
    double complex numerator = de - (Gamma_e - Gamma_i) * I / 2.0;
    double complex denominator = de + Gamma * I / 2.0;

    double complex exp_2i_bg = cos(2.0 * res->background_phase)
                             + sin(2.0 * res->background_phase) * I;

    return exp_2i_bg * numerator / denominator;
}

/* ==========================================================================
 * L4: Breit-Wigner Peak Cross Section
 * ========================================================================== */

double breit_wigner_peak_cross_section(const resonance_params_t *res, double k)
{
    if (res == NULL || k <= 0.0) return 0.0;

    double Gamma = res->width;
    double Gamma_e = res->partial_width_elastic;
    if (Gamma_e < 0.0) Gamma_e = Gamma;

    double unitarity_limit = (4.0 * M_PI / (k * k))
                             * (double)(2 * res->l + 1);

    return unitarity_limit * Gamma_e * Gamma_e / (Gamma * Gamma);
}

/* ==========================================================================
 * L6: Fano Resonance Profile
 * ==========================================================================
 *
 * The Fano profile describes the interference between a discrete
 * state |φ⟩ and a continuum |ψ_E⟩, producing an asymmetric line shape:
 *
 *   σ(ε) = σ_a (q + ε)² / (1 + ε²) + σ_b
 *
 * where:
 *   ε = (E - E_R) / (Γ/2)  — reduced energy
 *   q = ⟨Φ|T|i⟩ / (π V_E ⟨ψ_E|T|i⟩)  — Fano asymmetry parameter
 *
 * |q| → ∞: Lorentzian (no continuum interference)
 * q = 1: characteristic asymmetric Fano shape
 * q = 0: anti-resonance (window resonance, σ → 0)
 */

double fano_profile_cross_section(double E, const resonance_params_t *res,
                                  double sigma_a, double sigma_b)
{
    if (res == NULL || res->width <= 0.0) return sigma_b;

    double epsilon = (E - res->resonance_energy) / (res->width / 2.0);
    double q = res->q_parameter;

    double qe = q + epsilon;
    return sigma_a * (qe * qe) / (1.0 + epsilon * epsilon) + sigma_b;
}

/* ==========================================================================
 * L6: Fano Phase Shift
 * ==========================================================================
 *
 * The Fano phase shift incorporates both the resonant phase change
 * and the background continuum phase:
 *
 *   δ(E) = δ_bg + arctan[(q + ε) / (1 - q ε)]
 *
 * This form is derived from the Beutler-Fano theory of configuration
 * interaction between discrete and continuum states.
 *
 * For |q| → ∞: δ → δ_bg + arctan[1/(-ε)] = δ_bg - arctan(1/ε)
 *               which recovers the Breit-Wigner phase.
 */

double fano_phase_shift(double E, const resonance_params_t *res)
{
    if (res == NULL || res->width <= 0.0)
        return res ? res->background_phase : 0.0;

    double epsilon = (E - res->resonance_energy) / (res->width / 2.0);
    double q = res->q_parameter;

    double numerator = q + epsilon;
    double denominator = 1.0 - q * epsilon;

    if (fabs(denominator) < 1e-15) {
        return res->background_phase + ((numerator > 0) ? M_PI_2 : -M_PI_2);
    }

    return res->background_phase + atan2(numerator, denominator);
}

/* ==========================================================================
 * L5: Extract Fano q-Parameter from Two-Point Measurement
 * ==========================================================================
 *
 * Given cross sections at two energies E₁ and E₂, solve for q:
 *
 *   (σ_1 - σ_b)/(σ_2 - σ_b) = (q+ε₁)²(1+ε₂²) / [(q+ε₂)²(1+ε₁²)]
 *
 * Let r² = (σ_1 - σ_b)/(σ_2 - σ_b) · (1+ε₁²)/(1+ε₂²)
 *
 * Then q = (r ε₂ - ε₁) / (1 - r)  or  q = (r ε₂ + ε₁) / (r + 1)
 */

int fano_extract_q_parameter(double E1, double sigma_1,
                              double E2, double sigma_2,
                              const resonance_params_t *res,
                              double sigma_b, double *q_out)
{
    if (res == NULL || q_out == NULL || res->width <= 0.0) return -1;

    double half_width = res->width / 2.0;
    double eps1 = (E1 - res->resonance_energy) / half_width;
    double eps2 = (E2 - res->resonance_energy) / half_width;

    double ds1 = sigma_1 - sigma_b;
    double ds2 = sigma_2 - sigma_b;

    if (fabs(ds2) < 1e-40) return -1;

    double r_ratio = sqrt(ds1 / ds2 * (1.0 + eps1 * eps1) / (1.0 + eps2 * eps2));

    /* Two solutions: q = (r ε₂ ± ε₁) / (1 ∓ r) */
    /* Choose the one that matches the sign convention */
    double q1 = (r_ratio * eps2 - eps1) / (1.0 - r_ratio);
    double q2 = (r_ratio * eps2 + eps1) / (r_ratio + 1.0);

    /* Select the finite solution */
    if (isfinite(q1) && fabs(1.0 - r_ratio) > 1e-10) {
        *q_out = q1;
    } else if (isfinite(q2)) {
        *q_out = q2;
    } else {
        return -1;
    }

    return 0;
}

/* ==========================================================================
 * L7: Feshbach Resonance — Magnetic Field Tuning of Scattering Length
 * ==========================================================================
 *
 * Near a Feshbach resonance, the s-wave scattering length diverges:
 *
 *   a_s(B) = a_bg [1 - Δ/(B - B₀)]
 *
 * This arises from the coupling between an open channel (scattering
 * continuum) and a closed channel (molecular bound state) whose
 * relative energy is tuned by the Zeeman shift δμ·B.
 *
 *   a_bg: background scattering length (far from resonance)
 *   B₀:   resonance position (where a_s diverges)
 *   Δ:    resonance width (B-field range where a_s changes sign)
 */

double feshbach_scattering_length(double B, double B0, double delta,
                                  double a_bg)
{
    if (fabs(B - B0) < 1e-20) {
        /* At resonance, return large finite value to avoid infinity */
        return (a_bg > 0 ? 1e6 : -1e6) * COLLISION_A0;
    }
    return a_bg * (1.0 - delta / (B - B0));
}

/* ==========================================================================
 * L7: Feshbach Bound State Energy (Near Resonance)
 * ==========================================================================
 *
 * For a_s > 0 and large, there is a weakly bound dimer with
 * binding energy:
 *   E_b = -ħ² / (2μ a_s²)
 *
 * This is the "universal" formula valid when a_s ≫ r_vdW
 * (the van der Waals length).  The bound state energy goes to
 * zero as B → B₀ (resonance).
 *
 * On the other side of resonance (a_s < 0), the bound state
 * merges with the continuum (virtual state).
 */

double feshbach_bound_state_energy(double B, double B0, double delta,
                                   double a_bg, double mu)
{
    double a_s = feshbach_scattering_length(B, B0, delta, a_bg);

    if (fabs(a_s) > 1e-9 && a_s > 0.0) {
        return -COLLISION_HBAR * COLLISION_HBAR / (2.0 * mu * a_s * a_s);
    }
    /* Unbound or virtual state (a_s < 0 or |a_s| too small) */
    return 0.0;
}

/* ==========================================================================
 * L7: Feshbach Resonance Width from Molecular Parameters
 * ==========================================================================
 *
 * The width Δ is proportional to the magnetic moment difference
 * between channels and the inter-channel coupling strength:
 *
 *   Δ = δμ · ΔB_coupling / (∂E/∂B)
 *
 * Simplified estimate:
 *   Δ ≈ δμ * r_vdW * (E_vdW / μ_B) / a_bg
 *
 * where E_vdW = ħ²/(2μ r_vdW²) is the van der Waals energy.
 */

double feshbach_resonance_width(double delta_mu, double coupling_b)
{
    return fabs(delta_mu * coupling_b);
}

/* ==========================================================================
 * L7: Three-Body Recombination Near Feshbach Resonance
 * ==========================================================================
 *
 * For large positive scattering length, the three-body recombination
 * rate scales as:
 *   L₃ ≈ C · ħ a_s⁴ / m
 *
 * with C ≈ 67.1 (for identical bosons) in the zero-range limit.
 * Efimov physics introduces log-periodic modulation: L₃ ∝ a_s⁴ f(a_s/a_-)
 *
 * This implementation gives the universal scaling without log-periodic
 * oscillations (the "zero-range" or "van der Waals universal" limit).
 */

double feshbach_three_body_rate(double a_s, double v_rel, double mu)
{
    /* Universal Efimov-related scaling for a_s > 0, large */
    (void)v_rel;
    if (a_s <= 0.0) return 0.0;

    double C = 67.1;  /* universal constant for identical bosons */
    return C * COLLISION_HBAR * a_s * a_s * a_s * a_s / mu;
}

/* ==========================================================================
 * L8: Overlapping Resonances — Two-Channel Breit-Wigner
 * ==========================================================================
 *
 * When two resonances overlap (Γ ~ |E₁ - E₂|), the simple sum of
 * Breit-Wigner profiles is inadequate.  The S-matrix for two
 * overlapping resonances has the form:
 *
 *   S(E) = e^{2iδ_bg} · det[E I - H_eff + iΓ/2] / det[E I - H_eff - iΓ/2]
 *
 * where H_eff is a 2×2 effective Hamiltonian including inter-resonance
 * coupling.  This function computes the two-resonance cross section.
 */

int overlapping_resonances_cross_section(cross_section_t *sigma,
                                          const resonance_params_t *res1,
                                          const resonance_params_t *res2,
                                          double coupling, double E, double k)
{
    if (sigma == NULL || res1 == NULL || res2 == NULL) return -1;

    /* 2×2 effective Hamiltonian:
     *   H_eff = [[E₁, W], [W, E₂]]
     *   Γ     = [[Γ₁, 0], [0, Γ₂]]
     */
    double E1 = res1->resonance_energy;
    double E2 = res2->resonance_energy;
    double G1 = res1->width;
    double G2 = res2->width;

    /* Compute eigenvalues of (E·I - H_eff + iΓ/2) — the resonant denominator */
    double complex a = (E - E1) + G1 * I / 2.0;
    double complex d = (E - E2) + G2 * I / 2.0;
    double complex bc = -coupling;  /* off-diagonal */

    double complex det = a * d - bc * bc;

    /* The S-matrix element S_l has magnitude |det* / det| = 1 (unitary if no
     * inelasticity) or < 1 if inelastic channels are present.
     *
     * The cross section ∝ |1 - S_l|² / k² with appropriate factors.
     * For overlapping elastic resonances:
     *   σ ≈ (4π/k²)(2l+1) |1 - (det* / det)|² / 4
     */

    double complex S_l = (a * d + bc * bc) / det;
    /* More precisely: S = (det of H_eff + iΓ/2 - correction) / det */

    double complex one_minus_S = 1.0 - S_l;
    double cross = (cabs(one_minus_S) * cabs(one_minus_S));

    double unitarity_max = (4.0 * M_PI / (k * k))
                           * (double)(2 * res1->l + 1);

    memset(sigma, 0, sizeof(cross_section_t));
    sigma->total = unitarity_max * cross / 4.0;
    return 0;
}

/* ==========================================================================
 * L8: Shape Resonance from Centrifugal Barrier Tunneling
 * ==========================================================================
 *
 * A shape resonance occurs when the incident energy matches a
 * quasi-bound state behind a centrifugal barrier.  The width Γ
 * is given by the tunneling rate through the barrier:
 *
 *   Γ = ħ ω_0 · exp(-2 ∫_{r₁}^{r₂} √(2μ(V_eff(r) - E))/ħ dr)
 *
 * where ω_0 is the classical oscillation frequency in the inner well
 * and the integral runs over the classically forbidden region.
 *
 * This implementation estimates the shape resonance width using
 * the WKB barrier penetration formula.
 */

double shape_resonance_width_estimate(double E, double V0, double r_well,
                                      double r_barrier, double mu, int l)
{
    if (E <= 0.0 || mu <= 0.0) return 0.0;

    double hbar = COLLISION_HBAR;
    double hbar2_l = hbar * hbar * (double)(l * (l + 1)) / (2.0 * mu);

    /* Estimate oscillation frequency in well:
     * ω_0 ≈ π ħ / (2 μ r_well²) (particle-in-a-box estimate) */
    double omega_0 = M_PI * hbar / (mu * r_well * r_well);

    /* Barrier penetration integral — simplified rectangular barrier */
    double barrier_width = r_barrier - r_well;
    if (barrier_width <= 0.0) return INFINITY;  /* no barrier */

    /* Average effective potential in barrier region */
    double r_mid = (r_well + r_barrier) / 2.0;
    double V_eff_mid = hbar2_l / (r_mid * r_mid) + V0; /* V0 = well depth (negative) */
    if (V_eff_mid <= E) return INFINITY;  /* above barrier — no resonance */

    double kappa = sqrt(2.0 * mu * (V_eff_mid - E)) / hbar;
    double penetration = exp(-2.0 * kappa * barrier_width);

    return hbar * omega_0 * penetration;
}
