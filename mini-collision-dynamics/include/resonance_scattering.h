/**
 * @file    resonance_scattering.h
 * @brief   Resonance scattering — Breit-Wigner, Fano profiles, orbiting resonances
 *
 * Domain:  Resonance phenomena in atomic and molecular collisions.
 *          Shape resonances (tunneling through centrifugal barrier),
 *          Feshbach resonances (bound state coupled to continuum),
 *          Breit-Wigner and Fano line shapes.
 *
 * References:
 *   - Breit & Wigner, Phys. Rev. 49, 519 (1936)
 *   - Fano, Phys. Rev. 124, 1866 (1961)
 *   - Chin, Grimm, Julienne, Tiesinga, Rev. Mod. Phys. 82, 1225 (2010) — Feshbach
 *   - Child, "Molecular Collision Theory" (1974), Ch.9
 *
 * Knowledge Coverage:
 *   L2: Resonance as quasi-bound state in continuum
 *   L4: Breit-Wigner formula from S-matrix pole structure
 *   L6: Fano profile, shape vs Feshbach resonances
 *   L7: Cold-atom Feshbach resonance tuning (magnetic field)
 *   L8: Overlapping resonances, multichannel quantum defect theory (MQDT)
 */

#ifndef RESONANCE_SCATTERING_H
#define RESONANCE_SCATTERING_H

#include "collision_dynamics.h"

/* ============================================================================
 * L4: Breit-Wigner Resonance Formula
 * ============================================================================
 *
 * Near an isolated resonance at energy E_R with total width Γ:
 *
 *   σ_l(E) = (4π/k²)(2l+1) Γ²/4 / [(E - E_R)² + Γ²/4]
 *
 * For elastic scattering (Γ = Γ_e):
 *
 *   σ_el(E) = (4π/k²)(2l+1) Γ²/4          / [(E - E_R)² + Γ²/4]
 *   σ_inel(E) = (4π/k²)(2l+1) Γ_e Γ_i /4  / [(E - E_R)² + Γ²/4]
 *
 * The phase shift near resonance:
 *   δ_l(E) = δ_bg + arctan[Γ / (2(E_R - E))]
 */

/**
 * @brief Full Breit-Wigner cross section near an isolated resonance.
 *
 * @param sigma   [out] Cross section structure (all components filled)
 * @param res     Resonance parameters (E_R, Γ, Γ_e, Γ_i, l, δ_bg)
 * @param E       Energy at which to evaluate [J]
 * @return        0 on success
 *
 * Reference: Breit & Wigner (1936)
 * Complexity: O(1)
 */
int breit_wigner_cross_section(cross_section_t *sigma,
                               const resonance_params_t *res, double E);

/**
 * @brief Breit-Wigner phase shift near resonance.
 *
 * δ(E) = δ_bg + arctan[Γ / (2(E_R - E))]
 *
 * The phase shift increases by π across the resonance (Levinson's theorem).
 *
 * @param res     Resonance parameters
 * @param E       Energy [J]
 * @return        Phase shift [rad]
 *
 * Complexity: O(1)
 */
double breit_wigner_phase_shift(const resonance_params_t *res, double E);

/**
 * @brief S-matrix element near Breit-Wigner resonance.
 *
 * S_l(E) = e^{2iδ_bg} [E - E_R - i(Γ_e - Γ_i)/2] / [E - E_R + iΓ/2]
 *
 * @param res     Resonance parameters
 * @param E       Energy [J]
 * @return        Complex S_l matrix element
 *
 * Complexity: O(1)
 */
double complex breit_wigner_s_matrix(const resonance_params_t *res, double E);

/**
 * @brief Resonance peak cross section (on resonance, E = E_R).
 *
 * σ_max = (4π/k²)(2l+1) Γ_e² / Γ²
 *
 * For pure elastic scattering (Γ_e = Γ): σ_max = (4π/k²)(2l+1)
 *   — the unitarity limit for partial wave l.
 *
 * @param res     Resonance parameters
 * @param k       Wave number [1/m]
 * @return        Peak total cross section [m²]
 *
 * Complexity: O(1)
 */
double breit_wigner_peak_cross_section(const resonance_params_t *res, double k);

/* ============================================================================
 * L6: Fano Resonance Profile
 * ============================================================================
 *
 * The Fano profile describes resonance when a discrete state interferes
 * with a continuum, producing an asymmetric line shape:
 *
 *   σ(ε) = σ_a (q + ε)² / (1 + ε²) + σ_b
 *
 * where ε = (E - E_R) / (Γ/2) is the reduced energy,
 * q is the Fano asymmetry parameter,
 * σ_a is the resonant part, σ_b the non-resonant background.
 *
 * Limits:
 *   |q| → ∞  → Breit-Wigner (Lorentzian)
 *   q = 0    → anti-resonance (window resonance)
 *   q = 1    → characteristic Fano shape
 */

/**
 * @brief Fano profile cross section.
 *
 * @param E          Energy [J]
 * @param res        Resonance parameters (E_R, Γ, q_parameter set)
 * @param sigma_a    Amplitude of resonant part [m²]
 * @param sigma_b    Non-resonant background [m²]
 * @return           Cross section at energy E [m²]
 *
 * Reference: Fano, Phys. Rev. 124, 1866 (1961), Eq. (1)
 * Complexity: O(1)
 */
double fano_profile_cross_section(double E, const resonance_params_t *res,
                                  double sigma_a, double sigma_b);

/**
 * @brief Fano phase shift — includes both resonant and background.
 *
 * δ(E) = δ_bg + arctan[(q + ε) / (1 - qε)]   (for the Beutler-Fano form)
 *
 * This gives the correct phase behaviour across the Fano profile.
 *
 * @param E    Energy [J]
 * @param res  Resonance parameters
 * @return     Phase shift [rad]
 *
 * Complexity: O(1)
 */
double fano_phase_shift(double E, const resonance_params_t *res);

/**
 * @brief Extract Fano q-parameter from measured cross section data.
 *
 * Given two measured cross section values at energies E₁, E₂ and
 * the known resonance parameters, solve for the q-parameter.
 *
 * @param E1        First energy [J]
 * @param sigma_1   Cross section at E₁ [m²]
 * @param E2        Second energy [J]
 * @param sigma_2   Cross section at E₂ [m²]
 * @param res       Resonance parameters (E_R, Γ)
 * @param sigma_b   Background cross section [m²]
 * @param q_out     [out] Fano q-parameter
 * @return          0 on success, -1 if no real solution
 *
 * Complexity: O(1)
 */
int fano_extract_q_parameter(double E1, double sigma_1,
                              double E2, double sigma_2,
                              const resonance_params_t *res,
                              double sigma_b, double *q_out);

/* ============================================================================
 * L7: Feshbach Resonance for Cold Atoms
 * ============================================================================
 *
 * A Feshbach resonance occurs when the energy of a bound state in a
 * closed channel is tuned across the open-channel threshold, typically
 * via an external magnetic field B through the Zeeman effect.
 *
 *   a_s(B) = a_bg [1 - Δ / (B - B₀)]
 *
 * where a_bg is the background scattering length,
 * B₀ is the resonance position,
 * Δ is the resonance width (in magnetic field units).
 */

/**
 * @brief Feshbach-tuned scattering length a_s(B).
 *
 * @param B          Magnetic field [T]
 * @param B0         Resonance position [T]
 * @param delta      Resonance width Δ [T]
 * @param a_bg       Background scattering length [m]
 * @return           Scattering length a_s(B) [m]
 *
 * Reference: Chin et al., Rev. Mod. Phys. 82, 1225 (2010), Eq. (5)
 * Complexity: O(1)
 */
double feshbach_scattering_length(double B, double B0, double delta,
                                  double a_bg);

/**
 * @brief Feshbach resonance energy width as function of B.
 *
 * E_b(B) = (ħ² / 2μ a_s(B)²) for E_b < 0 (bound state)
 *        = -(ħ² / 2μ a_s(B)²) valid when a_s ≫ r_vdW
 *
 * @param B          Magnetic field [T]
 * @param B0         Resonance position [T]
 * @param delta      Resonance width [T]
 * @param a_bg       Background scattering length [m]
 * @param mu         Reduced mass [kg]
 * @return           Bound state energy [J] (negative when bound)
 *
 * Complexity: O(1)
 */
double feshbach_bound_state_energy(double B, double B0, double delta,
                                   double a_bg, double mu);

/**
 * @brief Width of Feshbach resonance from molecular parameters.
 *
 * Δ = (∂E_c/∂B) / (∂(a_bg - a_c)/∂B)
 *
 * Simplified: Δ ≈ δμ ΔB where δμ is the magnetic moment difference
 * between open and closed channels, ΔB is the coupling strength.
 *
 * @param delta_mu     Magnetic moment difference [J/T or μ_B]
 * @param coupling_b   Coupling strength parameter [T]
 * @return             Resonance width Δ [T]
 *
 * Complexity: O(1)
 */
double feshbach_resonance_width(double delta_mu, double coupling_b);

/**
 * @brief Three-body recombination rate near a Feshbach resonance.
 *
 * L₃ ∝ a_s⁴ for large positive a_s (Efimov physics).
 *
 * @param a_s      Scattering length [m]
 * @param v_rel    Mean relative velocity [m/s]
 * @param mu       Reduced mass [kg]
 * @return         Recombination rate coefficient L₃ [m⁶/s]
 *
 * Reference: Esry, Greene, Burke, PRL 83, 1751 (1999)
 * Complexity: O(1)
 */
double feshbach_three_body_rate(double a_s, double v_rel, double mu);

/* L8: Shape resonance width estimate via WKB barrier penetration */
double shape_resonance_width_estimate(double E, double V0, double r_well,
                                      double r_barrier, double mu, int l);

/* L8: Overlapping two-resonance cross section (coupled Breit-Wigner) */
int overlapping_resonances_cross_section(cross_section_t *sigma,
                                          const resonance_params_t *res1,
                                          const resonance_params_t *res2,
                                          double coupling, double E, double k);

#endif /* RESONANCE_SCATTERING_H */
