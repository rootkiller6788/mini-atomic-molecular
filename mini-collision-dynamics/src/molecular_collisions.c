/**
 * @file    molecular_collisions.c
 * @brief   Molecular collision processes — Penning ionization, Langevin
 *          capture, charge exchange, rotational/vibrational excitation
 *
 * Knowledge coverage:
 *   L6: Penning ionization, Langevin capture, charge exchange
 *   L7: Interstellar chemistry rates, cold molecule formation
 *   L8: Nonadiabatic transitions, Demkov model
 *
 * References:
 *   - Hasted, "Physics of Atomic Collisions", 2nd ed. (1972)
 *   - Levine, "Molecular Reaction Dynamics" (2005)
 *   - Smith, "Ion-Atom Collisions" (1989)
 *   - MIT 8.421 Atomic and Optical Physics I
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "../include/collision_dynamics.h"
#include "../include/molecular_collisions.h"

/* ==========================================================================
 * L6: Penning Ionization
 * ==========================================================================
 *
 * A* + B → A + B⁺ + e⁻
 *
 * Mechanism: When excited atom A* (with excitation energy E_A*)
 * approaches B, if E_A* exceeds the ionization potential I_B,
 * autoionization can occur via exchange interaction:
 *
 *   Γ(R) = Γ₀ exp(-R/ρ)
 *
 * where Γ₀ is the autoionization width at zero separation and
 * ρ is the exponential range parameter (~ 0.05-0.1 nm).
 */

double penning_ionization_rate(double n_A_star, double n_B,
                               double sigma, double v_rel)
{
    if (n_A_star < 0.0 || n_B < 0.0 || sigma < 0.0 || v_rel < 0.0)
        return 0.0;
    return n_A_star * n_B * sigma * v_rel;
}

double penning_cross_section_exchange(double E, double mu,
                                      double Gamma0, double rho)
{
    if (E <= 0.0 || mu <= 0.0 || Gamma0 <= 0.0 || rho <= 0.0)
        return 0.0;

    double v_rel = sqrt(2.0 * E / mu);
    double arg = Gamma0 / (COLLISION_HBAR * v_rel * rho);

    /* σ_P = (π/2) ρ² [ln(Γ₀/(ħ v_rel ρ))]² */
    if (arg <= 1.0) return 0.0;  /* below threshold */

    double ln_arg = log(arg);
    return (M_PI / 2.0) * rho * rho * ln_arg * ln_arg;
}

/* ==========================================================================
 * L6: Thermally Averaged Penning Rate Constant
 * ==========================================================================
 *
 * k_P(T) = ∫₀^∞ σ_P(v) v f_MB(v) dv
 *
 * where f_MB(v) = 4π (μ/(2π k_B T))^{3/2} v² exp(-μ v²/(2 k_B T))
 * is the Maxwell-Boltzmann speed distribution.
 *
 * Using the substitution x = μ v²/(2 k_B T):
 *   k_P(T) = √(8 k_B T/(π μ)) ∫₀^∞ x σ_P(x k_B T) exp(-x) dx
 *
 * Evaluated via Gauss-Laguerre quadrature (3-point).
 */

double penning_rate_constant_thermal(double T, double mu,
                                     double Gamma0, double rho)
{
    if (T <= 0.0 || mu <= 0.0) return 0.0;

    /* 3-point Gauss-Laguerre nodes and weights */
    static const double x_glag[3] = {
        0.415774556783, 2.294280360279, 6.289945082937
    };
    static const double w_glag[3] = {
        0.711093009929, 0.278517733569, 0.0103892565016
    };

    double k_B_T = COLLISION_KB * T;
    double sum = 0.0;

    for (int i = 0; i < 3; i++) {
        double E_i = x_glag[i] * k_B_T;
        double sigma = penning_cross_section_exchange(E_i, mu, Gamma0, rho);
        double v_i = sqrt(2.0 * E_i / mu);
        sum += w_glag[i] * sigma * v_i;
    }

    return sum;
}

/* ==========================================================================
 * L6: Langevin Capture Model
 * ==========================================================================
 *
 * For ion-molecule collisions, the long-range polarization potential
 * dominates the interaction:
 *
 *   V(R) = -α_pol / (2R⁴)
 *
 * where α_pol = α e² / (4π ε₀).
 *
 * The effective potential including the centrifugal term is:
 *   V_eff(R) = -α_pol/(2R⁴) + L²/(2μ R²)
 *
 * The centrifugal barrier height determines whether capture occurs.
 * The classical Langevin rate constant is:
 *
 *   k_L = 2π √(α_pol / μ)
 *
 * which is independent of temperature — the hallmark of
 * barrierless exothermic ion-molecule reactions.
 */

double langevin_capture_rate(double alpha_pol, double mu)
{
    if (alpha_pol <= 0.0 || mu <= 0.0) return 0.0;
    return 2.0 * M_PI * sqrt(alpha_pol / mu);
}

double langevin_cross_section(double E, double alpha_pol)
{
    if (E <= 0.0 || alpha_pol <= 0.0) return 0.0;
    return M_PI * sqrt(2.0 * alpha_pol / E);
}

double langevin_critical_impact_parameter(double E, double alpha_pol)
{
    if (E <= 0.0 || alpha_pol <= 0.0) return 0.0;
    return pow(4.0 * alpha_pol / E, 0.25);
}

/* ==========================================================================
 * L7: Quantum-Corrected Langevin Rate (Ultracold Regime)
 * ==========================================================================
 *
 * When the de Broglie wavelength becomes comparable to the critical
 * impact parameter, the classical Langevin formula overestimates
 * the rate.  The quantum correction from the Wigner threshold law
 * for s-wave dominated collisions gives:
 *
 *   k_L^Q(T) = k_L^C · (T/T_Q)^{1/2}   for T ≪ T_Q
 *
 * where T_Q = ħ²/(2μ k_B b_c²) is the quantum threshold temperature.
 *
 * Interpolation formula (quantum + classical):
 *   k_L(T) = k_L^C / √(1 + T_Q/T)
 */

double langevin_rate_thermal_quantum(double T, double alpha_pol, double mu)
{
    double k_L_classical = langevin_capture_rate(alpha_pol, mu);

    if (T <= 0.0 || mu <= 0.0) return k_L_classical;

    /* Estimate the quantum threshold energy */
    double b_c_thermal = langevin_critical_impact_parameter(
        COLLISION_KB * T, alpha_pol);
    double T_Q = COLLISION_HBAR * COLLISION_HBAR
                 / (2.0 * mu * COLLISION_KB * b_c_thermal * b_c_thermal);

    return k_L_classical / sqrt(1.0 + T_Q / T);
}

/* ==========================================================================
 * L6: Resonant Charge Exchange — Firsov Model
 * ==========================================================================
 *
 * For symmetric charge exchange A⁺ + A → A + A⁺:
 *   σ_CE = π a₀² [f₀ - f₁ ln(E/E₀)]²
 *
 * The ln(E) dependence comes from the phase integral between
 * gerade and ungerade molecular potentials at large separations.
 * Typical values: f₀ ≈ 20-30, f₁ ≈ 1-2 for noble gas ions.
 */

double charge_exchange_firsov(double E, double E0, double f0, double f1)
{
    if (E <= 0.0 || E0 <= 0.0) return 0.0;
    double lnE = log(E / E0);
    double bracket = f0 - f1 * lnE;
    if (bracket < 0.0) bracket = 0.0;
    return M_PI * COLLISION_A0 * COLLISION_A0 * bracket * bracket;
}

/* ==========================================================================
 * L6: Rapp-Francis Resonant Charge Exchange
 * ==========================================================================
 *
 * Rapp & Francis (1962) developed an impact-parameter method
 * for resonant charge exchange.  The cross section is:
 *
 *   σ_CE = (π/2) b_0²
 *
 * where b_0 is defined by the phase condition:
 *   ∫₀^{b_0} 2πb db sin²[∫ (ΔE(R)/ħ v_R) dZ] = π b_0²/2
 *
 * Simplified result for the exponential gap model:
 *   ΔE(R) = A exp(-λR)
 *   σ_CE ≈ (π/2) (1/λ²) [ln(A/ħ λ v)]²
 */

double charge_exchange_rapp_francis(double E, double ionization_potential,
                                    double mu)
{
    if (E <= 0.0 || ionization_potential <= 0.0 || mu <= 0.0)
        return 0.0;

    double v_rel = sqrt(2.0 * E / mu);

    /* Estimate A and λ from ionization potential:
     * The exchange splitting at the equilibrium separation
     * scales with the ionization potential. */
    double lambda = sqrt(2.0 * mu * ionization_potential) / COLLISION_HBAR;
    double A = ionization_potential * 2.0;  /* typical: splitting ~ 2 × I.P. */

    /* The characteristic impact parameter b_0 satisfies:
     * (π/2) ∫_{b_0}^{∞} [ΔE(R)/(ħ v)] dR ≈ π/2
     *
     * For exponential ΔE, the phase integral simplifies to:
     * φ(b) = A K_0(λ b) / (ħ v λ)
     * where K_0 is the modified Bessel function.
     *
     * We approximate by: b_0 ≈ (1/λ) ln(A/(ħ λ v))
     */

    double arg = A / (COLLISION_HBAR * lambda * v_rel);
    if (arg <= 1.0) arg = 1.001;  /* minimum for ln > 0 */

    double b_0 = log(arg) / lambda;
    return (M_PI / 2.0) * b_0 * b_0;
}

/* ==========================================================================
 * L8: Non-Resonant Charge Exchange — Demkov Model
 * ==========================================================================
 *
 * For A⁺ + B → A + B⁺ with energy defect ΔE = I_A - I_B ≠ 0,
 * the Demkov model predicts a maximum cross section when:
 *
 *   a ΔE / (ħ v) ≈ 1    (Massey adiabatic criterion)
 *
 * where a is the characteristic length of the exchange interaction.
 *
 * The two-state Landau-Zener transition probability at the crossing
 * is P_LZ = exp(-2π H_{12}² / (ħ v ΔF)), where ΔF is the difference
 * in slopes of the diabatic potentials.
 *
 * Demkov's formula for exponential coupling:
 *   σ = (π a²/2) [ln(2H_{12}/(ħ v a))]²
 */

double charge_exchange_demkov(double E, double delta_E, double mu, double a)
{
    if (E <= 0.0 || mu <= 0.0 || a <= 0.0) return 0.0;

    double v_rel = sqrt(2.0 * E / mu);

    /* Massey parameter: ξ = a |ΔE| / (ħ v) */
    double massey = a * fabs(delta_E) / (COLLISION_HBAR * v_rel);

    /* Demkov cross section peaks near ξ ≈ 1 and falls off as
     * exp(-2ξ) for ξ > 1 (adiabatic) and as 1/ξ² for ξ < 1 (sudden). */
    double sigma_max = M_PI * a * a * 0.5;
    double sigma;

    if (massey < 1.0) {
        /* Sudden regime: transition probability ≈ 1 */
        sigma = sigma_max;
    } else {
        /* Adiabatic regime: exponential suppression */
        sigma = sigma_max * exp(-2.0 * (massey - 1.0));
    }

    return sigma;
}

/* ==========================================================================
 * L2: Two-Body Collision Rate Density
 * ========================================================================== */

double two_body_collision_rate(double n_A, double n_B,
                               double sigma, double v_rel)
{
    if (n_A < 0.0 || n_B < 0.0 || sigma < 0.0 || v_rel < 0.0)
        return 0.0;
    return n_A * n_B * sigma * v_rel;
}

/* ==========================================================================
 * L5: Thermal Rate Coefficient — Maxwell-Boltzmann Average
 * ==========================================================================
 *
 * k(T) = (1/k_B T)² √(8/(π μ k_B T)) ∫₀^∞ E σ(E) exp(-E/k_B T) dE
 *
 * Evaluated via Gauss-Laguerre quadrature.
 */

double thermal_rate_coefficient(double T, double mu,
                                double (*sigma_fn)(double E, const void *params),
                                const void *sigma_params, int n_quad)
{
    if (T <= 0.0 || mu <= 0.0 || sigma_fn == NULL || n_quad < 2)
        return 0.0;

    if (n_quad > 10) n_quad = 10;  /* keep it manageable */

    /* Gauss-Laguerre quadrature weights for n up to 10.
     * Precomputed for n = 2, 3, 4, 5, 6. */
    static const double x_lag[10] = {
        0.137793470540,  0.729454549503,  1.808342901740,  3.401433697855,
        5.552496140064,  8.330152746764, 11.843785837900, 16.279257831378,
       21.996585811981, 29.920697012274
    };
    static const double w_lag[10] = {
        0.308441115765,  0.401119929155,  0.218068287612,  0.062087456282,
        0.009501516872,  0.000753008373,  0.000028259221, 4.249313985e-7,
        1.839564823e-9, 9.911827219e-13
    };

    double k_B_T = COLLISION_KB * T;
    double prefactor = sqrt(8.0 / (M_PI * mu * k_B_T));
    double sum = 0.0;

    for (int i = 0; i < n_quad && i < 10; i++) {
        double E_i = x_lag[i] * k_B_T;
        double sigma = sigma_fn(E_i, sigma_params);
        sum += w_lag[i] * sigma * E_i;
    }

    return prefactor * sum / k_B_T;
}

/* ==========================================================================
 * L7: Rotational Excitation Cross Section — IOS Approximation
 * ==========================================================================
 *
 * The infinite-order sudden (IOS) approximation simplifies
 * rotational scattering by assuming the molecule does not rotate
 * during the collision (sudden limit).  The cross section for
 * j → j' is:
 *
 *   σ(j→j') = (4π/k²) (2j'+1)
 *              Σ_L |⟨j' L 0 0|j L 0 0⟩|² sin²(δ_L)
 *
 * where ⟨...⟩ are Clebsch-Gordan coefficients.
 *
 * For simplicity, this implements the IOS using the
 * "angular momentum recoupling" form.
 */

double rotational_excitation_ios(int j_initial, int j_final,
                                 double B_rot,
                                 const collision_params_t *params)
{
    if (params == NULL || j_initial < 0 || j_final < 0 || B_rot < 0.0)
        return 0.0;

    /* Placeholder: full IOS requires Clebsch-Gordan coefficients
     * and an angular momentum sum.  This returns the energy-gap
     * scaled cross section based on the phase shift set.
     *
     * For a rotor with rotational constant B_rot:
     *   ΔE = B_rot [j_final(j_final+1) - j_initial(j_initial+1)]
     */

    double delta_E = B_rot * (
        (double)(j_final * (j_final + 1))
      - (double)(j_initial * (j_initial + 1)));

    /* Energy-dependent cross section: roughly σ ~ π b² where
     * b is the impact parameter for which the collision time
     * matches the rotational period. */
    double collision_time_scale = COLLISION_HBAR / fabs(delta_E + 1e-30);
    double v_rel = params->relative_velocity;
    double b_eff = v_rel * collision_time_scale;

    return M_PI * b_eff * b_eff;
}

/* ==========================================================================
 * L7: Vibrational Relaxation — Landau-Teller Model
 * ==========================================================================
 *
 * The Landau-Teller model for V-T (vibration-translation) energy
 * transfer gives the rate for v = 1 → 0 relaxation:
 *
 *   k_{1→0}(T) ∝ exp[-3(θ_v/T)^{1/3}]
 *
 * where θ_v = ħω/k_B is the characteristic vibrational temperature.
 *
 * The physical mechanism: an exponentially repulsive interaction
 * couples translation to vibration most efficiently when the
 * collision time matches the vibrational period (adiabatic limit).
 */

double vibrational_relaxation_landau_teller(double T, double omega_vib,
                                            double mu, double well_depth,
                                            double range_param)
{
    (void)well_depth;
    if (T <= 0.0 || omega_vib <= 0.0 || mu <= 0.0) return 0.0;

    double theta_v = COLLISION_HBAR * omega_vib / COLLISION_KB;
    double exponent = -3.0 * pow(theta_v / T, 1.0 / 3.0);

    /* Prefactor from SSH (Schwartz-Slawsky-Herzfeld) theory:
     * k_{1→0} ≈ (v̄ σ_hs) · (4π² μ ω a²/ħ)² · exp(...) */
    double v_bar = sqrt(8.0 * COLLISION_KB * T / (M_PI * mu));
    double sigma_hs = M_PI * range_param * range_param;
    double prefactor = v_bar * sigma_hs;

    /* Coupling strength from the repulsive wall */
    double coupling = 2.0 * M_PI * M_PI * mu * omega_vib
                      * range_param * range_param / COLLISION_HBAR;

    return prefactor * coupling * coupling * exp(exponent);
}
