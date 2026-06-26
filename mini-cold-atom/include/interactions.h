/**
 * interactions.h — Ultracold Interactions and Collision Physics
 *
 * Detailed structures for scattering theory, Feshbach resonances,
 * Efimov physics, and dipolar interactions beyond the basic
 * declarations in cold_atom.h.
 *
 * Reference: Chin et al., RMP 82, 1225 (2010)
 *            Braaten & Hammer, Phys. Rep. 428, 259 (2006)
 */

#ifndef INTERACTIONS_H
#define INTERACTIONS_H

#include "cold_atom.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Scattering Channel Descriptor
 * ================================================================ */

typedef struct {
    int    F1, mF1;           /** Hyperfine quantum numbers |F,mF⟩₁       */
    int    F2, mF2;           /** Hyperfine quantum numbers |F,mF⟩₂       */
    double a_bg;              /** Background scattering length [m]         */
    double C6;                /** van der Waals coefficient [J·m⁶]        */
    double r_vdW;             /** van der Waals length [m]                 */
    double r_eff;             /** Effective range [m]                     */
    char   symmetry;          /** 'b' = bosonic, 'f' = fermionic          */
} ScatteringChannel;

/** Initialize scattering channel for a given pair of atomic states */
void scattering_channel_init(ScatteringChannel *ch,
                             int F1, int mF1, int F2, int mF2,
                             double C6, double m);

/** Perturbative calculation of background scattering length
 *  from van der Waals tail using Gribakin-Flambaum formula:
 *  a_bg ≈ 0.478 r_vdW (1 - tan(Φ - π/8))
 */
double gribakin_flambaum_scattering_length(double r_vdW, double Phi);

/* ================================================================
 * L1: Feshbach Resonance Descriptor
 * ================================================================ */

typedef struct {
    double B0;                /** Resonance position [Gauss]              */
    double Delta;             /** Resonance width [Gauss]                  */
    double a_bg;              /** Background scattering length [m]         */
    double delta_mu;          /** Magnetic moment difference [μ_B]         */
    double s_res;             /** Resonance strength parameter             */
    char   type;              /** 'b' = broad, 'n' = narrow               */
    char   species[16];       /** Atomic species label                     */
    int    channel_open_F;    /** Open channel F quantum number            */
    int    channel_open_mF;   /** Open channel mF quantum number           */
} FeshbachResonance;

/** Initialize a Feshbach resonance from experimental parameters */
void feshbach_resonance_init(FeshbachResonance *fr, double B0,
                             double Delta, double a_bg, double delta_mu,
                             const char *species, int F, int mF);

/** Magnetic field for desired scattering length:
 *  Inverse of a(B): B(a) = B₀ + Δ · a_bg / (a_bg - a)
 */
double feshbach_inverse_field(double a_target, double B0, double Delta,
                              double a_bg);

/** Zero-crossing field: B where a(B) = 0
 *  B_zc = B₀ + Δ
 */
double feshbach_zero_crossing(double B0, double Delta);

/* ================================================================
 * L8: Efimov State Descriptor
 * ================================================================ */

typedef struct {
    double a_minus;           /** Scattering length at which Efimov state   */
                              /** merges with continuum (a < 0 side)       */
    double a_star;            /** Three-body parameter [m]                  */
    double eta_star;          /** Inelasticity parameter                    */
    int    n;                 /** Efimov state index (n=0,1,2,...)         */
    double E_binding;         /** Trimer binding energy [J]                 */
} EfimovState;

/** Efimov spectrum: E_n = E₀ exp(-2π n / s₀) */
void efimov_state_energy(EfimovState *ef, double E0, int n);

/** Efimov resonance positions (a < 0):
 *  a_n^(-) = a_minus · exp(π n / s₀)
 */
double efimov_resonance_position(double a_minus, int n);

/* ================================================================
 * L2: Dipolar Interaction Descriptor
 * ================================================================ */

typedef struct {
    double mu_magnetic;       /** Magnetic dipole moment [J/T]             */
    double mu_electric;       /** Electric dipole moment [C·m] (if induced)*/
    double epsilon_dd;        /** Dipolar interaction parameter ε_dd        */
    double a_dd;              /** Dipolar length a_dd = μ₀ μ² m / (12π ℏ²) */
    char   type;              /** 'm' = magnetic, 'e' = electric           */
} DipolarInteraction;

/** Initialize dipolar interaction parameters */
void dipolar_interaction_init(DipolarInteraction *di, double mu,
                              double m, double a_scat, char type);

/** Dipolar potential in momentum space:
 *  U_dd(k) = (μ₀ μ² / 3)(3 cos² θ_k - 1)
 */
double dipolar_potential_k_space(double k, double cos_theta_k,
                                 double mu_magnetic);

/** Stability threshold for a dipolar BEC:
 *  ε_dd < 1 → stable (contact dominates)
 *  ε_dd > 1 → unstable (dipolar attraction dominates along axis)
 *  ε_dd ≈ 1 → roton minimum appears
 */
int dipolar_bec_stability(double epsilon_dd);

/* ================================================================
 * L7: Collision Rate Calculator for Experimental Design
 * ================================================================ */

typedef struct {
    double n_peak;            /** Peak density [m⁻³]                       */
    double T;                 /** Temperature [K]                          */
    double elastic_rate;      /** Elastic collision rate [s⁻¹]            */
    double inelastic_rate;    /** Inelastic loss rate [s⁻¹]               */
    double thermalization_rate;/** Re-thermalization rate [s⁻¹]           */
    double tau_elastic;       /** Elastic collision time [s]               */
    double tau_inelastic;     /** Lifetime from inelastic collisions [s]   */
    double tau_total;         /** Total 1/e lifetime [s]                  */
} CollisionRates;

/** Compute all collision rates for an ultracold gas */
void collision_rates_compute(CollisionRates *cr, double n, double T,
                             double a_scat, double m, double K2,
                             double L3, int identical_bosons);

#ifdef __cplusplus
}
#endif

#endif /* INTERACTIONS_H */
