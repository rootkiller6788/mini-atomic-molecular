/**
 * collisions.c — Scattering Channels, Feshbach Parameters, Dipolar Physics
 *
 * Implements structures declared in interactions.h
 */

#include "cold_atom.h"
#include "interactions.h"
#include <stdio.h>
#include <string.h>

/* ================================================================
 * L1: Scattering Channel
 * ================================================================ */

void scattering_channel_init(ScatteringChannel *ch,
                             int F1, int mF1, int F2, int mF2,
                             double C6, double m) {
    ch->F1  = F1;
    ch->mF1 = mF1;
    ch->F2  = F2;
    ch->mF2 = mF2;
    ch->C6  = C6;
    ch->r_vdW = van_der_waals_length(m, C6);
    ch->symmetry = ((F1 + F2) % 2 == 0) ? 'b' : 'f';
    ch->a_bg = 0.478 * ch->r_vdW;  /* rough estimate */
    ch->r_eff = 2.79 * ch->r_vdW;  /* for vdW potential */
}

double gribakin_flambaum_scattering_length(double r_vdW, double Phi) {
    return 0.478 * r_vdW * (1.0 - tan(Phi - CA_PI / 8.0));
}

/* ================================================================
 * L1: Feshbach Resonance
 * ================================================================ */

void feshbach_resonance_init(FeshbachResonance *fr, double B0,
                             double Delta, double a_bg, double delta_mu,
                             const char *species, int F, int mF) {
    fr->B0 = B0;
    fr->Delta = Delta;
    fr->a_bg = a_bg;
    fr->delta_mu = delta_mu;
    strncpy(fr->species, species, 15);
    fr->species[15] = '\0';
    fr->channel_open_F = F;
    fr->channel_open_mF = mF;

    /* Classify as broad or narrow */
    double r_vdW = 82.0 * CA_A0;  /* Rb-87 default */
    double s_res = feshbach_resonance_strength(r_vdW, a_bg, Delta, delta_mu);
    fr->s_res = s_res;
    fr->type = (s_res > 1.0) ? 'b' : 'n';
}

double feshbach_inverse_field(double a_target, double B0, double Delta,
                              double a_bg) {
    if (fabs(a_target - a_bg) < 1e-20) return B0;  /* degenerate */
    return B0 + Delta * a_bg / (a_bg - a_target);
}

double feshbach_zero_crossing(double B0, double Delta) {
    return B0 + Delta;
}

/* ================================================================
 * L8: Efimov States
 * ================================================================ */

void efimov_state_energy(EfimovState *ef, double E0, int n) {
    ef->n = n;
    ef->E_binding = efimov_spectrum(n, E0);
}

double efimov_resonance_position(double a_minus, int n) {
    const double s0 = 1.00624;
    return a_minus * exp(CA_PI * n / s0);
}

/* ================================================================
 * L2: Dipolar Interaction
 * ================================================================ */

void dipolar_interaction_init(DipolarInteraction *di, double mu,
                              double m, double a_scat, char type) {
    di->type = type;
    if (type == 'm') {
        di->mu_magnetic = mu;
        di->mu_electric = 0.0;
    } else {
        di->mu_electric = mu;
        di->mu_magnetic = 0.0;
    }
    double mu_val = (type == 'm') ? di->mu_magnetic : di->mu_electric;
    /* a_dd = μ₀ μ² m / (12π ℏ²) */
    double prefactor = (type == 'm') ? CA_MU0 / (12.0 * CA_PI)
                      : 1.0 / (12.0 * CA_PI * CA_EPSILON0);
    di->a_dd = prefactor * mu_val * mu_val * m
             / (CA_HBAR * CA_HBAR);
    di->epsilon_dd = di->a_dd / a_scat;
}

double dipolar_potential_k_space(double k, double cos_theta_k,
                                 double mu_magnetic) {
    double prefactor = CA_MU0 * mu_magnetic * mu_magnetic / 3.0;
    return prefactor * (3.0 * cos_theta_k * cos_theta_k - 1.0);
}

int dipolar_bec_stability(double epsilon_dd) {
    if (epsilon_dd < 1.0) return 1;   /* stable */
    if (epsilon_dd > 1.0) return -1;  /* unstable (needs LHY correction) */
    return 0;                          /* marginal (roton) */
}

/* ================================================================
 * L7: Collision Rates
 * ================================================================ */

void collision_rates_compute(CollisionRates *cr, double n, double T,
                             double a_scat, double m, double K2,
                             double L3, int identical_bosons) {
    cr->n_peak = n;
    cr->T = T;

    double sigma = identical_bosons ? (8.0 * CA_PI * a_scat * a_scat)
                  : (4.0 * CA_PI * a_scat * a_scat);
    double v_mean = sqrt(8.0 * CA_KB * T / (CA_PI * m));

    cr->elastic_rate = n * sigma * v_mean;
    cr->inelastic_rate = K2 * n + L3 * n * n;
    cr->thermalization_rate = cr->elastic_rate / 2.7;

    cr->tau_elastic = 1.0 / (cr->elastic_rate + 1e-30);
    cr->tau_inelastic = 1.0 / (cr->inelastic_rate + 1e-30);
    cr->tau_total = 1.0 / ((1.0/cr->tau_elastic) + (1.0/cr->tau_inelastic));
}
