/**
 * spectroscopy_fluorescence.c ? Fluorescence and Phosphorescence
 *
 * Reference: Lakowicz (2006), Valeur (2002), F?rster (1948)
 */

#include "spectroscopy_fluorescence.h"
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Avogadro constant needed for FRET calculation */
#define SPEC_N_A 6.02214076e23  /* mol?? */

/* ============================================================
 * Fluorescence Lifetime and Quantum Yield
 * ============================================================ */

double fluorescence_lifetime(double k_r, double k_nr)
{
    /* ?_f = 1 / (k_r + k_nr)
     * Natural (radiative) lifetime: ?_r = 1 / k_r
     * Observed lifetime: ?_f ? ?_r (shorter if non-radiative decay) */
    double k_total = k_r + k_nr;
    if (k_total <= 0.0) return INFINITY;
    return 1.0 / k_total;
}

double fluorescence_quantum_yield(double k_r, double k_nr)
{
    /* ?_f = k_r / (k_r + k_nr)
     * ? number of emitted photons / number of absorbed photons
     *
     * For good fluorophores: ?_f ? 0.5 - 1.0
     *   Fluorescein in water: ?_f ? 0.92
     *   Rhodamine 6G: ?_f ? 0.95
     *   GFP: ?_f ? 0.79
     *   Tryptophan (protein): ?_f ? 0.13 */
    double k_total = k_r + k_nr;
    if (k_total <= 0.0) return 0.0;
    return k_r / k_total;
}

double fluorescence_intensity_decay(double I0, double t, double tau_f)
{
    /* I(t) = I_0 exp(-t / ?_f)
     * Single exponential decay (for homogeneous fluorophore population)
     *
     * Multi-exponential decays occur with heterogeneous environments
     * or multiple emitting species. */
    if (tau_f <= 0.0) return (t <= 0.0) ? I0 : 0.0;
    return I0 * exp(-t / tau_f);
}

double phosphorescence_lifetime(double k_p)
{
    /* ?_p = 1 / k_p
     * Phosphorescence lifetimes range from ?s to seconds.
     * The spin-forbidden T? ? S? transition gives very small k_p.
     *
     * Example: eosin in glycerol at 20?C: ?_p ~ 3 ms
     *          benzophenone at 77 K: ?_p ~ 6 ms
     *          ZnS:Cu phosphor: ?_p ~ minutes */
    if (k_p <= 0.0) return INFINITY;
    return 1.0 / k_p;
}

double phosphorescence_quantum_yield(double k_r, double k_nr, double k_isc,
                                      double k_p, double k_nr_T)
{
    /* ?_p = ?_isc ? ?_p,T
     *     = [k_isc/(k_r+k_nr+k_isc)] ? [k_p/(k_p+k_nr_T)]
     *
     * First factor: probability of ISC from S? to T?
     * Second factor: probability of radiative decay from T?
     *
     * ?_p is typically much smaller than ?_f because:
     * 1. ISC may be inefficient (k_isc ? k_r)
     * 2. T? has many non-radiative decay pathways */
    double k_S1_total = k_r + k_nr + k_isc;
    double k_T1_total = k_p + k_nr_T;

    if (k_S1_total <= 0.0 || k_T1_total <= 0.0) return 0.0;

    double phi_isc = k_isc / k_S1_total;
    double phi_p = k_p / k_T1_total;

    return phi_isc * phi_p;
}

/* ============================================================
 * Fluorescence Anisotropy ? Perrin Equation
 * ============================================================ */

double fluorescence_anisotropy(double I_parallel, double I_perp)
{
    /* r = (I_? - I_?) / (I_? + 2 I_?)
     *
     * r measures the depolarization of fluorescence.
     * r ? r_0 (fundamental anisotropy) when molecule is immobile.
     * r ? 0 when molecule rotates freely within the lifetime.
     *
     * I_total = I_? + 2 I_? (total fluorescence intensity) */
    double denom = I_parallel + 2.0 * I_perp;
    if (denom <= 0.0) return 0.0;
    return (I_parallel - I_perp) / denom;
}

double perrin_anisotropy(double r0, double tau_f, double theta)
{
    /* Perrin equation (1926):
     * r = r_0 / (1 + ?_f / ?)
     *
     * where ? = ? V / (k_B T) is the rotational correlation time.
     *
     * r_0 depends on the angle ? between absorption and emission
     * transition dipoles: r_0 = (2/5)(3cos?? - 1)/2
     * For randomly oriented dipoles: r_0 ? 0.4
     *
     * This formula is used to measure molecular weight and
     * binding of proteins (via fluorescence polarization assays). */
    if (theta <= 0.0) return 0.0;  /* infinitely fast rotation */
    return r0 / (1.0 + tau_f / theta);
}

double rotational_correlation_time(double eta, double V, double T)
{
    /* Stokes-Einstein-Debye relation:
     * ? = ? V / (k_B T)
     *
     * For a spherical molecule: V = (4/3)? r_h?
     * where r_h = hydrodynamic radius.
     *
     * For proteins in water at 20?C:
     *   ? = 1.0 ? 10?? Pa?s
     *   r_h ? 2-5 nm ? ? ? 5-80 ns
     *
     * This is well-matched to fluorescence lifetimes (1-100 ns),
     * making anisotropy a powerful probe of molecular size. */
    return eta * V / (SPEC_K_B * T);
}

/* ============================================================
 * FRET ? F?rster Resonance Energy Transfer
 *
 * Key insight: FRET efficiency E ? 1/r?, making it exquisitely
 * sensitive to distance in the 1-10 nm range (the "spectroscopic
 * ruler" ? Stryer & Haugland, 1967).
 *
 * R? (F?rster radius) depends on:
 *   1. Spectral overlap J(?) between donor emission and acceptor
 *      absorption.
 *   2. Donor quantum yield ?_D.
 *   3. Orientation factor ?? between donor and acceptor dipoles.
 *   4. Refractive index n of the medium.
 *
 * R?? = (9000 ln(10) ?? ?_D) / (128 ?? n? N_A) ? J(?)
 *      ? 8.79 ? 10??? ? ?? ?_D n?? ? J(?) [in m?]
 *
 * R? is typically 2-8 nm for organic dye pairs.
 * ============================================================ */

double fret_efficiency(double r, double R0)
{
    /* E = 1 / (1 + (r/R?)?)
     *
     * When r = R?: E = 0.5 (50% transfer efficiency)
     * When r = 0.5 R?: E ? 0.985
     * When r = 2 R?: E ? 0.015 */
    double r_r0 = r / R0;
    double r6 = r_r0 * r_r0;
    r6 = r6 * r6 * r6;
    return 1.0 / (1.0 + r6);
}

double fret_foerster_radius(double kappa2, double Phi_D,
                             double J_overlap, double n_refractive)
{
    /* R?? [m?] = (9000 ln(10) ?? ?_D J) / (128 ?? n? N_A)
     *
     * J_overlap in [M?? cm?? nm?]
     * Conversion: 1 M?? cm?? nm? = 10?? m?/mol ? 10?? m/cm
     *              ? (10??)? nm? = 10??? m?/mol
     * Actually: nm? ? m?: ?10???
     *           cm?? ? m??: ?100
     *           M?? ? m?/mol: ?10??
     * J [m?/mol] = J [M?? cm?? nm?] ? 10?? ? 100 ? 10???
     *             = J [M?? cm?? nm?] ? 10???
     *
     * Wait, let me use the conventional formula with proper units.
     * Return R? in [m]. */

    double ln10 = log(10.0);  /* ? 2.302585 */
    double pi5 = M_PI * M_PI * M_PI * M_PI * M_PI;  /* ?? */
    double n4 = n_refractive * n_refractive;
    n4 = n4 * n4;

    /* J_overlap in M?? cm?? nm?
     * Convert to m?/mol:
     *   nm? ? m?: ?10???
     *   cm?? ? m??: ?10?
     *   M?? ? m?/mol: ?10??
     *   Total: ?10??? */
    double J_SI = J_overlap * 1e-37;

    double R0_6 = (9000.0 * ln10 * kappa2 * Phi_D * J_SI)
                  / (128.0 * pi5 * n4 * SPEC_N_A);

    if (R0_6 <= 0.0) return 0.0;
    return pow(R0_6, 1.0/6.0);
}

double fret_distance_from_efficiency(double E, double R0)
{
    /* r = R? * ((1-E)/E)^(1/6)
     * At E = 0.5: r = R? (definition of F?rster radius)
     * This is used to measure protein conformational changes,
     * DNA hybridization, and membrane fusion events. */
    if (E <= 0.0 || E >= 1.0) return INFINITY;
    double ratio = (1.0 - E) / E;
    return R0 * pow(ratio, 1.0/6.0);
}

/* ============================================================
 * Spectral Overlap Integral J(?)
 *
 * J = ? f_D(?) ?_A(?) ?? d?
 *
 * f_D(?): donor emission spectrum, normalized: ? f_D d? = 1
 * ?_A(?): acceptor molar extinction coefficient [M?? cm??]
 * ?: wavelength [nm]
 *
 * Numerical integration via trapezoidal rule.
 * ============================================================ */

double spectral_overlap_integral(const double *f_D, const double *eps_A,
                                  const double *lambda, int n_points)
{
    if (n_points < 2) return 0.0;

    double integral = 0.0;

    for (int i = 0; i < n_points - 1; i++) {
        double lam_i = lambda[i];
        double lam_next = lambda[i + 1];
        double lam_avg = 0.5 * (lam_i + lam_next);

        /* ?? factor */
        double lam4 = lam_avg * lam_avg;
        lam4 *= lam4;

        /* Trapezoidal rule for integrand f_D * ?_A * ?? */
        double f_i = f_D[i] * eps_A[i] * (lam_i * lam_i * lam_i * lam_i);
        double f_next = f_D[i + 1] * eps_A[i + 1]
                        * (lam_next * lam_next * lam_next * lam_next);
        double dlam = lam_next - lam_i;

        integral += 0.5 * (f_i + f_next) * dlam;
    }

    return integral;
}

/* ============================================================
 * Stern-Volmer Quenching Analysis
 * ============================================================ */

double stern_volmer_dynamic(double k_q, double tau0, double Q_conc)
{
    /* I?/I = 1 + k_q ?? [Q] = 1 + K_SV [Q]
     *
     * Dynamic (collisional) quenching:
     * - Lifetime decreases: ??/? = I?/I
     * - Diffusion-controlled limit: k_q ? 10?? M?? s??
     *
     * The linear Stern-Volmer plot (I?/I vs [Q]) gives K_SV
     * from the slope. */
    return 1.0 + k_q * tau0 * Q_conc;
}

double stern_volmer_static(double K_S, double Q_conc)
{
    /* I?/I = 1 + K_S [Q]
     *
     * Static quenching (ground-state complex formation):
     * - Lifetime unchanged (complex is non-fluorescent)
     * - Distinguishable from dynamic by lifetime measurements. */
    return 1.0 + K_S * Q_conc;
}

double stern_volmer_combined(double k_q, double tau0, double K_S,
                              double Q_conc)
{
    /* I?/I = (1 + K_SV [Q])(1 + K_S [Q])
     *
     * With both static and dynamic quenching present:
     * - Plot curves upward (positive deviation from linear)
     * - Lifetime: ??/? = 1 + K_SV [Q] (dynamic only)
     * - Intensity: I?/I = (1 + K_SV [Q])(1 + K_S [Q])
     *
     * Ref: Eftink & Ghiron, Anal. Biochem. 114, 199 (1981) */
    double dynamic_term = 1.0 + k_q * tau0 * Q_conc;
    double static_term  = 1.0 + K_S * Q_conc;
    return dynamic_term * static_term;
}

double quenching_rate_from_sv(double slope, double tau0)
{
    /* k_q = slope / ??
     * From Stern-Volmer: slope = K_SV = k_q ?? */
    if (tau0 <= 0.0) return INFINITY;
    return slope / tau0;
}

/* ============================================================
 * FLIM Phasor Analysis
 * ============================================================ */

double flim_phasor_g(double omega, double tau)
{
    /* g = 1 / (1 + (??)?)
     * Real part of the Fourier transform of exp(-t/?) at ? */
    double omega_tau = omega * tau;
    return 1.0 / (1.0 + omega_tau * omega_tau);
}

double flim_phasor_s(double omega, double tau)
{
    /* s = ?? / (1 + (??)?)
     * Imaginary part of the Fourier transform */
    double omega_tau = omega * tau;
    return omega_tau / (1.0 + omega_tau * omega_tau);
}

double flim_lifetime_from_phasor(double g, double s, double omega)
{
    /* ? = s / (g ?)
     * From g = 1/(1+????) and s = ??/(1+????)
     * ? s/g = ?? ? ? = s/(g?) */
    if (g <= 0.0 || omega <= 0.0) return INFINITY;
    return s / (g * omega);
}

/* ============================================================
 * Two-Photon Absorption (G?ppert-Mayer, 1931)
 * ============================================================ */

double two_photon_absorption_rate(double sigma_2_GM, double I_intensity,
                                  double nu, double N)
{
    /* Rate per unit volume [s?? m??]:
     *
     * R = (1/2) N ?? (I/??)?
     *
     * The factor 1/2 accounts for the indistinguishability
     * of the two photons.
     *
     * ?? in G?ppert-Mayer units: 1 GM = 10??? cm? s photon??
     *   = 10??? m? s photon??
     *
     * I/?? = photon flux per unit area [photons s?? m??]
     *
     * Typical ??: 10-1000 GM for common dyes
     *   Fluorescein: ~30 GM at 780 nm
     *   Rhodamine B: ~210 GM at 840 nm
     *   GFP: ~40 GM at 920 nm */
    double sigma_2_SI = sigma_2_GM * 1e-58;  /* SI: m? s photon?? */
    double photon_flux = I_intensity / (SPEC_H_PLANCK * nu);

    return 0.5 * N * sigma_2_SI * photon_flux * photon_flux;
}

double two_photon_fluorescence_intensity(double I_exc, double const_factor)
{
    /* I_flu ? I_exc?
     * The quadratic dependence is the hallmark of two-photon
     * absorption ? used to confirm the process.
     *
     * const_factor: includes ??, fluorophore concentration,
     *               detection efficiency, geometry, etc. */
    return const_factor * I_exc * I_exc;
}
