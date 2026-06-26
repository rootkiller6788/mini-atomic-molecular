/**
 * spectroscopy_fluorescence.h ? Fluorescence and Phosphorescence Spectroscopy
 *
 * Covers: L1 (Jablonski diagram, lifetime, quantum yield, Kasha's rule),
 *         L2 (FRET, quenching, anisotropy),
 *         L4 (rate equations, Stern-Volmer),
 *         L6 (canonical systems: fluorescein, tryptophan),
 *         L7 (applications: lifetime imaging, FRET biosensors)
 *
 * Reference: Lakowicz "Principles of Fluorescence Spectroscopy" (2006)
 *            Valeur "Molecular Fluorescence" (2002)
 *            F?rster, Ann. Physik 437, 55 (1948) ? FRET
 */

#ifndef SPECTROSCOPY_FLUORESCENCE_H
#define SPECTROSCOPY_FLUORESCENCE_H

#include "spectroscopy_core.h"

/* ============================================================
 * L1: Jablonski Diagram ? Photophysical Processes
 *
 * S_0: ground singlet
 * S_1, S_2: excited singlet states
 * T_1: lowest triplet state
 *
 * Processes:
 *   Absorption: S_0 + h? ? S_n (10^-15 s)
 *   Internal Conversion (IC): S_n ? S_1 (10^-12 s, non-radiative)
 *   Vibrational Relaxation (VR): within same electronic state (10^-12 s)
 *   Fluorescence: S_1 ? S_0 + h? (10^-9 to 10^-7 s)
 *   Intersystem Crossing (ISC): S_1 ? T_1 (10^-10 to 10^-8 s)
 *   Phosphorescence: T_1 ? S_0 + h? (10^-6 to 10^2 s)
 *
 * Kasha's Rule (1950): fluorescence occurs predominantly from
 *   the lowest vibrational level of the first excited singlet state S_1.
 * ============================================================ */

/**
 * fluorescence_lifetime ? ?_f = 1 / (k_r + k_nr)
 * k_r: radiative decay rate [s^-1]
 * k_nr: non-radiative decay rate [s^-1]
 */
double fluorescence_lifetime(double k_r, double k_nr);

/**
 * fluorescence_quantum_yield ? ?_f = k_r / (k_r + k_nr)
 */
double fluorescence_quantum_yield(double k_r, double k_nr);

/**
 * fluorescence_intensity_decay ? I(t) = I_0 * exp(-t / ?_f)
 * I0: initial intensity
 * t: time [s]
 * tau_f: fluorescence lifetime [s]
 */
double fluorescence_intensity_decay(double I0, double t, double tau_f);

/**
 * phosphorescence_lifetime ? ?_p = 1 / k_p (triplet?singlet rate)
 * k_p: phosphorescence rate [s^-1] (very slow, spin-forbidden)
 */
double phosphorescence_lifetime(double k_p);

/**
 * phosphorescence_quantum_yield ? ?_p = (k_isc / (k_r+k_nr+k_isc))
 *                                     * (k_p / (k_p + k_nr_T))
 * k_r, k_nr: S_1 radiative/non-radiative rates
 * k_isc: intersystem crossing rate S_1?T_1
 * k_p: phosphorescence rate T_1?S_0
 * k_nr_T: non-radiative decay from T_1
 */
double phosphorescence_quantum_yield(double k_r, double k_nr, double k_isc,
                                      double k_p, double k_nr_T);

/**
 * fluorescence_anisotropy ? steady-state anisotropy
 * r = (I_? - I_?) / (I_? + 2 I_?)
 * I_parallel: intensity with polarizer parallel to excitation
 * I_perp: intensity with polarizer perpendicular
 */
double fluorescence_anisotropy(double I_parallel, double I_perp);

/**
 * perrin_equation ? anisotropy vs rotational correlation time
 * r = r_0 / (1 + ?_f / ?)
 * r_0: fundamental anisotropy (depends on angle between absorption
 *      and emission dipoles, typically 0.4)
 * tau_f: fluorescence lifetime [s]
 * theta: rotational correlation time [s] = ? V / (k_B T)
 *
 * Used to measure molecular size / protein binding.
 */
double perrin_anisotropy(double r0, double tau_f, double theta);

/**
 * rotational_correlation_time ? ? = ? V / (k_B T)
 * eta: viscosity [Pa?s]
 * V: molecular hydrodynamic volume [m^3]
 * T: temperature [K]
 */
double rotational_correlation_time(double eta, double V, double T);

/* ============================================================
 * L2: FRET ? F?rster Resonance Energy Transfer
 *
 * Non-radiative energy transfer from donor D* to acceptor A:
 *   D* + A ? D + A*
 *
 * Efficiency: E = 1 / (1 + (r/R_0)^6)
 *   where r = D-A distance
 *   R_0 = F?rster radius (distance at which E = 0.5)
 *
 * R_0^6 = (9000 ln(10) ?^2 ?_D J) / (128 ?^5 n^4 N_A)
 *   ?^2 = orientation factor (typically 2/3 for random)
 *   ?_D = donor quantum yield
 *   J = spectral overlap integral [M^-1 cm^-1 nm^4]
 *   n = refractive index
 *   N_A = Avogadro's number
 *
 * Ref: F?rster, Ann. Physik 437, 55 (1948)
 *      Stryer & Haugland, PNAS 58, 719 (1967) ? "spectroscopic ruler"
 * ============================================================ */

/**
 * fret_efficiency ? energy transfer efficiency
 * r: donor-acceptor distance [m]
 * R0: F?rster radius [m]
 */
double fret_efficiency(double r, double R0);

/**
 * fret_foerster_radius ? R_0 [m] from spectral parameters
 * kappa2: orientation factor (2/3 for isotropic)
 * Phi_D: donor quantum yield
 * J_overlap: spectral overlap integral [M^-1 cm^-1 nm^4]
 * n_refractive: refractive index of medium
 */
double fret_foerster_radius(double kappa2, double Phi_D,
                             double J_overlap, double n_refractive);

/**
 * fret_distance_from_efficiency ? measure distance from E
 * r = R_0 * ((1-E)/E)^(1/6)
 */
double fret_distance_from_efficiency(double E, double R0);

/**
 * spectral_overlap_integral ? J(?) [M^-1 cm^-1 nm^4]
 * f_D: donor emission spectrum (normalized, ?f_D d? = 1)
 * eps_A: acceptor extinction coefficient [M^-1 cm^-1]
 * lambda: wavelength grid [nm]
 * n_points: number of wavelengths
 *
 * J = ? f_D(?) ?_A(?) ?^4 d? (trapezoidal rule)
 */
double spectral_overlap_integral(const double *f_D, const double *eps_A,
                                  const double *lambda, int n_points);

/* ============================================================
 * L2/L4: Quenching ? Stern-Volmer Analysis
 *
 * Collisional (dynamic) quenching:
 *   I_0 / I = 1 + K_SV [Q] = 1 + k_q ?_0 [Q]
 *
 * Static quenching (ground-state complex):
 *   I_0 / I = 1 + K_S [Q]
 *
 * Combined:
 *   I_0 / I = (1 + K_SV [Q])(1 + K_S [Q])
 *
 * Ref: Stern & Volmer, Phys. Z. 20, 183 (1919)
 * ============================================================ */

/**
 * stern_volmer_dynamic ? I_0/I = 1 + k_q ?_0 [Q]
 * k_q: bimolecular quenching constant [M^-1 s^-1]
 * tau0: lifetime without quencher [s]
 * Q_conc: quencher concentration [M]
 */
double stern_volmer_dynamic(double k_q, double tau0, double Q_conc);

/**
 * stern_volmer_static ? I_0/I = 1 + K_S [Q]
 * K_S: association constant [M^-1]
 * Q_conc: quencher concentration [M]
 */
double stern_volmer_static(double K_S, double Q_conc);

/**
 * stern_volmer_combined ? combined static + dynamic quenching
 */
double stern_volmer_combined(double k_q, double tau0, double K_S,
                              double Q_conc);

/**
 * quenching_rate_from_sv ? extract k_q from SV plot slope
 * slope: d(I_0/I)/d[Q]
 * tau0: unquenched lifetime
 */
double quenching_rate_from_sv(double slope, double tau0);

/* ============================================================
 * L7: Fluorescence Lifetime Imaging (FLIM)
 *
 * Phasor approach: each pixel's decay is Fourier-transformed:
 *   g = ? I(t) cos(?t) dt / ? I(t) dt
 *   s = ? I(t) sin(?t) dt / ? I(t) dt
 *
 * For single exponential: (g, s) lie on universal semicircle
 *   g = 1/(1 + (??)^2), s = ??/(1 + (??)^2)
 *   ? (g - 1/2)^2 + s^2 = (1/2)^2
 *
 * Ref: Digman et al., Biophys. J. 94, L14 (2008)
 * ============================================================ */

/**
 * flim_phasor_g ? g coordinate for single exponential decay
 * omega: modulation frequency [rad/s]
 * tau: lifetime [s]
 */
double flim_phasor_g(double omega, double tau);

/**
 * flim_phasor_s ? s coordinate for single exponential decay
 */
double flim_phasor_s(double omega, double tau);

/**
 * flim_lifetime_from_phasor ? ? from (g,s) coordinates
 */
double flim_lifetime_from_phasor(double g, double s, double omega);

/* ============================================================
 * L1: Two-Photon Absorption
 *
 * Simultaneous absorption of two photons:
 *   Rate ? I^2 (quadratic intensity dependence)
 *   Cross-section in GM (G?ppert-Mayer): 1 GM = 10^-50 cm^4 s photon^-1
 *
 * Ref: G?ppert-Mayer, Ann. Physik 401, 273 (1931)
 *      Denk, Strickler, Webb, Science 248, 73 (1990)
 * ============================================================ */

/**
 * two_photon_absorption_rate ? rate [s^-1]
 * sigma_2: two-photon cross-section [GM]
 * I: intensity [W/m^2]
 * nu: photon frequency [Hz]
 * N: number density of absorbers [m^-3]
 * Returns: absorption events per second per unit volume
 */
double two_photon_absorption_rate(double sigma_2_GM, double I_intensity,
                                  double nu, double N);

/**
 * two_photon_fluorescence_intensity ? I_flu ? I_exc^2
 * I_exc: excitation intensity
 * const_factor: experimental constant
 */
double two_photon_fluorescence_intensity(double I_exc, double const_factor);

#endif /* SPECTROSCOPY_FLUORESCENCE_H */
