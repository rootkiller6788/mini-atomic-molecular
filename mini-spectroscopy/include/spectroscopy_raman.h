/**
 * spectroscopy_raman.h ? Raman Spectroscopy
 *
 * Covers: L1 (Rayleigh, Stokes, anti-Stokes, Raman cross-section),
 *         L2 (polarizability tensor, selection rules),
 *         L6 (diatomic Raman spectra, depolarization ratio),
 *         L7 (applications: material identification)
 *
 * Reference: Long "The Raman Effect" (2002)
 *            Ferraro, Nakamoto, Brown "Introductory Raman Spectroscopy"
 *              (2003)
 *            Placzek, Handbuch der Radiologie VI/2 (1934)
 */

#ifndef SPECTROSCOPY_RAMAN_H
#define SPECTROSCOPY_RAMAN_H

#include "spectroscopy_core.h"

/* ============================================================
 * L1: Raman Scattering
 *
 * Raman scattering is inelastic light scattering by molecular vibrations:
 *   ? ?_scattered = ? ?_incident ? ? ?_vib
 *
 * Stokes (energy loss): ?_S = ?_0 - ?_vib  (molecule excited)
 * Anti-Stokes (energy gain): ?_AS = ?_0 + ?_vib (molecule de-excited)
 *
 * Classical picture: induced dipole ? = ? E
 *   ? = ?_0 + (??/?Q)_0 Q(t) + ...
 *   Q(t) = Q_0 cos(?_vib t)
 * ? ?(t) = ?_0 E_0 cos(?_0 t) + E_0(??/?Q)_0 Q_0 cos(?_0 t)cos(?_vib t)
 *         = ?_0 E_0 cos(?_0 t)
 *           + (1/2)E_0(??/?Q)_0 Q_0 [cos((?_0-?_vib)t) + cos((?_0+?_vib)t)]
 *
 * Selection rule: ??/?Q ? 0 (polarizability must change with vibration)
 * ============================================================ */

/**
 * raman_stokes_shift ? Stokes scattered frequency [Hz]
 * nu_incident: incident light frequency [Hz]
 * nu_vib: vibrational frequency [Hz]
 * Returns: nu_S = nu_incident - nu_vib
 */
double raman_stokes_shift(double nu_incident, double nu_vib);

/**
 * raman_antistokes_shift ? anti-Stokes scattered frequency [Hz]
 * Returns: nu_AS = nu_incident + nu_vib
 */
double raman_antistokes_shift(double nu_incident, double nu_vib);

/**
 * raman_shift_wavenumber ? Raman shift in cm^-1
 * nu_incident: incident freq [Hz], nu_scattered: scattered freq [Hz]
 * Returns: ??? = (1/?_inc - 1/?_scat) [cm^-1]
 */
double raman_shift_wavenumber(double nu_incident, double nu_scattered);

/* ============================================================
 * L2/L4: Raman Intensity ? Placzek Polarizability Theory
 *
 * The Raman scattering cross-section depends on:
 *   1. Incident intensity I_0
 *   2. Frequency: ? ? ?_S^4 (same as Rayleigh)
 *   3. Polarizability derivative: |??/?Q|^2
 *   4. Population of initial state (Boltzmann factor)
 *
 * Stokes/anti-Stokes intensity ratio (for same vibrational mode):
 *   I_AS / I_S = (?_AS/?_S)^4 * exp(-h ?_vib / k_B T)
 *
 * This ratio is used for temperature measurement (CARS thermometry).
 *
 * Ref: Placzek (1934), Long (2002) ?4.6
 * ============================================================ */

/**
 * raman_intensity_ratio ? anti-Stokes to Stokes intensity ratio
 * nu_0: incident frequency [Hz]
 * nu_vib: vibrational frequency [Hz]
 * T: temperature [K]
 * Returns: I_AS / I_S
 */
double raman_intensity_ratio(double nu_0, double nu_vib, double T);

/**
 * raman_cross_section ? differential Raman cross-section
 * nu_0: incident frequency [Hz]
 * nu_vib: vibrational frequency [Hz]
 * dalpha_dQ: polarizability derivative [C m^2 / (V ? m)] = [F m^2 / (kg^{1/2})]
 * Returns: d?/d? [m^2/sr]
 *
 * d?/d? = (?^2/?_0^2) (?_0 ? ?_vib)^4 |??/?Q|^2 (?/(2 ? ?_vib))
 *         * (1/(4? ?_0)) (for Stokes)
 */
double raman_cross_section(double nu_0, double nu_vib, double dalpha_dQ,
                            int is_stokes);

/**
 * raman_temperature_from_ratio ? thermometer from anti-Stokes/Stokes ratio
 * ratio: measured I_AS / I_S
 * nu_0, nu_vib: frequencies [Hz]
 * Returns: temperature [K]
 *
 * T = -(h ?_vib / k_B) / ln(ratio * (?_S/?_AS)^4)
 */
double raman_temperature_from_ratio(double ratio, double nu_0, double nu_vib);

/* ============================================================
 * L1: Depolarization Ratio
 *
 * ? = I_? / I_? (perpendicular to parallel scattered intensity)
 *
 * For linearly polarized incident light:
 *   ? = 3?^2 / (45 ??^2 + 4?^2)
 * where ?? = trace(?)/3 (mean polarizability)
 *       ?^2 = anisotropy of polarizability tensor
 *
 * ? ? [0, 0.75]
 *   ? ? 0 ? totally symmetric mode
 *   ? = 0.75 ? non-totally symmetric (depolarized)
 *
 * Ref: Long (2002) ?4.9
 * ============================================================ */

/**
 * depolarization_ratio ? ? from polarizability invariants
 * alpha_mean: mean polarizability (trace/3)
 * gamma_sq: anisotropy squared
 * Returns: ? ? [0, 0.75]
 */
double depolarization_ratio(double alpha_mean, double gamma_sq);

/**
 * anisotrophy_from_depol ? estimate gamma^2/alpha_mean^2 from ?
 */
double anisotropy_from_depol(double rho);

/* ============================================================
 * L2: Resonance Raman
 *
 * When incident frequency approaches an electronic transition,
 * the Raman cross-section is greatly enhanced (10^3-10^6).
 *
 * Albrecht A-term (Franck-Condon scattering):
 *   ?_res ? ?_v ?f|v??v|i? / (?_ev,gi - ?_0 - i ?)
 * where |i?, |f? are initial/final vibrational states,
 * |v? are intermediate vibrational states in the excited electronic state.
 * ============================================================ */

/**
 * resonance_enhancement_factor ? estimated enhancement near resonance
 * nu_0: incident frequency [Hz]
 * nu_res: resonant electronic transition frequency [Hz]
 * Gamma: linewidth of electronic transition [Hz]
 * Returns: enhancement factor (dimensionless, ? 1)
 *
 * Simple Lorentzian model: |1/(?_res - ?_0 - i ?/2)|^2 / baseline
 */
double resonance_enhancement_factor(double nu_0, double nu_res, double Gamma);

/**
 * resonance_raman_cross_section ? cross-section with resonance
 */
double resonance_raman_cross_section(double nu_0, double nu_vib,
                                      double dalpha_dQ, int is_stokes,
                                      double nu_res, double Gamma);

#endif /* SPECTROSCOPY_RAMAN_H */
