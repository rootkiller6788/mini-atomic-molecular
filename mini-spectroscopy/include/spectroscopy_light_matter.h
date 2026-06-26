/**
 * spectroscopy_light_matter.h ? Light-Matter Interaction
 *
 * Covers: L2 (dipole interaction, rotating wave approximation),
 *         L3 (density matrix, Bloch equations),
 *         L4 (Fermi Golden Rule, optical Bloch equations)
 *
 * Reference: Allen & Eberly "Optical Resonance and Two-Level Atoms" (1987)
 *            Cohen-Tannoudji, Dupont-Roc, Grynberg
 *              "Atom-Photon Interactions" (1992)
 *            Scully & Zubairy "Quantum Optics" (1997)
 */

#ifndef SPECTROSCOPY_LIGHT_MATTER_H
#define SPECTROSCOPY_LIGHT_MATTER_H

#include "spectroscopy_core.h"

/* ============================================================
 * L2: Rabi Oscillations
 *
 * Two-level system driven by monochromatic field
 * E(t) = E_0 cos(? t)
 *
 * Hamiltonian in RWA:
 *   H = -?? |e><e| + ??_R/2 (|e><g| + |g><e|)
 *
 * where ? = ? - ?_0 (detuning)
 *       ?_R = d?E_0 / ? (Rabi frequency)
 *
 * Probability in excited state:
 *   P_e(t) = (?_R^2 / ?_R'^2) * sin^2(?_R' t / 2)
 *   ?_R' = sqrt(?_R^2 + ?^2) (generalized Rabi frequency)
 * ============================================================ */

/**
 * rabi_generalized_frequency ? ?' = sqrt(?_R^2 + ?^2)
 */
double rabi_generalized_frequency(double Omega_R, double detuning);

/**
 * rabi_excited_population ? P_e(t) on resonance or detuned
 * Omega_R: Rabi frequency [rad/s]
 * t: time [s]
 * detuning: ? = ?_laser - ?_0 [rad/s]
 * Returns: P_e(t) ? [0, 1]
 */
double rabi_excited_population(double Omega_R, double t, double detuning);

/**
 * rabi_pi_pulse_time ? time for a ? pulse (complete population inversion)
 * On resonance, ?_R * t_? = ? ? t_? = ?/?_R
 */
double rabi_pi_pulse_time(double Omega_R);

/**
 * rabi_pi_half_pulse_time ? time for ?/2 pulse (equal superposition)
 */
double rabi_pi_half_pulse_time(double Omega_R);

/* ============================================================
 * L3: AC Stark Shift (Light Shift / Autler-Townes effect)
 *
 * When a strong driving field is detuned, the atomic levels shift:
 *   ?E = ? ?/2 * (sqrt(?_R^2 + ?^2) - |?|)
 *
 * For large detuning |?| ? ?_R:
 *   ?E ? ? ? ?_R^2 / (4?)
 * ============================================================ */

/**
 * ac_stark_shift ? energy shift [J] from AC Stark effect
 * Omega_R: Rabi frequency [rad/s]
 * detuning: ? [rad/s]
 * sign: +1 for ground state, -1 for excited state
 */
double ac_stark_shift(double Omega_R, double detuning, int sign);

/**
 * ac_stark_shift_large_detuning ? approximate shift for |?| ? ?_R
 */
double ac_stark_shift_approx(double Omega_R, double detuning, int sign);

/* ============================================================
 * L3/L4: Optical Bloch Equations
 *
 * d?_gg/dt = ? ?_ee + i(?_R/2)(?_ge - ?_eg)
 * d?_ee/dt = -? ?_ee - i(?_R/2)(?_ge - ?_eg)
 * d?_ge/dt = -(i? + ?) ?_ge - i(?_R/2)(?_ee - ?_gg)
 * ?_eg = ?_ge* (conjugate)
 *
 * where ? = ?/2 + ?_deph (total coherence decay rate)
 * ============================================================ */

/**
 * bloch_derivatives ? compute time derivatives for Bloch equations
 * atom: current state
 * detuning: ?_laser - ?_0 [rad/s]
 * drho_gg, drho_ee: output derivatives (populations)
 * drho_ge_re, drho_ge_im: output derivatives (coherence, real & imag)
 */
void bloch_derivatives(const TwoLevelAtom *atom, double detuning,
                       double *drho_gg, double *drho_ee,
                       double *drho_ge_re, double *drho_ge_im);

/**
 * bloch_step_rk4 ? one RK4 step of optical Bloch equations
 * atom: input state (updated in place)
 * detuning, dt: detuning and time step
 */
void bloch_step_rk4(TwoLevelAtom *atom, double detuning, double dt);

/**
 * bloch_steady_state ? analytical steady-state solution
 * ?_ee(ss) = (?_R^2/4) / (?^2 + ?^2/4 + ?_R^2/2)
 *          = (s/2) / (1 + s + 4?^2/?^2)
 * where s = 2?_R^2/?^2 = I/I_sat is the saturation parameter
 */
void bloch_steady_state(double Omega_R, double detuning,
                        double Gamma, double gamma_deph,
                        double *rho_ee_ss, double *rho_gg_ss,
                        _Complex double *rho_ge_ss);

/**
 * bloch_steady_excited ? steady-state excited population only
 */
double bloch_steady_excited(double Omega_R, double detuning,
                            double Gamma, double gamma_deph);

/* ============================================================
 * L4: Fermi Golden Rule for Spectroscopy
 *
 * Transition rate from |i? to continuum around |f?:
 *   W_{i?f} = (2?/?) |?f|H'|i?|^2 ?(E_f)
 *
 * For electric dipole transitions:
 *   W_{i?f} = (? ?_{fi} / (3 ?_0 ? c^3)) |?_{fi}|^2
 *            = (?_{fi}^3 / (3? ?_0 ? c^3)) |?_{fi}|^2
 * ============================================================ */

/**
 * fermi_golden_rule_rate ? transition rate via Fermi Golden Rule
 * matrix_element_sq: |?f|H'|i?|^2 [J^2]
 * density_of_states: ?(E_f) [J^-1]
 */
double fermi_golden_rule_rate(double matrix_element_sq,
                              double density_of_states);

/**
 * dipole_transition_rate ? spontaneous emission rate (Einstein A)
 * omega_fi: transition angular frequency [rad/s]
 * dipole_sq: |?_fi|^2 [C^2 m^2]
 */
double dipole_transition_rate(double omega_fi, double dipole_sq);

/**
 * dipole_matrix_element ? estimate dipole moment from quantum numbers
 * n_upper, l_upper, n_lower, l_lower: principal & orbital quantum numbers
 * Returns: approximate |?_fi| in [C?m]
 *
 * Uses hydrogenic approximation: ?_fi ? e a0 n^2
 */
double dipole_matrix_element_hydrogenic(int n_upper, int l_upper,
                                        int n_lower, int l_lower);

/* ============================================================
 * L2: Rotating Wave Approximation (RWA)
 *
 * Full Hamiltonian: H = H_0 - d?E(t)
 * In interaction picture, counter-rotating terms e^{?i(?+?_0)t}
 * oscillate at ~2? and average to zero over optical cycles.
 * Keeping only e^{?i(?-?_0)t} terms ? RWA.
 *
 * Validity: |?| ? ?_0, ?_R ? ?_0
 * ============================================================ */

/**
 * rwa_validity_check ? check if RWA is valid
 * omega_0: transition frequency [rad/s]
 * Omega_R: Rabi frequency [rad/s]
 * detuning: ? [rad/s]
 * Returns: 1 if RWA valid, 0 if not
 *
 * Criteria: ?_R/?_0 < 0.1 and |?|/?_0 < 0.1
 */
int rwa_validity_check(double omega_0, double Omega_R, double detuning);

#endif /* SPECTROSCOPY_LIGHT_MATTER_H */
