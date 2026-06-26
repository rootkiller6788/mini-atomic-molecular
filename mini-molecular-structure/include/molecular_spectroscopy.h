#ifndef MOLECULAR_SPECTROSCOPY_H
#define MOLECULAR_SPECTROSCOPY_H

/** @file molecular_spectroscopy.h
 *  Molecular spectroscopy: rotational, vibrational, ro-vibrational,
 *  and electronic transitions. Selection rules, line intensities,
 *  and spectral simulation.
 *
 *  Ref: Herzberg Vol I-III, Hollas Modern Spectroscopy */

/* ---- Rotational Spectroscopy ---- */
/** Transition energy for rigid rotor: Delta E = 2*B*(J+1) for Delta J=+1 */
double rotational_transition_energy(double B, int J_lower);
/** R-branch (Delta J=+1) transition wavenumbers */
double rotational_r_branch(double B, int J);
/** P-branch (Delta J=-1) transition wavenumbers */
double rotational_p_branch(double B, int J);
/** Rotational line intensity (Honl-London factor for Sigma-Sigma) */
double rotational_line_intensity(int J_lower, int Delta_J);
/** Nuclear spin statistics effect on rotational level populations */
double nuclear_spin_weight(int I, int J, int is_homonuclear);

/* ---- Vibrational Spectroscopy ---- */
/** Fundamental transition: v=0 -> v=1, harmonic approx */
double fundamental_transition_harmonic(double omega_e);
/** Fundamental transition with anharmonicity: we - 2*wexe */
double fundamental_transition_anharmonic(double we, double wexe);
/** First overtone: v=0 -> v=2, energy = 2*we - 6*wexe */
double overtone_transition(double we, double wexe, int Delta_v);
/** Hot band: v=1 -> v=2, shifted from fundamental by -2*wexe */
double hot_band_transition(double we, double wexe);

/* ---- Ro-Vibrational Spectroscopy ---- */
/** Ro-vibrational transition: Delta v, Delta J */
double rovibrational_transition(double we, double wexe, double B0, double B1,
                                int v_lower, int J_lower, int Delta_v, int Delta_J);
/** R-branch (Delta J=+1) of vibrational band */
double rovibrational_r_branch(double v0, double B0, double B1, int J);
/** P-branch (Delta J=-1) of vibrational band */
double rovibrational_p_branch(double v0, double B0, double B1, int J);
/** Q-branch (Delta J=0) of vibrational band, only for non-Sigma states */
double rovibrational_q_branch(double v0, double B0, double B1, int J);
/** Band origin: pure vibrational transition (ignoring rotation) */
double band_origin(double we, double wexe, int vl, int Delta_v);
/** Fortrat parabola: J-dependence of R and P branch positions */
void fortrat_parabola(double B0, double B1, double v0,
                      double *r_branch, double *p_branch, int max_J);

/* ---- Electronic Spectroscopy ---- */
/** Vertical transition energy (Franck-Condon principle) */
double vertical_transition_energy(double Te, double we_p, double wexe_p,
                                   double we_pp, double wexe_pp,
                                   int vp, int vpp);
/** Absorption cross-section from oscillator strength */
double absorption_cross_section(double f_osc, double linewidth, double wavenum);
/** Oscillator strength from transition dipole moment */
double oscillator_strength(double transition_dipole, double wavenumber);

/* ---- Raman Spectroscopy (L7 Application) ---- */
/** Raman shift: Stokes = incident - vibrational, Anti-Stokes = incident + vibrational */
double raman_shift(double incident_wavenum, double vibrational_wavenum, int is_stokes);
/** Depolarization ratio for Raman bands */
double depolarization_ratio(double gamma_sq, double alpha_sq);

/* ---- Spectral Simulation ---- */
/** Generate stick spectrum: array of (wavenumber, intensity) pairs */
void generate_rotational_spectrum(double B, double T, int max_J,
                                   double *wavenums, double *intensities, int *n_lines);
/** Gaussian broadening of stick spectrum */
void broaden_spectrum(const double *sticks_w, const double *sticks_i, int n_sticks,
                      double fwhm, double w_start, double w_end, double dw,
                      double *spectrum, int n_points);

#endif
