/**
 * @file ultrafast.h
 * @brief Ultrafast Molecular Dynamics ? Core Definitions and Constants
 *
 * This module implements computational methods for ultrafast dynamics
 * in atomic and molecular systems, covering femtosecond to attosecond
 * timescales. Topics include laser pulse propagation, time-dependent
 * Schrodinger equation solving, pump-probe spectroscopy, high harmonic
 * generation, and coherent control.
 *
 * Reference courses:
 *   - MIT 8.421 (Atomic and Optical Physics I)
 *   - MIT 8.422 (Atomic and Optical Physics II)
 *   - Principles of Nonlinear Optical Spectroscopy (Mukamel, 1995)
 *   - Femtochemistry (Zewail, Nobel Prize 1999)
 *
 * @section knowledge_levels Knowledge Coverage
 *   L1 - Definitions: fundamental constants, unit conversions, data types
 *   L2 - Core Concepts: pulse characterization, molecular states
 *   L3 - Math Structures: complex numbers, Fourier transforms, Hilbert space
 *   L4 - Fundamental Laws: TDSE, Maxwell-Bloch, Fermi Golden Rule
 *   L5 - Computational Methods: split-operator, Chebyshev, Lanczos, RK4
 *   L6 - Canonical Systems: Rabi oscillations, Morse oscillator, photodissociation
 *   L7 - Applications: pump-probe spectroscopy, attosecond streaking
 *   L8 - Advanced Topics: strong-field ionization, non-adiabatic transitions
 *   L9 - Research Frontiers: attosecond science, coherent control
 */

#ifndef ULTRAFAST_H
#define ULTRAFAST_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* Ensure M_PI and related constants are available (C99 compliance) */
#ifndef M_PI
#define M_PI        3.14159265358979323846
#endif
#ifndef M_LN2
#define M_LN2       0.69314718055994530942
#endif
#ifndef M_E
#define M_E         2.71828182845904523536
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
 * L1: Fundamental Constants (CODATA 2018)
 */

#define UD_HBAR         1.054571817e-34
#define UD_E_CHARGE     1.602176634e-19
#define UD_M_E          9.1093837015e-31
#define UD_C            299792458.0
#define UD_EPSILON0     8.8541878128e-12
#define UD_A0           5.29177210903e-11
#define UD_E_HARTREE    4.3597447222071e-18
#define UD_T_ATOMIC     2.4188843265857e-17
#define UD_E_FIELD_AU   5.14220674763e11
#define UD_I_AU         3.509444831e16
#define UD_KB           1.380649e-23
#define UD_NA           6.02214076e23

/*
 * L1: Unit Conversions
 */

static inline double ud_fs_to_au(double t_fs) {
    return t_fs * 1e-15 / UD_T_ATOMIC;
}

static inline double ud_au_to_fs(double t_au) {
    return t_au * UD_T_ATOMIC * 1e15;
}

static inline double ud_ev_to_au(double e_ev) {
    return e_ev / 27.211386245988;
}

static inline double ud_au_to_ev(double e_au) {
    return e_au * 27.211386245988;
}

static inline double ud_nm_to_au(double x_nm) {
    return x_nm * 1e-9 / UD_A0;
}

static inline double ud_au_to_nm(double x_au) {
    return x_au * UD_A0 * 1e9;
}

static inline double ud_wcm2_to_au(double i_wcm2) {
    return i_wcm2 * 1e4 / UD_I_AU;
}

/*
 * L1: Complex Number Utilities (Hilbert Space Representation)
 */

typedef double ud_complex[2];

static inline void ud_complex_set(ud_complex z, double re, double im) {
    z[0] = re; z[1] = im;
}

static inline void ud_complex_mul(const ud_complex a, const ud_complex b, ud_complex c) {
    c[0] = a[0]*b[0] - a[1]*b[1];
    c[1] = a[0]*b[1] + a[1]*b[0];
}

static inline void ud_complex_add(const ud_complex a, const ud_complex b, ud_complex c) {
    c[0] = a[0] + b[0]; c[1] = a[1] + b[1];
}

static inline double ud_complex_norm2(const ud_complex z) {
    return z[0]*z[0] + z[1]*z[1];
}

static inline double ud_complex_arg(const ud_complex z) {
    return atan2(z[1], z[0]);
}

static inline void ud_complex_exp_i(double theta, ud_complex result) {
    result[0] = cos(theta); result[1] = sin(theta);
}

static inline void ud_complex_scale(double alpha, const ud_complex z, ud_complex out) {
    out[0] = alpha * z[0]; out[1] = alpha * z[1];
}

static inline void ud_complex_conj(const ud_complex z, ud_complex out) {
    out[0] = z[0]; out[1] = -z[1];
}

static inline void ud_complex_sub(const ud_complex a, const ud_complex b, ud_complex c) {
    c[0] = a[0] - b[0]; c[1] = a[1] - b[1];
}

static inline double ud_complex_real(const ud_complex z) { return z[0]; }
static inline double ud_complex_imag(const ud_complex z) { return z[1]; }

/*
 * L1: Grid and Wavefunction Data Structures
 */

typedef struct {
    int      n_points;
    double   x_min;
    double   x_max;
    double   dx;
    double  *x;
    double  *k;
    double   dk;
} ud_grid_1d;

typedef struct {
    ud_grid_1d  *grid;
    ud_complex  *psi;
    double       norm;
    int          n_states;
} ud_wavefunction_1d;

typedef struct {
    char    name[64];
    int     n_points;
    double *values;
    double *derivs;
    double  v_min;
    double  r_eq;
    double  dissoc_energy;
} ud_potential_1d;

typedef struct {
    int      n_steps;
    double   dt;
    double  *time;
    double  *value;
    double  *real_part;
    double  *imag_part;
} ud_observable;

/*
 * L1: Laser Pulse Parameter Structure
 *
 * Electric field: E(t) = E0 * env(t) * cos(omega*t + phi_cep + chirp*t^2)
 */

typedef struct {
    double   omega;
    double   e0;
    double   tau;
    double   phi_cep;
    double   chirp;
    double   t0;
    double   intensity;
    double   wavelength_nm;
    double   fluence;
    int      envelope_type;
    int      n_cycle;
} ud_laser_pulse;

#define UD_ENV_GAUSSIAN  0
#define UD_ENV_SECH2     1
#define UD_ENV_COS2      2

/*
 * L2: Molecular Two-State System (Diabatic Representation)
 */

typedef struct {
    ud_potential_1d *v11;
    ud_potential_1d *v22;
    ud_potential_1d *v12;
    double           transition_dipole;
    double           gap_min;
    double           gap_at_r_eq;
    int              has_conical_intersection;
    double           ci_position;
} ud_two_state_molecule;

/*
 * L2: Pump-Probe Configuration
 */

typedef struct {
    ud_laser_pulse  pump;
    ud_laser_pulse  probe;
    double          delay;
    double          delay_fs;
    int             probe_type;
    int             geometry;
    double          crossing_angle;
} ud_pump_probe_config;

#define UD_PROBE_ABSORPTION    0
#define UD_PROBE_FLUORESCENCE  1
#define UD_PROBE_IONIZATION    2
#define UD_GEOMETRY_COLLINEAR  0
#define UD_GEOMETRY_CROSSED    1

/*
 * L3: Density Matrix (Liouville Space)
 *
 * Liouville-von Neumann: d(rho)/dt = -(i/hbar)[H, rho]
 */

typedef struct {
    int          n_levels;
    ud_complex  *matrix;
    ud_complex  *hamiltonian;
    double      *populations;
    double      *coherences;
    double       purity;
    double       entropy_vn;
} ud_density_matrix;

/*
 * L5: TDSE Solver Configuration
 */

typedef struct {
    double   t_start;
    double   t_end;
    double   dt;
    int      n_steps;
    double   tolerance;
    int      propagator;
    int      output_interval;
    int      use_absorbing;
    double   absorb_width;
    double   absorb_strength;
    int      verbose;
} ud_tdse_config;

#define UD_PROP_RK4         0
#define UD_PROP_SPLIT_OP    1
#define UD_PROP_CHEBYSHEV   2
#define UD_PROP_LANCZOS     3

/*
 * L6: High Harmonic Generation Spectrum
 *
 * HHG cutoff law (Corkum 1993): E_cutoff = I_p + 3.17 * U_p
 */

typedef struct {
    int      n_harmonics;
    double  *harmonic_order;
    double  *intensity;
    double  *phase;
    double   cutoff_order;
    double   cutoff_energy;
    double   ip;
    double   up;
    double   omega;         /**< Fundamental laser frequency (au) */
} ud_hhg_spectrum;

/*
 * L8: Strong-Field Ionization Parameters (Keldysh Theory)
 */

typedef struct {
    double   ip;
    double   up;
    double   keldysh_gamma;
    double   e0;
    double   omega;
    double   rate_adk;
    double   rate_ppt;
    int      ati_order_max;
    double  *ati_spectrum;
} ud_strong_field_ionization;

/* === Memory Management === */

ud_grid_1d* ud_grid_1d_alloc(int n_points, double x_min, double x_max);
void ud_grid_1d_free(ud_grid_1d *grid);
ud_wavefunction_1d* ud_wavefunction_1d_alloc(ud_grid_1d *grid, int n_states);
void ud_wavefunction_1d_free(ud_wavefunction_1d *wf);
ud_potential_1d* ud_potential_1d_alloc(ud_grid_1d *grid);
void ud_potential_1d_free(ud_potential_1d *pot);
ud_observable* ud_observable_alloc(int n_steps);
void ud_observable_free(ud_observable *obs);
ud_density_matrix* ud_density_matrix_alloc(int n_levels);
void ud_density_matrix_free(ud_density_matrix *dm);

/* === L4: TDSE Observables === */

double ud_wavefunction_norm(const ud_wavefunction_1d *wf);
void ud_wavefunction_normalize(ud_wavefunction_1d *wf);
double ud_expectation_value(const ud_wavefunction_1d *wf, const double *operator_values);
void ud_autocorrelation(const ud_wavefunction_1d *psi0,
                        const ud_wavefunction_1d *psit,
                        ud_complex result);
double ud_expectation_x(const ud_wavefunction_1d *wf);
double ud_expectation_p(const ud_wavefunction_1d *wf);
double ud_expectation_kinetic(const ud_wavefunction_1d *wf, double mass);
double ud_uncertainty_x(const ud_wavefunction_1d *wf);
double ud_uncertainty_p(const ud_wavefunction_1d *wf);

/* === L6: Canonical Systems === */

void ud_potential_harmonic(ud_potential_1d *pot, double omega, double mass);
void ud_potential_morse(ud_potential_1d *pot, double D_e, double a, double R_e);
void ud_potential_double_well(ud_potential_1d *pot, double V0, double a);
void ud_potential_lennard_jones(ud_potential_1d *pot, double epsilon, double sigma);
void ud_potential_avoided_crossing(ud_potential_1d *v11, ud_potential_1d *v22,
                                    ud_potential_1d *v12,
                                    double k1, double k2, double coupling);
double ud_rabi_frequency(double transition_dipole, double e_field);
double ud_rabi_population_excited(double t, double rabi_freq, double detuning);
double ud_rabi_effective_frequency(double rabi_freq, double detuning);
double ud_rabi_population_ground(double t, double rabi_freq, double detuning);
double ud_landau_zener_probability(double coupling, double velocity,
                                    double slope_diff);

/* === L2+L4: Bloch Vector === */

typedef struct {
    double u;  /**< In-phase dipole component */
    double v;  /**< Quadrature dipole component */
    double w;  /**< Population inversion */
} ud_bloch_vector;

void ud_bloch_from_population_phase(double p_excited, double phase,
                                     ud_bloch_vector *bv);
double ud_bloch_purity(const ud_bloch_vector *bv);
void ud_bloch_step(ud_bloch_vector *bv, double omega, double delta,
                    double t1, double t2, double w_eq, double dt);
double ud_adiabatic_rapid_passage(double t_total,
                                   double delta_initial, double delta_final,
                                   double rabi_freq, int n_steps);

/* === L4: AC Stark Shift === */

double ud_ac_stark_shift_ground(double rabi_freq, double detuning);
double ud_ac_stark_shift_excited(double rabi_freq, double detuning);
void ud_dressed_state_energies(double rabi_freq, double detuning,
                                double *e_plus, double *e_minus);

/* === L7: Photon Echo === */

double ud_photon_echo_signal(double tau, double rabi_freq, double detuning,
                              double t2, double pi2_area, double pi_area);

/* === L7: Kinetic Isotope Effect === */

double ud_kinetic_isotope_effect(double k_light, double k_heavy);
double ud_kie_from_frequencies(double omega_light, double omega_heavy,
                                double temperature);

/* === L6: Huang-Rhys and Franck-Condon === */

double ud_huang_rhys_factor(double omega, double mass, double displacement);
double ud_franck_condon_displaced_ho(int v, double S);
double ud_franck_condon_factor(const ud_wavefunction_1d *psi_i,
                                const ud_wavefunction_1d *psi_f);
double ud_nonadiabatic_coupling(const ud_wavefunction_1d *psi_i,
                                 const ud_wavefunction_1d *psi_j);

/* === L6: Wavefunction Initialization === */

void ud_wavefunction_gaussian(ud_wavefunction_1d *wf, double x0,
                               double omega, double mass, double momentum);
void ud_wavefunction_morse_ground(ud_wavefunction_1d *wf,
                                   double D_e, double a, double R_e, double mass);
void ud_wavefunction_displaced_gaussian(ud_wavefunction_1d *wf,
                                         double x0, double displacement,
                                         double omega, double mass);
void ud_wavefunction_double_gaussian(ud_wavefunction_1d *wf, double x0,
                                      double delta_x, double omega, double mass);

/* === L6: Potential Fill Functions === */

void ud_potential_fill_harmonic(ud_potential_1d *pot, const ud_grid_1d *grid,
                                 double omega, double mass);
void ud_potential_fill_morse(ud_potential_1d *pot, const ud_grid_1d *grid,
                              double D_e, double a, double R_e);
void ud_potential_fill_double_well(ud_potential_1d *pot, const ud_grid_1d *grid,
                                    double V0, double a);
void ud_potential_fill_lennard_jones(ud_potential_1d *pot, const ud_grid_1d *grid,
                                      double epsilon, double sigma);
void ud_potential_fill_avoided_crossing(ud_potential_1d *v11, ud_potential_1d *v22,
                                         ud_potential_1d *v12, const ud_grid_1d *grid,
                                         double k1, double k2, double coupling);

/* === L5: Pulse Functions === */

void ud_pulse_init(ud_laser_pulse *pulse, double wavelength_nm,
                   double intensity_wcm2, double tau_fs, double phi_cep,
                   double chirp_fs2, int envelope_type);
double ud_pulse_envelope(const ud_laser_pulse *pulse, double t);
double ud_pulse_e_field(const ud_laser_pulse *pulse, double t);
double ud_pulse_vector_potential(const ud_laser_pulse *pulse, double t);
double ud_time_bandwidth_product(int envelope_type);
double ud_minimum_pulse_duration(double bandwidth_hz, int envelope_type);
double ud_transform_limited_bandwidth(double duration_fs, int envelope_type);
double ud_ponderomotive_energy_ev(double intensity_wcm2, double wavelength_nm);
double ud_ponderomotive_energy_au(double intensity_wcm2, double wavelength_nm);
double ud_keldysh_parameter(double ionization_potential_ev,
                             double intensity_wcm2, double wavelength_nm);
double ud_hhg_cutoff_energy_ev(double ionization_potential_ev,
                                double intensity_wcm2, double wavelength_nm);
double ud_hhg_cutoff_order(double ionization_potential_ev,
                            double intensity_wcm2, double wavelength_nm);
double ud_adk_ionization_rate(double ip_ev, double e_field_au, double omega_au);

/* === L5: TDSE Solvers === */

void ud_tdse_split_step(ud_wavefunction_1d *wf, const double *pot,
                         double dt, double mass);
void ud_tdse_crank_nicolson(ud_wavefunction_1d *wf, const double *pot,
                             double dt, double mass);
void ud_tdse_rk4_step(ud_wavefunction_1d *wf, const double *pot,
                       double dt, double mass);
void ud_tdse_rhs(const ud_wavefunction_1d *wf, const double *pot,
                  double mass, ud_complex *dpsidt);
double ud_tdse_propagate(ud_wavefunction_1d *wf, const double *pot,
                          const ud_tdse_config *config, double mass);

/* === L5: Advanced Propagators === */

void ud_hamiltonian_apply(const ud_wavefunction_1d *wf, const double *pot,
                           double mass, ud_wavefunction_1d *result);
void ud_inner_product(const ud_wavefunction_1d *psi_a,
                       const ud_wavefunction_1d *psi_b, ud_complex result);
void ud_spectral_range_estimate(const ud_wavefunction_1d *wf,
                                  const double *pot, double mass,
                                  double *e_min, double *e_max);
void ud_chebyshev_propagate(ud_wavefunction_1d *wf, const double *pot,
                             double mass, double t_total, int n_cheby);
void ud_lanczos_propagate_step(ud_wavefunction_1d *wf, const double *pot,
                                double mass, double dt, int krylov_dim);
void ud_taylor_propagate_step(ud_wavefunction_1d *wf, const double *pot,
                               double mass, double dt, int taylor_order);

/* === L5: FFT Functions === */

void ud_fft_forward(ud_wavefunction_1d *wf, ud_complex *psi_k);
void ud_fft_inverse(ud_complex *psi_k, ud_wavefunction_1d *wf);

/* === L5: Spectrum Functions === */

void ud_spectrum_from_autocorrelation(const double *c_re, const double *c_im,
                                       const double *t, int n_points,
                                       double *omega, double *spectrum,
                                       int n_freq);
void ud_power_spectrum(const double *signal, const double *t, int n_points,
                        double *freq, double *psd, int n_freq);
void ud_spectrogram(const double *signal, const double *t, int n_points,
                    double window_fwhm, double *spectrogram,
                    int n_time, int n_freq);
void ud_transient_absorption(double *probe_freq,
                              const double *gs_absorption,
                              const double *es_absorption,
                              const double *stimulated_emission,
                              double excited_population, int n_freq,
                              double *delta_od);
void ud_hhg_spectrum_from_dipole(const double *dipole_acc,
                                  const double *t, int n_points,
                                  ud_hhg_spectrum *hhg);

/* === L5: Lineshape Functions === */

double ud_gaussian(double x, double x0, double sigma, double amp);
double ud_lorentzian(double x, double x0, double gamma, double amp);
double ud_voigt(double x, double x0, double sigma_g, double gamma_l, double amp);

/* === L5: Utility Functions === */

void ud_bandpass_filter(double *signal, int n_points, double dt,
                         double f_low, double f_high);
double ud_fit_exponential_decay(const double *t, const double *y, int n,
                                 double *amplitude, double *tau, double *baseline);
void ud_frog_trace(const double *signal, const double *t, int n_points,
                    double gate_width, double *frog_trace,
                    int n_delays, int n_freqs);
void ud_absorbing_boundary(ud_wavefunction_1d *wf,
                            double width, double strength, int power);

/* === L7: Attosecond and Pump-Probe === */

double ud_attosecond_streaking_shift(const ud_laser_pulse *pulse, double delay_au);
void ud_streaking_spectrogram(const ud_laser_pulse *pulse,
                               const double *delays_au, double *shifts_au,
                               int n_delays);
double ud_differential_od(double i_probe_only, double i_pump_on);
double ud_pump_probe_signal_exponential(double delay_fs, double amplitude,
                                         double lifetime_fs, double baseline);
double ud_rabi_fit(const double *time, const double *signal, int n,
                    double *rabi_freq, double *decay_tau);
void ud_potential_evaluate(ud_potential_1d *pot, const ud_grid_1d *grid,
                           double (*v_func)(double));

#ifdef __cplusplus
}
#endif

#endif /* ULTRAFAST_H */
