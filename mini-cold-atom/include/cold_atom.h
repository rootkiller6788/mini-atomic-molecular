/**
 * cold_atom.h — Cold Atom Physics: Physical Constants and Common Types
 *
 * Reference: MIT 8.421 — Atomic and Optical Physics I
 *            Metcalf & van der Straten, "Laser Cooling and Trapping" (1999)
 *            Pethick & Smith, "Bose-Einstein Condensation in Dilute Gases" (2008)
 *
 * All quantities in SI units unless noted.
 */

#ifndef COLD_ATOM_H
#define COLD_ATOM_H

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: Physical Constants (CODATA 2018)
 * ================================================================ */

#define CA_HBAR      1.054571817e-34   /** Planck constant / 2π [J·s]         */
#define CA_KB        1.380649e-23      /** Boltzmann constant [J/K]           */
#define CA_MU_B      9.274009994e-24   /** Bohr magneton [J/T]                */
#define CA_MU0       1.25663706212e-6  /** Vacuum permeability [N/A²]         */
#define CA_C         2.99792458e8      /** Speed of light [m/s]               */
#define CA_EPSILON0  8.8541878128e-12  /** Vacuum permittivity [F/m]          */
#define CA_E         1.602176634e-19   /** Elementary charge [C]              */
#define CA_AMU       1.66053906660e-27 /** Atomic mass unit [kg]              */
#define CA_A0        5.29177210903e-11 /** Bohr radius [m]                    */
#define CA_PI        3.14159265358979323846

/* ================================================================
 * L1: Atomic Species Data — Alkali atoms used in cold atom experiments
 * ================================================================ */

/** Alkali atom parameters */
typedef struct {
    const char *name;           /** Element name                          */
    double      mass_amu;      /** Atomic mass [amu]                     */
    double      mass_kg;       /** Atomic mass [kg]                      */
    double      wavelength;    /** D2 line wavelength [m] (vacuum)       */
    double      gamma;         /** Natural linewidth Γ [rad/s]           */
    double      i_sat;         /** Saturation intensity [W/m²]           */
    double      recoil_vel;    /** Recoil velocity v_rec = ℏk/m [m/s]    */
    double      doppler_temp;  /** Doppler cooling limit T_D [K]         */
    double      recoil_temp;   /** Recoil temperature T_R [K]            */
} AtomicSpecies;

/** Pre-defined alkali species (populated at init) */
extern AtomicSpecies g_rb87, g_rb85, g_cs133, g_na23, g_k40, g_k39,
                     g_li6, g_li7;

/** Initialize an atomic species from its fundamental parameters */
void atomic_species_init(AtomicSpecies *sp, const char *name,
                         double mass_amu, double wavelength_nm,
                         double gamma_MHz);

/* ================================================================
 * L1: Laser Beam Parameters
 * ================================================================ */

typedef struct {
    double wavelength;         /** Laser wavelength [m]                  */
    double k;                  /** Wave number k = 2π/λ [rad/m]          */
    double power;              /** Beam power [W]                        */
    double waist;              /** Beam waist (1/e² radius) [m]          */
    double intensity;          /** Peak intensity I = 2P/(π w₀²) [W/m²] */
    double detuning;           /** Detuning Δ = ω_L - ω_A [rad/s]        */
    int    polarization;       /** +1 = σ⁺, -1 = σ⁻, 0 = π              */
} LaserBeam;

/** Initialize a Gaussian laser beam */
void laser_beam_init(LaserBeam *lb, double wavelength_nm, double power_W,
                     double waist_um, double detuning_MHz, int pol);

/* ================================================================
 * L1: Magnetic Field Configuration
 * ================================================================ */

typedef struct {
    double grad_B;             /** Field gradient B' [T/m]               */
    double bias_B;             /** Uniform bias field [T]                */
    double freq_rf;            /** RF knife frequency [Hz]               */
    char   type;               /** 'q'=quadrupole, 'i'=Ioffe-Pritchard   */
} MagneticField;

/** Calculate magnetic field magnitude at position (x,y,z) [T] */
double magnetic_field_magnitude(const MagneticField *mf,
                                double x, double y, double z);

/* ================================================================
 * L2: Two-Level Atom State — Optical Bloch Equations
 * ================================================================ */

typedef struct {
    double rho_ee;             /** Excited state population              */
    double rho_gg;             /** Ground state population               */
    double rho_eg_re;          /** Real part of coherence ρ_eg           */
    double rho_eg_im;          /** Imag part of coherence ρ_eg           */
} BlochState;

/** Optical Bloch Equations: dρ/dt for a two-level atom
 *
 *  dρ_ee/dt = -Γ ρ_ee + (Ω/2)(ρ_eg_im)
 *  dρ_eg/dt = -(Γ/2 - iΔ) ρ_eg + i(Ω/2)(ρ_gg - ρ_ee)
 *
 *  Source: Cohen-Tannoudji, "Atom-Photon Interactions" (1992), Ch.V
 */
void optical_bloch_derivatives(const BlochState *rho, double Gamma,
                               double Omega, double Delta,
                               BlochState *drho_dt);

/** Steady-state solution of Optical Bloch Equations
 *  ρ_ee = (s/2) / (1 + s + (2Δ/Γ)²)  where s = I/I_sat = 2Ω²/Γ²
 */
BlochState optical_bloch_steady_state(double s, double Delta, double Gamma);

/* ================================================================
 * L4: Fundamental Cooling & Trapping Formulas
 * ================================================================ */

/** Doppler cooling limit: T_D = ℏΓ / (2 k_B) */
double doppler_cooling_limit(double Gamma);

/** Recoil temperature: T_R = ℏ² k² / (2 m k_B) = ℏ² k² / (m k_B) */
double recoil_temperature(double k, double m);

/** Photon scattering rate: R_sc = (Γ/2) * s / (1 + s + (2Δ/Γ)²) */
double scattering_rate(double Gamma, double s, double Delta);

/** Doppler force on a stationary atom: F = ℏ k R_sc */
double doppler_force(double k, double Gamma, double s, double Delta);

/** Optical molasses damping coefficient: α = -dF/dv|_{v=0}
 *  For 1D molasses: α = 4ℏ k² s (-2Δ/Γ) / (1 + s + (2Δ/Γ)²)²
 */
double molasses_damping_coefficient(double k, double Gamma, double s,
                                    double Delta);

/* ================================================================
 * L2: Magneto-Optical Trap (MOT)
 * ================================================================ */

/** MOT force along one axis (1D model):
 *  F = (ℏkΓ/2)[s/(1+s+(2(Δ-kv-μ_B g_F m_F B'(x)/ℏ)/Γ)²)
 *               - s/(1+s+(2(Δ+kv+μ_B g_F m_F B'(x)/ℏ)/Γ)²)]
 *
 *  For small v, x: F ≈ -α v - κ x  (damped harmonic oscillator)
 */
double mot_force_1d(double v, double x, double k, double Gamma,
                    double s, double Delta, double grad_B,
                    double gF, double mF);

/** MOT spring constant κ = -∂F/∂x|_{v=0,x=0} */
double mot_spring_constant(double k, double Gamma, double s,
                           double Delta, double grad_B,
                           double gF, double mF);

/** MOT capture velocity v_c: maximum velocity an atom can have to be captured */
double mot_capture_velocity(double k, double Gamma, double s,
                            double Delta, double m);

/** MOT loading rate: dN/dt = L - γ N - β ∫ n² d³r */
double mot_loading_rate(double L, double gamma_loss, double beta,
                        double N);

/* ================================================================
 * L6: Zeeman Slower
 * ================================================================ */

/** Zeeman slower field profile B(z) for constant deceleration a:
 *  B(z) = (ℏ/μ_B)(Δ - k v(z)),  v(z) = √(v_i² - 2a z)
 *  Plus offset B_bias
 */
double zeeman_slower_field(double z, double v_initial, double a,
                           double k, double Delta, double mu_eff);

/** Final velocity after slowing: v_f */
double zeeman_slower_final_velocity(double v_initial, double a,
                                    double L_slower);

/* ================================================================
 * L1: Optical Dipole Trap (ODT)
 * ================================================================ */

/** AC Stark shift (dipole potential):
 *  U_dip(r) = (3πc²/2ω₀³) (Γ/Δ) I(r)
 *  where Δ = ω_L - ω₀ is the detuning from atomic resonance
 */
double optical_dipole_potential(double Gamma, double omega0,
                                double Delta, double intensity);

/** Scattering rate in ODT:
 *  R_sc_dip = (3πc²/2ℏω₀³) (Γ/Δ)² I(r)
 */
double optical_dipole_scattering_rate(double Gamma, double omega0,
                                      double Delta, double intensity);

/** Trap frequencies in a focused Gaussian ODT:
 *  ω_r = √(4|U₀|/(m w₀²)),  ω_z = √(2|U₀|/(m z_R²))
 */
void optical_dipole_trap_frequencies(double U0, double m, double w0,
                                     double lambda, double *omega_r,
                                     double *omega_z);

/* ================================================================
 * L4: Bose-Einstein Condensation
 * ================================================================ */

/** Ideal BEC critical temperature for uniform gas:
 *  T_c = (2πℏ²/m k_B)·(n/ζ(3/2))^(2/3)
 *  where ζ(3/2) ≈ 2.61238
 */
double bec_critical_temperature_uniform(double n, double m);

/** BEC critical temperature in harmonic trap (T_F approximation):
 *  T_c ≈ 0.94 ℏ ω̄ N^(1/3) / k_B   where ω̄ = (ω_x ω_y ω_z)^(1/3)
 */
double bec_critical_temperature_harmonic(double omega_bar, double N);

/** Condensate fraction: N₀/N = max(0, 1 - (T/T_c)³) for harmonic trap */
double bec_condensate_fraction(double T, double Tc);

/** Thomas-Fermi chemical potential:
 *  μ_TF = (ℏ ω̄ / 2) (15 N a/a_ho)^(2/5)
 *  where a_ho = √(ℏ/(m ω̄)) is the harmonic oscillator length
 */
double thomas_fermi_chemical_potential(double omega_bar, double N,
                                       double a_scat, double a_ho);

/** Thomas-Fermi radius in direction i:
 *  R_i = a_ho (15 N a/a_ho)^(1/5) · (ω̄/ω_i)
 */
double thomas_fermi_radius(double omega_i, double omega_bar, double N,
                           double a_scat, double a_ho);

/** Harmonic oscillator length: a_ho = √(ℏ/(m ω)) */
double harmonic_oscillator_length(double m, double omega);

/** Mean-field interaction parameter: g = 4πℏ² a / m */
double mean_field_interaction(double a_scat, double m);

/** Density profile in Thomas-Fermi approximation:
 *  n(r) = max(0, (μ - V(r))/g) for a harmonic trap
 */
double thomas_fermi_density(double r, double mu, double g,
                            double m, double omega);

/** Peak density in Thomas-Fermi limit:
 *  n_0 = μ/g
 */
double thomas_fermi_peak_density(double mu, double g);

/* ================================================================
 * L6: Gross-Pitaevskii Equation
 * ================================================================ */

/** GPE energy functional (1D):
 *  E[ψ] = ∫ [ℏ²/2m |∂ψ/∂x|² + V(x)|ψ|² + g/2 |ψ|⁴] dx
 *
 *  Numerical integration by Simpson's rule
 */
double gpe_energy_functional_1d(const double complex *psi, int N,
                                double dx, const double *V, double g,
                                double m);

/** GPE right-hand side iℏ ∂ψ/∂t = [-ℏ²/2m ∇² + V + g|ψ|²] ψ
 *  Computes the RHS for time evolution (1D, finite difference)
 */
void gpe_rhs_1d(const double complex *psi, double complex *rhs, int N,
                double dx, const double *V, double g, double m,
                double hbar);

/** Chemical potential from stationary GPE:
 *  μ = ∫ [ℏ²/2m |∂ψ/∂x|² + V|ψ|² + g|ψ|⁴] dx / ∫ |ψ|² dx
 */
double gpe_chemical_potential_1d(const double complex *psi, int N,
                                 double dx, const double *V, double g,
                                 double m);

/* ================================================================
 * L4: Feshbach Resonances
 * ================================================================ */

/** Scattering length near a Feshbach resonance:
 *  a(B) = a_bg · (1 - Δ / (B - B₀))
 *
 *  Source: Chin et al., Rev. Mod. Phys. 82, 1225 (2010)
 */
double feshbach_scattering_length(double B, double B0, double Delta,
                                  double a_bg);

/** Bound state energy near a Feshbach resonance:
 *  E_b ≈ -ℏ² / (m a(B)²) for a > 0 (molecular side)
 */
double feshbach_bound_state_energy(double a_scat, double m);

/** Coupled-channels model: scattering matrix for two-channel resonance
 *  tan δ = -(k a_bg) · (B - B₀ + Δ) / (B - B₀)
 */
double coupled_channels_phase_shift(double k, double a_bg, double B,
                                    double B0, double Delta);

/** s-wave scattering cross section: σ = 4π a² / (1 + k² a²) */
double s_wave_cross_section(double a_scat, double k);

/* ================================================================
 * L6: Optical Lattices
 * ================================================================ */

/** 1D optical lattice potential:
 *  V(x) = V₀ cos²(k_L x) = (V₀/2)(1 + cos(2 k_L x))
 *  where k_L = 2π/λ_L is the lattice laser wave vector
 */
double optical_lattice_potential_1d(double x, double V0, double kL);

/** Recoil energy: E_R = ℏ² k_L² / (2m) */
double recoil_energy(double kL, double m);

/** Solve 1D band structure via plane-wave expansion (Mathieu equation)
 *  Diagonalize: H_{m,n} = (q + 2m)² δ_{m,n} + (V₀/4E_R)(2δ_{m,n} - δ_{m,n±1})
 *
 *  Input:  q = k/k_L ∈ [0,1], band index n_bands
 *  Output: energies[nb] for nb = 0..n_bands-1
 */
void band_structure_1d(double q, double V0_over_ER, int n_bands,
                       double *energies);

/** Band gap between band n and n+1 at zone edge (q=1):
 *  For V₀/E_R = s: gap ≈ 4E_R for shallow, ≈ 2√(V₀·E_R) for deep
 */
double band_gap_1d(double V0_over_ER, int n);

/** Bose-Hubbard parameters from Wannier functions:
 *  Hopping J and on-site interaction U
 *
 *  Approximate formulas for deep lattices (V₀ >> E_R):
 *  J/E_R ≈ (4/√π)(V₀/E_R)^(3/4) exp[-2√(V₀/E_R)]
 *  U/E_R ≈ √(8/π) k_L a (V₀/E_R)^(3/4)
 */
void bose_hubbard_parameters(double V0_over_ER, double kL_a,
                             double *J_over_ER, double *U_over_ER);

/** Tight-binding dispersion: E(k) = -2J cos(k d)  where d = λ_L/2 */
double tight_binding_dispersion(double J, double k, double d);

/** Critical (U/J) for superfluid-Mott insulator transition in 1D:
 *  (U/J)_c ≈ 3.37 (Bose-Hubbard model, unit filling)
 *  More generally, for filling n₀: (U/J)_c ≈ 2n₀ + 1 + 2√(n₀(n₀+1))
 */
double mott_insulator_critical_uj(int n0_filling);

/* ================================================================
 * L5: Numerical Methods for Cold Atoms
 * ================================================================ */

/** Runge-Kutta 4th order for a system of ODEs:
 *  dy/dt = f(t, y), y is size n
 *
 *  Complexity: O(n) per step
 *  Reference: Butcher, "Numerical Methods for ODEs" (2016), §2.3
 */
void rk4_step(void (*f)(double t, const double *y, double *dydt, void *params),
              double t, double *y, double dt, int n, void *params);

/** Split-step Fourier method for 1D Gross-Pitaevskii equation:
 *  iℏ ∂ψ/∂t = [-ℏ²/2m ∂²/∂x² + V(x) + g|ψ|²] ψ
 *
 *  ψ(t+dt) ≈ exp(-i dt V_eff/2ℏ) F^{-1}[exp(-i dt ℏ k²/2m) F[exp(-i dt V_eff/2ℏ) ψ(t)]]
 *
 *  Complexity: O(N log N)
 *  Reference: Bao et al., J. Comput. Phys. 187, 318 (2003)
 */
void split_step_fourier_1d(double complex *psi, int N, double dx,
                           double dt, const double *V, double g, double m,
                           int n_steps);

/** Imaginary time propagation (τ = i t) to find GPE ground state:
 *  ∂ψ/∂τ = -(-ℏ²/2m ∇² + V + g|ψ|² - μ) ψ
 *  Uses adaptive μ to maintain normalization
 *
 *  Reference: Chiofalo et al., Phys. Rev. E 62, 7438 (2000)
 */
void imaginary_time_ground_state(double complex *psi, int N, double dx,
                                 double dtau, const double *V, double g,
                                 double m, int max_steps, double tol);

/** Newton-Raphson root finding: x_{n+1} = x_n - f(x_n)/f'(x_n) */
double newton_raphson(double (*f)(double, void*),
                      double (*df)(double, void*),
                      double x0, void *params,
                      double tol, int max_iter);

/** Simpson's 1/3 rule for numerical integration:
 *  ∫_a^b f(x) dx ≈ (Δx/3)[f₀ + 4f₁ + 2f₂ + 4f₃ + ... + f_N]
 *  N must be even
 */
double simpson_integrate(const double *f, int N, double dx);

/** Compute Riemann zeta function for s > 1 using series expansion
 *  ζ(s) = Σ_{n=1}^{∞} 1/n^s
 *  Truncated at N_terms with Euler-Maclaurin correction
 */
double riemann_zeta(double s, int n_terms);

/* ================================================================
 * L7: Applications — Quantum Simulation with Cold Atoms
 * ================================================================ */

/** Estimate atom number from absorption imaging (Beer-Lambert law):
 *  N_atoms = (A_pixel / σ₀) Σ ln(I₀/I)_ij
 *  where σ₀ = 3λ²/2π is the resonant cross section
 */
double atom_number_from_absorption(double A_pixel, double sigma0,
                                   const double *i0,
                                   const double *i1,
                                   int nx, int ny);

/** Cloud temperature from time-of-flight expansion:
 *  σ²(t) = σ₀² + (k_B T / m) t²
 *  Fit to get T from expansion data
 */
double temperature_from_tof(double sigma_tof, double sigma0,
                            double t_tof, double m);

/** Evaporative cooling efficiency:
 *  γ = d(ln PSD) / d(ln N)  where PSD = n λ_dB³ is phase-space density
 *  γ > 3 is needed for runaway evaporation
 */
double evaporation_efficiency(double d_ln_PSD, double d_ln_N);

/** Thermal de Broglie wavelength: λ_dB = √(2πℏ² / (m k_B T)) */
double thermal_de_broglie_wavelength(double T, double m);

/** Phase-space density: PSD = n λ_dB³ */
double phase_space_density(double n, double T, double m);

/* ================================================================
 * L8: Advanced Topics
 * ================================================================ */

/** Superfluid fraction from winding number fluctuations
 *  (Pollock-Ceperley formula): ρ_s/ρ = ⟨W²⟩/(2β J d L^(d-2))
 */
double superfluid_fraction_winding(double W2_mean, double beta,
                                   double J, double L, int dim);

/** Berezinskii-Kosterlitz-Thouless (BKT) transition temperature for 2D:
 *  T_BKT = (πℏ² n_s)/(2 m k_B) where n_s is superfluid density
 */
double bkt_transition_temperature(double n_s, double m);

/** Anderson localization length in 1D disordered lattice:
 *  ξ_loc ≈ 96 (J/W)² in the weak disorder limit
 *  where W is the disorder strength
 */
double anderson_localization_length_1d(double J, double W);

/** Bogoliubov excitation spectrum:
 *  E_k = √((ℏ²k²/2m)(ℏ²k²/2m + 2gn))
 */
double bogoliubov_spectrum(double k, double n, double g, double m);

/** Speed of sound in BEC (Bogoliubov): c = √(gn/m) */
double bec_speed_of_sound(double n, double g, double m);

/** Healing length: ξ = ℏ/√(2m g n) = 1/√(8π n a) */
double healing_length(double n, double g, double m);

/** Dipolar interaction parameter: ε_dd = μ₀ μ² m / (12π ℏ² a)
 *  Determines stability and roton in dipolar BEC
 */
double dipolar_interaction_parameter(double mu_magnetic, double m,
                                     double a_scat);

/** Lee-Huang-Yang correction to chemical potential:
 *  μ = g n [1 + (32/3√π) √(n a³)]
 */
double lee_huang_yang_correction(double n, double g, double a_scat);

/** Efimov parameter for 3-body physics near Feshbach resonance:
 *  κ_* = 3-body parameter for Efimov states
 *  Energy: E_n = E_0 e^{-2π n / s₀} where s₀ ≈ 1.00624
 */
double efimov_spectrum(int n, double E0);

/* ================================================================
 * Supplementary Declarations — cross-file dependencies
 * ================================================================ */

/* Laser cooling extras */
void cold_atom_default_species(void);
double scattering_rate_doppler(double Gamma, double s, double Delta,
                               double k, double v);
double molasses_equilibrium_temperature(double Gamma, double s, double Delta);
double sisyphus_cooling_temperature(double Omega, double Delta);
double sub_doppler_temperature_estimate(double Gamma, double Omega,
                                        double Delta, double T_R);
double mot_trap_frequency(double kappa, double m);
double mot_steady_state_number(double L, double gamma_loss,
                               double beta, double V);
double zeeman_slower_max_deceleration(double k, double Gamma, double m);
double zeeman_slower_length(double v_initial, double v_final, double a);
double zeeman_slower_optimal_detuning(double Gamma);
double effective_saturation_intensity(double I_sat_0, double CG_coeff);
double scattering_rate_multilevel(double Gamma, double intensity,
                                  double I_sat_0, double CG_coeff, double Delta);

/* Scattering extras */
double van_der_waals_length(double m, double C6);
double feshbach_inelastic_loss(double B, double B0, double Delta, double K2_bg);
double feshbach_delta_mu(double mu_open, double mu_closed);
double feshbach_molecule_size(double a_scat);
double feshbach_resonance_strength(double r_vdW, double a_bg,
                                   double Delta, double delta_mu);
double feshbach_zero_crossing(double B0, double Delta);
double rb87_feshbach_a(double B);
double k40_feshbach_a(double B);
double li6_feshbach_a(double B);
double thermal_collision_rate(double n0, double a_scat, double T,
                              double m, int identical_bosons);
double elastic_collision_time(double n0, double a_scat, double T,
                              double m, int identical_bosons);
double rethermalization_time(double n0, double a_scat, double T,
                             double m, int identical_bosons);

/* BEC extras */
double bec_condensate_fraction(double T, double Tc);
double thomas_fermi_peak_density(double mu, double g);
double thomas_fermi_density_3d(double x, double y, double z,
                               double n0, double Rx, double Ry, double Rz);
double quantum_depletion(double n, double a_scat);
void bogoliubov_amplitudes(double k, double n, double g, double m,
                           double *u_sq, double *v_sq);
void tof_thomas_fermi_radii(double t, double omega_x, double omega_y,
                            double omega_z, double Rx0, double Ry0,
                            double Rz0, double *Rxt, double *Ryt, double *Rzt);
double lhy_energy_density(double n, double a_scat, double m);

/* Optical lattice extras */
double lattice_constant(double kL);
double band_gap_1d(double V0_over_ER, int n);
double bose_hubbard_hopping(double V0_over_ER);
double bose_hubbard_interaction_3d(double V0_over_ER, double kL_a);
void bose_hubbard_parameters(double V0_over_ER, double kL_a,
                             double *J_over_ER, double *U_over_ER);
double tight_binding_dispersion(double J, double k, double d);
double tight_binding_effective_mass(double J, double d, double k);
double mott_insulator_critical_uj(int n0_filling);
double mott_gap(double U, double J, double z);
void mott_lobe_boundary(int n0, double z, double *J_over_U_tip,
                        double *mu_minus_over_U, double *mu_plus_over_U);
double superfluid_fraction_mf(double U_over_J, double U_over_J_crit);
double mean_free_path_disorder_1d(double J, double W, double d);
double ioffe_regel_parameter(double k_F, double mean_free_path);

/* Topological band extras */
double haldane_chern_number(double M, double t2, double phi);
void haldane_dirac_masses(double M, double t2, double phi,
                          double *Delta_K, double *Delta_Kp);

/* Feshbach extras */
double feshbach_inverse_field(double a_target, double B0, double Delta,
                              double a_bg);

/* Trap extras */
double optical_dipole_trap_depth(double Gamma, double omega0,
                                 double Delta, double I_peak);

/* Efimov extras */
double efimov_scaling_ratio(void);

#ifdef __cplusplus
}
#endif

#endif /* COLD_ATOM_H */
