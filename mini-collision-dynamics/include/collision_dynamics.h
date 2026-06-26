/**
 * @file    collision_dynamics.h
 * @brief   Collision Dynamics — core data structures and top-level API
 *
 * Domain: Atomic, molecular, and optical (AMO) physics collision theory.
 *
 * References:
 *   - Bransden & Joachain, "Physics of Atoms and Molecules", 2nd ed. (2003)
 *   - Child, "Molecular Collision Theory" (1974)
 *   - MIT 8.421 / 8.422 (Atomic and Optical Physics I/II)
 *   - Sakurai, "Modern Quantum Mechanics" (2017), Ch.7 Scattering Theory
 *
 * Knowledge Coverage:
 *   L1: typedef struct definitions for scattering parameters, cross sections,
 *       phase shifts, partial waves, resonance parameters
 *   L2: Classical vs. quantum scattering regimes, partial wave decomposition
 *   L3: Complex scattering amplitude, S-matrix unitarity, angular momentum
 *       basis expansion
 */

#ifndef COLLISION_DYNAMICS_H
#define COLLISION_DYNAMICS_H

#include <stddef.h>
#include <complex.h>
#include <math.h>

/* Ensure M_PI is defined (C11 does not mandate it in <math.h>) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2 1.57079632679489661923
#endif
#ifndef M_PI_4
#define M_PI_4 0.78539816339744830962
#endif

/* ============================================================================
 * L1: Core Type Definitions
 * ============================================================================
 *
 * All physical quantities in SI units unless otherwise noted.
 * Reduced units may be used internally for numerical stability.
 */

/** Physical constants (CODATA 2018) */
#define COLLISION_HBAR       1.054571817e-34   /**< Planck constant / 2π [J·s] */
#define COLLISION_ME         9.1093837015e-31  /**< Electron mass [kg] */
#define COLLISION_MP         1.67262192369e-27 /**< Proton mass [kg] */
#define COLLISION_AMU        1.66053906660e-27 /**< Atomic mass unit [kg] */
#define COLLISION_A0         5.29177210903e-11 /**< Bohr radius [m] */
#define COLLISION_EH         4.3597447222071e-18 /**< Hartree energy [J] */
#define COLLISION_KB         1.380649e-23      /**< Boltzmann constant [J/K] */
#define COLLISION_EPS0       8.8541878128e-12  /**< Vacuum permittivity [F/m] */
#define COLLISION_EC         1.602176634e-19   /**< Elementary charge [C] */
#define COLLISION_FOURPI     12.566370614359172 /**< 4π */

/** Maximum angular momentum quantum number for partial wave sums */
#define COLLISION_L_MAX_DEFAULT 200
/** Maximum radial points for integration grids */
#define COLLISION_R_GRID_MAX    10000

/* --------------------------------------------------------------------------
 * Potential function type — L2: core abstraction for scattering potentials
 * --------------------------------------------------------------------------
 * All scattering calculations are parameterised by the inter-particle
 * potential V(r).  This callback signature unifies classical, semiclassical,
 * and quantum treatments.
 *
 * \param r     Radial distance [m] (or reduced units)
 * \param params Opaque parameter block (e.g. well depth, screening length)
 * \return      Potential energy [J] at distance r
 */
typedef double (*collision_potential_fn)(double r, const void *params);

/**
 * @struct collision_params_t
 * @brief  Canonical set of collision parameters (L1 definition).
 *
 * Captures all independent variables characterising a two-body collision:
 * reduced mass μ, collision energy E, impact parameter b, and optional
 * potential parameters.  Sufficient to specify both classical and quantum
 * scattering calculations.
 */
typedef struct {
    double reduced_mass;    /**< Reduced mass μ = m1*m2/(m1+m2) [kg] */
    double collision_energy;/**< Centre-of-mass collision energy E [J] */
    double impact_parameter;/**< Impact parameter b [m] */
    double relative_velocity;/**< Relative speed v_rel = √(2E/μ) [m/s] */
    double wave_number;     /**< Wave number k = √(2μE)/ħ [1/m] */
    double de_broglie_wavelength; /**< λ_dB = h/√(2μE) [m] */
    collision_potential_fn potential; /**< Inter-particle potential V(r) */
    const void *pot_params; /**< Parameters passed to V(r) */
    int    l_max;           /**< Max angular momentum for partial waves */
    int    r_grid_points;   /**< Number of radial grid points */
    double r_min;           /**< Inner radial cutoff [m] */
    double r_max;           /**< Outer radial cutoff [m] */
} collision_params_t;

/**
 * @struct partial_wave_t
 * @brief  Single partial-wave channel (L1).
 *
 * Each partial wave is indexed by orbital angular momentum l and
 * characterised by its phase shift δ_l and S-matrix element S_l.
 */
typedef struct {
    int    l;            /**< Orbital angular momentum quantum number */
    double phase_shift;  /**< Phase shift δ_l [rad] */
    double complex s_matrix; /**< S-matrix element S_l = exp(2i δ_l) */
    double inelasticity; /**< Inelasticity η_l = |S_l| (η_l ≤ 1, =1 elastic) */
} partial_wave_t;

/**
 * @struct cross_section_t
 * @brief  Composite cross-section type bundling differential, total,
 *         momentum-transfer, and viscosity cross sections (L1).
 *
 * All cross sections have dimension [area], SI unit [m²].
 * a₀² = 2.800285e-21 m² is the atomic unit of cross section.
 */
typedef struct {
    double total;             /**< Total (integrated) cross section σ_tot [m²] */
    double total_elastic;     /**< Elastic total cross section [m²] */
    double total_inelastic;   /**< Inelastic/reactive cross section [m²] */
    double momentum_transfer; /**< Momentum-transfer cross section σ_mt [m²] */
    double viscosity;         /**< Viscosity cross section σ_η [m²] */
    double backward;          /**< Backward (θ=π) differential [m²/sr] */
    double forward;           /**< Forward (θ=0) differential [m²/sr] */
    double diff_at_angle;     /**< Differential cross section at specified θ */
    double angle_of_diff;     /**< The θ at which diff_at_angle is evaluated */
    double complex scatt_amplitude; /**< f(θ) at angle_of_diff */
} cross_section_t;

/**
 * @struct resonance_params_t
 * @brief  Resonance scattering parameters (L1) — Breit-Wigner / Fano.
 */
typedef struct {
    double resonance_energy; /**< Resonance position E_R [J] */
    double width;            /**< Resonance width Γ [J] (FWHM in energy) */
    double partial_width_elastic;  /**< Elastic partial width Γ_e [J] */
    double partial_width_inelastic;/**< Inelastic partial width Γ_i [J] */
    int    l;                /**< Dominant partial wave of resonance */
    double q_parameter;      /**< Fano asymmetry parameter q (∞ = BW limit) */
    double background_phase; /**< Background (potential) phase shift δ_bg */
} resonance_params_t;

/**
 * @struct classical_deflection_t
 * @brief  Result of a classical trajectory calculation (L1).
 */
typedef struct {
    double scattering_angle; /**< Deflection angle Θ(b) [rad] in (0,π] */
    double distance_closest_approach; /**< r_min [m] */
    double time_delay;       /**< Collision time delay relative to free [s] */
    int    orbiting;         /**< Flag: trajectory is orbiting (spiral) */
    int    glory;            /**< Flag: near glory scattering */
    int    rainbow;          /**< Flag: near rainbow scattering */
} classical_deflection_t;

/**
 * @struct wkb_params_t
 * @brief  Parameters for WKB (Jeffreys-Wentzel-Kramers-Brillouin)
 *         phase shift calculations (L1).
 */
typedef struct {
    int    num_turning_points; /**< Number of classical turning points */
    double turning_points[4];  /**< Turning point radii [m] */
    double phase_integral;     /**< ∫ k(r) dr between turning points */
    double maslov_index;       /**< Maslov index (typically 1/2 per TP) */
    double barrier_integral;   /**< ∫ |k(r)| dr through barrier (tunneling) */
} wkb_params_t;

/* ============================================================================
 * L2: Top-Level API — Collision Dynamics
 * ============================================================================ */

/**
 * @brief Initialise collision parameters from physical quantities.
 *
 * Given reduced mass μ, collision energy E, and impact parameter b,
 * compute derived quantities (v_rel, k, λ_dB) and set defaults.
 *
 * @param params    [out] Structure to populate
 * @param mu        Reduced mass [kg]
 * @param E         Collision energy [J]
 * @param b         Impact parameter [m]
 * @param potential Inter-particle potential function (may be NULL)
 * @return          0 on success, -1 on invalid parameters
 *
 * Theorem: k = √(2μE)/ħ  (de Broglie relation)
 * Complexity: O(1)
 */
int collision_params_init(collision_params_t *params,
                          double mu, double E, double b,
                          collision_potential_fn potential,
                          const void *pot_params);

/**
 * @brief Set radial grid for numerical integration.
 *
 * Defaults: r_min = 0.05 a₀, r_max = 100 a₀, N = 2000.
 *
 * @param params [in/out] Parameter structure to modify
 * @param r_min  Inner cutoff [m]
 * @param r_max  Outer cutoff [m]
 * @param n      Number of grid points
 * @return       0 on success
 */
int collision_set_grid(collision_params_t *params,
                       double r_min, double r_max, int n);

/**
 * @brief Compute the de Broglie wavelength from mass and energy.
 *
 * λ_dB = h / √(2 m E)  for massive particles.
 *
 * @param mass  Particle mass [kg]
 * @param E     Kinetic energy [J]
 * @return      de Broglie wavelength [m]
 *
 * Theorem: de Broglie (1924), verified by Davisson–Germer (1927).
 * Complexity: O(1)
 */
double collision_de_broglie_wavelength(double mass, double E);

/**
 * @brief Compute reduced mass of two-body system.
 *
 * μ = m₁ m₂ / (m₁ + m₂)
 *
 * @param m1  Mass of first body [kg]
 * @param m2  Mass of second body [kg]
 * @return    Reduced mass [kg]
 *
 * Complexity: O(1)
 */
double collision_reduced_mass(double m1, double m2);

/**
 * @brief Compute relative speed from reduced mass and energy.
 *
 * v_rel = √(2E/μ)
 *
 * @param mu  Reduced mass [kg]
 * @param E   Collision energy [J]
 * @return    Relative speed [m/s]
 *
 * Complexity: O(1)
 */
double collision_relative_velocity(double mu, double E);

/**
 * @brief Compute classical angular momentum from impact parameter.
 *
 * L = b √(2μE) = μ v_rel b
 *
 * @param mu  Reduced mass [kg]
 * @param E   Collision energy [J]
 * @param b   Impact parameter [m]
 * @return    Angular momentum magnitude [J·s]
 *
 * Complexity: O(1)
 */
double collision_angular_momentum(double mu, double E, double b);

/**
 * @brief Convert energy in eV to SI Joules.
 *
 * @param eV  Energy in electron-volts
 * @return    Energy in Joules [J]
 *
 * Complexity: O(1)
 */
double collision_ev_to_joule(double eV);

/**
 * @brief Convert energy in SI Joules to eV.
 *
 * @param J  Energy in Joules [J]
 * @return   Energy in electron-volts
 *
 * Complexity: O(1)
 */
double collision_joule_to_ev(double J);

/**
 * @brief Convert cross section in m² to atomic units a₀².
 *
 * @param sigma_m2  Cross section [m²]
 * @return          Cross section in a₀²
 *
 * Complexity: O(1)
 */
double collision_sigma_to_atomic(double sigma_m2);

/**
 * @brief Convert cross section from atomic units a₀² to m².
 *
 * @param sigma_au  Cross section [a₀²]
 * @return          Cross section [m²]
 *
 * Complexity: O(1)
 */
double collision_sigma_from_atomic(double sigma_au);

/* ============================================================================
 * L2: Additional Core Utilities
 * ============================================================================ */

/* Legendre polynomial P_l(x) by recurrence */
double collision_legendre(int l, double x);

/* Spherical Bessel function j_l(x), regular at origin */
double collision_spherical_bessel_j(int l, double x);

/* Spherical Neumann function n_l(x), irregular at origin */
double collision_spherical_neumann_n(int l, double x);

/* Spherical Bessel derivative j_l'(x) */
double collision_spherical_bessel_j_derivative(int l, double x);

/* Spherical Neumann derivative n_l'(x) */
double collision_spherical_neumann_n_derivative(int l, double x);

/* Riccati-Bessel functions */
double collision_riccati_bessel_psi(int l, double x);
double collision_riccati_bessel_chi(int l, double x);

/* Complex log-Gamma (Stirling approximation) */
double complex collision_lgamma_complex(double complex z);

/* Classical turning point for general potential */
double collision_classical_turning_point(double E, double b,
    double (*V)(double r, const void *params), const void *pot_params,
    double r_guess_min, double r_guess_max);

/* Detailed balance cross section */
double collision_detailed_balance_cross_section(
    double sigma_forward, double E_forward, int g_forward,
    double E_backward, int g_backward);

/* Time-reversal symmetry check */
int collision_verify_time_reversal(const double *phase_shifts, int l_max);

/* Gauss-Legendre quadrature */
int collision_gauss_legendre(double *x, double *w, int n);

/* Composite quadrature */
double collision_composite_quad(double a, double b, int n_sub, int n_gl,
    double (*integrand)(double x, const void *params), const void *params);

/* Radial grids */
int collision_log_grid(double *r, int n, double r_min, double r_max);
int collision_uniform_grid(double *r, int n, double r_min, double r_max);

/* Wigner 3j symbol estimate */
double collision_wigner_3j_estimate(int j1, int j2, int j3,
    int m1, int m2, int m3);

/* Centrifugal barrier height */
double collision_centrifugal_barrier_height(int l, double mu,
    double C_n, double n);

/* Sommerfeld parameter */
double collision_sommerfeld_parameter(double Z1, double Z2,
    double mu, double E);

/* Thermal de Broglie wavelength */
double collision_thermal_de_broglie(double mass, double T);

/* Wave number consistency */
double collision_wave_number_consistency(const collision_params_t *params);

#endif /* COLLISION_DYNAMICS_H */
