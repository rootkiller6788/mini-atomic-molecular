/**
 * @file atomic_structure.h
 * @brief Atomic Structure — Core Definitions, Constants, and API
 *
 * Comprehensive atomic structure computation library covering:
 * - Hydrogenic atoms (Bohr, Schrödinger solutions)
 * - Multi-electron atoms (Hartree-Fock, configurations, term symbols)
 * - Fine and hyperfine structure
 * - Radiative transitions and selection rules
 * - External fields (Zeeman, Stark, Paschen-Back effects)
 * - Thomas-Fermi statistical model and quantum defect theory
 *
 * Reference courses and texts:
 *   - MIT 8.421 / 8.422 (Atomic and Optical Physics I & II)
 *   - Bransden & Joachain, "Physics of Atoms and Molecules" (2nd ed., 2003)
 *   - C. J. Foot, "Atomic Physics" (Oxford Master Series, 2005)
 *   - Condon & Shortley, "Theory of Atomic Spectra" (1935)
 *   - J. C. Slater, "Quantum Theory of Atomic Structure" (1960)
 *   - I. I. Sobelman, "Atomic Spectra and Radiative Transitions" (2nd ed., 1992)
 *
 * @section knowledge_levels Knowledge Coverage
 *   L1 - Definitions: CODATA constants, atomic units, core data types
 *   L2 - Core Concepts: Bohr quantization, quantum defect, screening
 *   L3 - Math Structures: angular momentum algebra, spherical harmonics,
 *        Clebsch-Gordan coefficients, 3j/6j symbols
 *   L4 - Fundamental Laws: Schrödinger equation for H, selection rules,
 *        Aufbau principle, Hund's rules, Fermi golden rule
 *   L5 - Computational Methods: Hartree-Fock SCF, radial ODE integration,
 *        Thomas-Fermi solution, matrix diagonalization
 *   L6 - Canonical Systems: hydrogen energy levels, helium ground state,
 *        alkali doublets, fine-structure splitting, Zeeman patterns
 *   L7 - Applications: atomic clocks, astrophysical line identification,
 *        laser spectroscopy of atoms
 *   L8 - Advanced Topics: multi-configuration HF, Lamb shift, Breit interaction
 *   L9 - Research Frontiers: Rydberg atoms, exotic atoms
 */

#ifndef ATOMIC_STRUCTURE_H
#define ATOMIC_STRUCTURE_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* Ensure mathematical constants are available (C99 compliance) */
#ifndef M_PI
#define M_PI        3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2     1.41421356237309504880
#endif
#ifndef M_1_PI
#define M_1_PI      0.31830988618379067154
#endif
#ifndef M_LN2
#define M_LN2       0.69314718055994530942
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*
 * ============================================================================
 * L1: Fundamental Physical Constants (CODATA 2018)
 * ============================================================================
 */

/** Reduced Planck constant h/(2π) [J·s] */
#define AS_HBAR             1.054571817e-34

/** Elementary charge [C] */
#define AS_E_CHARGE         1.602176634e-19

/** Electron rest mass [kg] */
#define AS_M_E              9.1093837015e-31

/** Speed of light in vacuum [m/s] */
#define AS_C                299792458.0

/** Vacuum electric permittivity [F/m] */
#define AS_EPSILON0         8.8541878128e-12

/** Bohr radius a_0 = 4πε₀ħ²/(m_e e²) [m] */
#define AS_A0               5.29177210903e-11

/** Hartree energy E_h = e²/(4πε₀a₀) [J] = 27.2114 eV */
#define AS_E_HARTREE        4.3597447222071e-18

/** Rydberg constant R∞ [m⁻¹] */
#define AS_RY_INF           10973731.568157

/** Fine-structure constant α = e²/(4πε₀ħc) ≈ 1/137.036 */
#define AS_ALPHA_FS         7.2973525693e-3

/** Inverse fine-structure constant */
#define AS_ALPHA_FS_INV     137.035999084

/** Bohr magneton μ_B = eħ/(2m_e) [J/T] */
#define AS_MU_B             9.2740100783e-24

/** Nuclear magneton μ_N = eħ/(2m_p) [J/T] */
#define AS_MU_N             5.0507837461e-27

/** Electron g-factor (QED corrected) */
#define AS_G_S              2.00231930436256

/** Boltzmann constant [J/K] */
#define AS_KB               1.380649e-23

/** Planck constant [J·s] */
#define AS_H                6.62607015e-34

/** Proton rest mass [kg] */
#define AS_M_P              1.67262192369e-27

/** Ground-state hydrogen ionization energy [eV] — Rydberg unit of energy */
#define AS_RY_EV            13.605693122994

/*
 * ============================================================================
 * L1: Atomic Unit Conversions (Hartree atomic units)
 * ============================================================================
 *
 * In atomic units: ħ = m_e = e = 4πε₀ = 1
 * Length unit:  1 a.u. = a₀ (Bohr) = 0.529177 Å
 * Energy unit:  1 a.u. = E_h (Hartree) = 27.2114 eV
 * Time unit:    1 a.u. = ħ/E_h = 24.1888 as
 * Velocity:     1 a.u. = αc = 2.18769×10⁶ m/s
 * E-field:      1 a.u. = E_h/(e a₀) = 5.14221×10¹¹ V/m
 */

/** Convert eV to Hartree atomic units */
static inline double as_ev_to_au(double e_ev) {
    return e_ev / 27.211386245988;
}

/** Convert Hartree to eV */
static inline double as_au_to_ev(double e_au) {
    return e_au * 27.211386245988;
}

/** Convert nm to Bohr radii */
static inline double as_nm_to_au(double x_nm) {
    return x_nm * 1e-9 / AS_A0;
}

/** Convert Bohr radii to nm */
static inline double as_au_to_nm(double x_au) {
    return x_au * AS_A0 * 1e9;
}

/** Convert cm⁻¹ (wavenumber) to eV */
static inline double as_wn_to_ev(double wn_cm1) {
    return wn_cm1 * 1.239841984e-4;
}

/** Convert eV to cm⁻¹ */
static inline double as_ev_to_wn(double e_ev) {
    return e_ev / 1.239841984e-4;
}

/** Convert frequency [Hz] to eV */
static inline double as_hz_to_ev(double nu_hz) {
    return nu_hz * AS_H / AS_E_CHARGE;
}

/** Convert eV to angular frequency [rad/s] */
static inline double as_ev_to_omega(double e_ev) {
    return e_ev * AS_E_CHARGE / AS_HBAR;
}

/*
 * ============================================================================
 * L1: Quantum Numbers and Atomic Shells
 * ============================================================================
 */

/** Principal quantum number n (1, 2, 3, ...) */
/** Azimuthal quantum number l (0 = s, 1 = p, 2 = d, 3 = f, ...) */
/** Magnetic quantum number m_l (-l, ..., +l) */
/** Spin quantum number m_s (-1/2, +1/2) */

/** Maximum principal quantum number supported */
#define AS_MAX_N       50
/** Maximum orbital angular momentum supported */
#define AS_MAX_L       20

/** Spectroscopic notation for orbital angular momentum l */
static inline char as_l_to_letter(int l) {
    static const char letters[] = "spdfghiklmnoqrtuvwxyz";
    if (l < 0 || l > 20) return '?';
    return letters[l];
}

/** Get l from spectroscopic letter (s→0, p→1, d→2, f→3, ...) */
int as_letter_to_l(char letter);

/** Get degeneracy of shell nl: 2*(2l+1) */
static inline int as_shell_degeneracy(int l) {
    return 2 * (2 * l + 1);
}

/** Get maximum electrons for principal shell n */
static inline int as_n_shell_capacity(int n) {
    return 2 * n * n;
}

/*
 * ============================================================================
 * L1: Core Data Structures
 * ============================================================================
 */

/**
 * @brief Hydrogen-like atomic state quantum numbers
 *
 * Characterised by (n, l, m_l). For spin-included states,
 * also (m_s) or (j, m_j) in coupled basis.
 */
typedef struct {
    int     n;          /**< Principal quantum number n ≥ 1 */
    int     l;          /**< Orbital angular momentum 0 ≤ l < n */
    int     m_l;        /**< Magnetic quantum number -l ≤ m_l ≤ l */
    double  energy;     /**< Energy in Hartree (or eV, depending on context) */
    int     is_valid;   /**< Flag: valid quantum numbers? */
} as_hydrogenic_state;

/**
 * @brief Energy level with fine-structure (LS coupling)
 *
 * Label: n ^(2S+1)L_J  (e.g., 3 ^2P_{3/2} for Na D2 line)
 */
typedef struct {
    int     n;          /**< Principal quantum number */
    int     l;          /**< Orbital angular momentum */
    int     S;          /**< Total spin (×2: singlet=2, doublet=1, triplet=3...) */
    int     J;          /**< Total angular momentum (×2: J = 2*j for half-integer) */
    int     two_S;      /**< Store 2S for half-integer handling */
    int     two_L;      /**< Store 2L */
    int     two_J;      /**< Store 2J */
    double  energy;     /**< Energy [eV] */
    char    term_symbol[32]; /**< Spectroscopic term string */
} as_energy_level;

/**
 * @brief Angular momentum state (j, m_j) in the coupled basis
 */
typedef struct {
    double  j;          /**< Total angular momentum (integer or half-integer) */
    double  m_j;        /**< Magnetic projection -j ≤ m_j ≤ j */
    int     two_j;      /**< 2*j for exact integer storage */
    int     two_m;      /**< 2*m_j */
} as_angular_state;

/**
 * @brief Clebsch-Gordan coefficient ⟨j₁ m₁, j₂ m₂ | J M⟩
 *
 * Storage for precomputed CG coefficients in angular momentum coupling.
 */
typedef struct {
    int     two_j1, two_m1;
    int     two_j2, two_m2;
    int     two_J, two_M;
    double  value;      /**< CG coefficient value */
} as_cg_coefficient;

/**
 * @brief Radial wavefunction on a discrete grid
 */
typedef struct {
    int     n_points;
    double  r_min;
    double  r_max;
    double  dr;
    double *r;          /**< Radial coordinates [a₀] */
    double *P;          /**< P(r) = r·R(r) radial function */
    double *R;          /**< R(r) = P(r)/r */
    int     n, l;       /**< Quantum numbers */
    double  norm;       /**< Normalization integral */
} as_radial_wf;

/**
 * @brief Fine-structure contributions for a given state
 *
 * H_fs = H_so + H_Darwin + H_rel (relativistic mass correction)
 */
typedef struct {
    double  spin_orbit;       /**< Spin-orbit coupling energy [eV] */
    double  darwin;           /**< Darwin term [eV] (contact interaction for l=0) */
    double  relativistic;     /**< Relativistic mass-velocity correction [eV] */
    double  total_fs;         /**< Total fine-structure shift [eV] */
    double  lamb_shift;       /**< Lamb shift [eV] (QED, l-dependent splitting) */
} as_fine_structure;

/**
 * @brief Hyperfine-structure parameters
 *
 * Magnetic dipole hyperfine constant A_hfs and electric quadrupole constant B_hfs.
 * ΔE_hfs = (A/2)·K + B·[3K(K+1)/4 - I(I+1)J(J+1)] / [2I(2I-1)J(2J-1)]
 * where K = F(F+1) - I(I+1) - J(J+1)
 */
typedef struct {
    double  A_hfs;      /**< Magnetic dipole hyperfine constant [MHz or eV] */
    double  B_hfs;      /**< Electric quadrupole hyperfine constant [MHz or eV] */
    double  I;          /**< Nuclear spin (half-integer possible) */
    double  J;          /**< Total electronic angular momentum */
    double  F;          /**< Total atomic angular momentum F = I+J, ..., |I-J| */
    double  energy_shift; /**< Hyperfine energy shift */
} as_hyperfine;

/**
 * @brief Spectral transition line
 *
 * Connecting lower state i → upper state k.
 */
typedef struct {
    int     n_lower, l_lower;
    int     n_upper, l_upper;
    double  two_J_lower;    /**< 2*J of lower state */
    double  two_J_upper;    /**< 2*J of upper state */
    double  wavelength;     /**< Vacuum wavelength [nm] */
    double  wavenumber;     /**< Wavenumber [cm⁻¹] */
    double  frequency;      /**< Frequency [Hz] */
    double  energy;         /**< Transition energy [eV] */
    double  einstein_A;     /**< Spontaneous emission coefficient [s⁻¹] */
    double  einstein_B;     /**< Absorption coefficient [m³/(J·s²)] */
    double  oscillator_strength; /**< Absorption oscillator strength f_ik */
    double  line_strength_S;     /**< Line strength [a.u.] */
    int     is_e1_allowed;  /**< Electric dipole allowed? */
    int     is_m1_allowed;  /**< Magnetic dipole allowed? */
    int     is_e2_allowed;  /**< Electric quadrupole allowed? */
} as_spectral_line;

/**
 * @brief Electron configuration for multi-electron atom
 */
typedef struct {
    int     Z;          /**< Atomic number */
    int     N_elec;     /**< Number of electrons */
    int     n_occupied; /**< Number of occupied orbitals */
    int     n_shell;    /**< Number of (nl) subshells */
    int     n_l[AS_MAX_N * AS_MAX_N]; /**< n for each subshell */
    int     l_l[AS_MAX_N * AS_MAX_N]; /**< l for each subshell */
    int     occ[AS_MAX_N * AS_MAX_N]; /**< occupation number for each subshell */
    char    config_string[256];        /**< String representation, e.g., 1s²2s²2p⁶ */
    double  total_energy;              /**< Total energy [Hartree] */
} as_electron_config;

/**
 * @brief Term symbol for LS coupling: ^{2S+1}L_J
 */
typedef struct {
    int     two_S;      /**< 2*S */
    int     L;          /**< Total orbital angular momentum */
    int     two_J;      /**< 2*J */
    int     parity;     /**< +1 = even, -1 = odd */
    char    symbol[32]; /**< e.g., "^3P_2" or "^2D_{3/2}" */
} as_term_symbol;

/**
 * @brief Single-electron orbital in Hartree-Fock (radial part)
 */
typedef struct {
    int     n, l;
    int     n_points;
    double *r;          /**< Radial grid */
    double *P;          /**< P(r) = r·R(r) */
    double  energy;     /**< Orbital energy (diagonal Fock matrix element) */
    int     occupancy;  /**< Number of electrons in this orbital (0, 1, or 2) */
} as_orbital;

/**
 * @brief Hartree-Fock atom (non-relativistic, LS-averaged)
 */
typedef struct {
    int     Z;
    int     N_elec;
    int     n_orbitals;         /**< Number of occupied orbitals */
    as_orbital **orbitals;      /**< Array of radial orbitals */
    double   *V_dir;            /**< Direct (Coulomb) potential on grid */
    double   *V_exc;            /**< Exchange potential on grid */
    int      n_grid;
    double  *r_grid;
    double   E_total;           /**< Total HF energy [Hartree] */
    double   E_kinetic;
    double   E_nuclear;
    double   E_coulomb;
    double   E_exchange;
    int      converged;         /**< SCF converged? */
    int      iteration;
    double   convergence_error;
} as_hartree_fock;

/**
 * @brief Thomas-Fermi statistical atom
 */
typedef struct {
    int     Z;
    int     n_points;
    double *x;          /**< Scaled coordinate x = r/μ, μ = b*a₀/Z^{1/3} */
    double *phi;        /**< Screening function φ(x) */
    double *rho;        /**< Electron density n(r) */
    double  mu;         /**< Scaling parameter */
    double  r_max;
    double  dr;
} as_thomas_fermi;

/**
 * @brief Zeeman effect splitting (anomalous for J≠0)
 *
 * ΔE = g_J · μ_B · m_J · B
 */
typedef struct {
    int     n, l;
    double  two_J;
    double  g_Lande;    /**< Landé g-factor */
    double  B_field;    /**< Magnetic field [T] */
    int     n_components;
    double  m_J_values[21];       /**< m_J projections */
    double  energy_shifts[21];    /**< Energy shifts [eV] */
    double  splittings_gap[20];   /**< Adjacent energy gaps [eV] */
} as_zeeman_splitting;

/**
 * @brief Stark effect (linear and quadratic)
 *
 * Hydrogen: linear Stark (n-manifold mixing)
 * Non-hydrogenic: quadratic Stark (ΔE = -α_p·E²/2)
 */
typedef struct {
    int     n, l;
    double  two_J;
    double  E_field;            /**< Electric field [V/m] */
    double  linear_shift;       /**< Linear Stark shift [eV] */
    double  quadratic_shift;    /**< Quadratic Stark shift [eV] */
    double  polarizability;     /**< Atomic polarizability α [a.u.] */
    double  total_shift;
    int     n_states_in_manifold;
    double  *stark_matrix;      /**< Stark Hamiltonian in n-manifold */
    double  *stark_eigenvalues; /**< Sorted eigenvalues */
} as_stark_effect;

/**
 * @brief Quantum defect parameters for alkali atoms
 *
 * Effective quantum number: n* = n - δ_l
 * where δ_l = δ₀ + δ₂/(n-δ₀)² is the Rydberg-Ritz expansion.
 */
typedef struct {
    double  delta_s;     /**< Quantum defect for l=0 (s-states) */
    double  delta_p;     /**< Quantum defect for l=1 (p-states) */
    double  delta_d;     /**< Quantum defect for l=2 (d-states) */
    double  delta_f;     /**< Quantum defect for l=3 (f-states) */
    double  delta_0[4];  /**< δ₀: zero-order defect per l */
    double  delta_2[4];  /**< δ₂: Ritz expansion coefficient per l */
    double  ionization_energy;  /**< Ionization energy [eV] */
    int     Z;           /**< Atomic number */
    char    symbol[4];   /**< Chemical symbol, e.g., "Na", "K", "Rb" */
} as_quantum_defect;

/*
 * ============================================================================
 * L2: Hydrogen Atom — Bohr-Sommerfeld Model
 * ============================================================================
 */

/**
 * @brief Bohr radius for hydrogen-like ion with nuclear charge Z
 *
 * a_Z = a₀ / Z
 *
 * @param Z Nuclear charge
 * @return Bohr radius [m]
 */
static inline double as_bohr_radius_Z(double Z) {
    return (Z > 0.0) ? AS_A0 / Z : 0.0;
}

/**
 * @brief Bohr orbital velocity for state n of hydrogen-like ion
 *
 * v_n = Z·αc / n   (in SI units)
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @return Orbital velocity [m/s]
 */
static inline double as_bohr_velocity(int Z, int n) {
    return (n > 0) ? Z * AS_ALPHA_FS * AS_C / n : 0.0;
}

/**
 * @brief Bohr energy levels (non-relativistic)
 *
 * E_n = - (Z² / n²) · E_Ry = -Z²·13.6057 eV / n²
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @return Energy [eV]
 */
double as_hydrogen_energy_ev(int Z, int n);

/**
 * @brief Hydrogen energy including reduced mass correction
 *
 * E_n(M) = E_n(∞) · μ/m_e   where μ = m_e·M/(m_e+M)
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @param M Nuclear mass [kg]
 * @return Energy [eV]
 */
double as_hydrogen_energy_reduced_mass(int Z, int n, double M);

/**
 * @brief Rydberg formula for transition wavenumber
 *
 * 1/λ = R_M · (1/n₁² - 1/n₂²)    (n₂ > n₁)
 *
 * @param n1 Lower principal quantum number
 * @param n2 Upper principal quantum number
 * @param R_M Rydberg constant for isotope of mass M [m⁻¹]
 * @return Wavenumber [m⁻¹]
 */
double as_rydberg_wavenumber(int n1, int n2, double R_M);

/**
 * @brief Rydberg constant for isotope of mass M
 *
 * R_M = R∞ / (1 + m_e/M)
 *
 * @param M Nuclear mass [kg]
 * @return Rydberg constant [m⁻¹]
 */
double as_rydberg_constant_mass(double M);

/*
 * ============================================================================
 * L2: Hydrogen Radial Wavefunctions (Schrödinger Equation)
 * ============================================================================
 */

/* --- Hydrogenic radial wavefunctions (non-relativistic) --- */

/**
 * @brief Evaluate hydrogenic radial wavefunction R_{nl}(r) at point r
 *
 * R_{nl}(r) = sqrt((2Z/na₀)³ · (n-l-1)!/(2n·(n+l)!)) ·
 *             (2Zr/(na₀))^l · L_{n-l-1}^{2l+1}(2Zr/(na₀)) · exp(-Zr/(na₀))
 *
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param Z Nuclear charge
 * @param r Radial coordinate [a₀]
 * @return R_{nl}(r)
 */
double as_hydrogenic_radial_R(int n, int l, int Z, double r);

/**
 * @brief Evaluate associated Laguerre polynomial L_n^k(x) recursively
 *
 * L_0^k(x) = 1
 * L_1^k(x) = 1 + k - x
 * L_n^k(x) = ((2n+k-1-x)·L_{n-1}^k(x) - (n+k-1)·L_{n-2}^k(x)) / n
 *
 * @param n Degree (n ≥ 0)
 * @param k Order (k ≥ 0)
 * @param x Argument
 * @return L_n^k(x)
 */
double as_laguerre_L(int n, int k, double x);

/**
 * @brief Normalized associated Legendre function P_l^m(cos θ)
 *
 * Including Condon-Shortley phase: P_l^m(x) = (-1)^m·(1-x²)^{m/2}·d^m P_l(x)/dx^m
 *
 * @param l Degree
 * @param m Order (|m| ≤ l)
 * @param x cos(θ) ∈ [-1, 1]
 * @return P_l^m(x)
 */
double as_legendre_P(int l, int m, double x);

/**
 * @brief Spherical harmonic Y_{lm}(θ, φ)
 *
 * Y_{lm}(θ,φ) = (-1)^m·sqrt((2l+1)/(4π)·(l-m)!/(l+m)!)·P_l^m(cos θ)·exp(imφ)
 *
 * Stores real and imaginary parts.
 *
 * @param l Degree
 * @param m Order
 * @param theta Polar angle [rad]
 * @param phi Azimuthal angle [rad]
 * @param re Output: real part
 * @param im Output: imaginary part
 */
void as_spherical_harmonic(int l, int m, double theta, double phi,
                           double *re, double *im);

/**
 * @brief Radial probability density r²|R_{nl}(r)|² for hydrogenic atom
 *
 * @param n, l Quantum numbers
 * @param Z Nuclear charge
 * @param r Radial coordinate [a₀]
 * @return r²·|R_{nl}(r)|²
 */
double as_radial_probability_density(int n, int l, int Z, double r);

/**
 * @brief Expectation value ⟨r^k⟩ for hydrogenic state (n, l)
 *
 * Analytic formulas from Kramers' recurrence relation.
 *
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param k Power of r (integer)
 * @return ⟨r^k⟩ [a₀^k]
 */
double as_hydrogenic_expectation_rk(int n, int l, int k);

/**
 * @brief Compute radial wavefunction on a discrete grid
 *
 * Allocates and fills as_radial_wf with P_{nl}(r) = r·R_{nl}(r).
 *
 * @param n, l Quantum numbers
 * @param Z Nuclear charge
 * @param r_min Minimum radius [a₀]
 * @param r_max Maximum radius [a₀]
 * @param n_points Number of grid points
 * @return Pointer to allocated radial wavefunction, or NULL on failure.
 */
as_radial_wf *as_radial_wf_alloc(int n, int l, int Z,
                                  double r_min, double r_max, int n_points);

/** Free radial wavefunction memory */
void as_radial_wf_free(as_radial_wf *wf);

/** Normalize radial wavefunction: ∫₀^∞ P(r)² dr = 1 */
void as_radial_wf_normalize(as_radial_wf *wf);

/**
 * @brief Numerically solve radial Schrödinger equation for potential V(r)
 *
 * Uses Numerov method (5th order for y'' = f(r)·y(r)):
 * (1 - h²/12·f_{i+1})·y_{i+1} = 2(1+5h²/12·f_i)·y_i - (1-h²/12·f_{i-1})·y_{i-1}
 *
 * where f(r) = -2(E - V(r) - l(l+1)/(2r²))   (in atomic units)
 *
 * @param l Angular momentum
 * @param E Energy guess (on input) / converged energy (on output) [Hartree]
 * @param V Potential array on grid
 * @param r Radial grid
 * @param n_points Number of grid points
 * @param P Output radial function P(r) = r·R(r)
 * @param nodes Expected number of nodes = n-l-1
 * @return Number of nodes found, or -1 on error
 */
int as_numerov_radial(int l, double *E, const double *V, const double *r,
                      int n_points, double *P, int nodes);

/**
 * @brief Numerov outward integration from origin
 *
 * Integrates y'' = f(r)·y(r) from r_min outward by one step.
 *
 * Starting condition near origin: y ~ r^{l+1}
 *
 * @param l Angular momentum
 * @param f Function values f(r) = -2(E - V(r) - l(l+1)/(2r²))
 * @param h Step size
 * @param n_steps Number of points to integrate
 * @param y Output wavefunction values
 */
void as_numerov_outward(int l, const double *f, double h, int n_steps, double *y);

/*
 * ============================================================================
 * L3: Angular Momentum Algebra
 * ============================================================================
 */

/**
 * @brief Compute Clebsch-Gordan coefficient ⟨j₁ m₁, j₂ m₂ | J M⟩
 *
 * Uses Racah's formula (sum over k with factorial ratios).
 * Inputs and outputs use 2× values for exact half-integer handling.
 *
 * @param two_j1, two_m1 2× quantum numbers for first angular momentum
 * @param two_j2, two_m2 2× quantum numbers for second angular momentum
 * @param two_J, two_M   2× quantum numbers for total angular momentum
 * @return CG coefficient value
 */
double as_clebsch_gordan(int two_j1, int two_m1, int two_j2, int two_m2,
                          int two_J, int two_M);

/**
 * @brief Compute Wigner 3j symbol ( j₁ j₂ j₃ ; m₁ m₂ m₃ )
 *
 * Related to CG coefficient by:
 * ⟨j₁ m₁, j₂ m₂ | j₃ m₃⟩ = (-1)^{j₁-j₂+m₃}·√(2j₃+1)·(j₁ j₂ j₃; m₁ m₂ -m₃)
 *
 * @param two_j1, two_m1 2× values for j₁, m₁
 * @param two_j2, two_m2 2× values for j₂, m₂
 * @param two_j3, two_m3 2× values for j₃, m₃
 * @return Wigner 3j symbol
 */
double as_wigner_3j(int two_j1, int two_m1, int two_j2, int two_m2,
                     int two_j3, int two_m3);

/**
 * @brief Compute Wigner 6j symbol { j₁ j₂ j₃ ; j₄ j₅ j₆ }
 *
 * @param two_j1..two_j6 2× angular momenta
 * @return Wigner 6j symbol
 */
double as_wigner_6j(int two_j1, int two_j2, int two_j3,
                     int two_j4, int two_j5, int two_j6);

/**
 * @brief Landé g-factor for LS coupling
 *
 * g_J = 1 + [J(J+1) + S(S+1) - L(L+1)] / [2J(J+1)]
 *
 * For J = 0: g_J = 0 (by convention, but use with care)
 *
 * @param two_L 2*L
 * @param two_S 2*S
 * @param two_J 2*J
 * @return Landé g-factor
 */
double as_lande_g_factor(int two_L, int two_S, int two_J);

/**
 * @brief Reduced matrix element of spherical tensor operator T^(k)_q
 *
 * Wigner-Eckart theorem:
 * ⟨j' m'|T^(k)_q|j m⟩ = ⟨j m, k q | j' m'⟩ · ⟨j'||T^(k)||j⟩ / √(2j'+1)
 *
 * @param two_j, two_m Initial angular momentum (×2)
 * @param two_k, two_q Tensor rank and component (×2)
 * @param two_jp, two_mp Final angular momentum (×2)
 * @param reduced_matrix_element ⟨j'||T^(k)||j⟩
 * @return Matrix element ⟨j' m'|T^(k)_q|j m⟩
 */
double as_wigner_eckart_matrix(int two_j, int two_m,
                                int two_k, int two_q,
                                int two_jp, int two_mp,
                                double reduced_matrix_element);

/*
 * ============================================================================
 * L4: Fine Structure
 * ============================================================================
 */

/**
 * @brief Spin-orbit coupling constant ζ_{nl} for hydrogenic states
 *
 * ζ_{nl} = (α²·Z⁴)/(2·n³·l·(l+1/2)·(l+1)) · E_h   (l > 0)
 *        = 0   (l = 0, no spin-orbit for s-states)
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @return Spin-orbit constant [eV]
 */
double as_spin_orbit_constant(int Z, int n, int l);

/**
 * @brief Spin-orbit energy splitting
 *
 * ΔE_{SO} = (ζ_{nl}/2) · [j(j+1) - l(l+1) - s(s+1)]
 *
 * For l > 0, two levels: j = l+1/2 and j = l-1/2
 * Difference: E(j=l+1/2) - E(j=l-1/2) = ζ_{nl}·(l+1/2)
 *
 * @param zeta Spin-orbit constant [eV]
 * @param l Orbital angular momentum
 * @param two_j 2*j for the state
 * @return Spin-orbit shift [eV]
 */
double as_spin_orbit_shift(double zeta, int l, double two_j);

/**
 * @brief Relativistic mass-velocity correction (p⁴ term)
 *
 * For hydrogenic states:
 * ΔE_rel = -(Zα)²·E_n · [4n/(l+1/2) - 3] / n²
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @return Relativistic correction [eV]
 */
double as_relativistic_correction(int Z, int n, int l);

/**
 * @brief Darwin term (contact term for s-states, l=0)
 *
 * ΔE_Darwin = (Zα)²·|ψ(0)|²·πħ²/(2m_e²c²) = δ_{l,0}·Z⁴α²·E_h/(2n³)
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @return Darwin correction [eV]
 */
double as_darwin_correction(int Z, int n, int l);

/**
 * @brief Complete fine-structure calculation for hydrogenic state
 *
 * Sums spin-orbit, relativistic, and Darwin terms.
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param two_j 2*j
 * @return Pointer to filled as_fine_structure struct (heap-allocated)
 */
as_fine_structure *as_fine_structure_compute(int Z, int n, int l, double two_j);

/** Free fine-structure result */
void as_fine_structure_free(as_fine_structure *fs);

/**
 * @brief Lamb shift estimate (n=2, hydrogenic)
 *
 * ΔE(n=2, j=1/2) − ΔE(n=2, j=1/2, l=0) ≈ 1057.8 MHz ≈ 4.374×10⁻⁶ eV
 *
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param two_j 2*j
 * @return Lamb shift [eV]
 */
double as_lamb_shift_estimate(int n, int l, double two_j);

/*
 * ============================================================================
 * L4: Hyperfine Structure
 * ============================================================================
 */

/**
 * @brief Compute hyperfine A coefficient from Fermi contact term
 *
 * A = (2/3)·μ₀·g_I·μ_N·g_S·μ_B·|ψ(0)|² / (I·J)
 *
 * For hydrogen 1s ground state: A ≈ 1420.405751766 MHz (21 cm line)
 *
 * @param Z Nuclear charge
 * @param n Principal quantum number
 * @param g_I Nuclear g-factor
 * @param I Nuclear spin
 * @param J Total electronic angular momentum
 * @return A_hfs [MHz]
 */
double as_hyperfine_A_fermi_contact(int Z, int n, double g_I, double I, double J);

/**
 * @brief Hyperfine energy shift
 *
 * ΔE_HFS = (A/2)·K + B·[3K(K+1)/4 - I(I+1)J(J+1)] / [2I(2I-1)J(2J-1)]
 *
 * where K = F(F+1) - I(I+1) - J(J+1)
 *
 * @param A_hfs Magnetic dipole constant [MHz]
 * @param B_hfs Electric quadrupole constant [MHz]
 * @param I Nuclear spin
 * @param J Electronic angular momentum
 * @param F Total angular momentum
 * @return Hyperfine shift [MHz]
 */
double as_hyperfine_energy_shift(double A_hfs, double B_hfs,
                                  double I, double J, double F);

/**
 * @brief Hyperfine interval rule
 *
 * ΔE(F) - ΔE(F-1) = A·F   (for B=0, i.e., pure magnetic dipole)
 *
 * @param A_hfs Hyperfine A constant [MHz]
 * @param F Upper F value in interval
 * @return Interval energy [MHz]
 */
double as_hyperfine_interval_A(double A_hfs, double F);

/*
 * ============================================================================
 * L4: Radiative Transitions
 * ============================================================================
 */

/**
 * @brief Electric dipole selection rules check
 *
 * Δl = ±1, Δj = 0, ±1 (but not j=0→j=0), Δm_j = 0, ±1,
 * parity must change.
 *
 * @param li, lf Initial and final l
 * @param two_ji, two_jf Initial and final 2*j
 * @param two_mi, two_mf Initial and final 2*m_j
 * @return 1 if E1 allowed, 0 otherwise
 */
int as_e1_selection_rule(int li, int lf, int two_ji, int two_jf,
                          int two_mi, int two_mf);

/**
 * @brief Magnetic dipole selection rules check
 *
 * Δl = 0, Δn = 0 (within same configuration), Δj = 0, ±1 (not 0→0)
 *
 * @return 1 if M1 allowed, 0 otherwise
 */
int as_m1_selection_rule(int ni, int nf, int li, int lf,
                          int two_ji, int two_jf);

/**
 * @brief Einstein A coefficient for E1 transition (spontaneous emission)
 *
 * A_{ul} = (16π³·ν³·|⟨u|D|l⟩|²) / (3ε₀·h·c³)
 *        = (2.0261×10⁻⁶)·ν³·S / g_u   [s⁻¹]  (ν in cm⁻¹, S in a.u.)
 *
 * @param wavenumber Transition wavenumber [cm⁻¹]
 * @param line_strength_S Line strength [a.u.]
 * @param g_upper Upper state degeneracy (2J+1)
 * @return A coefficient [s⁻¹]
 */
double as_einstein_A_e1(double wavenumber, double line_strength_S, int g_upper);

/**
 * @brief Einstein B coefficient for absorption
 *
 * B_{lu} = (c³)/(8πhν³)·(g_u/g_l)·A_{ul}
 *
 * @param A_ul Einstein A coefficient [s⁻¹]
 * @param g_lower, g_upper Degeneracies
 * @param frequency Transition frequency [Hz]
 * @return B_{lu} [m³/(J·s²)]
 */
double as_einstein_B_absorption(double A_ul, int g_lower, int g_upper,
                                 double frequency);

/**
 * @brief Absorption oscillator strength (f-value)
 *
 * f_{lu} = (4π·m_e·c·ε₀) / (π·e²) · hν·B_{lu}
 *        = (303.75)·g_u/g_l·λ²·A_{ul}   (λ in nm, A in 10⁸ s⁻¹)
 *
 * Sum rule: ∑_k f_{ik} = N  (Thomas-Reiche-Kuhn sum rule for N electrons)
 *
 * @param wavelength Transition wavelength [nm]
 * @param A_ul Einstein A [s⁻¹]
 * @param g_lower, g_upper Degeneracies
 * @return Absorption oscillator strength (positive for absorption)
 */
double as_oscillator_strength_absorption(double wavelength, double A_ul,
                                          int g_lower, int g_upper);

/**
 * @brief Emission oscillator strength
 *
 * f_{ul} = -(g_l/g_u)·f_{lu}  (negative by convention)
 *
 * @param f_abs Absorption oscillator strength
 * @param g_lower, g_upper Degeneracies
 * @return Emission oscillator strength (negative)
 */
double as_oscillator_strength_emission(double f_abs, int g_lower, int g_upper);

/**
 * @brief Reduced E1 matrix element for hydrogenic transition n,l → n',l'
 *
 * ⟨n'l'||r||nl⟩ = ∫₀^∞ P_{n'l'}(r)·r·P_{nl}(r) dr
 *
 * @param n1, l1 Initial state
 * @param n2, l2 Final state
 * @return Radial matrix element [a₀]
 */
double as_radial_dipole_matrix(int n1, int l1, int n2, int l2);

/**
 * @brief Line strength S (E1) for transition n,l → n',l'
 *
 * S = |⟨n'l'||r||nl⟩|² · (2l+1)·(2l'+1)·(l 1 l'; 0 0 0)²
 *     · max(l,l')
 *
 * @param n1,l1 Initial state
 * @param n2,l2 Final state
 * @return Line strength [a₀²]
 */
double as_e1_line_strength(int n1, int l1, int n2, int l2);

/**
 * @brief Transition rate for E1 spontaneous emission (summed over m')
 *
 * γ_{n'l'→nl} = A_{n'l'→nl}
 *
 * @param delta_E Transition energy [eV]
 * @param line_strength_S Line strength [a₀²]
 * @return Transition rate [s⁻¹]
 */
double as_e1_transition_rate(double delta_E, double line_strength_S);

/**
 * @brief Natural linewidth from lifetime
 *
 * Γ = ħ/τ = ħ·A  (FWHM in energy)
 *
 * @param A_ul Summed Einstein A coefficients [s⁻¹]
 * @return Natural linewidth Γ [eV]
 */
double as_natural_linewidth(double A_ul);

/*
 * ============================================================================
 * L5: Multi-Electron Atoms
 * ============================================================================
 */

/**
 * @brief Build electron configuration by Aufbau principle
 *
 * Fills orbitals in order: 1s, 2s, 2p, 3s, 3p, 4s, 3d, 4p, 5s, 4d, 5p, 6s, 4f, ...
 * (Madelung rule: n+l, then n)
 *
 * @param Z Atomic number
 * @param n_elec Number of electrons (typically Z for neutral)
 * @return Allocated electron configuration
 */
as_electron_config *as_aufbau_config(int Z, int n_elec);

/** Free electron configuration */
void as_electron_config_free(as_electron_config *cfg);

/**
 * @brief Determine ground-state term symbol for a configuration
 *
 * Uses Hund's rules:
 * 1. Maximise total S
 * 2. Maximise total L for given S
 * 3. For less-than-half-filled shell: J = |L-S|; for more-than-half: J = L+S
 *
 * @param cfg Electron configuration
 * @return Ground term symbol
 */
as_term_symbol as_hunds_rules_ground_term(const as_electron_config *cfg);

/**
 * @brief List all possible terms for an open-shell configuration l^N
 *
 * Uses group-theoretic branching rules.
 *
 * @param l Orbital angular momentum
 * @param N Number of equivalent electrons (1 ≤ N ≤ 4l+2)
 * @param terms Output array of term symbols
 * @param max_terms Maximum number of terms to return
 * @return Actual number of terms generated
 */
int as_equivalent_electron_terms(int l, int N, as_term_symbol *terms,
                                  int max_terms);

/**
 * @brief Parity of an electron configuration
 *
 * π = ∏_i (-1)^{l_i} = (-1)^{∑ l_i}
 *
 * @param cfg Electron configuration
 * @return +1 (even) or -1 (odd)
 */
int as_configuration_parity(const as_electron_config *cfg);

/**
 * @brief LS to jj coupling transformation coefficient
 *
 * ⟨(l₁ l₂)L, (s₁ s₂)S; J | (l₁ s₁)j₁, (l₂ s₂)j₂; J⟩
 *
 * This is the 9j symbol recoupling transformation.
 *
 * @param l1,l2 Orbital angular momenta (×2)
 * @param two_L Total orbital (×2)
 * @param two_j1,two_j2 Individual total angular momenta (×2)
 * @param two_J Total angular momentum (×2)
 * @return Transformation coefficient
 */
double as_ls_to_jj_coefficient(int l1, int l2, int two_L,
                                int two_j1, int two_j2, int two_J);

/*
 * ============================================================================
 * L5: Hartree-Fock Method
 * ============================================================================
 */

/**
 * @brief Allocate Hartree-Fock atom structure
 *
 * @param Z Atomic number
 * @param n_orbitals Number of radial orbitals
 * @param n_grid Number of grid points
 * @return Allocated HF atom, or NULL
 */
as_hartree_fock *as_hartree_fock_alloc(int Z, int n_orbitals, int n_grid);

/** Free Hartree-Fock atom */
void as_hartree_fock_free(as_hartree_fock *hf);

/**
 * @brief Initialize HF orbitals with hydrogenic wavefunctions
 *
 * Sets up initial guess for SCF iteration.
 *
 * @param hf Hartree-Fock atom
 * @param r_min, r_max Radial grid bounds [a₀]
 */
void as_hf_init_hydrogenic(as_hartree_fock *hf, double r_min, double r_max);

/**
 * @brief Build Fock matrix element between orbitals a and b
 *
 * F_{ab} = h_{ab} + ∑_c n_c·(J_{ab}^c - K_{ab}^c)
 *
 * where h_{ab} = ⟨a| -½∇² - Z/r |b⟩ (one-electron part)
 *       J_{ab}^c = ⟨ac|1/r₁₂|bc⟩ (direct Coulomb)
 *       K_{ab}^c = ⟨ac|1/r₁₂|cb⟩ (exchange)
 *
 * For diagonal (a=b), returns orbital energy ε_a.
 *
 * @param hf Hartree-Fock atom
 * @param i_orb Index of orbital a
 * @param j_orb Index of orbital b
 * @return Fock matrix element [Hartree]
 */
double as_hf_fock_element(as_hartree_fock *hf, int i_orb, int j_orb);

/**
 * @brief Compute direct Coulomb potential V_dir(r) from all occupied orbitals
 *
 * V_dir(r) = ∑_b n_b ∫₀^∞ P_b(r')² / max(r, r') dr'
 *
 * @param hf Hartree-Fock atom
 */
void as_hf_compute_direct_potential(as_hartree_fock *hf);

/**
 * @brief Compute exchange potential acting on orbital a
 *
 * (V_exc·P_a)(r) = -∑_b n_b·Y^k(l_a,l_b;r)·P_b(r) / (2·max(l_a,l_b)+1)
 *
 * where Y^k is the Hartree Y-function.
 *
 * @param hf Hartree-Fock atom
 * @param i_orb Index of orbital to compute exchange for
 * @param V_exc Output exchange potential on grid
 */
void as_hf_compute_exchange_potential(as_hartree_fock *hf, int i_orb,
                                       double *V_exc);

/**
 * @brief Compute radial Slater integral F^k(a,b) or G^k(a,b)
 *
 * Direct: F^k(a,b) = ∫₀^∞ ∫₀^∞ P_a(r₁)²·(r_<^k/r_>^{k+1})·P_b(r₂)² dr₁ dr₂
 * Exchange: G^k(a,b) = ∫₀^∞ ∫₀^∞ P_a(r₁)P_b(r₁)·(r_<^k/r_>^{k+1})·P_a(r₂)P_b(r₂) dr₁ dr₂
 *
 * @param P_a First radial function
 * @param P_b Second radial function
 * @param r Radial grid
 * @param n_points Number of grid points
 * @param k Rank
 * @param is_exchange 0 for F^k (direct), 1 for G^k (exchange)
 * @return Slater integral value [Hartree]
 */
double as_slater_integral(const double *P_a, const double *P_b,
                           const double *r, int n_points, int k,
                           int is_exchange);

/**
 * @brief Perform one Hartree-Fock SCF iteration
 *
 * Solves radial equation for each orbital, updates potentials.
 *
 * @param hf Hartree-Fock atom
 * @return Maximum change in orbital energies (convergence metric)
 */
double as_hf_scf_iteration(as_hartree_fock *hf);

/**
 * @brief Hartree-Fock total energy
 *
 * E_HF = ∑_a n_a·ε_a - ½∑_{ab} n_a·n_b·(J_{ab} - K_{ab})
 *
 * @param hf Hartree-Fock atom with converged orbitals
 * @return Total energy [Hartree]
 */
double as_hf_total_energy(const as_hartree_fock *hf);

/**
 * @brief Koopmans' theorem: ionization energy ≈ -ε_a (orbital energy)
 *
 * @param hf Hartree-Fock atom
 * @param i_orb Index of orbital to ionize
 * @return Ionization energy estimate [eV]
 */
double as_koopmans_ionization(const as_hartree_fock *hf, int i_orb);

/*
 * ============================================================================
 * L5: Thomas-Fermi Statistical Model
 * ============================================================================
 */

/**
 * @brief Allocate and initialize Thomas-Fermi atom
 *
 * The Thomas-Fermi equation: d²φ/dx² = φ^{3/2} / √x
 * Boundary conditions: φ(0) = 1, φ(∞) = 0
 *
 * @param Z Atomic number
 * @param n_points Number of grid points
 * @param x_max Maximum scaled coordinate
 * @return Allocated TF atom
 */
as_thomas_fermi *as_thomas_fermi_alloc(int Z, int n_points, double x_max);

/** Free Thomas-Fermi atom */
void as_thomas_fermi_free(as_thomas_fermi *tf);

/**
 * @brief Solve Thomas-Fermi equation by Runge-Kutta shooting method
 *
 * φ''(x) = φ(x)^{3/2} / √x,  φ(0) = 1, φ'(0) determined by shooting.
 *
 * The initial slope φ'(0) ≈ -1.58807102261 (for neutral atom).
 *
 * @param tf Thomas-Fermi atom (with x grid allocated)
 * @param phi_prime_0 Initial slope guess
 * @return Converged initial slope φ'(0)
 */
double as_thomas_fermi_solve(as_thomas_fermi *tf, double phi_prime_0);

/**
 * @brief Thomas-Fermi screening function
 *
 * φ(r) = χ(x) where x = r/μ
 *
 * @param tf Thomas-Fermi atom
 * @param r Radial coordinate [a₀]
 * @return Screening function φ(r/μ)
 */
double as_thomas_fermi_screening(const as_thomas_fermi *tf, double r);

/**
 * @brief Electron density from Thomas-Fermi model
 *
 * n(r) = (Z/(4πμ³)) · (φ(x)/x)^{3/2}
 *
 * @param tf Thomas-Fermi atom
 * @param r Radial coordinate [a₀]
 * @return Electron number density [a₀⁻³]
 */
double as_thomas_fermi_density(const as_thomas_fermi *tf, double r);

/**
 * @brief Total binding energy from Thomas-Fermi model
 *
 * @param Z Atomic number
 * @return Binding energy [Hartree] (approximate)
 */
double as_thomas_fermi_energy(int Z);

/*
 * ============================================================================
 * L6: External Fields — Zeeman Effect
 * ============================================================================
 */

/**
 * @brief Compute Zeeman splitting for an LS-coupled state
 *
 * ΔE(m_J) = g_J · μ_B · B · m_J
 *
 * @param two_L, two_S, two_J 2× quantum numbers
 * @param B_field Magnetic field [T]
 * @return Allocated Zeeman splitting result
 */
as_zeeman_splitting *as_zeeman_compute(int two_L, int two_S, int two_J,
                                        double B_field);

/** Free Zeeman splitting result */
void as_zeeman_free(as_zeeman_splitting *zs);

/**
 * @brief Normal Zeeman effect (S=0, singlet states)
 *
 * Three lines: Δm_J = -1 (σ⁻), 0 (π), +1 (σ⁺)
 * Splitting: ΔE = μ_B·B  (independent of J)
 *
 * @param B_field Magnetic field [T]
 * @param shifts Output: 3 energy shifts [eV]
 */
void as_normal_zeeman_triplet(double B_field, double shifts[3]);

/**
 * @brief Paschen-Back effect (strong field, uncouples L and S)
 *
 * ΔE = μ_B·B·(m_L + g_S·m_S) + ζ_{nl}·m_L·m_S
 *
 * @param m_L Orbital magnetic quantum number
 * @param m_S Spin magnetic quantum number (×2)
 * @param B_field Magnetic field [T]
 * @param zeta Spin-orbit constant [eV]
 * @return Energy shift [eV]
 */
double as_paschen_back_shift(int m_L, int two_m_S, double B_field, double zeta);

/*
 * ============================================================================
 * L6: External Fields — Stark Effect
 * ============================================================================
 */

/**
 * @brief Compute quadratic Stark shift for non-hydrogenic state
 *
 * ΔE = -(α/2)·E²  where α is the polarizability
 *
 * @param n,l Quantum numbers
 * @param E_field Electric field [V/m]
 * @return Quadratic Stark shift [eV]
 */
double as_quadratic_stark_shift(int n, int l, double E_field);

/**
 * @brief Atomic polarizability for hydrogenic state (n,l)
 *
 * α_{nl} = (n²/(2Z⁴))·[5n² + 1 - 3l(l+1)]  (a.u.)
 *
 * @param Z Nuclear charge
 * @param n, l Quantum numbers
 * @return Polarizability [a.u.] (a₀³)
 */
double as_hydrogenic_polarizability(int Z, int n, int l);

/**
 * @brief Linear Stark effect matrix for hydrogen n-manifold
 *
 * For hydrogen (degenerate l states within same n),
 * ⟨nlm|eEz|nl'm'⟩ is non-zero and produces linear splitting.
 *
 * @param n Principal quantum number
 * @param E_field Electric field [V/m]
 * @param eigenvalues Output: 2n-1 sorted eigenvalues [eV]
 * @param max_dim Maximum dimension (should be ≥ n*(n+2))
 * @return Number of states (n-states including m degeneracy)
 */
int as_hydrogen_linear_stark(int n, double E_field,
                              double *eigenvalues, int max_dim);

/*
 * ============================================================================
 * L6: Quantum Defect Theory — Alkali Atoms
 * ============================================================================
 */

/**
 * @brief Effective quantum number from quantum defect
 *
 * n* = n - δ_l   where δ_l = δ₀ + δ₂/(n-δ₀)²
 *
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param qd Quantum defect parameters
 * @return n*
 */
double as_effective_quantum_number(int n, int l, const as_quantum_defect *qd);

/**
 * @brief Rydberg-Ritz formula for term energy
 *
 * T(n,l) = E_ion - R / (n*)^2
 *        = E_ion - R / (n - δ₀ - δ₂/(n-δ₀)²)²
 *
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param qd Quantum defect parameters
 * @return Term energy [cm⁻¹] relative to ground state
 */
double as_rydberg_ritz_energy(int n, int l, const as_quantum_defect *qd);

/**
 * @brief Quantum defect for given alkali atom
 *
 * Returns preset quantum defect parameters for common alkali atoms.
 *
 * @param symbol Element symbol: "Li", "Na", "K", "Rb", "Cs"
 * @return Quantum defect structure (zeroed if unknown)
 */
as_quantum_defect as_alkali_quantum_defect(const char *symbol);

/**
 * @brief Alkali doublet splitting (n ^2P_{3/2} − n ^2P_{1/2})
 *
 * @param n Principal quantum number
 * @param qd Quantum defect parameters
 * @return Doublet splitting [cm⁻¹]
 */
double as_alkali_doublet_splitting(int n, const as_quantum_defect *qd);

/**
 * @brief Generate Rydberg series for alkali atom
 *
 * @param qd Quantum defect parameters
 * @param l Orbital angular momentum
 * @param n_start Starting n
 * @param n_end Ending n
 * @param energies Output: energies [cm⁻¹]
 * @param max_terms Maximum array size
 * @return Number of terms generated
 */
int as_rydberg_series(const as_quantum_defect *qd, int l,
                       int n_start, int n_end,
                       double *energies, int max_terms);

/*
 * ============================================================================
 * L7: Applications — Atomic Clocks and Spectroscopy
 * ============================================================================
 */

/**
 * @brief Cs-133 hyperfine clock transition frequency
 *
 * ΔE(F=4) − ΔE(F=3) for ⁶²S_{1/2} ground state = 9.192631770 GHz (exact, SI definition)
 *
 * @return Frequency [Hz]
 */
double as_cs133_clock_frequency(void);

/**
 * @brief Hydrogen 21 cm hyperfine line frequency
 *
 * F=1 → F=0 in 1s ground state = 1420.405751766 MHz
 *
 * @return Frequency [MHz]
 */
double as_hydrogen_21cm_frequency(void);

/**
 * @brief Doppler width (FWHM) for a spectral line
 *
 * Δν_D = ν₀·√(8kT·ln(2)/(mc²))
 *
 * @param nu0 Center frequency [Hz]
 * @param temperature Temperature [K]
 * @param mass Atomic mass [kg]
 * @return Doppler FWHM [Hz]
 */
double as_doppler_width(double nu0, double temperature, double mass);

/**
 * @brief Voigt profile (convolution of Gaussian and Lorentzian)
 *
 * V(x; σ, γ) = ∫_{-∞}^{∞} G(x'; σ)·L(x-x'; γ) dx'
 *
 * Uses the Faddeeva function (complex error function):
 * V(x) = Re[w(z)] / (σ·√(2π)) where z = (x + iγ)/(σ·√2)
 *
 * @param x Frequency detuning
 * @param sigma Gaussian width
 * @param gamma Lorentzian HWHM
 * @return Voigt profile value
 */
double as_voigt_profile(double x, double sigma, double gamma);

/**
 * @brief Saha ionization equilibrium
 *
 * n_{i+1}·n_e / n_i = (2/Λ³)·(U_{i+1}/U_i)·exp(-I_i/kT)
 * where Λ = h/√(2π·m_e·kT) is the thermal de Broglie wavelength
 *
 * @param n_i Neutral atom density [m⁻³]
 * @param I_i Ionization energy [eV]
 * @param U_i, U_ip1 Partition functions
 * @param T Temperature [K]
 * @return Electron density n_e [m⁻³]
 */
double as_saha_electron_density(double n_i, double I_i,
                                 double U_i, double U_ip1, double T);

/**
 * @brief Boltzmann excitation fraction
 *
 * n_u/n_l = (g_u/g_l)·exp(-ΔE/kT)
 *
 * @param g_u, g_l Degeneracies
 * @param delta_E Energy difference [eV]
 * @param T Temperature [K]
 * @return Population ratio n_u/n_l
 */
double as_boltzmann_ratio(int g_u, int g_l, double delta_E, double T);

/*
 * ============================================================================
 * L8: Advanced Topics
 * ============================================================================
 */

/**
 * @brief Breit interaction energy (transverse photon exchange)
 *
 * For two-electron systems, the Breit operator:
 * B_{12} = -(α₁·α₂)/r₁₂ - (α₁·∇₁)(α₂·∇₂)r₁₂/2
 *
 * where α_i are Dirac matrices.
 *
 * This function computes the orbit-orbit contribution to the Breit interaction
 * for LS-averaged configurations.
 *
 * @param Z Nuclear charge
 * @param n1,l1,n2,l2 Quantum numbers for the two electrons
 * @return Breit correction [eV]
 */
double as_breit_interaction(int Z, int n1, int l1, int n2, int l2);

/**
 * @brief Multi-configuration Hartree-Fock (MCHF) mixing coefficient
 *
 * Computes the interaction between two CSF that differ by a double excitation.
 *
 * @param Z Nuclear charge
 * @param n1,l1,n2,l2 Reference configuration orbitals
 * @param n3,l3,n4,l4 Excited configuration orbitals
 * @return Off-diagonal Hamiltonian matrix element [Hartree]
 */
double as_mchf_configuration_interaction(int Z,
     int n1, int l1, int n2, int l2,
     int n3, int l3, int n4, int l4);

/**
 * @brief Dielectronic recombination resonance energy
 *
 * For process: e⁻ + A^{q+} → A^{(q-1)+**} → A^{(q-1)+} + hν
 *
 * Resonance condition: E_res = ΔE_core - E_binding(nl)
 *
 * @param Z Core charge seen by captured electron
 * @param n,l Quantum numbers of captured electron
 * @param delta_E_core Core excitation energy [eV]
 * @return Resonance energy [eV]
 */
double as_dielectronic_recombination_energy(int Z, int n, int l,
                                             double delta_E_core);

/*
 * ============================================================================
 * L9: Research Frontiers
 * ============================================================================
 */

/**
 * @brief Rydberg atom properties — blockade radius
 *
 * For Rydberg state n, the van der Waals interaction V(r) ~ C₆/r⁶
 * and C₆ ∝ n¹¹.
 *
 * Blockade radius R_b: where |V(R_b)| = ħ·Ω (Rabi frequency)
 *
 * @param n Principal quantum number
 * @param C6_coeff C₆ coefficient [a.u.]
 * @param rabi_freq Rabi frequency [MHz]
 * @return Blockade radius [μm]
 */
double as_rydberg_blockade_radius(int n, double C6_coeff, double rabi_freq);

/**
 * @brief Rydberg atom lifetime scaling
 *
 * Spontaneous emission lifetime: τ ∝ n³ (low-l) or τ ∝ n⁵ (high-l)
 * Blackbody-radiation-induced lifetime at T=300K.
 *
 * @param n Principal quantum number
 * @param l Orbital angular momentum
 * @param temperature Temperature [K]
 * @return Lifetime [s]
 */
double as_rydberg_lifetime(int n, int l, double temperature);

/**
 * @brief Exotic atom properties — pionium (π⁺π⁻ bound state)
 *
 * Bohr radius scaled by reduced mass: a_exotic = a₀/(μ·Z)
 * Binding energy: E_n = -(μ/m_e)·Z²·13.6 eV / n²
 *
 * @param reduced_mass_MeV Reduced mass of the system [MeV/c²]
 * @param Z_ch1,Z_ch2 Charge numbers of the two particles
 * @param n Principal quantum number
 * @param output_radius Output: Bohr radius [fm]
 * @return Binding energy [keV]
 */
double as_exotic_atom_energy(double reduced_mass_MeV,
                              int Z_ch1, int Z_ch2, int n,
                              double *output_radius);

/**
 * @brief Antihydrogen ground-state hyperfine splitting (estimated)
 *
 * Same as hydrogen to first order (CPT symmetry).
 * @return Hyperfine splitting [GHz]
 */
double as_antihydrogen_hyperfine(void);

#ifdef __cplusplus
}
#endif

#endif /* ATOMIC_STRUCTURE_H */
