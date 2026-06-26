#ifndef BEC_CORE_H
#define BEC_CORE_H

/**
 * bec_core.h — Bose-Einstein Condensation: Core Definitions & Order Parameter
 *
 * References:
 *   - Pethick & Smith "Bose-Einstein Condensation in Dilute Gases" (2008)
 *   - Pitaevskii & Stringari "Bose-Einstein Condensation" (2003)
 *   - MIT 8.421 "Atomic and Optical Physics I"
 *   - F. Dalfovo et al., Rev. Mod. Phys. 71, 463 (1999)
 *
 * L1 Definitions: BEC order parameter, critical temperature, healing length,
 *                  scattering length, chemical potential, coherence properties
 * L2 Core Concepts: macroscopic wave function, off-diagonal long-range order,
 *                   phase coherence, spontaneous symmetry breaking
 */

#include <stddef.h>
#include <complex.h>
#include <math.h>
#include <stdint.h>

/* M_PI is a POSIX extension, not standard C11 */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * L1: Core Data Types — BEC fundamental structures
 * ============================================================ */

/**
 * BEC parameters for a dilute gas at low energy.
 *
 * The s-wave scattering length a_s characterizes the effective two-body
 * interaction in the low-energy limit (ka_s << 1). The coupling constant
 * g = 4πℏ²a_s/m.
 */
typedef struct {
    double mass;              /**< atomic mass (kg) */
    double scattering_length; /**< s-wave scattering length a_s (m) */
    double coupling_const;    /**< g = 4πℏ²a_s/m (J·m³) */
    double hbar;              /**< reduced Planck constant (J·s) */
    double k_B;               /**< Boltzmann constant (J/K) */
    double omega_x, omega_y, omega_z; /**< trap frequencies (Hz) */
    double particle_number;   /**< total particle number N */
    int    dimension;         /**< effective dimensionality (1,2,3) */
} BecParameters;

/**
 * Order parameter / macroscopic wave function for the condensate.
 * psi(r,t) = sqrt(n(r,t)) * exp(i * phi(r,t))
 *
 * This complex field represents the broken U(1) symmetry below T_c.
 */
typedef struct {
    size_t   nx, ny, nz;      /**< grid dimensions */
    double   dx, dy, dz;      /**< grid spacings (m) */
    double  *re;              /**< real part of wave function */
    double  *im;              /**< imaginary part of wave function */
    double  *density;         /**< |psi|^2 - condensate density */
    double  *phase;           /**< arg(psi) - phase field */
    uint32_t flags;           /**< configuration flags */
} BecOrderParameter;

/**
 * Physical observables derived from the order parameter.
 * These are the key measurable quantities in BEC experiments.
 */
typedef struct {
    double chemical_potential;
    double healing_length;
    double sound_velocity;
    double coherence_length;
    double condensate_fraction;
    double kinetic_energy;
    double interaction_energy;
    double trap_energy;
    double total_energy;
    double rms_radius;
    double peak_density;
} BecObservables;

/**
 * Condensate statistics for finite-temperature treatment.
 */
typedef struct {
    double temperature;
    double critical_temperature;
    double fugacity;
    double chemical_potential;
    double condensate_fraction;
    double energy_per_particle;
    double heat_capacity;
    double pressure;
    double compressibility;
} BecStatistics;

/* ============================================================
 * L1: Physical constants for common BEC species
 * ============================================================ */

/** 87Rb - the workhorse of BEC experiments (JILA 1995) */
#define BEC_SPECIES_RB87_MASS       (1.44316e-25)
#define BEC_SPECIES_RB87_A_S        (5.313e-9)
#define BEC_SPECIES_RB87_G          (4.682e-51)

/** 23Na - MIT 1995 (Ketterle group) */
#define BEC_SPECIES_NA23_MASS       (3.81754e-26)
#define BEC_SPECIES_NA23_A_S        (2.75e-9)
#define BEC_SPECIES_NA23_G          (2.028e-51)

/** 7Li - Rice 1995 (Hulet group), attractive interaction */
#define BEC_SPECIES_LI7_MASS        (1.16503e-26)
#define BEC_SPECIES_LI7_A_S         (-1.46e-9)

/** 1H - MIT 1998 (Kleppner group) */
#define BEC_SPECIES_H1_MASS         (1.67356e-27)
#define BEC_SPECIES_H1_A_S          (0.72e-10)

/** 4He* - Orsay 2001, metastable */
#define BEC_SPECIES_HE4_MASS        (6.64648e-27)
#define BEC_SPECIES_HE4_A_S         (7.512e-9)

/** Universal constants */
#define BEC_HBAR                    (1.054571817e-34)
#define BEC_KB                      (1.380649e-23)
#define BEC_MU0                     (4.0e-7 * M_PI)

/* ============================================================
 * L1/L4: Core Function Declarations
 * ============================================================ */

int bec_init_params(BecParameters *params, double mass, double a_s,
                    double N, double omega_x, double omega_y, double omega_z);

double bec_coupling_constant(double mass, double a_s);

int bec_order_parameter_alloc(BecOrderParameter *psi,
                               size_t nx, size_t ny, size_t nz,
                               double dx, double dy, double dz);

void bec_order_parameter_free(BecOrderParameter *psi);

void bec_order_parameter_set_uniform(BecOrderParameter *psi,
                                      double re_val, double im_val);

int bec_order_parameter_set_gaussian(BecOrderParameter *psi,
                                      const BecParameters *params,
                                      double sigma_x, double sigma_y,
                                      double sigma_z);

void bec_compute_density(BecOrderParameter *psi);

void bec_compute_phase(BecOrderParameter *psi);

double bec_total_particle_number(const BecOrderParameter *psi);

int bec_compute_observables(const BecOrderParameter *psi,
                             const BecParameters *params,
                             BecObservables *obs);

double bec_check_normalization(const BecOrderParameter *psi,
                                double N_expected);

double complex bec_overlap(const BecOrderParameter *psi1,
                            const BecOrderParameter *psi2);

double bec_rms_radius(const BecOrderParameter *psi);

double bec_phase_coherence(const BecOrderParameter *psi);

/* L2: Off-Diagonal Long-Range Order (ODLRO) */

double complex bec_correlation_g1(const BecOrderParameter *psi,
                                   size_t i1, size_t j1, size_t k1,
                                   size_t i2, size_t j2, size_t k2);

double bec_correlation_g2(const BecOrderParameter *psi,
                           size_t i1, size_t j1, size_t k1,
                           size_t i2, size_t j2, size_t k2);

int bec_momentum_distribution(const BecOrderParameter *psi,
                               double *nk, size_t n_kr);

/* L2: Superfluid velocity and current */

int bec_superfluid_velocity(const BecOrderParameter *psi,
                             double *vx, double *vy, double *vz);

int bec_superfluid_current(const BecOrderParameter *psi,
                            double *jx, double *jy, double *jz);

double bec_circulation_around_path(const BecOrderParameter *psi,
                                    const size_t *path_i,
                                    const size_t *path_j,
                                    const size_t *path_k,
                                    size_t path_len);

#endif /* BEC_CORE_H */
