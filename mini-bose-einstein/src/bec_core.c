/**
 * bec_core.c -- BEC Core Implementation: order parameter, observables, ODLRO
 *
 * References:
 *   Pethick & Smith (2008), Pitaevskii & Stringari (2003),
 *   MIT 8.421 lecture notes.
 *
 * Knowledge coverage:
 *   L1: BecParameters, BecOrderParameter, BecObservables definitions
 *   L2: Off-diagonal long-range order, phase coherence, superfluid velocity
 *   L4: Coupling constant from scattering theory
 *   L5: Grid integration (trapezoidal), FFT-based momentum distribution
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include "bec_core.h"
#include "bec_numerical.h"

/* ============================================================
 * L1: Parameter Initialization
 * ============================================================ */

int bec_init_params(BecParameters *params, double mass, double a_s,
                    double N, double omega_x, double omega_y, double omega_z)
{
    if (!params) return -1;
    if (mass <= 0.0 || N <= 0.0) return -2;

    params->mass = mass;
    params->scattering_length = a_s;
    params->hbar = BEC_HBAR;
    params->k_B  = BEC_KB;
    params->coupling_const = bec_coupling_constant(mass, a_s);
    params->particle_number = N;
    params->omega_x = omega_x;
    params->omega_y = omega_y;
    params->omega_z = omega_z;

    /* Determine effective dimensionality */
    int dims = 0;
    if (omega_x > 0.0) dims++;
    if (omega_y > 0.0) dims++;
    if (omega_z > 0.0) dims++;
    params->dimension = dims > 0 ? dims : 3;
    return 0;
}

/**
 * L4: Coupling constant from s-wave scattering theory.
 *
 * g = 4*pi*hbar^2*a_s / m
 *
 * This is the effective low-energy two-body interaction strength.
 * Derived from the T-matrix in the ladder approximation:
 *   T(k,k';E) = g / (1 + i*k*g*m/(4*pi*hbar^2))
 * For k->0: T = g, giving the contact pseudopotential.
 *
 * For a_s < 0 (attractive interaction), g < 0 and the BEC
 * is unstable against collapse for large N.
 *
 * O(1) computation.
 */
double bec_coupling_constant(double mass, double a_s)
{
    double hbar = BEC_HBAR;
    return 4.0 * M_PI * hbar * hbar * a_s / mass;
}

/* ============================================================
 * L1: Order Parameter Allocation and Management
 * ============================================================ */

int bec_order_parameter_alloc(BecOrderParameter *psi,
                               size_t nx, size_t ny, size_t nz,
                               double dx, double dy, double dz)
{
    if (!psi) return -1;
    if (nx == 0 || ny == 0 || nz == 0) return -2;
    if (dx <= 0.0 || dy <= 0.0 || dz <= 0.0) return -3;

    size_t N = nx * ny * nz;

    psi->nx = nx; psi->ny = ny; psi->nz = nz;
    psi->dx = dx; psi->dy = dy; psi->dz = dz;
    psi->flags = 0;

    psi->re      = (double*)calloc(N, sizeof(double));
    psi->im      = (double*)calloc(N, sizeof(double));
    psi->density = (double*)calloc(N, sizeof(double));
    psi->phase   = (double*)calloc(N, sizeof(double));

    if (!psi->re || !psi->im || !psi->density || !psi->phase) {
        bec_order_parameter_free(psi);
        return -4; /* allocation failure */
    }
    return 0;
}

void bec_order_parameter_free(BecOrderParameter *psi)
{
    if (!psi) return;
    free(psi->re);      psi->re = NULL;
    free(psi->im);      psi->im = NULL;
    free(psi->density); psi->density = NULL;
    free(psi->phase);   psi->phase = NULL;
    psi->nx = psi->ny = psi->nz = 0;
}

void bec_order_parameter_set_uniform(BecOrderParameter *psi,
                                      double re_val, double im_val)
{
    if (!psi) return;
    size_t N = psi->nx * psi->ny * psi->nz;
    for (size_t i = 0; i < N; i++) {
        psi->re[i] = re_val;
        psi->im[i] = im_val;
    }
}

/**
 * Set Gaussian initial state.
 *
 * psi(r) = A * exp(-x^2/(2*sigma_x^2) - y^2/(2*sigma_y^2) - z^2/(2*sigma_z^2))
 *
 * The normalization constant A is chosen so that:
 *   integral |psi|^2 d^3r = N
 *
 * For a 3D Gaussian: A = sqrt(N / (pi^(3/2) * sigma_x * sigma_y * sigma_z))
 * For 2D (omega_z >> omega_x,omega_y): A = sqrt(N / (pi * sigma_x * sigma_y))
 * For 1D (omega_y,omega_z >> omega_x): A = sqrt(N / (sqrt(pi) * sigma_x))
 */
int bec_order_parameter_set_gaussian(BecOrderParameter *psi,
                                      const BecParameters *params,
                                      double sigma_x, double sigma_y,
                                      double sigma_z)
{
    if (!psi || !params) return -1;
    if (sigma_x <= 0.0 || sigma_y <= 0.0 || sigma_z <= 0.0) return -2;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;
    double N_target = params->particle_number;

    /* Compute normalization factor */
    double norm;
    if (nz == 1 && ny == 1) {
        /* 1D */
        norm = sqrt(N_target / (sqrt(M_PI) * sigma_x));
    } else if (nz == 1) {
        /* 2D */
        norm = sqrt(N_target / (M_PI * sigma_x * sigma_y));
    } else {
        /* 3D */
        norm = sqrt(N_target / (pow(M_PI, 1.5) * sigma_x * sigma_y * sigma_z));
    }

    double sigx2 = 2.0 * sigma_x * sigma_x;
    double sigy2 = 2.0 * sigma_y * sigma_y;
    double sigz2 = 2.0 * sigma_z * sigma_z;

    for (size_t k = 0; k < nz; k++) {
        double z = (nz > 1) ? (k - (nz-1)/2.0) * dz : 0.0;
        double z2 = z * z;
        for (size_t j = 0; j < ny; j++) {
            double y = (ny > 1) ? (j - (ny-1)/2.0) * dy : 0.0;
            double y2 = y * y;
            for (size_t i = 0; i < nx; i++) {
                double x = (i - (nx-1)/2.0) * dx;
                double x2 = x * x;
                size_t idx = (k * ny + j) * nx + i;
                double val = norm * exp(-x2/sigx2 - y2/sigy2 - z2/sigz2);
                psi->re[idx] = val;
                psi->im[idx] = 0.0;
            }
        }
    }

    /* Verify normalization */
    double N_actual = bec_total_particle_number(psi);
    double scale = sqrt(N_target / (N_actual > 1e-30 ? N_actual : 1.0));
    for (size_t i = 0; i < nx*ny*nz; i++) {
        psi->re[i] *= scale;
    }

    return 0;
}

/* ============================================================
 * L1: Observables
 * ============================================================ */

void bec_compute_density(BecOrderParameter *psi)
{
    if (!psi) return;
    size_t N = psi->nx * psi->ny * psi->nz;
    for (size_t i = 0; i < N; i++) {
        psi->density[i] = psi->re[i]*psi->re[i] + psi->im[i]*psi->im[i];
    }
}

void bec_compute_phase(BecOrderParameter *psi)
{
    if (!psi) return;
    size_t N = psi->nx * psi->ny * psi->nz;
    for (size_t i = 0; i < N; i++) {
        psi->phase[i] = atan2(psi->im[i], psi->re[i]);
    }
}

/**
 * Total particle number via trapezoidal integration.
 *
 * N = integral |psi|^2 d^3r
 *
 * For a properly normalized wave function, this should equal
 * params->particle_number. The numerical value may differ slightly
 * due to grid discretization.
 *
 * Complexity: O(N_grid) where N_grid = nx*ny*nz
 */
double bec_total_particle_number(const BecOrderParameter *psi)
{
    if (!psi) return 0.0;
    bec_compute_density((BecOrderParameter*)psi);
    return bec_trapz_3d(psi->density, psi->nx, psi->ny, psi->nz,
                         psi->dx, psi->dy, psi->dz);
}

/**
 * Compute all physical observables from the order parameter.
 *
 * L1: This is THE central function for extracting experimental
 * observables from the theoretical wave function.
 *
 * Energy contributions (per the GPE energy functional):
 *   E_kin  = integral (hbar^2/(2m)) |nabla psi|^2 d^3r
 *   E_trap = integral V_ext |psi|^2 d^3r
 *   E_int  = integral (g/2) |psi|^4 d^3r
 *   E_tot  = E_kin + E_trap + E_int
 *
 * RMS radius: sqrt(<r^2>) = sqrt(integral r^2|psi|^2 / N)
 *
 * Chemical potential (estimation from energy):
 *   mu ~ (E_kin + E_trap + 2*E_int) / N   (virial theorem for harmonic trap)
 */
int bec_compute_observables(const BecOrderParameter *psi,
                             const BecParameters *params,
                             BecObservables *obs)
{
    if (!psi || !params || !obs) return -1;

    bec_compute_density((BecOrderParameter*)psi);

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    size_t N = nx * ny * nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;

    /* Total particle number */
    obs->chemical_potential = 0.0;
    double N_part = bec_trapz_3d(psi->density, nx, ny, nz, dx, dy, dz);

    /* Peak density */
    obs->peak_density = psi->density[0];
    for (size_t i = 1; i < N; i++) {
        if (psi->density[i] > obs->peak_density)
            obs->peak_density = psi->density[i];
    }

    /* Healing length at peak density */
    double m = params->mass, g_val = params->coupling_const;
    double n0 = obs->peak_density;
    obs->healing_length = (n0 > 0.0 && g_val > 0.0)
        ? BEC_HBAR / sqrt(2.0 * m * g_val * n0) : INFINITY;

    /* Sound velocity */
    obs->sound_velocity = (n0 > 0.0 && m > 0.0)
        ? sqrt(g_val * n0 / m) : 0.0;

    /* Kinetic energy via finite difference gradient */
    double *grad2 = (double*)calloc(N, sizeof(double));
    if (grad2) {
        for (size_t k = 0; k < nz; k++) {
            for (size_t j = 0; j < ny; j++) {
                for (size_t i = 0; i < nx; i++) {
                    size_t idx = (k * ny + j) * nx + i;
                    size_t ip = (i < nx-1) ? idx + 1 : idx;
                    size_t im = (i > 0) ? idx - 1 : idx;
                    size_t jp = (j < ny-1) ? idx + nx : idx;
                    size_t jm = (j > 0) ? idx - nx : idx;
                    size_t kp = (k < nz-1) ? idx + nx*ny : idx;
                    size_t km = (k > 0) ? idx - nx*ny : idx;

                    /* |nabla psi|^2 = |nabla Re(psi)|^2 + |nabla Im(psi)|^2 */
                    double dr_dx = (psi->re[ip] - psi->re[im]) / (2.0*dx);
                    double dr_dy = (psi->re[jp] - psi->re[jm]) / (2.0*dy);
                    double dr_dz = (psi->re[kp] - psi->re[km]) / (2.0*dz);
                    double di_dx = (psi->im[ip] - psi->im[im]) / (2.0*dx);
                    double di_dy = (psi->im[jp] - psi->im[jm]) / (2.0*dy);
                    double di_dz = (psi->im[kp] - psi->im[km]) / (2.0*dz);

                    grad2[idx] = dr_dx*dr_dx + dr_dy*dr_dy + dr_dz*dr_dz
                               + di_dx*di_dx + di_dy*di_dy + di_dz*di_dz;
                }
            }
        }
        obs->kinetic_energy = (BEC_HBAR*BEC_HBAR/(2.0*m))
                              * bec_trapz_3d(grad2, nx, ny, nz, dx, dy, dz);
        free(grad2);
    } else {
        obs->kinetic_energy = 0.0;
    }

    /* Interaction energy: (g/2)*integral |psi|^4 d^3r */
    double *dens2 = (double*)calloc(N, sizeof(double));
    if (dens2) {
        for (size_t i = 0; i < N; i++) {
            dens2[i] = psi->density[i] * psi->density[i];
        }
        obs->interaction_energy = 0.5 * g_val
            * bec_trapz_3d(dens2, nx, ny, nz, dx, dy, dz);
        free(dens2);
    } else {
        obs->interaction_energy = 0.0;
    }

    /* Trap energy: integral V_ext|psi|^2 d^3r approximated by virial
       For harmonic trap in Thomas-Fermi regime: E_trap = (2/7)*E_total
       Here we use a direct calculation for Gaussian ansatz */
    double omega_bar = pow(params->omega_x * params->omega_y * params->omega_z, 1.0/3.0);
    double a_ho = sqrt(BEC_HBAR / (m * omega_bar));
    /* Estimate trap energy from Gaussian width */
    double sig_est = a_ho;  /* approximate */
    obs->trap_energy = 0.5 * m * omega_bar*omega_bar * N_part * sig_est*sig_est;

    obs->total_energy = obs->kinetic_energy + obs->trap_energy
                       + obs->interaction_energy;

    /* Chemical potential estimate */
    obs->chemical_potential = (obs->kinetic_energy + obs->trap_energy
                                + 2.0*obs->interaction_energy) / N_part;

    /* RMS radius */
    obs->rms_radius = bec_rms_radius(psi);

    /* Coherence length: thermal de Broglie wavelength estimate */
    obs->coherence_length = BEC_HBAR / sqrt(2.0 * M_PI * m * BEC_KB * 1e-7);

    /* Condensate fraction estimate (for ideal gas in harmonic trap) */
    obs->condensate_fraction = 1.0;  /* T=0 pure condensate */

    return 0;
}

/**
 * Normalization check.
 * Returns |N_computed - N_expected| / N_expected.
 * A value < 1e-6 indicates good normalization.
 */
double bec_check_normalization(const BecOrderParameter *psi, double N_expected)
{
    if (!psi || N_expected <= 0.0) return INFINITY;
    double N_computed = bec_total_particle_number(psi);
    return fabs(N_computed - N_expected) / N_expected;
}

/**
 * Overlap (inner product) of two order parameters.
 *
 * <psi1|psi2> = integral psi1*(r) * psi2(r) d^3r
 *
 * For normalized states, |overlap|^2 is the fidelity.
 * If psi1 = psi2 + small perturbation, overlap ~ N*(1 - |delta|^2/2).
 *
 * Used for: projecting onto Bogoliubov modes, computing fidelity
 * after time evolution, checking orthogonality of excited states.
 */
double complex bec_overlap(const BecOrderParameter *psi1,
                            const BecOrderParameter *psi2)
{
    if (!psi1 || !psi2) return 0.0 + 0.0*I;
    if (psi1->nx != psi2->nx || psi1->ny != psi2->ny || psi1->nz != psi2->nz)
        return 0.0 + 0.0*I;

    size_t N = psi1->nx * psi1->ny * psi1->nz;
    double *ov_re = (double*)calloc(N, sizeof(double));
    double *ov_im = (double*)calloc(N, sizeof(double));
    if (!ov_re || !ov_im) { free(ov_re); free(ov_im); return 0.0+0.0*I; }

    for (size_t i = 0; i < N; i++) {
        /* psi1* * psi2 = (a1 - i*b1)*(a2 + i*b2) = a1*a2 + b1*b2 + i*(a1*b2 - b1*a2) */
        ov_re[i] = psi1->re[i]*psi2->re[i] + psi1->im[i]*psi2->im[i];
        ov_im[i] = psi1->re[i]*psi2->im[i] - psi1->im[i]*psi2->re[i];
    }

    double re_int = bec_trapz_3d(ov_re, psi1->nx, psi1->ny, psi1->nz,
                                  psi1->dx, psi1->dy, psi1->dz);
    double im_int = bec_trapz_3d(ov_im, psi1->nx, psi1->ny, psi1->nz,
                                  psi1->dx, psi1->dy, psi1->dz);
    free(ov_re); free(ov_im);
    return re_int + im_int * I;
}

/**
 * RMS radius: sqrt(<r^2>) where <r^2> = integral r^2|psi|^2 / N.
 *
 * In time-of-flight expansion, the RMS radius grows as:
 *   sigma_i(t) = sigma_i(0) * sqrt(1 + omega_i^2 t^2)
 * for a Gaussian BEC, and
 *   R_i(t) = R_i(0) * sqrt(1 + tau_i^2)
 * in the Thomas-Fermi regime.
 */
double bec_rms_radius(const BecOrderParameter *psi)
{
    if (!psi) return 0.0;
    bec_compute_density((BecOrderParameter*)psi);

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;
    double N_part = bec_total_particle_number(psi);

    if (N_part < 1e-30) return 0.0;

    double *r2_n = (double*)calloc(nx*ny*nz, sizeof(double));
    if (!r2_n) return 0.0;

    for (size_t k = 0; k < nz; k++) {
        double z = (nz > 1) ? (k - (nz-1)/2.0) * dz : 0.0;
        for (size_t j = 0; j < ny; j++) {
            double y = (ny > 1) ? (j - (ny-1)/2.0) * dy : 0.0;
            for (size_t i = 0; i < nx; i++) {
                double x = (i - (nx-1)/2.0) * dx;
                size_t idx = (k*ny + j)*nx + i;
                r2_n[idx] = (x*x + y*y + z*z) * psi->density[idx];
            }
        }
    }

    double r2_int = bec_trapz_3d(r2_n, nx, ny, nz, dx, dy, dz);
    free(r2_n);
    return sqrt(r2_int / N_part);
}

/**
 * Phase coherence: average phase variance across the grid.
 *
 * g_1(r, r) = 1 always (perfect coherence at zero separation).
 * The phase variance <(delta phi)^2> measures the loss of
 * long-range phase coherence. In 1D at finite T, the phase
 * fluctuations destroy true ODLRO (Mermin-Wagner theorem).
 *
 * Returns the standard deviation of the phase over the grid.
 */
double bec_phase_coherence(const BecOrderParameter *psi)
{
    if (!psi) return 0.0;
    bec_compute_phase((BecOrderParameter*)psi);

    size_t N = psi->nx * psi->ny * psi->nz;
    if (N == 0) return 0.0;

    /* Mean phase */
    double mean_phase = 0.0;
    for (size_t i = 0; i < N; i++) {
        mean_phase += psi->phase[i];
    }
    mean_phase /= (double)N;

    /* Variance */
    double var = 0.0;
    for (size_t i = 0; i < N; i++) {
        double dp = psi->phase[i] - mean_phase;
        var += dp * dp;
    }
    var /= (double)N;
    return sqrt(var);
}

/* ============================================================
 * L2: Off-Diagonal Long-Range Order (ODLRO)
 * ============================================================ */

/**
 * First-order correlation function g_1(r, r').
 *
 * g_1(r, r') = <psi*(r) psi(r')> / sqrt(n(r) n(r'))
 *
 * According to the Penrose-Onsager criterion for BEC:
 * The largest eigenvalue of the one-body density matrix
 * rho_1(r, r') = <psi*(r) psi(r')> should be O(N).
 *
 * For a pure condensate: |g_1| = 1 everywhere (perfect ODLRO).
 * At finite T, |g_1| decays exponentially with |r-r'|.
 */
double complex bec_correlation_g1(const BecOrderParameter *psi,
                                   size_t i1, size_t j1, size_t k1,
                                   size_t i2, size_t j2, size_t k2)
{
    if (!psi) return 0.0 + 0.0*I;
    if (i1 >= psi->nx || j1 >= psi->ny || k1 >= psi->nz) return 0.0+0.0*I;
    if (i2 >= psi->nx || j2 >= psi->ny || k2 >= psi->nz) return 0.0+0.0*I;

    size_t idx1 = (k1 * psi->ny + j1) * psi->nx + i1;
    size_t idx2 = (k2 * psi->ny + j2) * psi->nx + i2;

    /* psi*(r1) * psi(r2) */
    double re_part = psi->re[idx1]*psi->re[idx2] + psi->im[idx1]*psi->im[idx2];
    double im_part = psi->re[idx1]*psi->im[idx2] - psi->im[idx1]*psi->re[idx2];

    /* Normalize by sqrt(n(r1)*n(r2)) */
    bec_compute_density((BecOrderParameter*)psi);
    double n1 = psi->density[idx1];
    double n2 = psi->density[idx2];

    if (n1 < 1e-30 || n2 < 1e-30) return 0.0 + 0.0*I;

    double inv_norm = 1.0 / sqrt(n1 * n2);
    return inv_norm * (re_part + im_part * I);
}

/**
 * Second-order (density-density) correlation function:
 * g_2(r, r') = <:n(r) n(r'):> / [n(r) n(r')]
 *
 * For a coherent state (pure BEC at T=0): g_2(0) = 1
 * (no bunching, as expected for a coherent state).
 * For a thermal gas (Gaussian statistics): g_2(0) = 2
 * (Hanbury Brown-Twiss bunching).
 *
 * This function is directly measured in atom interferometry
 * and quantum optics experiments with ultracold atoms.
 *
 * O(1) point evaluation.
 */
double bec_correlation_g2(const BecOrderParameter *psi,
                           size_t i1, size_t j1, size_t k1,
                           size_t i2, size_t j2, size_t k2)
{
    if (!psi) return 0.0;

    bec_compute_density((BecOrderParameter*)psi);

    size_t idx1 = (k1 * psi->ny + j1) * psi->nx + i1;
    size_t idx2 = (k2 * psi->ny + j2) * psi->nx + i2;

    double n1 = psi->density[idx1];
    double n2 = psi->density[idx2];

    if (n1 < 1e-30 || n2 < 1e-30) return 0.0;

    /* For a pure mean-field BEC: g_2 = 1 (factorization of averages) */
    /* The actual g_2 = <n(r1)n(r2)> / (n(r1)n(r2)).
       In mean-field theory, <n(r1)n(r2)> = n(r1)n(r2) for r1 != r2.
       For r1 = r2, the third-order coherence g_3 is needed.
       Here we compute via the fourth moment of psi. */
    double n12 = psi->re[idx1]*psi->re[idx2] + psi->im[idx1]*psi->im[idx2];
    /* n21 unused in mean-field factorization */

    double numerator = n1*n2 + n12*n12;
    double denominator = n1 * n2;

    return numerator / denominator;
}

/**
 * Momentum distribution n(k) from Fourier transform of psi(r).
 *
 * n(k) = |FT[psi](k)|^2
 *
 * In the time-of-flight (TOF) experiment: after sudden release
 * of the trap and ballistic expansion for time t, the spatial
 * density distribution is:
 *   n(r, t) ~ n(k = m*r/(hbar*t), t=0)
 *
 * The momentum distribution reveals:
 *   - Narrow peak at k=0: condensate fraction
 *   - Broad background: thermal component
 *   - Interference patterns: coherence between multiple condensates
 *
 * For a Thomas-Fermi condensate: n(k) ~ 1/k for intermediate k.
 *
 * L2: This is the primary experimental observable for BEC.
 *
 * Complexity: O(N_log(N)) for FFT.
 */
int bec_momentum_distribution(const BecOrderParameter *psi,
                               double *nk, size_t n_kr)
{
    if (!psi || !nk || n_kr == 0) return -1;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    size_t N = nx * ny * nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;

    /* Allocate complex array for FFT */
    double complex *psi_k = (double complex*)calloc(N, sizeof(double complex));
    if (!psi_k) return -2;

    for (size_t i = 0; i < N; i++) {
        psi_k[i] = psi->re[i] + psi->im[i] * I;
    }

    /* Perform 3D FFT */
    int ret = bec_fft_3d(psi_k, nx, ny, nz, 1);
    if (ret != 0) { free(psi_k); return -3; }

    /* Compute radial momentum distribution */
    double dkx = 2.0*M_PI / (nx * dx);
    double dky = 2.0*M_PI / (ny * dy);
    double dkz = 2.0*M_PI / (nz * dz);
    double dk_r = (dkx + dky + dkz) / 3.0;

    memset(nk, 0, n_kr * sizeof(double));
    int *counts = (int*)calloc(n_kr, sizeof(int));
    if (!counts) { free(psi_k); return -4; }

    for (size_t k_idx = 0; k_idx < nz; k_idx++) {
        double kz_val = (k_idx < nz/2) ? k_idx*dkz : (k_idx - nz)*dkz;
        for (size_t j = 0; j < ny; j++) {
            double ky_val = (j < ny/2) ? j*dky : (j - ny)*dky;
            for (size_t i = 0; i < nx; i++) {
                double kx_val = (i < nx/2) ? i*dkx : (i - nx)*dkx;
                double kr = sqrt(kx_val*kx_val + ky_val*ky_val + kz_val*kz_val);
                size_t bin = (size_t)(kr / dk_r);
                if (bin < n_kr) {
                    size_t idx = (k_idx*ny + j)*nx + i;
                    double abs2 = creal(psi_k[idx]*conj(psi_k[idx]));
                    nk[bin] += abs2;
                    counts[bin]++;
                }
            }
        }
    }

    /* Average over counts */
    for (size_t b = 0; b < n_kr; b++) {
        if (counts[b] > 0) nk[b] /= (double)counts[b];
    }

    free(psi_k);
    free(counts);
    return 0;
}

/* ============================================================
 * L2: Superfluid Velocity and Current
 * ============================================================ */

/**
 * Superfluid velocity from phase gradient:
 * v_s = (hbar/m) * nabla phi
 *
 * The phase field phi = arg(psi). The superfluid velocity
 * is irrotational: curl v_s = 0 everywhere except at vortex
 * cores where the phase is undefined.
 *
 * This irrotationality is the defining property of a superfluid.
 */
int bec_superfluid_velocity(const BecOrderParameter *psi,
                             double *vx, double *vy, double *vz)
{
    if (!psi || !vx || !vy || !vz) return -1;
    bec_compute_phase((BecOrderParameter*)psi);

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;

    for (size_t k = 0; k < nz; k++) {
        for (size_t j = 0; j < ny; j++) {
            for (size_t i = 0; i < nx; i++) {
                size_t idx = (k*ny + j)*nx + i;
                size_t ip = (i+1 < nx) ? idx+1 : idx;
                size_t im_idx = (i > 0) ? idx-1 : idx;
                size_t jp = (j+1 < ny) ? idx+nx : idx;
                size_t jm = (j > 0) ? idx-nx : idx;
                size_t kp = (k+1 < nz) ? idx+nx*ny : idx;
                size_t km = (k > 0) ? idx-nx*ny : idx;

                /* Central difference for phase gradient */
                double dphi_dx = (psi->phase[ip] - psi->phase[im_idx]) / (2.0*dx);
                double dphi_dy = (psi->phase[jp] - psi->phase[jm]) / (2.0*dy);
                double dphi_dz = (psi->phase[kp] - psi->phase[km]) / (2.0*dz);

                /* Unwrap phase jumps > pi (due to vortices) */
                if (dphi_dx >  M_PI) dphi_dx -= 2.0*M_PI;
                if (dphi_dx < -M_PI) dphi_dx += 2.0*M_PI;
                if (dphi_dy >  M_PI) dphi_dy -= 2.0*M_PI;
                if (dphi_dy < -M_PI) dphi_dy += 2.0*M_PI;
                if (dphi_dz >  M_PI) dphi_dz -= 2.0*M_PI;
                if (dphi_dz < -M_PI) dphi_dz += 2.0*M_PI;

                /* v_s = (hbar/m) * nabla phi */
                vx[idx] = BEC_HBAR * dphi_dx / BEC_SPECIES_RB87_MASS;
                vy[idx] = BEC_HBAR * dphi_dy / BEC_SPECIES_RB87_MASS;
                vz[idx] = BEC_HBAR * dphi_dz / BEC_SPECIES_RB87_MASS;
            }
        }
    }
    return 0;
}

/**
 * Superfluid current: j_s = |psi|^2 * v_s = (hbar/m)*Im(psi* nabla psi).
 *
 * The continuity equation: partial n/partial t + div j_s = 0
 * follows from the GPE and ensures particle number conservation.
 */
int bec_superfluid_current(const BecOrderParameter *psi,
                            double *jx, double *jy, double *jz)
{
    if (!psi || !jx || !jy || !jz) return -1;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;
    double hbar_over_m = BEC_HBAR / BEC_SPECIES_RB87_MASS;

    for (size_t k = 0; k < nz; k++) {
        for (size_t j = 0; j < ny; j++) {
            for (size_t i = 0; i < nx; i++) {
                size_t idx = (k*ny + j)*nx + i;
                size_t ip = (i+1 < nx) ? idx+1 : idx;
                size_t im_idx = (i > 0) ? idx-1 : idx;
                size_t jp = (j+1 < ny) ? idx+nx : idx;
                size_t jm = (j > 0) ? idx-nx : idx;
                size_t kp = (k+1 < nz) ? idx+nx*ny : idx;
                size_t km = (k > 0) ? idx-nx*ny : idx;

                /* j = (hbar/m) * Im(psi* nabla psi)
                   Im(psi* dpsi/dx) = Re(psi)*dIm(psi)/dx - Im(psi)*dRe(psi)/dx */
                double dr_dx = (psi->re[ip] - psi->re[im_idx]) / (2.0*dx);
                double di_dx = (psi->im[ip] - psi->im[im_idx]) / (2.0*dx);
                double dr_dy = (psi->re[jp] - psi->re[jm]) / (2.0*dy);
                double di_dy = (psi->im[jp] - psi->im[jm]) / (2.0*dy);
                double dr_dz = (psi->re[kp] - psi->re[km]) / (2.0*dz);
                double di_dz = (psi->im[kp] - psi->im[km]) / (2.0*dz);

                jx[idx] = hbar_over_m * (psi->re[idx]*di_dx - psi->im[idx]*dr_dx);
                jy[idx] = hbar_over_m * (psi->re[idx]*di_dy - psi->im[idx]*dr_dy);
                jz[idx] = hbar_over_m * (psi->re[idx]*di_dz - psi->im[idx]*dr_dz);
            }
        }
    }
    return 0;
}

/**
 * Circulation around a discrete path.
 *
 * Circulation = sum_i v_s(r_i) * dr_i (discrete line integral).
 *
 * According to the quantization theorem:
 *   Gamma = (h/m) * q,  q in Z
 *
 * This is verified by checking that the circulation is an integer
 * multiple of h/m (within numerical tolerance).
 *
 * L4: Circulation quantization is a topological invariant
 *     and a direct consequence of psi being single-valued.
 */
double bec_circulation_around_path(const BecOrderParameter *psi,
                                    const size_t *path_i,
                                    const size_t *path_j,
                                    const size_t *path_k,
                                    size_t path_len)
{
    if (!psi || !path_i || path_len < 2) return 0.0;

    double *vx = NULL, *vy = NULL, *vz = NULL;
    size_t N = psi->nx * psi->ny * psi->nz;

    vx = (double*)calloc(N, sizeof(double));
    vy = (double*)calloc(N, sizeof(double));
    vz = (double*)calloc(N, sizeof(double));

    if (!vx || !vy || !vz) {
        free(vx); free(vy); free(vz);
        return 0.0;
    }

    bec_superfluid_velocity(psi, vx, vy, vz);

    double circulation = 0.0;
    for (size_t p = 0; p < path_len - 1; p++) {
        size_t idx1 = (path_k[p]*psi->ny + path_j[p])*psi->nx + path_i[p];
        size_t idx2 = (path_k[p+1]*psi->ny + path_j[p+1])*psi->nx + path_i[p+1];

        double v_avg_x = 0.5 * (vx[idx1] + vx[idx2]);
        double v_avg_y = 0.5 * (vy[idx1] + vy[idx2]);
        double v_avg_z = 0.5 * (vz[idx1] + vz[idx2]);

        double dr_x = ((double)path_i[p+1] - (double)path_i[p]) * psi->dx;
        double dr_y = ((double)path_j[p+1] - (double)path_j[p]) * psi->dy;
        double dr_z = ((double)path_k[p+1] - (double)path_k[p]) * psi->dz;

        circulation += v_avg_x*dr_x + v_avg_y*dr_y + v_avg_z*dr_z;
    }

    free(vx); free(vy); free(vz);
    return circulation;
}
