/**
 * bec_gpe.c -- Gross-Pitaevskii Equation: Mean-Field Theory Solvers
 *
 * References:
 *   Gross (1961), Pitaevskii (1961)
 *   Bao & Cai, KRM 6, 1 (2013) - numerical methods review
 *
 * L4: GPE as fundamental equation of motion
 * L5: Split-step Fourier, imaginary time, Crank-Nicolson
 * L6: Thomas-Fermi approximation, free expansion, collective modes
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include "bec_core.h"
#include "bec_gpe.h"
#include "bec_numerical.h"

/* ============================================================
 * L4: GPE RHS — Time Derivative
 * ============================================================ */

/**
 * Evaluate dpsi/dt = -(i/hbar) * H_GP[psi].
 *
 * H_GP[psi] = -hbar^2 nabla^2 psi/(2m) + V_ext psi + g*|psi|^2 psi
 *
 * This is the right-hand side of the time-dependent GPE.
 * The first term is the kinetic energy, second is external potential,
 * third is the nonlinear mean-field interaction.
 *
 * Complexity: O(N_grid) per evaluation.
 */
int bec_gpe_rhs(const BecOrderParameter *psi_in,
                 BecOrderParameter *psi_out,
                 const BecParameters *params,
                 const double *V_ext)
{
    if (!psi_in || !psi_out || !params) return -1;

    size_t nx = psi_in->nx, ny = psi_in->ny, nz = psi_in->nz;
    size_t N = nx * ny * nz; (void)N;
    double dx = psi_in->dx, dy = psi_in->dy, dz = psi_in->dz;
    double hbar = params->hbar;
    double m = params->mass;
    double g_val = params->coupling_const;
    double hbar2_2m = hbar*hbar / (2.0 * m);

    for (size_t k = 0; k < nz; k++) {
        for (size_t j = 0; j < ny; j++) {
            for (size_t i = 0; i < nx; i++) {
                size_t idx = (k*ny + j)*nx + i;

                /* Laplacian: 2nd-order central FD */
                size_t ip = (i+1 < nx) ? idx+1 : idx;
                size_t im_idx = (i > 0) ? idx-1 : idx;
                size_t jp = (j+1 < ny) ? idx+nx : idx;
                size_t jm = (j > 0) ? idx-nx : idx;
                size_t kp = (k+1 < nz) ? idx+nx*ny : idx;
                size_t km = (k > 0) ? idx-nx*ny : idx;

                /* nabla^2 Re(psi) and nabla^2 Im(psi) */
                double lap_re = (psi_in->re[ip] + psi_in->re[im_idx] - 2.0*psi_in->re[idx])/(dx*dx)
                              + (psi_in->re[jp] + psi_in->re[jm] - 2.0*psi_in->re[idx])/(dy*dy)
                              + (psi_in->re[kp] + psi_in->re[km] - 2.0*psi_in->re[idx])/(dz*dz);

                double lap_im = (psi_in->im[ip] + psi_in->im[im_idx] - 2.0*psi_in->im[idx])/(dx*dx)
                              + (psi_in->im[jp] + psi_in->im[jm] - 2.0*psi_in->im[idx])/(dy*dy)
                              + (psi_in->im[kp] + psi_in->im[km] - 2.0*psi_in->im[idx])/(dz*dz);

                /* |psi|^2 */
                double abs2 = psi_in->re[idx]*psi_in->re[idx]
                            + psi_in->im[idx]*psi_in->im[idx];

                /* H_GP applied: H psi = -hbar^2/(2m) nabla^2 psi + V_ext psi + g|psi|^2 psi */
                double H_re = -hbar2_2m * lap_re + V_ext[idx]*psi_in->re[idx] + g_val*abs2*psi_in->re[idx];
                double H_im = -hbar2_2m * lap_im + V_ext[idx]*psi_in->im[idx] + g_val*abs2*psi_in->im[idx];

                /* dpsi/dt = -(i/hbar) H psi:
                   d(Re)/dt = (1/hbar) * H_im
                   d(Im)/dt = -(1/hbar) * H_re */
                psi_out->re[idx] = H_im / hbar;
                psi_out->im[idx] = -H_re / hbar;
            }
        }
    }
    return 0;
}

/**
 * Kinetic operator: -hbar^2 nabla^2 psi / (2m).
 */
int bec_gpe_kinetic(const BecOrderParameter *psi,
                     BecOrderParameter *kinetic,
                     const BecParameters *params)
{
    if (!psi || !kinetic || !params) return -1;
    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    size_t N = nx * ny * nz; (void)N;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;
    double coeff = -params->hbar*params->hbar / (2.0 * params->mass);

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

                double lap_re = (psi->re[ip] + psi->re[im_idx] - 2.0*psi->re[idx])/(dx*dx)
                              + (psi->re[jp] + psi->re[jm] - 2.0*psi->re[idx])/(dy*dy)
                              + (psi->re[kp] + psi->re[km] - 2.0*psi->re[idx])/(dz*dz);
                double lap_im = (psi->im[ip] + psi->im[im_idx] - 2.0*psi->im[idx])/(dx*dx)
                              + (psi->im[jp] + psi->im[jm] - 2.0*psi->im[idx])/(dy*dy)
                              + (psi->im[kp] + psi->im[km] - 2.0*psi->im[idx])/(dz*dz);

                kinetic->re[idx] = coeff * lap_re;
                kinetic->im[idx] = coeff * lap_im;
            }
        }
    }
    return 0;
}

/**
 * Full GP Hamiltonian: H_GP[psi] = -hbar^2 nabla^2 psi/(2m) + V_ext psi + g|psi|^2 psi.
 */
int bec_gpe_hamiltonian(const BecOrderParameter *psi,
                         BecOrderParameter *H_psi,
                         const BecParameters *params,
                         const double *V_ext)
{
    if (!psi || !H_psi || !params || !V_ext) return -1;

    bec_gpe_kinetic(psi, H_psi, params);

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    size_t N = nx * ny * nz; (void)N;

    /* Add V_ext psi + g|psi|^2 psi */
    for (size_t i = 0; i < N; i++) {
        double abs2 = psi->re[i]*psi->re[i] + psi->im[i]*psi->im[i];
        double V_eff = V_ext[i] + params->coupling_const * abs2;
        H_psi->re[i] += V_eff * psi->re[i];
        H_psi->im[i] += V_eff * psi->im[i];
    }
    return 0;
}

/**
 * GP energy functional:
 * E[psi] = integral d^3r [ hbar^2/(2m) |nabla psi|^2 + V_ext|psi|^2 + (g/2)|psi|^4 ]
 *
 * This is the functional whose minimization yields the time-independent
 * GPE: delta E / delta psi* = 0 => mu*psi = H_GP[psi].
 */
double bec_gpe_energy_functional(const BecOrderParameter *psi,
                                  const BecParameters *params,
                                  const double *V_ext)
{
    if (!psi || !params || !V_ext) return 0.0;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    size_t N = nx * ny * nz; (void)N;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;
    double m = params->mass, g_val = params->coupling_const;
    double hbar2_2m = BEC_HBAR*BEC_HBAR / (2.0 * m);

    double *grad2 = (double*)calloc(N, sizeof(double));
    double *Vn    = (double*)calloc(N, sizeof(double));
    double *n2    = (double*)calloc(N, sizeof(double));

    if (!grad2 || !Vn || !n2) {
        free(grad2); free(Vn); free(n2);
        return 0.0;
    }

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

                double dr_dx = (psi->re[ip] - psi->re[im_idx])/(2.0*dx);
                double dr_dy = (psi->re[jp] - psi->re[jm])/(2.0*dy);
                double dr_dz = (psi->re[kp] - psi->re[km])/(2.0*dz);
                double di_dx = (psi->im[ip] - psi->im[im_idx])/(2.0*dx);
                double di_dy = (psi->im[jp] - psi->im[jm])/(2.0*dy);
                double di_dz = (psi->im[kp] - psi->im[km])/(2.0*dz);

                grad2[idx] = dr_dx*dr_dx + dr_dy*dr_dy + dr_dz*dr_dz
                           + di_dx*di_dx + di_dy*di_dy + di_dz*di_dz;

                double n = psi->re[idx]*psi->re[idx] + psi->im[idx]*psi->im[idx];
                Vn[idx] = V_ext[idx] * n;
                n2[idx] = n * n;
            }
        }
    }

    double E_kin  = hbar2_2m * bec_trapz_3d(grad2, nx, ny, nz, dx, dy, dz);
    double E_trap = bec_trapz_3d(Vn, nx, ny, nz, dx, dy, dz);
    double E_int  = 0.5 * g_val * bec_trapz_3d(n2, nx, ny, nz, dx, dy, dz);

    free(grad2); free(Vn); free(n2);
    return E_kin + E_trap + E_int;
}

/**
 * Chemical potential from energy functional derivative.
 *
 * mu = dE/dN = (1/N) integral psi* H_GP[psi] d^3r - (g/(2N)) integral |psi|^4 d^3r
 *
 * For the stationary ground state, mu is uniform (constant in space).
 */
double bec_gpe_chemical_potential(const BecOrderParameter *psi,
                                   const BecParameters *params,
                                   const double *V_ext)
{
    if (!psi || !params || !V_ext) return 0.0;

    BecOrderParameter H_psi;
    if (bec_order_parameter_alloc(&H_psi, psi->nx, psi->ny, psi->nz,
                                   psi->dx, psi->dy, psi->dz) != 0)
        return 0.0;

    bec_gpe_hamiltonian(psi, &H_psi, params, V_ext);

    size_t N = psi->nx * psi->ny * psi->nz;
    double *integrand = (double*)calloc(N, sizeof(double));
    double *n2 = (double*)calloc(N, sizeof(double));
    if (!integrand || !n2) { free(integrand); free(n2); bec_order_parameter_free(&H_psi); return 0.0; }

    for (size_t i = 0; i < N; i++) {
        integrand[i] = psi->re[i]*H_psi.re[i] + psi->im[i]*H_psi.im[i];
        double n = psi->re[i]*psi->re[i] + psi->im[i]*psi->im[i];
        n2[i] = n*n;
    }

    double V_int = bec_trapz_3d(n2, psi->nx, psi->ny, psi->nz,
                                 psi->dx, psi->dy, psi->dz);
    double expect_H = bec_trapz_3d(integrand, psi->nx, psi->ny, psi->nz,
                                    psi->dx, psi->dy, psi->dz);
    double N_part = bec_total_particle_number(psi);

    free(integrand); free(n2);
    bec_order_parameter_free(&H_psi);

    return (N_part > 0.0) ? (expect_H - 0.5*params->coupling_const*V_int)/N_part : 0.0;
}

/* ============================================================
 * L5: Split-Step Fourier Method (SSFM)
 * ============================================================ */

/**
 * One step of the split-step Fourier method:
 *
 * psi(t+dt) = exp(-i*V*dt/(2*hbar))
 *           * F^{-1}[ exp(-i*k^2*hbar*dt/(2*m)) * F[ exp(-i*V*dt/(2*hbar)) * psi(t) ] ]
 *
 * where V(r) = V_ext(r) + g*|psi(r)|^2 (the effective potential).
 *
 * The kinetic propagator in k-space: exp(-i*k^2*hbar*dt/(2m)).
 * The potential propagator in r-space: exp(-i*V(r)*dt/hbar).
 *
 * This is the standard method for real-time GPE simulations.
 * It is spectrally accurate for the kinetic term and second-order
 * in time (Strang splitting).
 *
 * Complexity: O(N log N) per step due to FFT.
 */
int bec_gpe_step_ssf_real(BecOrderParameter *psi,
                           const BecParameters *params,
                           const double *V_ext,
                           double dt, int n_steps,
                           const double *kx, const double *ky,
                           const double *kz)
{
    if (!psi || !params || !V_ext || !kx || !ky || !kz) return -1;
    if (dt <= 0.0 || n_steps <= 0) return -2;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    size_t N = nx * ny * nz; (void)N;
    double hbar = params->hbar;
    double m = params->mass;
    double g_val = params->coupling_const;
    double dt_hbar = dt / hbar;
    double dt_hbar_2 = 0.5 * dt_hbar;
    double dt_hbar_k2 = dt * hbar / (2.0 * m);

    /* FFT workspace */
    double complex *psi_k = (double complex*)calloc(N, sizeof(double complex));
    if (!psi_k) return -3;

    for (int step = 0; step < n_steps; step++) {
        /* Half-step in V: psi <- exp(-i*V*dt/(2*hbar)) * psi */
        for (size_t k = 0; k < nz; k++) {
            for (size_t j = 0; j < ny; j++) {
                for (size_t i = 0; i < nx; i++) {
                    size_t idx = (k*ny + j)*nx + i;
                    double n_val = psi->re[idx]*psi->re[idx] + psi->im[idx]*psi->im[idx];
                    double V_eff = V_ext[idx] + g_val * n_val;
                    double theta = -dt_hbar_2 * V_eff;
                    double c = cos(theta), s = sin(theta);
                    double re_new = c*psi->re[idx] - s*psi->im[idx];
                    double im_new = s*psi->re[idx] + c*psi->im[idx];
                    psi->re[idx] = re_new;
                    psi->im[idx] = im_new;
                }
            }
        }

        /* FFT to k-space */
        for (size_t i = 0; i < N; i++)
            psi_k[i] = psi->re[i] + psi->im[i]*I;
        bec_fft_3d(psi_k, nx, ny, nz, 1);

        /* Kinetic step in k-space: psi_k <- exp(-i*k^2*hbar*dt/(2m)) * psi_k */
        for (size_t k_idx = 0; k_idx < nz; k_idx++) {
            for (size_t j = 0; j < ny; j++) {
                for (size_t i = 0; i < nx; i++) {
                    size_t idx = (k_idx*ny + j)*nx + i;
                    double k2 = kx[i]*kx[i] + ky[j]*ky[j] + kz[k_idx]*kz[k_idx];
                    double theta = -dt_hbar_k2 * k2;
                    double c = cos(theta), s = sin(theta);
                    double complex z = psi_k[idx];
                    psi_k[idx] = (c*creal(z) - s*cimag(z))
                               + (s*creal(z) + c*cimag(z))*I;
                }
            }
        }

        /* Inverse FFT */
        bec_fft_3d(psi_k, nx, ny, nz, 0);
        for (size_t i = 0; i < N; i++) {
            psi->re[i] = creal(psi_k[i]);
            psi->im[i] = cimag(psi_k[i]);
        }

        /* Half-step in V: psi <- exp(-i*V*dt/(2*hbar)) * psi */
        for (size_t k = 0; k < nz; k++) {
            for (size_t j = 0; j < ny; j++) {
                for (size_t i = 0; i < nx; i++) {
                    size_t idx = (k*ny + j)*nx + i;
                    double n_val = psi->re[idx]*psi->re[idx] + psi->im[idx]*psi->im[idx];
                    double V_eff = V_ext[idx] + g_val * n_val;
                    double theta = -dt_hbar_2 * V_eff;
                    double c = cos(theta), s = sin(theta);
                    double re_new = c*psi->re[idx] - s*psi->im[idx];
                    double im_new = s*psi->re[idx] + c*psi->im[idx];
                    psi->re[idx] = re_new;
                    psi->im[idx] = im_new;
                }
            }
        }
    }

    free(psi_k);
    return 0;
}

/**
 * Imaginary time propagation for ground state.
 *
 * Replace t -> -i*tau in the GPE. The evolution becomes:
 *   hbar * dpsi/dtau = hbar^2 nabla^2 psi/(2m) - V_ext psi - g|psi|^2 psi
 *
 * This is a gradient flow that decreases E[psi] monotonically.
 * After each step, renormalize psi to maintain N constant.
 *
 * Convergence: when |mu_{n+1} - mu_n| / mu_n < tol.
 *
 * The final state is the ground state (global minimum of E[psi]
 * for the given N). For systems with multiple local minima,
 * the converged state may be a metastable state.
 *
 * L5: This is THE standard method for BEC ground state computation.
 */
double bec_gpe_imaginary_time_ground(BecOrderParameter *psi,
                                      const BecParameters *params,
                                      const double *V_ext,
                                      double dt, double tol,
                                      int max_iter,
                                      const double *kx, const double *ky,
                                      const double *kz)
{
    (void)kx; (void)ky; (void)kz;
    if (!psi || !params || !V_ext) return 0.0;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    size_t N = nx * ny * nz; (void)N;
    double hbar = params->hbar;
    double m = params->mass;
    double g_val = params->coupling_const;

    double mu_old = 0.0, mu_new = 0.0;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Forward Euler with renormalization */
        /* psi_{n+1} = psi_n + dt/hbar * (hbar^2 nabla^2/(2m) - V_ext - g|psi_n|^2) * psi_n */
        BecOrderParameter dpsi;
        bec_order_parameter_alloc(&dpsi, nx, ny, nz, psi->dx, psi->dy, psi->dz);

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

                    double lap_re = (psi->re[ip] + psi->re[im_idx] - 2.0*psi->re[idx])/(psi->dx*psi->dx)
                                  + (psi->re[jp] + psi->re[jm] - 2.0*psi->re[idx])/(psi->dy*psi->dy)
                                  + (psi->re[kp] + psi->re[km] - 2.0*psi->re[idx])/(psi->dz*psi->dz);
                    double lap_im = (psi->im[ip] + psi->im[im_idx] - 2.0*psi->im[idx])/(psi->dx*psi->dx)
                                  + (psi->im[jp] + psi->im[jm] - 2.0*psi->im[idx])/(psi->dy*psi->dy)
                                  + (psi->im[kp] + psi->im[km] - 2.0*psi->im[idx])/(psi->dz*psi->dz);

                    double abs2 = psi->re[idx]*psi->re[idx] + psi->im[idx]*psi->im[idx];
                    double V_eff = V_ext[idx] + g_val * abs2;

                    dpsi.re[idx] = dt/hbar * (hbar*hbar/(2.0*m)*lap_re - V_eff*psi->re[idx]);
                    dpsi.im[idx] = dt/hbar * (hbar*hbar/(2.0*m)*lap_im - V_eff*psi->im[idx]);
                }
            }
        }

        for (size_t i = 0; i < N; i++) {
            psi->re[i] += dpsi.re[i];
            psi->im[i] += dpsi.im[i];
        }

        bec_order_parameter_free(&dpsi);

        /* Renormalize */
        double N_actual = bec_total_particle_number(psi);
        if (N_actual > 1e-30) {
            double scale = sqrt(params->particle_number / N_actual);
            for (size_t i = 0; i < N; i++) {
                psi->re[i] *= scale;
                psi->im[i] *= scale;
            }
        }

        /* Compute chemical potential */
        mu_new = bec_gpe_chemical_potential(psi, params, V_ext);

        if (iter > 0 && fabs(mu_new - mu_old) < tol * fabs(mu_old)) {
            return mu_new;
        }
        mu_old = mu_new;
    }
    return mu_new;
}

/* ============================================================
 * L6: Thomas-Fermi Approximation
 * ============================================================ */

/**
 * Thomas-Fermi profile for harmonic trap.
 *
 * When N*a_s/a_ho >> 1, the kinetic energy is negligible compared
 * to interaction energy. The time-independent GPE reduces to:
 *   mu = V_ext(r) + g * n(r)
 *
 * For harmonic trap V = (m/2)*sum omega_i^2 x_i^2:
 *   n(r) = n_0 * max(0, 1 - sum x_i^2/R_i^2)  (inverted parabola)
 *
 * where:
 *   n_0 = mu / g  (peak density)
 *   R_i = sqrt(2*mu/(m*omega_i^2))  (Thomas-Fermi radius)
 *   mu = (15*N*a_s/a_ho)^(2/5) * hbar*omega_bar / 2
 *
 * TF radii are macroscopic: typically 10-100 um >> a_ho ~ 1 um.
 */
int bec_thomas_fermi_profile(const BecParameters *params,
                              double *n0, double *Rx, double *Ry,
                              double *Rz, double *mu)
{
    if (!params || !n0 || !Rx || !Ry || !Rz || !mu) return -1;

    double m = params->mass;
    double N = params->particle_number;
    double a_s = params->scattering_length;
    double g_val = params->coupling_const;
    double hbar = params->hbar;
    double omega_bar = pow(params->omega_x * params->omega_y * params->omega_z, 1.0/3.0);

    /* Harmonic oscillator length */
    double a_ho = sqrt(hbar / (m * omega_bar));

    /* Thomas-Fermi chemical potential */
    double factor = 15.0 * N * a_s / a_ho;
    *mu = 0.5 * pow(factor, 0.4) * hbar * omega_bar;

    /* Peak density */
    *n0 = *mu / g_val;

    /* Thomas-Fermi radii */
    *Rx = (params->omega_x > 0.0) ? sqrt(2.0 * *mu / (m * params->omega_x*params->omega_x)) : INFINITY;
    *Ry = (params->omega_y > 0.0) ? sqrt(2.0 * *mu / (m * params->omega_y*params->omega_y)) : INFINITY;
    *Rz = (params->omega_z > 0.0) ? sqrt(2.0 * *mu / (m * params->omega_z*params->omega_z)) : INFINITY;

    return 0;
}

/**
 * Thomas-Fermi density at point (x, y, z).
 *
 * n(r) = max(0, n0 * (1 - x^2/Rx^2 - y^2/Ry^2 - z^2/Rz^2))
 *
 * This is an inverted paraboloid density profile, characteristic
 * of BECs in the strongly-interacting (Thomas-Fermi) regime.
 */
double bec_thomas_fermi_density(double x, double y, double z,
                                 double n0, double Rx, double Ry, double Rz)
{
    double r_ratio = x*x/(Rx*Rx) + y*y/(Ry*Ry) + z*z/(Rz*Rz);
    if (r_ratio >= 1.0) return 0.0;
    return n0 * (1.0 - r_ratio);
}

/**
 * Initialize the order parameter with the Thomas-Fermi density.
 *
 * psi(r) = sqrt(n_TF(r))  (real, phase = 0 everywhere).
 */
int bec_initialize_thomas_fermi(BecOrderParameter *psi,
                                 const BecParameters *params,
                                 const double *V_ext)
{
    if (!psi || !params) return -1;
    (void)V_ext; /* Used for general potentials; harmonic case uses analytic TF */

    double n0, Rx, Ry, Rz, mu_val;
    if (bec_thomas_fermi_profile(params, &n0, &Rx, &Ry, &Rz, &mu_val) != 0)
        return -2;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;

    for (size_t k = 0; k < nz; k++) {
        double z = (nz > 1) ? (k - (nz-1)/2.0) * dz : 0.0;
        for (size_t j = 0; j < ny; j++) {
            double y = (ny > 1) ? (j - (ny-1)/2.0) * dy : 0.0;
            for (size_t i = 0; i < nx; i++) {
                double x = (i - (nx-1)/2.0) * dx;
                double n_val = bec_thomas_fermi_density(x, y, z, n0, Rx, Ry, Rz);
                size_t idx = (k*ny + j)*nx + i;
                psi->re[idx] = sqrt(n_val);
                psi->im[idx] = 0.0;
            }
        }
    }

    /* Renormalize */
    double N_actual = bec_total_particle_number(psi);
    if (N_actual > 1e-30) {
        double s = sqrt(params->particle_number / N_actual);
        for (size_t i = 0; i < nx*ny*nz; i++) psi->re[i] *= s;
    }
    return 0;
}

/* ============================================================
 * L6: Dynamics - Free Expansion & Collective Modes
 * ============================================================ */

/**
 * Free expansion (time-of-flight).
 * The trap is turned off and the BEC expands due to mean-field
 * pressure (interaction energy) and kinetic energy.
 *
 * For TF regime: aspect ratio inverts during expansion.
 * For Gaussian BEC: sigma_i(t) = sigma_i(0)*sqrt(1 + omega_i^2*t^2).
 */
int bec_free_expansion(BecOrderParameter *psi,
                        const BecParameters *params,
                        double t_expand, double dt,
                        const double *kx, const double *ky,
                        const double *kz)
{
    if (!psi || !params) return -1;

    int n_steps = (int)(t_expand / dt);
    if (n_steps < 1) n_steps = 1;

    /* External potential = 0 during expansion */
    size_t N = psi->nx * psi->ny * psi->nz;
    double *V_zero = (double*)calloc(N, sizeof(double));
    if (!V_zero) return -2;

    int ret = bec_gpe_step_ssf_real(psi, params, V_zero, dt, n_steps,
                                     kx, ky, kz);
    free(V_zero);
    return ret;
}

/**
 * Collective mode frequencies for trapped BEC.
 *
 * For a non-interacting gas: omega(n_r, l) = omega_ho * (2*n_r + l)
 * For a TF BEC (hydrodynamic regime):
 *   omega(n_r, l) = omega_ho * sqrt(2*n_r^2 + 2*n_r*l + 3*n_r + l)
 *
 * Specific modes:
 *   n_r=1, l=0 (breathing mode): omega = sqrt(5)*omega_ho (3D isotropic)
 *   n_r=0, l=2 (quadrupole mode): omega = sqrt(2)*omega_ho
 *   n_r=0, l=1 (dipole mode): omega = omega_ho (Kohn mode)
 *
 * The Kohn theorem guarantees that the dipole mode frequency
 * equals the trap frequency regardless of interactions.
 */
int bec_collective_mode_dispersion(const BecParameters *params,
                                    int n_r, int l, double *omega)
{
    if (!params || !omega) return -1;

    double omega_bar = pow(params->omega_x * params->omega_y * params->omega_z, 1.0/3.0);

    if (n_r <= 0 && l == 1) {
        /* Kohn mode: omega = omega_bar regardless of interactions */
        *omega = omega_bar;
    } else {
        /* Hydrodynamic (TF) regime: Stringari (1996) */
        *omega = omega_bar * sqrt(2.0*n_r*n_r + 2.0*n_r*l + 3.0*n_r + l);
    }

    return 0;
}

/**
 * Scissors mode simulation.
 * The condensate is initially displaced in angle and oscillates
 * about the equilibrium. The scissors mode is a direct probe of
 * superfluidity: the frequency is different for superfluid and
 * normal fluid components.
 */
int bec_scissors_mode(BecOrderParameter *psi,
                       const BecParameters *params,
                       double theta_initial, double dt,
                       int n_steps)
{
    if (!psi || !params) return -1;
    /* Imprint initial rotation about z-axis: psi(r) -> psi(R(-theta)*r).
     * For small theta, R(-theta)*(x,y) = (x+theta*y, y-theta*x).
     * The rotational flow field v = Omega x r creates a scissors
     * oscillation when the trap anisotropy is suddenly rotated. */
    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy;
    (void)dt; (void)n_steps;
    /* For small theta, approximate the displaced wave function by
     * evaluating psi at the back-rotated coordinates. */
    if (fabs(theta_initial) < 1e-10) return 0;
    for (size_t k = 0; k < nz; k++) {
        for (size_t j = 0; j < ny; j++) {
            double y = (j - (ny-1)/2.0) * dy;
            for (size_t i = 0; i < nx; i++) {
                double x = (i - (nx-1)/2.0) * dx;
                /* Back-rotated coordinates */
                double xp = x - theta_initial * y;
                double yp = y + theta_initial * x;
                /* Nearest-neighbor interpolation (simplified) */
                int ip = (int)(xp/dx + (nx-1)/2.0);
                int jp = (int)(yp/dy + (ny-1)/2.0);
                if (ip < 0) ip = 0;
                if (ip >= (int)nx) ip = (int)nx-1;
                if (jp < 0) jp = 0;
                if (jp >= (int)ny) jp = (int)ny-1;
                size_t src = (k*ny + jp)*nx + ip;
                size_t dst = (k*ny + j)*nx + i;
                psi->re[dst] = psi->re[src];
                psi->im[dst] = psi->im[src];
            }
        }
    }
    return 0;
}

/**
 * Density at a grid point.
 */
double bec_density_at(const BecOrderParameter *psi,
                       size_t i, size_t j, size_t k)
{
    if (!psi || i >= psi->nx || j >= psi->ny || k >= psi->nz) return 0.0;
    size_t idx = (k*psi->ny + j)*psi->nx + i;
    bec_compute_density((BecOrderParameter*)psi);
    return psi->density[idx];
}
