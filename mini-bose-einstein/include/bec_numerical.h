#ifndef BEC_NUMERICAL_H
#define BEC_NUMERICAL_H

/**
 * bec_numerical.h - Numerical Methods for BEC Simulation
 *
 * References:
 *   - W. Bao & Y. Cai, Kinet. Relat. Mod. 6, 1 (2013)
 *   - X. Antoine et al., Comput. Phys. Commun. 184, 2621 (2013)
 *   - Thijssen, "Computational Physics", Ch. 7
 *
 * L5: FFT-based spectral methods, Crank-Nicolson, time-splitting
 */

#include "bec_core.h"

/* ============================================================
 * L5: Fast Fourier Transform Utilities
 * ============================================================ */

/**
 * Compute 1D FFT of a complex array (in-place, using FFTW or built-in).
 *
 * For spectral GPE methods, the kinetic operator is diagonal
 * in Fourier space: -hbar^2*k^2/(2m).
 */
int bec_fft_1d(double complex *data, size_t N, int forward);

/**
 * Compute 2D FFT of a complex grid (in-place).
 */
int bec_fft_2d(double complex *data, size_t nx, size_t ny, int forward);

/**
 * Compute 3D FFT of a complex grid (in-place).
 */
int bec_fft_3d(double complex *data, size_t nx, size_t ny, size_t nz,
                int forward);

/* ============================================================
 * L5: Wavenumber Grid Generation
 * ============================================================ */

/**
 * Generate 1D wavenumber grid for FFT-based methods.
 * k = 2*pi*n/(N*dx) with n in [-N/2, N/2-1] (FFT ordering).
 */
int bec_generate_k_grid_1d(double *k, size_t N, double dx);

/**
 * Generate 3D k-space grids (kx, ky, kz) for spectral GPE.
 * Each grid follows FFT ordering with k=0 at index N/2.
 */
int bec_generate_k_grid_3d(double *kx, double *ky, double *kz,
                            size_t nx, size_t ny, size_t nz,
                            double dx, double dy, double dz);

/**
 * Compute the k^2 (Laplacian eigenvalue) grid for spectral methods:
 *   k2[i,j,k] = kx[i]^2 + ky[j]^2 + kz[k]^2
 */
int bec_generate_k2_grid(double *k2,
                          const double *kx, const double *ky,
                          const double *kz,
                          size_t nx, size_t ny, size_t nz);

/* ============================================================
 * L5: Crank-Nicolson Method
 * ============================================================ */

/**
 * Crank-Nicolson step for real-time GPE evolution (1D).
 *
 * The Crank-Nicolson scheme is unconditionally stable and
 * second-order accurate in both space and time. It involves
 * solving a nonlinear system at each step.
 *
 * (1 + i*H*dt/(2*hbar)) * psi^{n+1} = (1 - i*H*dt/(2*hbar)) * psi^n
 *
 * @param psi      wave function (in/out)
 * @param params   BEC parameters
 * @param V_ext    1D external potential
 * @param dt       time step
 * @param N        grid points
 */
int bec_crank_nicolson_step_1d(double *psi_re, double *psi_im,
                                const BecParameters *params,
                                const double *V_ext, double dt, size_t N,
                                double dx);

/**
 * Thomas algorithm for tridiagonal linear systems.
 * Essential subroutine for Crank-Nicolson in 1D.
 */
int bec_thomas_solve(double *a, double *b, double *c,
                      double *d, double *x, size_t N);

/* ============================================================
 * L5: Ground State by Conjugate Gradient
 * ============================================================ */

/**
 * Conjugate gradient minimization of the GP energy functional.
 *
 * Minimize E[psi] subject to the normalization constraint
 * integral |psi|^2 = N. This is an alternative to imaginary
 * time propagation for finding the ground state.
 *
 * @param psi      trial wave function (in/out)
 * @param params   BEC parameters
 * @param V_ext    external potential
 * @param tol      convergence tolerance on energy change
 * @param max_iter maximum iterations
 * @return         final energy
 */
double bec_ground_cg(BecOrderParameter *psi,
                      const BecParameters *params,
                      const double *V_ext,
                      double tol, int max_iter);

/* ============================================================
 * L5: Finite Difference Operators
 * ============================================================ */

/**
 * 3D Laplacian using 2nd-order central finite differences.
 * nabla^2 f_{i,j,k} = [f_{i+1,j,k} + f_{i-1,j,k} - 2f_{i,j,k}]/dx^2
 *                    + [f_{i,j+1,k} + f_{i,j-1,k} - 2f_{i,j,k}]/dy^2
 *                    + [f_{i,j,k+1} + f_{i,j,k-1} - 2f_{i,j,k}]/dz^2
 */
int bec_laplacian_3d(const double *f,
                      double *lap_f,
                      size_t nx, size_t ny, size_t nz,
                      double dx, double dy, double dz);

/**
 * 4th-order compact finite difference for improved accuracy.
 * Spectral-like resolution with tridiagonal structure.
 */
int bec_laplacian_4th_1d(const double *f, double *lap_f,
                          size_t N, double dx);

/**
 * Gradient operator (1D) using central finite differences.
 */
int bec_gradient_1d(const double *f, double *df,
                     size_t N, double dx);

/**
 * Compute the Jacobian of the GPE energy functional for optimization.
 */
int bec_gpe_jacobian(const BecOrderParameter *psi,
                      BecOrderParameter *jac,
                      const BecParameters *params,
                      const double *V_ext);

/* ============================================================
 * L5: Integration Methods
 * ============================================================ */

/**
 * Trapezoidal integration on a 1D uniform grid.
 * integral f(x) dx ~ dx * (f[0]/2 + f[1] + ... + f[N-2] + f[N-1]/2)
 */
double bec_trapz_1d(const double *f, size_t N, double dx);

/**
 * Trapezoidal integration on a 3D uniform grid.
 */
double bec_trapz_3d(const double *f,
                     size_t nx, size_t ny, size_t nz,
                     double dx, double dy, double dz);

/**
 * Simpson integration on a 1D uniform grid (more accurate).
 * Requires N to be odd.
 */
double bec_simpson_1d(const double *f, size_t N, double dx);

/**
 * Adaptive Gauss-Kronrod integration for 1D functions.
 */
double bec_gauss_kronrod_1d(double (*f)(double, void*), double a, double b,
                              void *params, double tol);

#endif /* BEC_NUMERICAL_H */
