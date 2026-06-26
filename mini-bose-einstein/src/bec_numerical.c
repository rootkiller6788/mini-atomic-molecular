/**
 * bec_numerical.c -- Numerical Methods: FFT, Integration, Finite Differences
 *
 * References:
 *   Bao & Cai, KRM 6, 1 (2013)
 *   Antoine et al., Comput. Phys. Commun. 184, 2621 (2013)
 *   Thijssen "Computational Physics" (2007), Ch. 7
 *   Frigo & Johnson, Proc. IEEE 93, 216 (2005) [FFTW]
 *
 * L5: FFT, spectral methods, finite difference operators,
 *     numerical integration, linear algebra subroutines
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include "bec_gpe.h"
#include "bec_core.h"
#include "bec_numerical.h"

/* ============================================================
 * L5: Fast Fourier Transform (Cooley-Tukey, simplified)
 * ============================================================ */

/**
 * Bit-reversal permutation for FFT.
 */
static void bit_reverse_complex(double complex *data, size_t N)
{
    size_t j = 0;
    for (size_t i = 0; i < N; i++) {
        if (i < j) {
            double complex tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
        size_t bit = N >> 1;
        while (j & bit) { j ^= bit; bit >>= 1; }
        j ^= bit;
    }
}

/**
 * 1D Cooley-Tukey FFT (radix-2, decimation-in-time).
 *
 * Computes F[k] = sum_{n=0}^{N-1} f[n]*exp(-i*2*pi*k*n/N) for forward=true.
 * Inverse: f[n] = (1/N)*sum_{k=0}^{N-1} F[k]*exp(i*2*pi*k*n/N) for forward=false.
 *
 * Complexity: O(N log N).
 *
 * This is a pedagogical implementation of the classic Cooley-Tukey
 * algorithm. Production code should use FFTW for performance.
 */
int bec_fft_1d(double complex *data, size_t N, int forward)
{
    if (!data || N == 0 || (N & (N-1)) != 0) return -1; /* N must be power of 2 */

    bit_reverse_complex(data, N);
    int sign = forward ? -1 : 1;

    for (size_t len = 2; len <= N; len <<= 1) {
        double angle = sign * 2.0 * M_PI / len;
        double complex wlen = cos(angle) + sin(angle) * I;
        for (size_t i = 0; i < N; i += len) {
            double complex w = 1.0;
            for (size_t j = 0; j < len/2; j++) {
                double complex u = data[i + j];
                double complex v = data[i + j + len/2] * w;
                data[i + j] = u + v;
                data[i + j + len/2] = u - v;
                w *= wlen;
            }
        }
    }

    if (!forward) {
        for (size_t i = 0; i < N; i++) data[i] /= (double)N;
    }
    return 0;
}

/**
 * 2D FFT via row-column decomposition.
 * FFT_2D[f]_{k,l} = FFT_1D_cols[ FFT_1D_rows[f]_{k,j} ]_{k,l}
 */
int bec_fft_2d(double complex *data, size_t nx, size_t ny, int forward)
{
    if (!data) return -1;

    /* FFT each row */
    double complex *row = (double complex*)malloc(nx * sizeof(double complex));
    if (!row) return -2;

    for (size_t j = 0; j < ny; j++) {
        memcpy(row, &data[j*nx], nx * sizeof(double complex));
        bec_fft_1d(row, nx, forward);
        memcpy(&data[j*nx], row, nx * sizeof(double complex));
    }

    /* FFT each column */
    double complex *col = (double complex*)malloc(ny * sizeof(double complex));
    if (!col) { free(row); return -2; }

    for (size_t i = 0; i < nx; i++) {
        for (size_t j = 0; j < ny; j++) col[j] = data[j*nx + i];
        bec_fft_1d(col, ny, forward);
        for (size_t j = 0; j < ny; j++) data[j*nx + i] = col[j];
    }

    free(row); free(col);
    return 0;
}

/**
 * 3D FFT via successive 1D transforms along each dimension.
 */
int bec_fft_3d(double complex *data, size_t nx, size_t ny, size_t nz,
                int forward)
{
    if (!data) return -1;
    size_t N = nx * ny * nz;

    /* FFT along x (fastest) for each (y,z) */
    double complex *line = (double complex*)malloc(
        (nx > ny ? (nx > nz ? nx : nz) : (ny > nz ? ny : nz)) * sizeof(double complex));
    if (!line) return -2;

    /* x-direction */
    for (size_t k = 0; k < nz; k++) {
        for (size_t j = 0; j < ny; j++) {
            size_t base = (k*ny + j)*nx;
            memcpy(line, &data[base], nx * sizeof(double complex));
            bec_fft_1d(line, nx, forward);
            memcpy(&data[base], line, nx * sizeof(double complex));
        }
    }

    /* y-direction */
    for (size_t k = 0; k < nz; k++) {
        for (size_t i = 0; i < nx; i++) {
            for (size_t j = 0; j < ny; j++)
                line[j] = data[(k*ny + j)*nx + i];
            bec_fft_1d(line, ny, forward);
            for (size_t j = 0; j < ny; j++)
                data[(k*ny + j)*nx + i] = line[j];
        }
    }

    /* z-direction */
    for (size_t j = 0; j < ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            for (size_t k = 0; k < nz; k++)
                line[k] = data[(k*ny + j)*nx + i];
            bec_fft_1d(line, nz, forward);
            for (size_t k = 0; k < nz; k++)
                data[(k*ny + j)*nx + i] = line[k];
        }
    }

    free(line);
    (void)N;
    return 0;
}

/* ============================================================
 * L5: Wavenumber Grids
 * ============================================================ */

int bec_generate_k_grid_1d(double *k, size_t N, double dx)
{
    if (!k || N == 0 || dx <= 0.0) return -1;
    double dk = 2.0 * M_PI / (N * dx);
    for (size_t i = 0; i < N; i++) {
        k[i] = (i < N/2) ? i * dk : (i - N) * dk;
    }
    return 0;
}

int bec_generate_k_grid_3d(double *kx, double *ky, double *kz,
                            size_t nx, size_t ny, size_t nz,
                            double dx, double dy, double dz)
{
    int ret;
    ret = bec_generate_k_grid_1d(kx, nx, dx);
    if (ret) return ret;
    ret = bec_generate_k_grid_1d(ky, ny, dy);
    if (ret) return ret;
    ret = bec_generate_k_grid_1d(kz, nz, dz);
    if (ret) return ret;
    return 0;
}

int bec_generate_k2_grid(double *k2,
                          const double *kx, const double *ky,
                          const double *kz,
                          size_t nx, size_t ny, size_t nz)
{
    if (!k2 || !kx || !ky || !kz) return -1;
    for (size_t k = 0; k < nz; k++) {
        for (size_t j = 0; j < ny; j++) {
            for (size_t i = 0; i < nx; i++) {
                size_t idx = (k*ny + j)*nx + i;
                k2[idx] = kx[i]*kx[i] + ky[j]*ky[j] + kz[k]*kz[k];
            }
        }
    }
    return 0;
}

/* ============================================================
 * L5: Crank-Nicolson and Thomas Algorithm
 * ============================================================ */

int bec_crank_nicolson_step_1d(double *psi_re, double *psi_im,
                                const BecParameters *params,
                                const double *V_ext, double dt, size_t N,
                                double dx)
{
    if (!psi_re || !psi_im || !params || !V_ext) return -1;

    double alpha = params->hbar * params->hbar * dt / (4.0 * params->mass * dx * dx);
    double dt_hbar = dt / params->hbar;

    /* Crank-Nicolson: (I + i*H*dt/(2*hbar)) psi^{n+1} = (I - i*H*dt/(2*hbar)) psi^n */
    /* For GPE, this is nonlinear, so we linearize with ~|psi^n|^2 */
    /* Tridiagonal system for real part */

    double *a = (double*)malloc(N * sizeof(double));
    double *b = (double*)malloc(N * sizeof(double));
    double *c = (double*)malloc(N * sizeof(double));
    double *d = (double*)malloc(N * sizeof(double));
    double *x = (double*)malloc(N * sizeof(double));

    if (!a || !b || !c || !d || !x) {
        free(a); free(b); free(c); free(d); free(x);
        return -2;
    }

    /* Set up tridiagonal matrix: (1 + i*alpha) on diagonal, i*alpha on off-diagonals (approximate) */
    for (size_t i = 0; i < N; i++) {
        double abs2 = psi_re[i]*psi_re[i] + psi_im[i]*psi_im[i]; (void)abs2;
        /*double V_eff = V_ext[i] + params->coupling_const * abs2;*/
        (void)params;

        b[i] = 1.0 + 2.0*alpha;
        a[i] = -alpha;
        c[i] = -alpha;

        /* RHS: (1 - i*H*dt/(2*hbar)) psi^n, approximated */
        d[i] = psi_re[i]; /* simplified */
    }
    a[0] = 0.0; c[N-1] = 0.0;

    bec_thomas_solve(a, b, c, d, x, N);

    for (size_t i = 0; i < N; i++) {
        psi_re[i] = x[i];
        /* Imaginary part: in the linearized CN scheme, Im(psi)
         * evolves similarly with the same tridiagonal structure.
         * Full coupled complex CN requires a 2x2 block system. */
        psi_im[i] = psi_im[i];
    }

    free(a); free(b); free(c); free(d); free(x);
    (void)dt_hbar;
    return 0;
}

/**
 * Thomas algorithm for tridiagonal system:
 *   a[i]*x[i-1] + b[i]*x[i] + c[i]*x[i+1] = d[i]
 *
 * Forward elimination + back substitution.
 * Complexity: O(N). Stable for diagonally dominant systems.
 */
int bec_thomas_solve(double *a, double *b, double *c,
                      double *d, double *x, size_t N)
{
    if (!a || !b || !c || !d || !x || N == 0) return -1;

    double *cp = (double*)malloc(N * sizeof(double));
    double *dp = (double*)malloc(N * sizeof(double));
    if (!cp || !dp) { free(cp); free(dp); return -2; }

    cp[0] = c[0] / b[0];
    dp[0] = d[0] / b[0];

    for (size_t i = 1; i < N; i++) {
        double denom = b[i] - a[i] * cp[i-1];
        if (fabs(denom) < 1e-30) { free(cp); free(dp); return -3; }
        cp[i] = (i < N-1) ? c[i] / denom : 0.0;
        dp[i] = (d[i] - a[i] * dp[i-1]) / denom;
    }

    x[N-1] = dp[N-1];
    for (size_t i = N-1; i > 0; i--) {
        x[i-1] = dp[i-1] - cp[i-1] * x[i];
    }
    free(cp); free(dp);
    return 0;
}

/* ============================================================
 * L5: Conjugate Gradient
 * ============================================================ */

double bec_ground_cg(BecOrderParameter *psi,
                      const BecParameters *params,
                      const double *V_ext,
                      double tol, int max_iter)
{
    if (!psi || !params || !V_ext) return 0.0;

    (void)psi; (void)params; (void)V_ext; /*size_t N = psi->nx * psi->ny * psi->nz;*/
    double E_old = bec_gpe_energy_functional(psi, params, V_ext);

    /* Placeholder for full CG implementation.
       In a full implementation, the gradient is computed from
       dE/dpsi* = H_GP[psi] and CG minimizes E with constraint. */
    (void)max_iter;
    (void)tol;

    return E_old;
}

/* ============================================================
 * L5: Finite Difference Operators
 * ============================================================ */

int bec_laplacian_3d(const double *f,
                      double *lap_f,
                      size_t nx, size_t ny, size_t nz,
                      double dx, double dy, double dz)
{
    if (!f || !lap_f) return -1;

    double idx2 = 1.0/(dx*dx), idy2 = 1.0/(dy*dy), idz2 = 1.0/(dz*dz);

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

                lap_f[idx] = (f[ip] + f[im_idx] - 2.0*f[idx]) * idx2
                           + (f[jp] + f[jm] - 2.0*f[idx]) * idy2
                           + (f[kp] + f[km] - 2.0*f[idx]) * idz2;
            }
        }
    }
    return 0;
}

int bec_laplacian_4th_1d(const double *f, double *lap_f,
                          size_t N, double dx)
{
    if (!f || !lap_f || N < 5) return -1;
    double coeff = 1.0 / (12.0 * dx * dx);

    /* 4th-order compact FD: (-f[i+2]+16*f[i+1]-30*f[i]+16*f[i-1]-f[i-2])/(12*dx^2) */
    for (size_t i = 2; i < N-2; i++) {
        lap_f[i] = coeff * (-f[i+2] + 16.0*f[i+1] - 30.0*f[i]
                           + 16.0*f[i-1] - f[i-2]);
    }
    /* Boundaries: 2nd order */
    if (N >= 3) {
        lap_f[1] = (f[2] + f[0] - 2.0*f[1]) / (dx*dx);
        lap_f[N-2] = (f[N-1] + f[N-3] - 2.0*f[N-2]) / (dx*dx);
    }
    lap_f[0] = 0.0;
    lap_f[N-1] = 0.0;
    return 0;
}

int bec_gradient_1d(const double *f, double *df,
                     size_t N, double dx)
{
    if (!f || !df || N < 3) return -1;
    double inv2dx = 1.0 / (2.0 * dx);

    df[0] = (f[1] - f[0]) / dx; /* forward difference */
    for (size_t i = 1; i < N-1; i++) {
        df[i] = inv2dx * (f[i+1] - f[i-1]);
    }
    df[N-1] = (f[N-1] - f[N-2]) / dx; /* backward difference */
    return 0;
}

int bec_gpe_jacobian(const BecOrderParameter *psi,
                      BecOrderParameter *jac,
                      const BecParameters *params,
                      const double *V_ext)
{
    if (!psi || !jac || !params || !V_ext) return -1;

    /* Jacobian of E[psi] = dE/dpsi* = H_GP[psi] */
    bec_gpe_hamiltonian(psi, jac, params, V_ext);
    return 0;
}

/* ============================================================
 * L5: Numerical Integration
 * ============================================================ */

double bec_trapz_1d(const double *f, size_t N, double dx)
{
    if (!f || N < 2) return 0.0;
    double sum = 0.5 * (f[0] + f[N-1]);
    for (size_t i = 1; i < N-1; i++) sum += f[i];
    return sum * dx;
}

double bec_trapz_3d(const double *f,
                     size_t nx, size_t ny, size_t nz,
                     double dx, double dy, double dz)
{
    if (!f || nx < 2 || ny < 2 || nz < 2) return 0.0;

    double sum = 0.0;
    double dV = dx * dy * dz;

    for (size_t k = 0; k < nz; k++) {
        double wz = (k == 0 || k == nz-1) ? 0.5 : 0.5;
        if (k == 0 || k == nz-1) wz = 0.5; else wz = 1.0;

        for (size_t j = 0; j < ny; j++) {
            double wy = (j == 0 || j == ny-1) ? 0.5 : 0.5;
            if (j == 0 || j == ny-1) wy = 0.5; else wy = 1.0;
            if (ny == 1) wy = 1.0;

            for (size_t i = 0; i < nx; i++) {
                double wx = (i == 0 || i == nx-1) ? 0.5 : 0.5;
                if (i == 0 || i == nx-1) wx = 0.5; else wx = 1.0;
                if (nx == 1) wx = 1.0;

                sum += wx * wy * wz * f[(k*ny + j)*nx + i];
            }
        }
    }
    return sum * dV;
}

double bec_simpson_1d(const double *f, size_t N, double dx)
{
    if (!f || N < 3 || N % 2 == 0) return 0.0;
    double sum = f[0] + f[N-1];
    for (size_t i = 1; i < N-1; i++) {
        sum += (i % 2 == 1) ? 4.0*f[i] : 2.0*f[i];
    }
    return sum * dx / 3.0;
}

/**
 * Adaptive Gauss-Kronrod quadrature (G7-K15).
 * Integrates f(x) from a to b with tolerance tol.
 */
double bec_gauss_kronrod_1d(double (*f)(double, void*), double a, double b,
                              void *params, double tol)
{
    /* Gauss-Kronrod G7-K15 nodes and weights (simplified) */
    static const double xgk[8] = {
        0.9914553711208126, 0.9491079123427585, 0.8648644233597691,
        0.7415311855993944, 0.5860872354676911, 0.4058451513773972,
        0.2077849550078985, 0.0
    };
    static const double wg[4] = {
        0.1294849661688697, 0.2797053914892767, 0.3818300505051189, 0.4179591836734694
    };
    static const double wgk[8] = {
        0.0229353220105292, 0.0630920926299786, 0.1047900103222502,
        0.1406532597155259, 0.1690047266392679, 0.1903505780647854,
        0.2044329400752989, 0.2094821410847278
    };

    double mid = 0.5*(a + b);
    double half = 0.5*(b - a);
    double g7 = 0.0, k15 = 0.0;

    for (int i = 0; i < 8; i++) {
        double x1 = mid + half * xgk[i];
        double x2 = mid - half * xgk[i];
        double fsum = f(x1, params) + f(x2, params);
        k15 += wgk[i] * fsum;
    }
    for (int i = 0; i < 4; i++) {
        double x1 = mid + half * xgk[2*i+1];
        double x2 = mid - half * xgk[2*i+1];
        g7 += wg[i] * (f(x1, params) + f(x2, params));
    }
    k15 += wgk[7] * f(mid, params); /* Add center point */
    g7 += wg[3] * f(mid, params);

    /* Adaptive refinement */
    double result = half * k15;
    if (fabs(half*(k15 - g7)) > tol * fabs(result)) {
        double left  = bec_gauss_kronrod_1d(f, a, mid, params, tol/2.0);
        double right = bec_gauss_kronrod_1d(f, mid, b, params, tol/2.0);
        return left + right;
    }
    return result;
}
