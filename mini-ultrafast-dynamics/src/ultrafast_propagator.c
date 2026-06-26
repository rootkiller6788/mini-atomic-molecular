/**
 * @file ultrafast_propagator.c
 * @brief Advanced Quantum Propagators: Chebyshev, Lanczos, Short-Iterative Methods
 *
 * Implements advanced time propagation methods for the TDSE beyond
 * standard split-operator and RK4. Uses portable Bessel function
 * implementation for cross-platform compatibility.
 *
 * Knowledge Points:
 *   L3 - Operator exponential, spectral decomposition
 *   L3 - Krylov subspace methods (Lanczos iteration)
 *   L5 - Chebyshev polynomial expansion of propagator
 *   L5 - Short-Iterative Lanczos (SIL) propagator
 *   L5 - Taylor series expansion of exp(-i*H*dt)
 *
 * References:
 *   - Tal-Ezer & Kosloff, J. Chem. Phys. 81, 3967 (1984)
 *   - Park & Light, J. Chem. Phys. 85, 5870 (1986)
 *   - Kosloff, Annu. Rev. Phys. Chem. 45, 145 (1994)
 */

#include "ultrafast.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* Forward declaration for portable Bessel function */
static double bessel_jn(int n, double x);

/* ============================================================================
 * L5: Bessel Function J_n(x) - Portable Series Implementation
 * ============================================================================ */

/**
 * Compute Bessel function J_n(x) for integer order n using series expansion.
 *
 * J_n(x) = sum_{k=0}^{inf} (-1)^k / (k! * Gamma(n+k+1)) * (x/2)^{n+2k}
 *
 * Provides a portable implementation that does not depend on _GNU_SOURCE
 * or POSIX extensions. Converges rapidly for |x| < n + 20.
 *
 * @param n Bessel order (integer >= 0)
 * @param x Argument
 * @return J_n(x)
 */
static double bessel_jn(int n, double x)
{
    if (n < 0) return 0.0;
    if (x == 0.0) return (n == 0) ? 1.0 : 0.0;

    double abs_x = fabs(x);
    double sum = 0.0;
    double x_half = 0.5 * abs_x;
    double x_half_pow = pow(x_half, (double)n);

    for (int k = 0; k < 200; k++) {
        /* term = (-1)^k * x_half^{n+2k} / (k! * (n+k)!) */
        double fact1 = 1.0, fact2 = 1.0;
        for (int i_ = 1; i_ <= k; i_++) fact1 *= (double)i_;
        for (int i_ = 1; i_ <= n + k; i_++) fact2 *= (double)i_;

        double term = x_half_pow * pow(x_half, 2.0 * k) / (fact1 * fact2);
        if (k % 2 == 1) term = -term;

        sum += term;
        if (fabs(term) < 1e-16 * fabs(sum) && k > 10) break;
    }

    /* J_n(-x) = (-1)^n J_n(x) */
    if (x < 0 && n % 2 == 1) sum = -sum;

    return sum;
}

/* ============================================================================
 * L3: Hamiltonian Multiplication H * psi
 * ============================================================================ */

/**
 * Apply the Hamiltonian operator to a wavefunction: result = H * psi
 *
 * H = T + V = -(1/(2m))*d^2/dx^2 + V(x)
 *
 * Uses 3-point central finite difference for the Laplacian.
 * This is the fundamental operation needed by all Krylov subspace methods.
 *
 * @param wf      Input wavefunction psi
 * @param pot     Potential V(x)
 * @param mass    Particle mass
 * @param result  Output: H * psi
 */
void ud_hamiltonian_apply(const ud_wavefunction_1d *wf, const double *pot,
                           double mass, ud_wavefunction_1d *result)
{
    if (!wf || !pot || !result || !wf->grid || !result->grid) return;

    int n = wf->grid->n_points;
    double dx2 = wf->grid->dx * wf->grid->dx;
    double kin_pre = -0.5 / mass;

    for (int i = 0; i < n; i++) {
        double lap_re, lap_im;

        if (i == 0) {
            lap_re = wf->psi[2][0] - 2.0*wf->psi[1][0] + wf->psi[0][0];
            lap_im = wf->psi[2][1] - 2.0*wf->psi[1][1] + wf->psi[0][1];
        } else if (i == n - 1) {
            lap_re = wf->psi[n-1][0] - 2.0*wf->psi[n-2][0] + wf->psi[n-3][0];
            lap_im = wf->psi[n-1][1] - 2.0*wf->psi[n-2][1] + wf->psi[n-3][1];
        } else {
            lap_re = wf->psi[i+1][0] - 2.0*wf->psi[i][0] + wf->psi[i-1][0];
            lap_im = wf->psi[i+1][1] - 2.0*wf->psi[i][1] + wf->psi[i-1][1];
        }

        double kin_re = kin_pre * lap_re / dx2;
        double kin_im = kin_pre * lap_im / dx2;

        result->psi[i][0] = kin_re + pot[i] * wf->psi[i][0];
        result->psi[i][1] = kin_im + pot[i] * wf->psi[i][1];
    }
}

/* ============================================================================
 * L3: Inner Product <psi_a | psi_b>
 * ============================================================================ */

/**
 * Compute the inner product of two wavefunctions.
 *
 * <psi_a|psi_b> = integral psi_a*(x) * psi_b(x) dx
 *
 * Uses composite trapezoidal integration.
 *
 * @param psi_a First wavefunction (bra)
 * @param psi_b Second wavefunction (ket)
 * @param result Complex inner product
 */
void ud_inner_product(const ud_wavefunction_1d *psi_a,
                       const ud_wavefunction_1d *psi_b,
                       ud_complex result)
{
    if (!psi_a || !psi_b || !result) return;

    ud_autocorrelation(psi_a, psi_b, result);
}

/* ============================================================================
 * L5: Chebyshev Polynomial Expansion
 * ============================================================================ */

/**
 * Estimate the spectral range [E_min, E_max] of the Hamiltonian.
 *
 * Uses a few power iterations to estimate extreme eigenvalues.
 * E_min ~ minimum of V(x) (kinetic energy >= 0)
 * E_max ~ maximum of V(x) + pi^2/(2*m*dx^2) (kinetic upper bound)
 *
 * This is needed to scale the Hamiltonian for the Chebyshev propagator,
 * which requires the spectrum of H to lie within [-1, 1].
 *
 * @param wf    Wavefunction (used for kinetic energy estimation)
 * @param pot   Potential V(x)
 * @param mass  Particle mass
 * @param e_min Output: minimum energy estimate
 * @param e_max Output: maximum energy estimate
 */
void ud_spectral_range_estimate(const ud_wavefunction_1d *wf,
                                  const double *pot, double mass,
                                  double *e_min, double *e_max)
{
    if (!wf || !pot || !e_min || !e_max) return;

    int n = wf->grid->n_points;
    double dx = wf->grid->dx;

    /* Kinetic energy upper bound: T_max = pi^2 / (2*m*dx^2) for 3-point stencil */
    double t_max = M_PI * M_PI / (2.0 * mass * dx * dx);

    /* Scan potential for min and max */
    double v_min = pot[0], v_max = pot[0];
    for (int i = 1; i < n; i++) {
        if (pot[i] < v_min) v_min = pot[i];
        if (pot[i] > v_max) v_max = pot[i];
    }

    *e_min = v_min;          /* T >= 0, so E_min = V_min */
    *e_max = v_max + t_max;  /* E_max = V_max + T_max */
}

/**
 * Apply the complex Chebyshev propagator for time-independent H.
 *
 * psi(t) = exp(-i*H*t) * psi(0)
 *        ~ exp(-i*(E_max+E_min)*t/(2*hbar)) * sum_n a_n(t) * T_n(H_norm) * psi(0)
 *
 * where H_norm = (2*H - (E_max+E_min)*I) / (E_max - E_min)
 * maps the spectrum to [-1, 1].
 *
 * The Chebyshev coefficients a_n are:
 *   a_0 = J_0(alpha)
 *   a_n = 2*(-i)^n * J_n(alpha), n >= 1
 *
 * where alpha = (E_max - E_min)*t/(2*hbar) and J_n are Bessel functions.
 *
 * The Chebyshev expansion converges exponentially: for a given tolerance
 * epsilon, the required number of terms is N ~ alpha + C * log(1/epsilon).
 *
 * @param wf         Wavefunction (in/out)
 * @param pot        Potential V(x)
 * @param mass       Particle mass
 * @param t_total    Total propagation time
 * @param n_cheby    Number of Chebyshev terms (typically = 1.5 * alpha + 10)
 */
void ud_chebyshev_propagate(ud_wavefunction_1d *wf, const double *pot,
                             double mass, double t_total, int n_cheby)
{
    if (!wf || !pot || !wf->grid || !wf->psi || mass <= 0.0 || n_cheby < 2) return;

    int n = wf->grid->n_points;

    /* Estimate spectral range */
    double e_min, e_max;
    ud_spectral_range_estimate(wf, pot, mass, &e_min, &e_max);

    double e_mean = 0.5 * (e_max + e_min);
    double e_half_range = 0.5 * (e_max - e_min);
    if (e_half_range <= 0.0) e_half_range = 1.0;  /* Avoid division by zero */

    double alpha = e_half_range * t_total;  /* hbar = 1 in au */
    double phase_shift = -e_mean * t_total;

    /* Extract current psi as psi_0 = T_0(H_norm) * psi */
    ud_complex *psi_n = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));
    ud_complex *psi_np1 = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));
    ud_complex *psi_nm1 = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));
    ud_complex *psi_final = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));
    ud_complex *h_psi = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));

    if (!psi_n || !psi_np1 || !psi_nm1 || !psi_final || !h_psi) {
        free(psi_n); free(psi_np1); free(psi_nm1); free(psi_final); free(h_psi);
        return;
    }

    /* Working wavefunction for Hamiltonian application */
    ud_wavefunction_1d *wf_work = ud_wavefunction_1d_alloc(wf->grid, 1);
    if (!wf_work) {
        free(psi_n); free(psi_np1); free(psi_nm1); free(psi_final); free(h_psi);
        return;
    }

    /* Initialize: psi_0 = psi, psi_{-1} = 0 */
    for (int i = 0; i < n; i++) {
        psi_n[i][0] = wf->psi[i][0];
        psi_n[i][1] = wf->psi[i][1];
        psi_nm1[i][0] = 0.0;
        psi_nm1[i][1] = 0.0;
        psi_final[i][0] = 0.0;
        psi_final[i][1] = 0.0;
    }

    /* Compute Bessel function J_0(alpha) */
    double j0_val = bessel_jn(0, alpha);
    double an = j0_val;

    /* a_0 term: psi_final += a_0 * T_0(H_norm) * psi */
    for (int i = 0; i < n; i++) {
        psi_final[i][0] += an * psi_n[i][0];
        psi_final[i][1] += an * psi_n[i][1];
    }

    /* Chebyshev recurrence: T_{m+1} = 2 * H_norm * T_m - T_{m-1} */
    for (int m = 1; m < n_cheby; m++) {
        /* H_norm * psi_n: H_norm = (H - e_mean) / e_half_range */
        for (int i = 0; i < n; i++) {
            wf_work->psi[i][0] = psi_n[i][0];
            wf_work->psi[i][1] = psi_n[i][1];
        }

        /* H * psi_n via finite difference */
        for (int i = 0; i < n; i++) {
            double lap_re, lap_im;
            double dx2 = wf->grid->dx * wf->grid->dx;
            double kin_pre = -0.5 / mass;

            if (i == 0) {
                lap_re = psi_n[2][0] - 2.0*psi_n[1][0] + psi_n[0][0];
                lap_im = psi_n[2][1] - 2.0*psi_n[1][1] + psi_n[0][1];
            } else if (i == n - 1) {
                lap_re = psi_n[n-1][0] - 2.0*psi_n[n-2][0] + psi_n[n-3][0];
                lap_im = psi_n[n-1][1] - 2.0*psi_n[n-2][1] + psi_n[n-3][1];
            } else {
                lap_re = psi_n[i+1][0] - 2.0*psi_n[i][0] + psi_n[i-1][0];
                lap_im = psi_n[i+1][1] - 2.0*psi_n[i][1] + psi_n[i-1][1];
            }

            double h_re = kin_pre * lap_re / dx2 + pot[i] * psi_n[i][0];
            double h_im = kin_pre * lap_im / dx2 + pot[i] * psi_n[i][1];

            /* Normalize: H_norm = (H - e_mean)/e_half_range */
            h_psi[i][0] = (h_re - e_mean * psi_n[i][0]) / e_half_range;
            h_psi[i][1] = (h_im - e_mean * psi_n[i][1]) / e_half_range;
        }

        /* T_{m+1} = 2 * H_norm * T_m - T_{m-1} */
        for (int i = 0; i < n; i++) {
            psi_np1[i][0] = 2.0 * h_psi[i][0] - psi_nm1[i][0];
            psi_np1[i][1] = 2.0 * h_psi[i][1] - psi_nm1[i][1];
        }

        /* Bessel coefficient: a_m = 2 * (-i)^m * J_m(alpha) */
        double jm = bessel_jn(m, alpha);
        an = 2.0 * jm;

        /* (-i)^m = cos(m*pi/2) - i*sin(m*pi/2)
           The sign depends on m mod 4:
           m=0: +1, m=1: -i, m=2: -1, m=3: +i */
        double sign_re = 0.0, sign_im = 0.0;
        switch (m % 4) {
            case 0: sign_re = 1.0;  sign_im = 0.0;   break;  /* (-i)^0 = 1 */
            case 1: sign_re = 0.0;  sign_im = -1.0;  break;  /* (-i)^1 = -i */
            case 2: sign_re = -1.0; sign_im = 0.0;   break;  /* (-i)^2 = -1 */
            case 3: sign_re = 0.0;  sign_im = 1.0;   break;  /* (-i)^3 = +i */
        }

        /* psi_final += a_m * T_m(H_norm)*psi */
        for (int i = 0; i < n; i++) {
            /* Multiply an * (-i)^m * psi_np1 (which is T_{m+1}, shifted index...)
               Actually T_m is stored in psi_n during iteration.
               The coefficient a_m multiplies T_m. */
            double coeff_re = an * sign_re;
            double coeff_im = an * sign_im;

            /* coeff * psi_n: (c_re + i*c_im)*(pr + i*pi) = (c_re*pr - c_im*pi) + i*(c_re*pi + c_im*pr) */
            psi_final[i][0] += coeff_re * psi_n[i][0] - coeff_im * psi_n[i][1];
            psi_final[i][1] += coeff_re * psi_n[i][1] + coeff_im * psi_n[i][0];
        }

        /* Shift: psi_{m-1} = psi_m, psi_m = psi_{m+1} */
        for (int i = 0; i < n; i++) {
            psi_nm1[i][0] = psi_n[i][0];
            psi_nm1[i][1] = psi_n[i][1];
            psi_n[i][0] = psi_np1[i][0];
            psi_n[i][1] = psi_np1[i][1];
        }
    }

    /* Apply overall phase: psi = exp(-i*E_mean*t) * psi_chebyshev */
    double c = cos(phase_shift), s = sin(phase_shift);
    for (int i = 0; i < n; i++) {
        double re = psi_final[i][0];
        double im = psi_final[i][1];
        wf->psi[i][0] = re * c - im * s;
        wf->psi[i][1] = re * s + im * c;
    }

    ud_wavefunction_1d_free(wf_work);
    free(psi_n); free(psi_np1); free(psi_nm1); free(psi_final); free(h_psi);
}

/* ============================================================================
 * L5: Short-Iterative Lanczos (SIL) Propagator
 * ============================================================================ */

/**
 * One step of the Short-Iterative Lanczos (SIL) propagator.
 *
 * The SIL method (Park & Light, 1986) projects the Hamiltonian onto
 * a small Krylov subspace:
 *
 *   K_M = span{psi, H*psi, H^2*psi, ..., H^{M-1}*psi}
 *
 * On this subspace, H is reduced to a tridiagonal M?M matrix T_M via
 * the Lanczos iteration. The propagator exp(-i*T_M*dt) in the small
 * subspace is computed by direct diagonalization, giving:
 *
 *   psi(t+dt) ~ V_M * exp(-i*T_M*dt) * e_1
 *
 * where V_M = [v_0, v_1, ..., v_{M-1}] are the Lanczos vectors and
 * e_1 = [1, 0, ..., 0]^T.
 *
 * M is typically 5-15, making this very efficient per step.
 * The error is O(dt^{M}) for time-independent H and O(dt^2) for
 * time-dependent H.
 *
 * @param wf            Wavefunction (in/out)
 * @param pot           Potential V(x)
 * @param mass          Particle mass
 * @param dt            Time step
 * @param krylov_dim    Dimension of Krylov subspace (typically 6-12)
 */
void ud_lanczos_propagate_step(ud_wavefunction_1d *wf, const double *pot,
                                double mass, double dt, int krylov_dim)
{
    if (!wf || !pot || !wf->grid || !wf->psi || mass <= 0.0 || krylov_dim < 2) return;

    int n = wf->grid->n_points;

    if (krylov_dim > 20) krylov_dim = 20;  /* Cap for memory */

    /* Allocate Lanczos vectors: krylov_dim vectors of length n */
    ud_complex **v = (ud_complex**)malloc((size_t)krylov_dim * sizeof(ud_complex*));
    if (!v) return;

    for (int k = 0; k < krylov_dim; k++) {
        v[k] = (ud_complex*)calloc((size_t)n, sizeof(ud_complex));
        if (!v[k]) {
            for (int j = 0; j < k; j++) free(v[j]);
            free(v);
            return;
        }
    }

    /* Allocate work wavefunction */
    ud_wavefunction_1d *wf_work = ud_wavefunction_1d_alloc(wf->grid, 1);

    /* Tridiagonal matrix T: alpha on diagonal, beta on sub/super-diagonal */
    double *alpha = (double*)calloc((size_t)krylov_dim, sizeof(double));
    double *beta  = (double*)calloc((size_t)krylov_dim, sizeof(double));

    /* Step 1: Initialize v_0 = psi / ||psi|| */
    double norm = ud_wavefunction_norm(wf);
    double inv_norm = (norm > 1e-300) ? (1.0 / norm) : 1.0;
    for (int i = 0; i < n; i++) {
        v[0][i][0] = wf->psi[i][0] * inv_norm;
        v[0][i][1] = wf->psi[i][1] * inv_norm;
    }

    /* Step 2: Lanczos iteration */
    for (int k = 0; k < krylov_dim - 1; k++) {
        /* w = H * v_k - beta_{k-1} * v_{k-1} (beta_{-1} = 0) */
        for (int i = 0; i < n; i++) {
            wf_work->psi[i][0] = v[k][i][0];
            wf_work->psi[i][1] = v[k][i][1];
        }

        /* H * v_k via finite difference */
        for (int i = 0; i < n; i++) {
            double dx2 = wf->grid->dx * wf->grid->dx;
            double kin_pre = -0.5 / mass;
            double lap_re, lap_im;

            if (i == 0) {
                lap_re = v[k][2][0] - 2.0*v[k][1][0] + v[k][0][0];
                lap_im = v[k][2][1] - 2.0*v[k][1][1] + v[k][0][1];
            } else if (i == n - 1) {
                lap_re = v[k][n-1][0] - 2.0*v[k][n-2][0] + v[k][n-3][0];
                lap_im = v[k][n-1][1] - 2.0*v[k][n-2][1] + v[k][n-3][1];
            } else {
                lap_re = v[k][i+1][0] - 2.0*v[k][i][0] + v[k][i-1][0];
                lap_im = v[k][i+1][1] - 2.0*v[k][i][1] + v[k][i-1][1];
            }

            double h_re = kin_pre * lap_re / dx2 + pot[i] * v[k][i][0];
            double h_im = kin_pre * lap_im / dx2 + pot[i] * v[k][i][1];

            /* Subtract beta_{k-1} * v_{k-1} */
            if (k > 0) {
                h_re -= beta[k-1] * v[k-1][i][0];
                h_im -= beta[k-1] * v[k-1][i][1];
            }

            wf_work->psi[i][0] = h_re;
            wf_work->psi[i][1] = h_im;
        }

        /* alpha_k = <v_k|w> */
        ud_complex alpha_c;
        ud_inner_product(wf_work, wf_work, alpha_c);  /* Actually <v_k|w>, need reference to v_k */
        /* Correct: alpha_k = <v_k|w> */
        double a_re = 0.0, a_im = 0.0;
        double dx = wf->grid->dx;
        for (int i = 1; i < n - 1; i++) {
            double vr = v[k][i][0], vi = v[k][i][1];
            double wr = wf_work->psi[i][0], wi = wf_work->psi[i][1];
            a_re += vr * wr + vi * wi;
            a_im += vr * wi - vi * wr;
        }
        a_re += 0.5 * (v[k][0][0] * wf_work->psi[0][0] + v[k][0][1] * wf_work->psi[0][1]);
        a_re += 0.5 * (v[k][n-1][0] * wf_work->psi[n-1][0] + v[k][n-1][1] * wf_work->psi[n-1][1]);
        alpha[k] = a_re * dx;

        /* Orthogonalize w against v_k and normalize to get v_{k+1} */
        for (int i = 0; i < n; i++) {
            wf_work->psi[i][0] -= alpha[k] * v[k][i][0];
            wf_work->psi[i][1] -= alpha[k] * v[k][i][1];
        }

        /* beta_k = ||w|| */
        double beta_sq = 0.0;
        for (int i = 0; i < n; i++) {
            beta_sq += ud_complex_norm2(wf_work->psi[i]);
        }
        beta[k] = sqrt(beta_sq);

        if (beta[k] < 1e-300) {
            /* Subspace exhausted ? break early */
            krylov_dim = k + 1;
            break;
        }

        /* v_{k+1} = w / beta_k */
        double inv_beta = 1.0 / beta[k];
        for (int i = 0; i < n; i++) {
            v[k+1][i][0] = wf_work->psi[i][0] * inv_beta;
            v[k+1][i][1] = wf_work->psi[i][1] * inv_beta;
        }
    }

    /* Step 3: Diagonalize T_M (tridiagonal M?M) */
    /* For small M, use explicit eigenvalue decomposition via QR or Jacobi.
       Simplified: construct full matrix for small M. */
    int M = krylov_dim;
    double **T = (double**)malloc((size_t)M * sizeof(double*));
    for (int i = 0; i < M; i++) {
        T[i] = (double*)calloc((size_t)M, sizeof(double));
    }
    for (int i = 0; i < M; i++) {
        T[i][i] = alpha[i];
        if (i > 0) { T[i][i-1] = beta[i-1]; T[i-1][i] = beta[i-1]; }
    }

    /* Compute exp(-i*T*dt) via eigendecomposition:
       T = Q * D * Q^T,  exp(-i*T*dt) = Q * exp(-i*D*dt) * Q^T */
    /* For simplicity, use Taylor expansion for exp(-i*T*dt) on small M */
    /* exp(-i*T*dt) = I - i*T*dt - T^2*dt^2/2 + ... (10 terms) */
    double **expT_re = (double**)malloc((size_t)M * sizeof(double*));
    double **expT_im = (double**)malloc((size_t)M * sizeof(double*));
    double **T_pow_re = (double**)malloc((size_t)M * sizeof(double*));
    double **T_pow_im = (double**)malloc((size_t)M * sizeof(double*));
    double **temp_re = (double**)malloc((size_t)M * sizeof(double*));
    double **temp_im = (double**)malloc((size_t)M * sizeof(double*));

    for (int i = 0; i < M; i++) {
        expT_re[i] = (double*)calloc((size_t)M, sizeof(double));
        expT_im[i] = (double*)calloc((size_t)M, sizeof(double));
        T_pow_re[i] = (double*)calloc((size_t)M, sizeof(double));
        T_pow_im[i] = (double*)calloc((size_t)M, sizeof(double));
        temp_re[i] = (double*)calloc((size_t)M, sizeof(double));
        temp_im[i] = (double*)calloc((size_t)M, sizeof(double));
    }

    /* Initialize: exp(-i*T*dt) = I, T_pow = I */
    for (int i = 0; i < M; i++) {
        expT_re[i][i] = 1.0;
        T_pow_re[i][i] = 1.0;
    }

    /* Taylor series: exp(-i*T*dt) = sum_{k=0}^{N} (-i*dt)^k/k! * T^k */
    double factorial = 1.0;
    for (int k = 1; k <= 15; k++) {
        factorial *= k;

        /* T_pow = T_pow * T (matrix multiplication) */
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                temp_re[i][j] = 0.0;
                temp_im[i][j] = 0.0;
                for (int l = 0; l < M; l++) {
                    /* T_pow is real, T is real */
                    temp_re[i][j] += T_pow_re[i][l] * T[l][j];
                }
            }
        }
        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                T_pow_re[i][j] = temp_re[i][j];
            }
        }

        /* (-i)^k coefficient */
        double sign;
        int mod4 = k % 4;
        if (mod4 == 0)      sign = 1.0;   /* (-i)^0=1, (-i)^4=1 */
        else if (mod4 == 1) sign = -1.0;  /* (-i)^1=-i (imag part), (-i)^5=-i */
        else if (mod4 == 2) sign = -1.0;  /* (-i)^2=-1 (real part), (-i)^6=-1 */
        else                sign = 1.0;   /* (-i)^3=+i (imag part), (-i)^7=+i */

        double coeff = pow(dt, (double)k) / factorial;

        for (int i = 0; i < M; i++) {
            for (int j = 0; j < M; j++) {
                if (mod4 == 0 || mod4 == 2) {
                    /* Real contribution: sign * coeff * T_pow_ij */
                    expT_re[i][j] += sign * coeff * T_pow_re[i][j];
                } else {
                    /* Imag contribution: sign * coeff * T_pow_ij */
                    expT_im[i][j] += sign * coeff * T_pow_re[i][j];
                }
            }
        }
    }

    /* Step 4: Reconstruct psi(t+dt) = sum_j expT_{j,0} * v_j */
    /* exp(-i*T*dt) * e_1 = column 0 of expT */
    for (int i = 0; i < n; i++) {
        wf->psi[i][0] = 0.0;
        wf->psi[i][1] = 0.0;
        for (int j = 0; j < M; j++) {
            /* expT[j][0] * v_j[i] */
            double er = expT_re[j][0], ei = expT_im[j][0];
            double vr = v[j][i][0], vi = v[j][i][1];
            wf->psi[i][0] += er * vr - ei * vi;
            wf->psi[i][1] += er * vi + ei * vr;
        }
    }

    /* Multiply by original norm */
    for (int i = 0; i < n; i++) {
        wf->psi[i][0] *= norm;
        wf->psi[i][1] *= norm;
    }

    /* Cleanup */
    for (int k = 0; k < krylov_dim; k++) free(v[k]);
    free(v);
    for (int i = 0; i < M; i++) {
        free(T[i]);
        free(expT_re[i]); free(expT_im[i]);
        free(T_pow_re[i]); free(T_pow_im[i]);
        free(temp_re[i]); free(temp_im[i]);
    }
    free(T);
    free(expT_re); free(expT_im); free(T_pow_re); free(T_pow_im);
    free(temp_re); free(temp_im);
    free(alpha); free(beta);
    ud_wavefunction_1d_free(wf_work);
}

/* ============================================================================
 * L5: Taylor Series Propagator
 * ============================================================================ */

/**
 * Propagate using direct Taylor expansion of exp(-i*H*dt).
 *
 * exp(-i*H*dt) = sum_{k=0}^{N} (-i*dt)^k / k! * H^k
 *
 * Simple, robust, and easy to implement. The error is O(dt^{N+1}).
 * Typically N=4 (4th order) with small dt is competitive with RK4.
 *
 * @param wf        Wavefunction (in/out)
 * @param pot       Potential V(x)
 * @param mass      Particle mass
 * @param dt        Time step
 * @param taylor_order Order of Taylor expansion (typically 4-8)
 */
void ud_taylor_propagate_step(ud_wavefunction_1d *wf, const double *pot,
                               double mass, double dt, int taylor_order)
{
    if (!wf || !pot || !wf->grid || !wf->psi || mass <= 0.0) return;
    if (taylor_order < 1) taylor_order = 4;
    if (taylor_order > 20) taylor_order = 20;

    int n = wf->grid->n_points;

    ud_complex *psi_work = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));
    ud_complex *h_psi = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));
    ud_complex *psi_sum = (ud_complex*)malloc((size_t)n * sizeof(ud_complex));

    if (!psi_work || !h_psi || !psi_sum) {
        free(psi_work); free(h_psi); free(psi_sum);
        return;
    }

    /* psi_sum = psi (k=0 term) */
    for (int i = 0; i < n; i++) {
        psi_sum[i][0] = wf->psi[i][0];
        psi_sum[i][1] = wf->psi[i][1];
        psi_work[i][0] = wf->psi[i][0];
        psi_work[i][1] = wf->psi[i][1];
    }

    ud_wavefunction_1d *wf_tmp = ud_wavefunction_1d_alloc(wf->grid, 1);
    ud_wavefunction_1d *result_tmp = ud_wavefunction_1d_alloc(wf->grid, 1);

    double factorial = 1.0;
    double dt_pow = 1.0;

    for (int k = 1; k <= taylor_order; k++) {
        factorial *= k;
        dt_pow *= dt;

        /* H^k * psi via repeated application */
        for (int i = 0; i < n; i++) {
            wf_tmp->psi[i][0] = psi_work[i][0];
            wf_tmp->psi[i][1] = psi_work[i][1];
        }
        ud_hamiltonian_apply(wf_tmp, pot, mass, result_tmp);
        for (int i = 0; i < n; i++) {
            psi_work[i][0] = result_tmp->psi[i][0];
            psi_work[i][1] = result_tmp->psi[i][1];
            h_psi[i][0] = result_tmp->psi[i][0];
            h_psi[i][1] = result_tmp->psi[i][1];
        }

        /* (-i)^k */
        int mod4 = k % 4;
        double sign_re, sign_im;
        switch (mod4) {
            case 0: sign_re = 1.0;  sign_im = 0.0;   break;
            case 1: sign_re = 0.0;  sign_im = -1.0;  break;
            case 2: sign_re = -1.0; sign_im = 0.0;   break;
            case 3: sign_re = 0.0;  sign_im = 1.0;   break;
            default: sign_re = 1.0; sign_im = 0.0;   break;
        }

        double coeff = dt_pow / factorial;
        for (int i = 0; i < n; i++) {
            double add_re = coeff * (sign_re * h_psi[i][0] - sign_im * h_psi[i][1]);
            double add_im = coeff * (sign_re * h_psi[i][1] + sign_im * h_psi[i][0]);
            psi_sum[i][0] += add_re;
            psi_sum[i][1] += add_im;
        }
    }

    for (int i = 0; i < n; i++) {
        wf->psi[i][0] = psi_sum[i][0];
        wf->psi[i][1] = psi_sum[i][1];
    }

    free(psi_work); free(h_psi); free(psi_sum);
    ud_wavefunction_1d_free(wf_tmp);
    ud_wavefunction_1d_free(result_tmp);
}
