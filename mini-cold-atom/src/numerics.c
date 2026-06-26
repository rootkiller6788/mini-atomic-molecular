/**
 * numerics.c — Numerical Methods for Cold Atom Physics
 *
 * Implements: RK4 ODE integration, Newton-Raphson root finding,
 * Simpson integration, Riemann zeta function, matrix operations,
 * and helper routines used throughout the cold atom module.
 *
 * Course Mapping:
 *   MIT 18.330 — Introduction to Numerical Analysis
 *   Thijssen, "Computational Physics" (2007)
 *   Press et al., "Numerical Recipes" (2007)
 *
 * L5: All functions — computational methods
 */

#include "cold_atom.h"
#include <stdio.h>

/* ================================================================
 * L5: Runge-Kutta 4th Order (RK4)
 *
 * Classical 4-stage explicit RK method for ODEs:
 *
 *   k1 = h f(t_n, y_n)
 *   k2 = h f(t_n + h/2, y_n + k1/2)
 *   k3 = h f(t_n + h/2, y_n + k2/2)
 *   k4 = h f(t_n + h, y_n + k3)
 *
 *   y_{n+1} = y_n + (k1 + 2k2 + 2k3 + k4)/6
 *
 * Local truncation error: O(h⁵)
 * Global error: O(h⁴)
 *
 * Reference: Butcher, "Numerical Methods for ODEs" (2016), §2.3
 * ================================================================ */

void rk4_step(void (*f)(double t, const double *y, double *dydt,
                         void *params),
              double t, double *y, double dt, int n, void *params) {
    double *k1 = (double *)malloc(n * sizeof(double));
    double *k2 = (double *)malloc(n * sizeof(double));
    double *k3 = (double *)malloc(n * sizeof(double));
    double *k4 = (double *)malloc(n * sizeof(double));
    double *ytmp = (double *)malloc(n * sizeof(double));

    /* k1 = f(t, y) */
    f(t, y, k1, params);

    /* k2 = f(t + dt/2, y + k1 * dt/2) */
    for (int i = 0; i < n; i++) ytmp[i] = y[i] + 0.5 * dt * k1[i];
    f(t + 0.5*dt, ytmp, k2, params);

    /* k3 = f(t + dt/2, y + k2 * dt/2) */
    for (int i = 0; i < n; i++) ytmp[i] = y[i] + 0.5 * dt * k2[i];
    f(t + 0.5*dt, ytmp, k3, params);

    /* k4 = f(t + dt, y + k3 * dt) */
    for (int i = 0; i < n; i++) ytmp[i] = y[i] + dt * k3[i];
    f(t + dt, ytmp, k4, params);

    /* Update: y += (k1 + 2k2 + 2k3 + k4) * dt/6 */
    for (int i = 0; i < n; i++) {
        y[i] += dt * (k1[i] + 2.0*k2[i] + 2.0*k3[i] + k4[i]) / 6.0;
    }

    free(k1); free(k2); free(k3); free(k4); free(ytmp);
}

/** Adaptive RK4 (RK45) using Cash-Karp embedded method:
 *
 *  Uses 5th-order estimate for error control.
 *  Adjusts step size to keep error below tolerance.
 *
 *  Returns number of steps taken.
 */
int rk4_adaptive(void (*f)(double, const double*, double*, void*),
                 double t0, double tf, double *y, double dt0,
                 int n, void *params, double tol) {
    double t = t0;
    double dt = dt0;
    int n_steps = 0;
    int max_steps = 1000000;

    double *y_tmp = (double *)malloc(n * sizeof(double));
    double *y_err = (double *)malloc(n * sizeof(double));
    double *k1 = (double *)malloc(n * sizeof(double));
    double *k2 = (double *)malloc(n * sizeof(double));
    double *k3 = (double *)malloc(n * sizeof(double));
    double *k4 = (double *)malloc(n * sizeof(double));
    double *k5 = (double *)malloc(n * sizeof(double));
    double *k6 = (double *)malloc(n * sizeof(double));

    while (t < tf && n_steps < max_steps) {
        if (t + dt > tf) dt = tf - t;

        /* Cash-Karp coefficients */
        f(t, y, k1, params);
        for (int i = 0; i < n; i++) y_tmp[i] = y[i] + dt * 0.2 * k1[i];
        f(t + 0.2*dt, y_tmp, k2, params);
        for (int i = 0; i < n; i++) y_tmp[i] = y[i] + dt * (0.075*k1[i] + 0.225*k2[i]);
        f(t + 0.3*dt, y_tmp, k3, params);
        for (int i = 0; i < n; i++) y_tmp[i] = y[i] + dt * (0.3*k1[i] - 0.9*k2[i] + 1.2*k3[i]);
        f(t + 0.6*dt, y_tmp, k4, params);
        for (int i = 0; i < n; i++) y_tmp[i] = y[i] + dt * ((-11.0/54.0)*k1[i] + 2.5*k2[i]
                          - (70.0/27.0)*k3[i] + (35.0/27.0)*k4[i]);
        f(t + dt, y_tmp, k5, params);
        for (int i = 0; i < n; i++) y_tmp[i] = y[i] + dt * ((1631.0/55296.0)*k1[i]
                          + (175.0/512.0)*k2[i] + (575.0/13824.0)*k3[i]
                          + (44275.0/110592.0)*k4[i] + (253.0/4096.0)*k5[i]);
        f(t + 0.875*dt, y_tmp, k6, params);

        /* 4th and 5th order estimates */
        double err_max = 0.0;
        for (int i = 0; i < n; i++) {
            double y4 = y[i] + dt * ((37.0/378.0)*k1[i] + (250.0/621.0)*k3[i]
                        + (125.0/594.0)*k4[i] + (512.0/1771.0)*k6[i]);
            double y5 = y[i] + dt * ((2825.0/27648.0)*k1[i]
                        + (18575.0/48384.0)*k3[i] + (13525.0/55296.0)*k4[i]
                        + (277.0/14336.0)*k5[i] + 0.25*k6[i]);
            y_err[i] = y5 - y4;
            double err = fabs(y_err[i]) / (fabs(y[i]) + 1e-10);
            if (err > err_max) err_max = err;
            y[i] = y4;  /* use 4th order as it tends to be more stable */
        }

        t += dt;
        n_steps++;

        /* Adjust step size */
        if (err_max > 0) {
            double safety = 0.9;
            double factor = safety * pow(tol / err_max, 0.2);
            if (factor < 0.1) factor = 0.1;
            if (factor > 5.0) factor = 5.0;
            dt *= factor;
        }
    }

    free(y_tmp); free(y_err);
    free(k1); free(k2); free(k3); free(k4); free(k5); free(k6);
    return n_steps;
}

/* ================================================================
 * L5: Newton-Raphson Root Finding
 *
 * Iterative method for solving f(x) = 0:
 *
 *   x_{n+1} = x_n - f(x_n) / f'(x_n)
 *
 * Quadratic convergence near root: |e_{n+1}| ∝ |e_n|²
 *
 * Reference: Press et al., "Numerical Recipes" (2007), §9.4
 * ================================================================ */

double newton_raphson(double (*f)(double, void*),
                      double (*df)(double, void*),
                      double x0, void *params,
                      double tol, int max_iter) {
    double x = x0;
    for (int i = 0; i < max_iter; i++) {
        double fx = f(x, params);
        if (fabs(fx) < tol) return x;
        double dfx = df(x, params);
        if (fabs(dfx) < 1e-20) {
            x += 0.001 * (x0 + 1.0);  /* perturb to avoid derivative zero */
            continue;
        }
        double dx = fx / dfx;
        x -= dx;
        if (fabs(dx) < tol * (fabs(x) + 1e-10)) return x;
    }
    return x;
}

/** Secant method (derivative-free alternative to Newton):
 *
 *  x_{n+1} = x_n - f(x_n) (x_n - x_{n-1}) / (f(x_n) - f(x_{n-1}))
 *
 *  Superlinear convergence: order ≈ 1.618 (golden ratio).
 */
double secant_method(double (*f)(double, void*),
                     double x0, double x1, void *params,
                     double tol, int max_iter) {
    double f0 = f(x0, params);
    double f1 = f(x1, params);
    double x = x1;
    for (int i = 0; i < max_iter; i++) {
        if (fabs(f1) < tol) return x;
        if (fabs(f1 - f0) < 1e-20) {
            x += 0.01;  /* perturb */
        } else {
            x = x - f1 * (x - x0) / (f1 - f0);
        }
        x0 = x;
        f0 = f1;
        f1 = f(x, params);
    }
    return x;
}

/* ================================================================
 * L5: Simpson's 1/3 Rule
 *
 *   ∫_a^b f(x) dx ≈ (h/3)[f₀ + 4f₁ + 2f₂ + 4f₃ + ... + 2f_{N-2} + 4f_{N-1} + f_N]
 *
 * where h = (b-a)/N and N is even.
 * Error: O(h⁴) for smooth functions.
 *
 * Reference: Stoer & Bulirsch, "Introduction to Numerical Analysis" (2002), §3.1
 * ================================================================ */

double simpson_integrate(const double *f, int N, double dx) {
    if (N < 2) return 0.0;
    if (N == 2) return 0.5 * dx * (f[0] + f[1]);  /* trapezoid for 2 points */

    /* Number of intervals = N-1 */
    int n_intervals = N - 1;

    if (n_intervals % 2 == 0) {
        /* Even number of intervals → straight Simpson's 1/3 */
        double sum = f[0] + f[N-1];
        for (int j = 1; j < N - 1; j++) {
            sum += (j % 2 == 1) ? 4.0 * f[j] : 2.0 * f[j];
        }
        return sum * dx / 3.0;
    } else {
        /* Odd number of intervals → Simpson on N-4 pts + 3/8 on last 4 pts */
        double sum = 0.0;
        int M = N - 3;  /* N-4 intervals → M points for 1/3 rule */
        if (M >= 3) {
            /* Simpson 1/3 on first M points (M-1 intervals, which is even) */
            double s13 = f[0] + f[M-1];
            for (int j = 1; j < M - 1; j++) {
                s13 += (j % 2 == 1) ? 4.0 * f[j] : 2.0 * f[j];
            }
            sum = s13 * dx / 3.0;
        } else if (M == 2) {
            sum = 0.5 * dx * (f[0] + f[1]);
        }
        /* Simpson's 3/8 for last 4 points (3 intervals) */
        sum += 3.0 * dx / 8.0 * (f[N-4] + 3.0*f[N-3] + 3.0*f[N-2] + f[N-1]);
        return sum;
    }
}

/* ================================================================
 * L5: Riemann Zeta Function
 *
 *   ζ(s) = Σ_{n=1}^{∞} 1/n^s  for Re(s) > 1
 *
 * We compute via direct series summation with Euler-Maclaurin
 * correction for efficient convergence.
 *
 * Reference: Edwards, "Riemann's Zeta Function" (1974)
 * ================================================================ */

double riemann_zeta(double s, int n_terms) {
    if (s <= 1.0) {
        /* Analytic continuation would be needed for s ≤ 1.
         * For cold atom physics, we only need s > 1 (ζ(3/2), ζ(3), etc.). */
        fprintf(stderr, "riemann_zeta: s=%g ≤ 1 not supported in direct series\n", s);
        return 1.0 / 0.0;  /* Infinity */
    }

    double sum = 0.0;
    for (int n = 1; n <= n_terms; n++) {
        sum += 1.0 / pow((double)n, s);
    }

    /* Euler-Maclaurin correction: ∫_{N+1}^∞ x^{-s} dx = (N+1)^{1-s} / (s-1) */
    double correction = pow((double)(n_terms + 1), 1.0 - s) / (s - 1.0);
    sum += correction;

    /* plus first derivative term: - (1/2) N^{-s} */
    sum -= 0.5 * pow((double)(n_terms + 1), -s);

    return sum;
}

/* ================================================================
 * L5: Gaussian Quadrature (Gauss-Legendre)
 *
 * More accurate than Simpson for smooth functions.
 * n-point Gauss-Legendre rule integrates polynomials up to
 * degree 2n-1 exactly.
 * ================================================================ */

/** Generate Gauss-Legendre nodes and weights using the
 *  Golub-Welsch algorithm (eigenvalues of Jacobi matrix).
 *
 *  Input: n = number of points
 *  Output: x[n] = nodes in [-1, 1], w[n] = weights
 */
void gauss_legendre_nodes(int n, double *x, double *w) {
    if (n == 0) return;

    /* Golub-Welsch: tridiagonal Jacobi matrix */
    double *diag = (double *)malloc(n * sizeof(double));
    double *offdiag = (double *)malloc(n * sizeof(double));

    for (int i = 0; i < n; i++) {
        diag[i] = 0.0;
        /* β_i = i / sqrt((2i)^2 - 1) for i = 1, ..., n-1 */
        if (i < n - 1) {
            double ip1 = (double)(i + 1);
            offdiag[i] = ip1 / sqrt(4.0 * ip1 * ip1 - 1.0);
        }
    }

    /* Use simple Jacobi to find eigenvalues (nodes) */
    /* Initialize: x = diag, w = first row of eigenvectors squared */
    for (int i = 0; i < n; i++) {
        x[i] = diag[i];
        w[i] = 1.0;  /* will store first component of eigenvector */
    }

    double *eigvec_first = (double *)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) eigvec_first[i] = 1.0 / sqrt((double)n);

    for (int sweep = 0; sweep < 30; sweep++) {
        double max_off = 0.0;
        for (int i = 0; i < n - 1; i++) {
            if (fabs(offdiag[i]) > max_off) max_off = fabs(offdiag[i]);
        }
        if (max_off < 1e-14) break;

        for (int i = 0; i < n - 1; i++) {
            double theta = 0.5 * atan2(2.0 * offdiag[i], x[i+1] - x[i]);
            double c = cos(theta);
            double s = sin(theta);

            double xi = x[i], xip1 = x[i+1];
            x[i]   = c*c*xi + s*s*xip1 - 2.0*c*s*offdiag[i];
            x[i+1] = s*s*xi + c*c*xip1 + 2.0*c*s*offdiag[i];
            offdiag[i] = 0.0;

            double ew_i = eigvec_first[i];
            double ew_ip1 = eigvec_first[i+1];
            eigvec_first[i]   = c*ew_i - s*ew_ip1;
            eigvec_first[i+1] = s*ew_i + c*ew_ip1;
        }
    }

    /* Sort nodes */
    for (int i = 0; i < n - 1; i++) {
        for (int j = i + 1; j < n; j++) {
            if (x[j] < x[i]) {
                double tmp = x[i]; x[i] = x[j]; x[j] = tmp;
                tmp = w[i]; w[i] = w[j]; w[j] = tmp;
            }
        }
    }

    /* Weights: w_i = 2 * [first component of eigenvector]² */
    for (int i = 0; i < n; i++) {
        w[i] = 2.0 * eigvec_first[i] * eigvec_first[i];
    }

    free(diag);
    free(offdiag);
    free(eigvec_first);
}

/** Integrate using Gauss-Legendre quadrature over [a, b] */
double gauss_legendre_integrate(double (*f)(double, void*), double a,
                                double b, int n, void *params) {
    double *x_nodes = (double *)malloc(n * sizeof(double));
    double *w_nodes = (double *)malloc(n * sizeof(double));
    gauss_legendre_nodes(n, x_nodes, w_nodes);

    double result = 0.0;
    double half = 0.5 * (b - a);
    double mid  = 0.5 * (b + a);
    for (int i = 0; i < n; i++) {
        double xi = mid + half * x_nodes[i];
        result += w_nodes[i] * f(xi, params);
    }
    result *= half;

    free(x_nodes);
    free(w_nodes);
    return result;
}

/* ================================================================
 * L5: Three-Point Numerical Differentiation
 * ================================================================ */

/** Central difference: f'(x) ≈ (f(x+h) - f(x-h)) / (2h)
 *  Error: O(h²)
 */
double central_difference_1st(const double *f, int i, double dx) {
    return (f[i+1] - f[i-1]) / (2.0 * dx);
}

/** Central difference 2nd derivative: f''(x) ≈ (f(x+h) - 2f(x) + f(x-h)) / h²
 *  Error: O(h²)
 */
double central_difference_2nd(const double *f, int i, double dx) {
    return (f[i+1] - 2.0 * f[i] + f[i-1]) / (dx * dx);
}

/** Five-point stencil for 1st derivative (O(h⁴)):
 *  f'(x) ≈ (-f(x+2h) + 8f(x+h) - 8f(x-h) + f(x-2h)) / (12h)
 */
double five_point_1st_derivative(const double *f, int i, double dx) {
    return (-f[i+2] + 8.0*f[i+1] - 8.0*f[i-1] + f[i-2]) / (12.0 * dx);
}

/* ================================================================
 * L5: Eigenvalue Problem — Power Iteration
 * ================================================================ */

/** Power iteration for dominant eigenvalue of a real symmetric matrix A:
 *
 *  v_{k+1} = A v_k / ||A v_k||
 *  λ ≈ v^T A v / v^T v
 *
 *  Converges to the eigenvalue with largest magnitude.
 *  Complexity: O(n²) per iteration
 *
 *  Reference: Golub & Van Loan, "Matrix Computations" (2013), §7.3
 */
double power_iteration(const double *A, int n, double *v,
                       int max_iter, double tol) {
    double *Av = (double *)malloc(n * sizeof(double));
    double lambda = 0.0, lambda_old = 0.0;

    /* Initialize with ones */
    for (int i = 0; i < n; i++) v[i] = 1.0 / sqrt((double)n);

    for (int iter = 0; iter < max_iter; iter++) {
        /* Compute Av */
        for (int i = 0; i < n; i++) {
            Av[i] = 0.0;
            for (int j = 0; j < n; j++) {
                Av[i] += A[i*n + j] * v[j];
            }
        }

        /* Normalize */
        double norm = 0.0;
        for (int i = 0; i < n; i++) norm += Av[i] * Av[i];
        norm = sqrt(norm);
        for (int i = 0; i < n; i++) v[i] = Av[i] / norm;

        /* Rayleigh quotient: λ = v^T A v */
        lambda = 0.0;
        for (int i = 0; i < n; i++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) sum += A[i*n + j] * v[j];
            lambda += v[i] * sum;
        }

        if (fabs(lambda - lambda_old) < tol) break;
        lambda_old = lambda;
    }

    free(Av);
    return lambda;
}

/* ================================================================
 * L5: Trap Frequency Solver — Secular Equation for Trapped Gases
 * ================================================================ */

/** Solve secular equation for collective mode frequencies
 *  in a harmonically trapped BEC (Stringari modes):
 *
 *  For a spherical trap in the Thomas-Fermi limit:
 *    ω_breathing = √5 ω_trap
 *    ω_quadrupole = √2 ω_trap
 *
 *  More generally, for axisymmetric trap:
 *    Mode frequencies are roots of:
 *    ω⁴ - 2ω²(ω_r² + ω_z²) + (5ω_r⁴ - 4ω_r²ω_z²) = 0  (for m=0)
 *
 *  Reference: Stringari, PRL 77, 2360 (1996)
 */
void stringari_mode_frequencies(double omega_r, double omega_z,
                                double *omega_breathing,
                                double *omega_quadrupole) {
    /* Breathing mode (m=0) */
    double a = 1.0;
    double b = -(2.0*omega_r*omega_r + 2.0*omega_z*omega_z);
    double c = 5.0*pow(omega_r, 4) - 4.0*omega_r*omega_r*omega_z*omega_z;

    double disc = b*b - 4.0*a*c;
    if (disc >= 0) {
        *omega_breathing   = sqrt((-b + sqrt(disc)) / (2.0*a));
        *omega_quadrupole  = sqrt((-b - sqrt(disc)) / (2.0*a));
    } else {
        *omega_breathing  = sqrt(5.0) * omega_r;
        *omega_quadrupole = sqrt(2.0) * omega_r;
    }
}

/* ================================================================
 * L5: Convolution for Image Analysis (TOF fitting)
 * ================================================================ */

/** 1D convolution: (f * g)[i] = Σ_j f[j] g[i-j]
 *
 *  Used for smoothing absorption images in TOF analysis.
 *  Gaussian kernel for noise reduction.
 */
void convolve_1d(const double *f, int N, const double *kernel,
                 int K, double *result) {
    int k_half = K / 2;
    for (int i = 0; i < N; i++) {
        double sum = 0.0;
        for (int j = -k_half; j <= k_half; j++) {
            int idx = i + j;
            if (idx >= 0 && idx < N) {
                sum += f[idx] * kernel[j + k_half];
            }
        }
        result[i] = sum;
    }
}

/** Generate Gaussian kernel for smoothing */
void gaussian_kernel(double *kernel, int K, double sigma, double dx) {
    int k_half = K / 2;
    double norm = 0.0;
    for (int i = 0; i < K; i++) {
        double x = (i - k_half) * dx;
        kernel[i] = exp(-0.5 * x * x / (sigma * sigma));
        norm += kernel[i];
    }
    for (int i = 0; i < K; i++) kernel[i] /= norm;
}
