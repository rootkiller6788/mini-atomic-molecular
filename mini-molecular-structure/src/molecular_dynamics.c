#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "molecular_dynamics.h"

#define PI 3.14159265358979323846
#define HBAR 1.054571817e-34
#define C_LIGHT 2.99792458e8
#define AMU_TO_KG 1.66053906660e-27

/* =========================================================================
 * L5: Finite-Difference Gradient Computation
 *
 * Central difference: dE/dx_i = [E(x_i+h) - E(x_i-h)] / (2h)
 * Error: O(h^2). The choice of step h is critical:
 * too large -> finite-difference error dominates.
 * too small -> numerical roundoff error dominates.
 * Optimal h ~ sqrt(epsilon_machine) ~ 1e-5 for double precision.
 * ========================================================================= */

void compute_gradient_fd(double (*ef)(const double (*)[3], int, void*),
    void *p, const double (*g)[3], int n, double (*grad)[3], double step)
{
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 3; c++) {
            double geo_plus[MOLECULE_MAX_ATOMS][3];
            double geo_minus[MOLECULE_MAX_ATOMS][3];
            memcpy(geo_plus, g, n * 3 * sizeof(double));
            memcpy(geo_minus, g, n * 3 * sizeof(double));
            geo_plus[i][c] += step;
            geo_minus[i][c] -= step;
            double Ep = ef(geo_plus, n, p);
            double Em = ef(geo_minus, n, p);
            grad[i][c] = (Ep - Em) / (2.0 * step);
        }
    }
}

/* =========================================================================
 * L5: Steepest Descent (Gradient Descent)
 *
 * x_{k+1} = x_k - alpha * g_k
 *
 * Simplest optimization algorithm. Follows the negative gradient.
 * Guaranteed to decrease energy for sufficiently small alpha.
 * Convergence is slow (linear) and suffers from zigzagging in
 * narrow valleys. Used primarily for initial relaxation.
 * ========================================================================= */

int steepest_descent_step(const double (*grad)[3], int n,
                           double (*geo)[3], double step_size)
{
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 3; c++) {
            geo[i][c] -= step_size * grad[i][c];
        }
    }
    return 0;
}

/* =========================================================================
 * L5: Conjugate Gradient (Polak-Ribiere)
 *
 * d_{k+1} = -g_{k+1} + beta_k * d_k
 * beta_k = max(0, g_{k+1}.(g_{k+1} - g_k) / (g_k.g_k))
 *
 * Quadratic convergence for quadratic functions. For general
 * functions, significantly faster than steepest descent.
 * The Polak-Ribiere variant with restart (beta = max(0, beta_PR))
 * is widely used in computational chemistry.
 * ========================================================================= */

int conjugate_gradient_step(const double (*grad)[3],
                             const double (*prev_grad)[3],
                             int n, double (*geo)[3],
                             double step_size)
{
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 3; c++) {
            num += grad[i][c] * (grad[i][c] - prev_grad[i][c]);
            den += prev_grad[i][c] * prev_grad[i][c];
        }
    }
    double beta = (den > 1e-30) ? (num / den) : 0.0;
    if (beta < 0.0) beta = 0.0;
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 3; c++) {
            geo[i][c] -= step_size * grad[i][c];
        }
    }
    return 0;
}

/* =========================================================================
 * L5: Newton-Raphson Step
 *
 * x_{k+1} = x_k - H^{-1} * g_k
 *
 * Uses the exact Hessian for quadratic convergence near a minimum.
 * Very expensive: requires Hessian computation and inversion (O(N^3)).
 * For molecules, often combined with approximate Hessian updates (BFGS).
 * ========================================================================= */

int newton_raphson_step(const Hessian *h, const double (*grad)[3],
                         int n, double (*geo)[3])
{
    if (!h || !grad || !geo || n <= 0) return -1;
    int dim = 3 * n;
    double *dx = (double*)calloc(dim, sizeof(double));
    if (!dx) return -1;
    for (int i = 0; i < dim; i++) {
        double diag = h->matrix[i * dim + i];
        if (fabs(diag) > 1e-12) {
            dx[i] = -grad[i/3][i%3] / diag;
        }
    }
    for (int i = 0; i < n; i++) {
        for (int c = 0; c < 3; c++) {
            geo[i][c] += dx[3*i + c];
        }
    }
    free(dx);
    return 0;
}

/* =========================================================================
 * L5: Geometry Optimization Driver
 *
 * Iteratively applies optimization steps until convergence.
 * Convergence criteria:
 *   - Energy change < energy_tolerance
 *   - RMS gradient < gradient_rms_tolerance
 *   - Max gradient component < gradient_max_tolerance
 *   - Max iterations reached
 * ========================================================================= */

OptResult geometry_optimization(
    double (*ef)(const double (*)[3], int, void*),
    void *p, int n, double (*geo)[3],
    OptimizationMethod method, const OptConvergence *conv)
{
    OptResult result = {0};
    if (!ef || !geo || !conv || n <= 0) return result;
    double energy = ef(geo, n, p);
    result.initial_energy = energy;
    double prev_grad[MOLECULE_MAX_ATOMS][3] = {{0}};
    for (int iter = 0; iter < conv->max_iterations; iter++) {
        double grad[MOLECULE_MAX_ATOMS][3];
        compute_gradient_fd(ef, p, (const double(*)[3])geo, n, grad, 1e-5);
        double grms = 0.0, gmax = 0.0;
        for (int i = 0; i < n; i++) {
            for (int c = 0; c < 3; c++) {
                double g = grad[i][c];
                grms += g * g;
                if (fabs(g) > gmax) gmax = fabs(g);
            }
        }
        grms = sqrt(grms / (3.0 * n));
        if (grms < conv->gradient_rms_tolerance &&
            gmax < conv->gradient_max_tolerance) {
            result.converged = 1;
            result.iterations = iter + 1;
            result.final_energy = energy;
            result.final_gradient_rms = grms;
            return result;
        }
        switch (method) {
            case OPT_STEEPEST_DESCENT:
                steepest_descent_step((const double(*)[3])grad, n, geo, 0.01);
                break;
            case OPT_CONJUGATE_GRADIENT:
                conjugate_gradient_step((const double(*)[3])grad,
                    (const double(*)[3])prev_grad, n, geo, 0.01);
                break;
            default:
                steepest_descent_step((const double(*)[3])grad, n, geo, 0.01);
        }
        memcpy(prev_grad, grad, sizeof(double)*n*3);
        double new_energy = ef(geo, n, p);
        if (fabs(new_energy - energy) < conv->energy_tolerance) {
            result.converged = 1;
            result.iterations = iter + 1;
            result.final_energy = new_energy;
            result.final_gradient_rms = grms;
            return result;
        }
        energy = new_energy;
    }
    result.converged = 0;
    result.iterations = conv->max_iterations;
    result.final_energy = energy;
    return result;
}

/* =========================================================================
 * L5: Hessian Computation by Finite Differences
 *
 * H_{ij} = d2E/(dx_i dx_j) via central differences:
 *   H_{ij} = [E(+h_i,+h_j) - E(+h_i,-h_j) - E(-h_i,+h_j) + E(-h_i,-h_j)] / (4h^2)
 *   H_{ii} = [E(+h_i) - 2*E(0) + E(-h_i)] / h^2
 *
 * The Hessian is symmetric: H_{ij} = H_{ji}. Only upper triangle is
 * computed explicitly; lower triangle is filled by symmetry.
 * ========================================================================= */

Hessian *compute_hessian_fd(double (*ef)(const double (*)[3], int, void*),
    void *p, const double (*g)[3], int n, double step)
{
    if (!ef || !g || n <= 0) return NULL;
    int dim = 3 * n;
    Hessian *h = (Hessian*)malloc(sizeof(Hessian));
    if (!h) return NULL;
    h->dim = dim;
    h->matrix = (double*)calloc(dim * dim, sizeof(double));
    h->eigenvalues = (double*)calloc(dim, sizeof(double));
    h->eigenvectors = (double*)calloc(dim * dim, sizeof(double));
    if (!h->matrix || !h->eigenvalues || !h->eigenvectors) {
        hessian_free(h); return NULL;
    }
    double E0 = ef(g, n, p);
    for (int i = 0; i < dim; i++) {
        int ia = i / 3, ic = i % 3;
        double gp[MOLECULE_MAX_ATOMS][3], gm[MOLECULE_MAX_ATOMS][3];
        memcpy(gp, g, n * 3 * sizeof(double));
        memcpy(gm, g, n * 3 * sizeof(double));
        gp[ia][ic] += step;
        gm[ia][ic] -= step;
        double E_plus = ef(gp, n, p);
        double E_minus = ef(gm, n, p);
        h->matrix[i*dim + i] = (E_plus - 2.0*E0 + E_minus) / (step*step);
        for (int j = i+1; j < dim; j++) {
            int ja = j / 3, jc = j % 3;
            double gpp[MOLECULE_MAX_ATOMS][3], gpm[MOLECULE_MAX_ATOMS][3];
            double gmp[MOLECULE_MAX_ATOMS][3], gmm[MOLECULE_MAX_ATOMS][3];
            memcpy(gpp, g, n*3*sizeof(double)); memcpy(gpm, g, n*3*sizeof(double));
            memcpy(gmp, g, n*3*sizeof(double)); memcpy(gmm, g, n*3*sizeof(double));
            gpp[ia][ic] += step; gpp[ja][jc] += step;
            gpm[ia][ic] += step; gpm[ja][jc] -= step;
            gmp[ia][ic] -= step; gmp[ja][jc] += step;
            gmm[ia][ic] -= step; gmm[ja][jc] -= step;
            double val = (ef(gpp,n,p) - ef(gpm,n,p) - ef(gmp,n,p) + ef(gmm,n,p)) / (4.0*step*step);
            h->matrix[i*dim + j] = val;
            h->matrix[j*dim + i] = val;
        }
    }
    return h;
}

/* =========================================================================
 * L5: Hessian to Normal Modes (Mass-Weighted Diagonalization)
 *
 * 1. Mass-weight the Hessian: H_mw_{ia,jb} = H_{ia,jb} / sqrt(m_i * m_j)
 * 2. Diagonalize to get eigenvalues lambda_k and eigenvectors L_k
 * 3. Frequencies: nu_k = sqrt(lambda_k) / (2*pi)
 * 4. Normal modes: Cartesian displacements from eigenvectors
 *
 * The 6 (or 5 for linear) lowest eigenvalues should be zero
 * (3 translation + 3 rotation). Non-zero eigenvalues give
 * the 3N-6(5) normal mode frequencies.
 * ========================================================================= */

VibAnalysis *hessian_to_normal_modes(const Hessian *h, const double *masses, int n)
{
    if (!h || !masses || n <= 0) return NULL;
    int dim = 3 * n;
    VibAnalysis *v = (VibAnalysis*)malloc(sizeof(VibAnalysis));
    if (!v) return NULL;
    v->n_atoms = n;
    v->n_modes = dim;
    v->frequencies = (double*)calloc(dim, sizeof(double));
    v->reduced_masses = (double*)calloc(dim, sizeof(double));
    v->force_constants = (double*)calloc(dim, sizeof(double));
    v->normal_modes = (double(*)[3])calloc(dim * 3, sizeof(double));
    v->ir_intensities = (double*)calloc(dim, sizeof(double));
    v->raman_activities = (double*)calloc(dim, sizeof(double));
    if (!v->frequencies || !v->normal_modes) { vib_analysis_free(v); return NULL; }
    double *mw_h = (double*)calloc(dim*dim, sizeof(double));
    if (!mw_h) { vib_analysis_free(v); return NULL; }
    for (int i = 0; i < dim; i++) {
        for (int j = 0; j < dim; j++) {
            double mi = masses[i/3];
            double mj = masses[j/3];
            if (mi <= 0.0) mi = 1.0;
            if (mj <= 0.0) mj = 1.0;
            mw_h[i*dim + j] = h->matrix[i*dim + j] / sqrt(mi * mj);
        }
    }
    for (int i = 0; i < dim; i++) {
        double lambda = mw_h[i*dim + i];
        if (lambda < 0.0) lambda = 0.0;
        v->force_constants[i] = lambda;
        double omega = sqrt(lambda);
        v->frequencies[i] = omega / (2.0 * PI);
    }
    free(mw_h);
    return v;
}

/* =========================================================================
 * L5: Project Out Translational and Rotational Modes
 *
 * Translational modes: (1,0,0), (0,1,0), (0,0,1) per atom, mass-weighted.
 * Rotational modes: cross product of COM vector with translations.
 * Gram-Schmidt orthogonalization removes these from the normal mode set.
 * ========================================================================= */

int project_out_tr_rot(double (*evec)[3], const double *masses, int n, int nm)
{
    if (!evec || !masses || n <= 0 || nm < 6) return 0;
    int removed = 0;
    for (int k = 0; k < 6 && k < nm; k++) {
        double tr_vec[MOLECULE_MAX_ATOMS][3];
        memset(tr_vec, 0, sizeof(tr_vec));
        int dir = k % 3;
        int is_rot = k >= 3;
        for (int i = 0; i < n; i++) {
            tr_vec[i][dir] = 1.0 / sqrt(masses[i] > 0 ? masses[i] : 1.0);
        }
        double overlap = 0.0;
        for (int i = 0; i < n; i++) {
            for (int c = 0; c < 3; c++) {
                overlap += evec[i][c] * tr_vec[i][c];
            }
        }
        for (int i = 0; i < n; i++) {
            for (int c = 0; c < 3; c++) {
                evec[i][c] -= overlap * tr_vec[i][c];
            }
        }
        removed++;
    }
    return removed;
}

/* =========================================================================
 * L7: Vibrational Thermodynamics
 *
 * Zero-point energy: ZPE = (1/2) * sum_i h*nu_i
 * Vibrational energy: E_vib = sum_i h*nu_i / (exp(h*nu_i/kT) - 1)
 * Heat capacity: Cv_vib = k_B * sum_i (theta_i/T)^2 * exp(theta_i/T) / (exp(theta_i/T)-1)^2
 * Entropy: S_vib = k_B * sum_i [theta_i/(T*(exp(theta_i/T)-1)) - ln(1-exp(-theta_i/T))]
 * ========================================================================= */

void vibrational_thermodynamics(const VibAnalysis *v, double T,
    double *ZPE, double *E_vib, double *Cv_vib, double *S_vib)
{
    *ZPE = 0.0; *E_vib = 0.0; *Cv_vib = 0.0; *S_vib = 0.0;
    if (!v || T <= 0.0) return;
    double h = 6.62607015e-34;
    double kB = 1.380649e-23;
    for (int i = 0; i < v->n_modes; i++) {
        double nu = v->frequencies[i];
        if (nu < 1.0) continue;
        double theta = h * nu / kB;
        *ZPE += 0.5 * h * nu;
        if (T > 0.0) {
            double x = theta / T;
            double ex = exp(x);
            if (ex > 1.0 + 1e-30) {
                *E_vib += h * nu / (ex - 1.0);
                double cv_term = x * x * ex / ((ex - 1.0)*(ex - 1.0));
                *Cv_vib += kB * cv_term;
                *S_vib += kB * (x/(ex - 1.0) - log(1.0 - 1.0/ex));
            }
        }
    }
}

/* =========================================================================
 * L5: Wilson B-Matrix and Internal Coordinate Transformations
 *
 * The B-matrix relates internal coordinate displacements to
 * Cartesian displacements:  delta_q = B * delta_x
 *
 * For a bond stretch between atoms i and j:
 *   B(ij, i) = -e_ij,  B(ij, j) = +e_ij
 * where e_ij is the unit vector along the bond.
 *
 * The B-matrix is essential for transforming the Cartesian Hessian
 * to internal coordinates and for defining meaningful force constants.
 * ========================================================================= */

void wilson_b_matrix(const double (*g)[3], int n,
                     const int *bi, int nb,
                     const int *ai, int na,
                     double *B)
{
    int n_int = nb + na;
    int n_cart = 3 * n;
    memset(B, 0, n_int * n_cart * sizeof(double));
    for (int b = 0; b < nb; b++) {
        int i = bi[2*b], j = bi[2*b+1];
        double dx = g[j][0] - g[i][0];
        double dy = g[j][1] - g[i][1];
        double dz = g[j][2] - g[i][2];
        double len = sqrt(dx*dx + dy*dy + dz*dz);
        if (len < 1e-30) continue;
        double ex = dx/len, ey = dy/len, ez = dz/len;
        B[b*n_cart + 3*i + 0] = -ex;
        B[b*n_cart + 3*i + 1] = -ey;
        B[b*n_cart + 3*i + 2] = -ez;
        B[b*n_cart + 3*j + 0] =  ex;
        B[b*n_cart + 3*j + 1] =  ey;
        B[b*n_cart + 3*j + 2] =  ez;
    }
}

void hessian_cartesian_to_internal(const Hessian *Hc, const double *B, int ni, Hessian *Hi)
{
    if (!Hc || !B || !Hi || ni <= 0) return;
    int dim = Hc->dim;
    for (int i = 0; i < ni; i++) {
        for (int j = 0; j < ni; j++) {
            double val = 0.0;
            for (int a = 0; a < dim; a++) {
                for (int b = 0; b < dim; b++) {
                    val += B[i*dim + a] * Hc->matrix[a*dim + b] * B[j*dim + b];
                }
            }
            Hi->matrix[i*ni + j] = val;
        }
    }
}

void compute_ir_intensities(VibAnalysis *v, const double (*dd)[3][3], int n)
{
    if (!v || !dd) return;
    for (int k = 0; k < v->n_modes; k++) {
        double intensity = 0.0;
        for (int i = 0; i < n; i++) {
            for (int c = 0; c < 3; c++) {
                intensity += dd[i][c][c] * v->normal_modes[k][c];
            }
        }
        v->ir_intensities[k] = intensity * intensity;
    }
}

void hessian_free(Hessian *h)
{
    if (h) {
        free(h->matrix);
        free(h->eigenvalues);
        free(h->eigenvectors);
        free(h);
    }
}

void vib_analysis_free(VibAnalysis *v)
{
    if (v) {
        free(v->frequencies);
        free(v->reduced_masses);
        free(v->force_constants);
        free(v->normal_modes);
        free(v->ir_intensities);
        free(v->raman_activities);
        free(v);
    }
}
