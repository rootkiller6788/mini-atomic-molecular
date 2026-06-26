/**
 * @file qchem_utils.c
 * @brief Linear algebra and utility function implementations
 *
 * Self-contained pure C implementations of:
 *   - Matrix-matrix/vector multiply (dgemm, dgemv)
 *   - Jacobi eigenvalue algorithm for symmetric matrices
 *   - Cholesky decomposition and solve
 *   - Symmetric matrix inversion and S^{-1/2}
 *   - Memory management with error checking
 *
 * All implementations are educational: clear, documented, no external
 * dependencies beyond standard C library.
 *
 * References:
 *   - Golub & Van Loan, "Matrix Computations" (2013)
 *   - Press et al., "Numerical Recipes in C" (1992)
 *   - Trefethen & Bau, "Numerical Linear Algebra" (1997)
 *   - Wilkinson, "The Algebraic Eigenvalue Problem" (1965)
 */

#include "qchem_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L3: Memory Management
 * ========================================================================== */

void *qchem_malloc(size_t size) {
    void *ptr = malloc(size);
    if (!ptr && size > 0) {
        fprintf(stderr, "qchem_malloc: failed to allocate %zu bytes\n", size);
        abort();
    }
    return ptr;
}

void *qchem_calloc(size_t nmemb, size_t size) {
    void *ptr = calloc(nmemb, size);
    if (!ptr && nmemb > 0 && size > 0) {
        fprintf(stderr, "qchem_calloc: failed to allocate %zu x %zu bytes\n",
                nmemb, size);
        abort();
    }
    return ptr;
}

void qchem_free(void **ptr) {
    if (ptr && *ptr) {
        free(*ptr);
        *ptr = NULL;
    }
}

double *qchem_vector_alloc(int n) {
    assert(n > 0);
    return (double *)qchem_calloc((size_t)n, sizeof(double));
}

double *qchem_matrix_alloc(int rows, int cols) {
    assert(rows > 0 && cols > 0);
    return (double *)qchem_calloc((size_t)rows * (size_t)cols, sizeof(double));
}

void qchem_vector_free(double *v) {
    free(v);
}

void qchem_matrix_free(double *m) {
    free(m);
}

/* ==========================================================================
 * L3: Basic Linear Algebra ? dgemv
 * ========================================================================== */

void qchem_dgemv(int rows, int cols, double alpha, const double *A,
                  const double *x, double beta, double *y) {
    assert(rows > 0 && cols > 0);
    assert(A && x && y);
    /* y = beta * y */
    for (int i = 0; i < rows; i++) {
        y[i] *= beta;
    }
    /* y += alpha * A * x */
    for (int i = 0; i < rows; i++) {
        double sum = 0.0;
        for (int j = 0; j < cols; j++) {
            sum += A[i * cols + j] * x[j];
        }
        y[i] += alpha * sum;
    }
}

/* ==========================================================================
 * L3: Matrix-Matrix Multiply ? dgemm (row-major, C = alpha*A*B + beta*C)
 * ========================================================================== */

void qchem_dgemm(int m, int n, int k, double alpha,
                  const double *A, const double *B,
                  double beta, double *C) {
    assert(m > 0 && n > 0 && k > 0);
    assert(A && B && C);
    /* C = beta * C, then accumulate region by region */
    for (int i = 0; i < m * n; i++) {
        C[i] *= beta;
    }
    /* C += alpha * A * B using i-k-j loop order for cache efficiency */
    for (int i = 0; i < m; i++) {
        for (int kk = 0; kk < k; kk++) {
            double aik = alpha * A[i * k + kk];
            if (fabs(aik) < 1e-300) continue;  /* skip zero contribution */
            for (int j = 0; j < n; j++) {
                C[i * n + j] += aik * B[kk * n + j];
            }
        }
    }
}

/* ==========================================================================
 * L3: Matrix Transpose
 * ========================================================================== */

void qchem_transpose(int rows, int cols, const double *A, double *B) {
    assert(rows > 0 && cols > 0);
    assert(A && B);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            B[j * rows + i] = A[i * cols + j];
        }
    }
}

/* ==========================================================================
 * L3: Matrix Copy
 * ========================================================================== */

void qchem_matrix_copy(int n, const double *A, double *B) {
    assert(n > 0);
    assert(A && B);
    memcpy(B, A, (size_t)n * sizeof(double));
}

/* ==========================================================================
 * L3: Matrix Trace, Dot Product, Norm
 * ========================================================================== */

double qchem_trace(int n, const double *A) {
    assert(n > 0 && A);
    double tr = 0.0;
    for (int i = 0; i < n; i++) {
        tr += A[i * n + i];
    }
    return tr;
}

double qchem_dot(int n, const double *a, const double *b) {
    assert(n > 0 && a && b);
    double sum = 0.0;
    for (int i = 0; i < n; i++) {
        sum += a[i] * b[i];
    }
    return sum;
}

double qchem_norm2(int n, const double *v) {
    assert(n > 0 && v);
    return sqrt(qchem_dot(n, v, v));
}

void qchem_matrix_sub(int n, const double *A, const double *B, double *C) {
    assert(n > 0 && A && B && C);
    for (int i = 0; i < n; i++) {
        C[i] = A[i] - B[i];
    }
}

/* ==========================================================================
 * L5: Jacobi Eigenvalue Algorithm for Real Symmetric Matrices
 *
 * Cyclic Jacobi method: iteratively zeroes off-diagonal elements
 * using Givens (Jacobi) plane rotations.
 *
 * Rotation angle phi chosen so that A[p,q] becomes zero:
 *   cot(2*phi) = (A[p,p] - A[q,q]) / (2 * A[p,q])
 *
 * Each rotation updates only rows/columns p and q: O(n) per rotation.
 * One full sweep (n*(n-1)/2 rotations) costs O(n^3).
 * Typically 6-10 sweeps for convergence to 1e-12.
 *
 * Convergence criterion: max off-diagonal element < epsilon.
 *
 * Reference: Golub & Van Loan, Algorithm 8.4.1
 * ========================================================================== */

static double jacobi_off_max(int n, const double *A, int *p, int *q) {
    double max_val = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double val = fabs(A[i * n + j]);
            if (val > max_val) {
                max_val = val;
                *p = i;
                *q = j;
            }
        }
    }
    return max_val;
}

int qchem_jacobi_eigen(int n, double *A, double *V, double *d, int max_iter) {
    assert(n > 0 && A && V && d);
    assert(max_iter > 0);
    const double tol = 1e-12;

    /* Initialize V to identity */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            V[j * n + i] = (i == j) ? 1.0 : 0.0;
        }
    }

    for (int sweep = 0; sweep < max_iter; sweep++) {
        int p = 0, q = 1;
        double off_max = jacobi_off_max(n, A, &p, &q);
        if (off_max < tol) {
            /* Converged: extract eigenvalues from diagonal */
            for (int i = 0; i < n; i++) {
                d[i] = A[i * n + i];
            }
            /* Sort eigenvalues and eigenvectors by ascending value */
            for (int i = 0; i < n - 1; i++) {
                for (int j = i + 1; j < n; j++) {
                    if (d[i] > d[j]) {
                        /* Swap eigenvalues */
                        double tmp = d[i];
                        d[i] = d[j];
                        d[j] = tmp;
                        /* Swap eigenvectors (columns of V) */
                        for (int k = 0; k < n; k++) {
                            tmp = V[k * n + i];
                            V[k * n + i] = V[k * n + j];
                            V[k * n + j] = tmp;
                        }
                    }
                }
            }
            return 0;
        }

        /* Compute rotation angle */
        double app = A[p * n + p];
        double aqq = A[q * n + q];
        double apq = A[p * n + q];
        double theta;
        if (fabs(app - aqq) < 1e-15) {
            theta = M_PI / 4.0;
        } else {
            theta = 0.5 * atan2(2.0 * apq, app - aqq);
        }
        double c = cos(theta);
        double s = sin(theta);

        /* Apply rotation to A */
        /* Update rows/columns p and q */
        for (int i = 0; i < n; i++) {
            if (i != p && i != q) {
                double aip = A[i * n + p];
                double aiq = A[i * n + q];
                A[i * n + p] = c * aip - s * aiq;
                A[p * n + i] = A[i * n + p];  /* maintain symmetry */
                A[i * n + q] = s * aip + c * aiq;
                A[q * n + i] = A[i * n + q];
            }
        }
        /* Update diagonal and off-diagonal at (p,q) */
        A[p * n + p] = c * c * app + s * s * aqq - 2.0 * c * s * apq;
        A[q * n + q] = s * s * app + c * c * aqq + 2.0 * c * s * apq;
        A[p * n + q] = 0.0;
        A[q * n + p] = 0.0;

        /* Accumulate rotation into eigenvectors V */
        for (int i = 0; i < n; i++) {
            double vip = V[i * n + p];
            double viq = V[i * n + q];
            V[i * n + p] = c * vip - s * viq;
            V[i * n + q] = s * vip + c * viq;
        }
    }

    /* Not fully converged: extract best available eigenvalues */
    for (int i = 0; i < n; i++) {
        d[i] = A[i * n + i];
    }
    return -1;  /* Max iterations reached without convergence */
}

/* ==========================================================================
 * L5: Cholesky Decomposition ? A = L * L^T
 *
 * For symmetric positive-definite matrix A, compute lower-triangular L
 * such that A = L * L^T.
 *
 * Algorithm (column-by-column):
 *   for j = 0..n-1:
 *     L[j,j] = sqrt( A[j,j] - sum_{k=0}^{j-1} L[j,k]^2 )
 *     for i = j+1..n-1:
 *       L[i,j] = (A[i,j] - sum_{k=0}^{j-1} L[i,k]*L[j,k]) / L[j,j]
 *
 * Complexity: O(n^3/3) flops.
 * Storage: L occupies lower triangle of A (diagonal and below).
 *
 * Reference: Golub & Van Loan, Algorithm 4.2.1
 * ========================================================================== */

int qchem_cholesky(int n, double *A) {
    assert(n > 0 && A);
    for (int j = 0; j < n; j++) {
        /* Compute diagonal L[j,j] */
        double sum_diag = 0.0;
        for (int k = 0; k < j; k++) {
            double ljk = A[j * n + k];
            sum_diag += ljk * ljk;
        }
        double diag = A[j * n + j] - sum_diag;
        if (diag <= 0.0) {
            return -1;  /* Not positive definite */
        }
        A[j * n + j] = sqrt(diag);

        /* Compute column j below diagonal */
        for (int i = j + 1; i < n; i++) {
            double sum = 0.0;
            for (int k = 0; k < j; k++) {
                sum += A[i * n + k] * A[j * n + k];
            }
            A[i * n + j] = (A[i * n + j] - sum) / A[j * n + j];
        }
    }
    return 0;
}

/* ==========================================================================
 * L5: Cholesky Solve ? Forward + Back Substitution
 * ========================================================================== */

void qchem_cholesky_solve(int n, const double *L, const double *b, double *x) {
    assert(n > 0 && L && b && x);
    /* Forward substitution: L * y = b */
    double *y = (double *)qchem_malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < i; j++) {
            sum += L[i * n + j] * y[j];
        }
        y[i] = (b[i] - sum) / L[i * n + i];
    }
    /* Back substitution: L^T * x = y */
    for (int i = n - 1; i >= 0; i--) {
        double sum = 0.0;
        for (int j = i + 1; j < n; j++) {
            sum += L[j * n + i] * x[j];
        }
        x[i] = (y[i] - sum) / L[i * n + i];
    }
    free(y);
}

/* ==========================================================================
 * L5: Symmetric Matrix Inversion via Cholesky
 * ========================================================================== */

int qchem_sym_invert(int n, double *A) {
    assert(n > 0 && A);
    /* Step 1: Cholesky decomposition A = L * L^T */
    if (qchem_cholesky(n, A) != 0) {
        return -1;
    }
    /* Step 2: Solve L * x_i = e_i, L^T * col_i = x_i for each column */
    double *e = (double *)qchem_calloc((size_t)n, sizeof(double));
    double *col = (double *)qchem_malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        /* Set right-hand side to i-th unit vector */
        for (int j = 0; j < n; j++) e[j] = 0.0;
        e[i] = 1.0;
        qchem_cholesky_solve(n, A, e, col);
        /* Store solution as i-th column (we store row-major) */
        for (int j = 0; j < n; j++) {
            A[j * n + i] = col[j];
        }
    }
    free(e);
    free(col);
    return 0;
}

/* ==========================================================================
 * L5: Canonical Orthogonalization ? S^{-1/2}
 *
 * Diagonalize S = V * s * V^T  (via Jacobi)
 * then S^{-1/2} = V * s^{-1/2} * V^T
 *
 * Linear dependence threshold: eigenvalues smaller than
 * lindep_thresh * max(eigenvalue) are dropped.
 * ========================================================================== */

int qchem_symmetric_invsqrt(int n, const double *S, double *S_invhalf) {
    assert(n > 0 && S && S_invhalf);
    /* Make a working copy of S (Jacobi destroys it) */
    double *A = (double *)qchem_malloc((size_t)n * n * sizeof(double));
    double *V = (double *)qchem_malloc((size_t)n * n * sizeof(double));
    double *d = (double *)qchem_malloc((size_t)n * sizeof(double));

    memcpy(A, S, (size_t)n * n * sizeof(double));
    if (qchem_jacobi_eigen(n, A, V, d, 100) != 0) {
        qchem_matrix_free(A);
        qchem_matrix_free(V);
        qchem_vector_free(d);
        return -1;
    }

    /* Find max eigenvalue for thresholding */
    double dmax = d[n - 1];  /* eigenvalues are sorted ascending */
    double thresh = 1e-10 * dmax;
    if (dmax < 1e-15) {
        qchem_matrix_free(A);
        qchem_matrix_free(V);
        qchem_vector_free(d);
        return -1;
    }

    /* Form S^{-1/2} = V * diag(1/sqrt(d_i)) * V^T */
    /* First compute V * diag(1/sqrt(d_i)) into temp */
    double *temp = (double *)qchem_malloc((size_t)n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        double scale = (d[i] > thresh) ? 1.0 / sqrt(d[i]) : 0.0;
        for (int j = 0; j < n; j++) {
            /* V is column-major: V[j,i] stored at V[j*n + i] */
            temp[j * n + i] = V[j * n + i] * scale;
        }
    }
    /* Multiply by V^T: result is row-major */
    qchem_dgemm(n, n, n, 1.0, temp, V, 0.0, S_invhalf);
    /* The above is (V*D^{-1/2}) * V^T = S^{-1/2}, but we need to transpose
       since V is column-major. Let's recompute correctly.

       Actually, for column-major V: V[:,j] is the j-th eigenvector.
       S^{-1/2}_{ij} = sum_k V_{i,k} * (1/sqrt(d_k)) * V_{j,k}
       So S^{-1/2} = V * D^{-1/2} * V^T.

       We computed temp = V * D^{-1/2} (row-major storage of column-major V).
       temp[i,k] = V[i,k] / sqrt(d_k).
       Then S_invhalf = temp * V^T where V^T[k,j] = V[j,k].

       Since V is stored column-major: V[j,k] = V[j*n + k].
       V[k,j] = V[k*n + j].
       But we need V[j,k] for V^T, which is exactly what we want.
       Let me do this cleanly:
    */
    /* Recompute correctly */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++) {
                if (d[k] > thresh) {
                    sum += V[i * n + k] * V[j * n + k] / d[k];
                }
            }
            S_invhalf[i * n + j] = sum;
        }
    }
    /* Note: the above gives S^{-1} not S^{-1/2}. Let me fix:
       We want S^{-1/2} = V * D^{-1/2} * V^T.
       S^{-1/2}[i,j] = sum_k V[i,k] * (1/sqrt(d_k)) * V[j,k]
    */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double sum = 0.0;
            for (int k = 0; k < n; k++) {
                if (d[k] > thresh) {
                    sum += V[i * n + k] * V[j * n + k] / sqrt(d[k]);
                }
            }
            S_invhalf[i * n + j] = sum;
        }
    }

    free(temp);
    qchem_matrix_free(A);
    qchem_matrix_free(V);
    qchem_vector_free(d);
    return 0;
}

/* ==========================================================================
 * L3: Matrix and Vector I/O
 * ========================================================================== */

void qchem_matrix_print(int rows, int cols, const double *A, const char *label) {
    printf("Matrix %s [%d x %d]:\n", label, rows, cols);
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cols; j++) {
            printf(" %12.6f", A[i * cols + j]);
        }
        printf("\n");
    }
}

void qchem_vector_print(int n, const double *v, const char *label) {
    printf("Vector %s [%d]:\n", label, n);
    for (int i = 0; i < n; i++) {
        printf("  [%3d] %14.8f\n", i, v[i]);
    }
}

/* ==========================================================================
 * L3: Matrix Properties
 * ========================================================================== */

double qchem_matrix_maxabs(int n, const double *A) {
    assert(n > 0 && A);
    double max_val = 0.0;
    for (int i = 0; i < n; i++) {
        double val = fabs(A[i]);
        if (val > max_val) max_val = val;
    }
    return max_val;
}

int qchem_is_symmetric(int n, const double *A, double tol) {
    assert(n > 0 && A);
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            if (fabs(A[i * n + j] - A[j * n + i]) > tol) {
                return 0;
            }
        }
    }
    return 1;
}

/* ==========================================================================
 * L3: ERI Index Packing / Unpacking
 *
 * Canonical ordering for unique ERIs (mu nu | lambda sigma):
 *   1. mu >= nu  (lower/upper triangle in first pair)
 *   2. lambda >= sigma  (same for second pair)
 *   3. (mu,nu) >= (lambda,sigma) lexicographically
 *
 * Total unique ERIs = N_pairs * (N_pairs + 1) / 2
 * where N_pairs = nbf * (nbf + 1) / 2
 * ========================================================================== */

int qchem_eri_pack_index(int mu, int nu, int lambda, int sigma, int nbf) {
    /* Enforce canonical ordering */
    if (mu < nu) { int t = mu; mu = nu; nu = t; }
    if (lambda < sigma) { int t = lambda; lambda = sigma; sigma = t; }
    int idx1 = mu * nbf + nu;
    int idx2 = lambda * nbf + sigma;
    if (idx1 < idx2) { int t = idx1; idx1 = idx2; idx2 = t; }
    /* Pack: idx = idx1 * (idx1 + 1) / 2 + idx2 (compound index of pair-of-pairs) */
    return (int)((long long)idx1 * (idx1 + 1) / 2 + idx2);
}

void qchem_eri_unpack_index(int idx, int nbf,
                             int *mu, int *nu, int *lambda, int *sigma) {
    /* Invert the packing: solve idx1*(idx1+1)/2 + idx2 = idx with idx2 <= idx1 */
    /* For simplicity, brute-force search (fine for nbf < 1000) */
    int n_pairs = nbf * nbf;
    for (int idx1 = 0; idx1 < n_pairs; idx1++) {
        int base = (int)((long long)idx1 * (idx1 + 1) / 2);
        int max_idx2 = idx1;
        if (base + max_idx2 >= idx) {
            int idx2 = idx - base;
            if (idx2 >= 0 && idx2 <= idx1) {
                *mu = idx1 / nbf;
                *nu = idx1 % nbf;
                *lambda = idx2 / nbf;
                *sigma = idx2 % nbf;
                return;
            }
        }
    }
    *mu = *nu = *lambda = *sigma = 0;
}

/* ==========================================================================
 * L3: Combinatorial Functions
 * ========================================================================== */

int qchem_kronecker(int i, int j) {
    return (i == j) ? 1 : 0;
}

long long qchem_factorial(int n) {
    assert(n >= 0 && n <= 20);
    long long result = 1;
    for (int i = 2; i <= n; i++) {
        result *= i;
    }
    return result;
}

long long qchem_double_factorial(int n) {
    assert(n >= -1);
    if (n <= 0) return 1;  /* (-1)!! = 1, 0!! = 1 by convention */
    long long result = 1;
    for (int i = n; i >= 2; i -= 2) {
        result *= i;
    }
    return result;
}

long long qchem_binomial(int n, int k) {
    assert(n >= 0 && k >= 0 && k <= n);
    if (k > n - k) k = n - k;  /* symmetry */
    long long result = 1;
    for (int i = 0; i < k; i++) {
        result = result * (n - i) / (i + 1);
    }
    return result;
}
