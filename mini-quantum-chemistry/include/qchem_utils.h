/**
 * @file qchem_utils.h
 * @brief Linear algebra and utility functions for quantum chemistry
 *
 * Self-contained linear algebra routines for:
 *   - Matrix-matrix and matrix-vector operations
 *   - Symmetric matrix diagonalization (Jacobi eigenvalue algorithm)
 *   - Cholesky decomposition
 *   - Matrix inversion via Cholesky for symmetric positive-definite matrices
 *   - Memory management and I/O helpers
 *
 * No external BLAS/LAPACK dependency: all pure C implementations
 * suitable for embedded/educational use.
 *
 * References:
 *   - Golub & Van Loan, "Matrix Computations" (2013)
 *   - Press et al., "Numerical Recipes in C" (1992)
 *   - Trefethen & Bau, "Numerical Linear Algebra" (1997)
 */

#ifndef QCHEM_UTILS_H
#define QCHEM_UTILS_H

#include <stddef.h>

/* ==========================================================================
 * L3: Memory Management
 * ========================================================================== */

/**
 * @brief Safe malloc with error checking
 *
 * Terminates program with error message on allocation failure.
 */
void *qchem_malloc(size_t size);

/**
 * @brief Safe calloc with error checking
 */
void *qchem_calloc(size_t nmemb, size_t size);

/**
 * @brief Safe free (sets pointer to NULL)
 */
void qchem_free(void **ptr);

/**
 * @brief Allocate and zero a vector of doubles
 */
double *qchem_vector_alloc(int n);

/**
 * @brief Allocate and zero a matrix (row-major, contiguous storage)
 */
double *qchem_matrix_alloc(int rows, int cols);

/**
 * @brief Free a vector
 */
void qchem_vector_free(double *v);

/**
 * @brief Free a matrix
 */
void qchem_matrix_free(double *m);

/* ==========================================================================
 * L3: Basic Linear Algebra
 * ========================================================================== */

/**
 * @brief Matrix-vector multiply: y = alpha*A*x + beta*y
 *
 * @param rows   Number of rows in A
 * @param cols   Number of columns in A
 * @param alpha  Scalar multiplier
 * @param A      Matrix [rows*cols], row-major
 * @param x      Vector [cols]
 * @param beta   Scalar multiplier for y
 * @param y      Vector [rows] (input/output)
 */
void qchem_dgemv(int rows, int cols, double alpha, const double *A,
                  const double *x, double beta, double *y);

/**
 * @brief Matrix-matrix multiply: C = alpha*A*B + beta*C
 *
 * A: m x k, B: k x n, C: m x n, all row-major.
 *
 * Uses standard triple-loop with i-k-j ordering for cache efficiency.
 * Complexity: O(m*k*n)
 *
 * @param m      Rows of A and C
 * @param n      Cols of B and C
 * @param k      Inner dimension (cols of A, rows of B)
 * @param alpha  Scalar multiplier
 * @param A      Matrix A [m*k], row-major
 * @param B      Matrix B [k*n], row-major
 * @param beta   Scalar multiplier for C
 * @param C      Matrix C [m*n], row-major (input/output)
 */
void qchem_dgemm(int m, int n, int k, double alpha,
                  const double *A, const double *B,
                  double beta, double *C);

/**
 * @brief Matrix transpose: B = A^T
 *
 * @param rows  Rows of A (= cols of B)
 * @param cols  Cols of A (= rows of B)
 * @param A     Input matrix [rows*cols], row-major
 * @param B     Output transposed matrix [cols*rows], row-major
 */
void qchem_transpose(int rows, int cols, const double *A, double *B);

/**
 * @brief Matrix copy: B = A
 *
 * @param n   Number of elements (rows*cols)
 * @param A   Source matrix
 * @param B   Destination matrix
 */
void qchem_matrix_copy(int n, const double *A, double *B);

/**
 * @brief Matrix trace: sum_i A[i,i]
 *
 * @param n   Dimension of square matrix
 * @param A   Matrix [n*n], row-major
 * @return    Trace
 */
double qchem_trace(int n, const double *A);

/**
 * @brief Dot product of two vectors
 */
double qchem_dot(int n, const double *a, const double *b);

/**
 * @brief Vector 2-norm
 */
double qchem_norm2(int n, const double *v);

/**
 * @brief Matrix subtraction: C = A - B (element-wise)
 */
void qchem_matrix_sub(int n, const double *A, const double *B, double *C);

/* ==========================================================================
 * L5: Symmetric Matrix Diagonalization (Jacobi Algorithm)
 * ========================================================================== */

/**
 * @brief Diagonalize a real symmetric matrix A = V * D * V^T
 *
 * Uses the cyclic Jacobi eigenvalue algorithm. Suitable for
 * matrices up to ~100x100. For larger matrices, consider
 * tridiagonalization + QR iteration.
 *
 * Jacobi method: iteratively applies plane rotations to zero
 * off-diagonal elements until convergence.
 *
 * Reference: Golub & Van Loan, Sec. 8.4; Press et al., Sec. 11.1
 *
 * @param n      Dimension of matrix
 * @param A      Input: symmetric matrix [n*n], row-major
 *               Output: destroyed (holds intermediate values)
 * @param V      Output: eigenvectors [n*n], column-major (V[:,j] = j-th eigenvector)
 * @param d      Output: eigenvalues [n], sorted ascending
 * @param max_iter Maximum Jacobi sweeps (e.g., 50)
 * @return       0 = success, -1 = no convergence
 */
int qchem_jacobi_eigen(int n, double *A, double *V, double *d, int max_iter);

/* ==========================================================================
 * L5: Cholesky Decomposition
 * ========================================================================== */

/**
 * @brief Cholesky decomposition of symmetric positive-definite matrix
 *
 * A = L * L^T where L is lower-triangular with positive diagonal.
 *
 * Algorithm: column-by-column factorization.
 * Complexity: O(n^3/3)
 *
 * Reference: Golub & Van Loan, Algorithm 4.2.1
 *
 * @param n  Dimension
 * @param A  Input: symmetric positive-definite matrix [n*n], row-major
 *           Output: lower-triangular factor L (upper part untouched)
 * @return   0 = success, -1 = matrix not positive-definite
 */
int qchem_cholesky(int n, double *A);

/**
 * @brief Solve A * x = b using pre-computed Cholesky factor L
 *
 * Forward substitution: L * y = b
 * Back substitution:   L^T * x = y
 *
 * @param n  Dimension
 * @param L  Lower-triangular Cholesky factor [n*n], row-major
 * @param b  Right-hand side vector [n]
 * @param x  Solution vector [n]
 */
void qchem_cholesky_solve(int n, const double *L, const double *b, double *x);

/* ==========================================================================
 * L5: Symmetric Matrix Inversion via Cholesky
 * ========================================================================== */

/**
 * @brief Invert a symmetric positive-definite matrix
 *
 * Computes A^{-1} via Cholesky decomposition:
 *   1. A = L * L^T
 *   2. Solve L * x_i = e_i for each column i
 *   3. Assemble A^{-1} from columns x_i
 *
 * @param n   Dimension
 * @param A   Input: symmetric positive-definite matrix [n*n], row-major
 *            Output: A^{-1} [n*n], row-major
 * @return    0 = success, -1 = matrix not positive-definite
 */
int qchem_sym_invert(int n, double *A);

/**
 * @brief Compute S^{-1/2} via canonical orthogonalization
 *
 * Diagonalizes S: V^T * S * V = s
 * then S^{-1/2} = V * s^{-1/2} * V^T
 *
 * @param n          Dimension
 * @param S          Symmetric overlap matrix [n*n], row-major (preserved)
 * @param S_invhalf  Output S^{-1/2} [n*n], row-major
 * @return           0 = success
 */
int qchem_symmetric_invsqrt(int n, const double *S, double *S_invhalf);

/* ==========================================================================
 * L3: Utility Functions
 * ========================================================================== */

/**
 * @brief Print matrix to stdout (for debugging)
 */
void qchem_matrix_print(int rows, int cols, const double *A, const char *label);

/**
 * @brief Print vector to stdout
 */
void qchem_vector_print(int n, const double *v, const char *label);

/**
 * @brief Maximum absolute element in matrix
 */
double qchem_matrix_maxabs(int n, const double *A);

/**
 * @brief Check if matrix is symmetric within tolerance
 */
int qchem_is_symmetric(int n, const double *A, double tol);

/**
 * @brief Packed index: maps 4 indices to compressed ERI index
 *
 * Canonical ordering: mu >= nu, lambda >= sigma, (mu nu) >= (lambda sigma).
 *
 * @param mu, nu, lambda, sigma  AO basis function indices
 * @param nbf                     Number of basis functions
 * @return                        Unique packed index, or -1 if invalid ordering
 */
int qchem_eri_pack_index(int mu, int nu, int lambda, int sigma, int nbf);

/**
 * @brief Unpack ERI index into 4 AO indices
 */
void qchem_eri_unpack_index(int idx, int nbf,
                             int *mu, int *nu, int *lambda, int *sigma);

/**
 * @brief Kronecker delta function
 */
int qchem_kronecker(int i, int j);

/**
 * @brief Factorial of n (exact for n <= 20)
 */
long long qchem_factorial(int n);

/**
 * @brief Double factorial n!! = n*(n-2)*(n-4)*...
 */
long long qchem_double_factorial(int n);

/**
 * @brief Binomial coefficient C(n,k) = n! / (k! * (n-k)!)
 */
long long qchem_binomial(int n, int k);

#endif /* QCHEM_UTILS_H */
