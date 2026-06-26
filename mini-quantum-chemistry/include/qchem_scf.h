/**
 * @file qchem_scf.h
 * @brief Self-Consistent Field (SCF) / Hartree-Fock method
 *
 * Implements the Roothaan-Hall equations for closed-shell systems
 * and the unrestricted Hartree-Fock (UHF) for open-shell systems.
 *
 * Key equations:
 *   Roothaan-Hall:  F C = S C epsilon   (generalized eigenvalue problem)
 *   Fock matrix:    F_{mu,nu} = H^{core}_{mu,nu} + sum_{ls} D_{ls} * [2*(mu nu|ls) - (mu ls|nu)]
 *
 * DIIS acceleration (Pulay 1980) for SCF convergence.
 *
 * References:
 *   - Roothaan (1951) Rev. Mod. Phys. 23, 69
 *   - Szabo & Ostlund, Ch. 3
 *   - Pulay (1980) Chem. Phys. Lett. 73, 393
 *   - MIT 8.421 / Stanford PHYSICS 230
 */

#ifndef QCHEM_SCF_H
#define QCHEM_SCF_H

#include "qchem_integrals.h"

/* ==========================================================================
 * L1: Density Matrix & Fock Matrix
 * ========================================================================== */

/**
 * @brief Compute density matrix D from molecular orbital coefficients C
 *
 * D_{mu,nu} = sum_{i occupied} C_{mu,i} * C_{nu,i}
 *
 * For closed-shell RHF: occupation = 2 for each occupied MO.
 *
 * @param nbf     Number of basis functions
 * @param nocc    Number of occupied MOs
 * @param C       MO coefficient matrix [nbf x nbf], column-major
 * @param D       Output density matrix [nbf x nbf], row-major
 */
void qchem_density_matrix(int nbf, int nocc, const double *C, double *D);

/**
 * @brief Build the closed-shell Fock matrix
 *
 * F_{mu,nu} = H^{core}_{mu,nu} + G_{mu,nu}
 *
 * where G_{mu,nu} = sum_{lambda,sigma} D_{lambda,sigma} *
 *                   [ 2*(mu nu | lambda sigma) - (mu lambda | nu sigma) ]
 *
 * @param nbf       Number of basis functions
 * @param H_core    Core Hamiltonian [nbf*nbf], row-major
 * @param D         Density matrix [nbf*nbf], row-major
 * @param eri_vals  ERI values array
 * @param eri_idx   ERI packed indices [4*n_int]
 * @param n_int     Number of stored ERIs
 * @param F         Output Fock matrix [nbf*nbf], row-major
 */
void qchem_fock_matrix_rhf(int nbf, const double *H_core, const double *D,
                            const double *eri_vals, const int *eri_idx,
                            int n_int, double *F);

/**
 * @brief Compute Hartree-Fock electronic energy
 *
 * E_HF = sum_{mu,nu} D_{mu,nu} * (H^{core}_{mu,nu} + F_{mu,nu}) / 2
 *
 * For closed-shell, multiply by 2 for the two electrons per orbital
 * in the trace formula used above.
 *
 * @param nbf     Number of basis functions
 * @param H_core  Core Hamiltonian [nbf*nbf]
 * @param F       Fock matrix [nbf*nbf]
 * @param D       Density matrix [nbf*nbf]
 * @return        Electronic energy (Hartree)
 */
double qchem_hf_energy(int nbf, const double *H_core,
                        const double *F, const double *D);

/**
 * @brief Compute total energy = E_HF + E_nuc
 */
double qchem_total_energy(double e_hf, double e_nuc);

/* ==========================================================================
 * L5: SCF Solver
 * ========================================================================== */

/**
 * @brief SCF convergence parameters
 */
typedef struct {
    int    max_iter;       /**< Maximum SCF iterations (default: 100) */
    double conv_thresh;    /**< Density matrix RMS change threshold (default: 1e-8) */
    double level_shift;    /**< Level shifting parameter for convergence (default: 0.0) */
    int    diis;           /**< Use DIIS acceleration (0=no, 1=yes, default: 1) */
    int    diis_dim;       /**< DIIS subspace dimension (default: 8) */
    int    verbose;        /**< Print SCF iterations (0=quiet, 1=normal, 2=verbose) */
} QCHEM_SCFParams;

/**
 * @brief Default SCF parameters
 */
QCHEM_SCFParams qchem_scf_params_default(void);

/**
 * @brief SCF result container
 */
typedef struct {
    int     n_iter;        /**< Number of iterations performed */
    int     converged;     /**< 1 if converged, 0 if max_iter reached */
    double  e_hf;          /**< Final Hartree-Fock energy (Hartree) */
    double  e_total;       /**< Total energy = E_HF + E_nuc (Hartree) */
    double  *C;            /**< MO coefficients [nbf*nbf], column-major */
    double  *epsilon;      /**< Orbital energies [nbf] (Hartree) */
    double  *D;            /**< Final density matrix [nbf*nbf], row-major */
    double  *F;            /**< Final Fock matrix [nbf*nbf], row-major */
    double  *S;            /**< Overlap matrix [nbf*nbf], row-major */
    double  dipole[3];     /**< Dipole moment components (Debye) */
} QCHEM_SCFResult;

/**
 * @brief Allocate SCF result
 */
QCHEM_SCFResult *qchem_scf_result_create(int nbf);

/**
 * @brief Free SCF result
 */
void qchem_scf_result_free(QCHEM_SCFResult *result);

/**
 * @brief Run restricted Hartree-Fock calculation
 *
 * Full RHF SCF procedure:
 *   1. Build overlap S, core Hamiltonian H, ERIs
 *   2. Initial guess: diagonalize H, form initial D
 *   3. SCF loop:
 *      a. Build Fock matrix F(D)
 *      b. Transform to orthogonal AO basis: F' = X^T F X
 *      c. Diagonalize F' -> C', epsilon
 *      d. Back-transform: C = X C'
 *      e. Form new D from C
 *      f. Check convergence (DIIS acceleration if enabled)
 *   4. Compute final energy and properties
 *
 * @param basis       Basis set with molecule data
 * @param params      SCF parameters
 * @param eri_thresh  ERI screening threshold
 * @return            SCF result (caller frees)
 */
QCHEM_SCFResult *qchem_scf_rhf(QCHEM_BasisSet *basis,
                                const QCHEM_SCFParams *params,
                                double eri_thresh);

/* ==========================================================================
 * L5: DIIS Acceleration (Pulay 1980)
 * ========================================================================== */

/**
 * @brief DIIS (Direct Inversion of the Iterative Subspace) extrapolation
 *
 * Minimizes the error vector in a subspace of previous Fock matrices.
 *
 * Error vector: e_i = F_i D_i S - S D_i F_i  (commutator)
 *
 * Solves the linear system:
 *   [ B    -1 ] [ c ]   [ 0 ]
 *   [ -1^T  0 ] [lambda] = [ -1 ]
 *
 * where B_{ij} = <e_i | e_j> (inner product of error vectors).
 *
 * Reference: Pulay (1980) Chem. Phys. Lett. 73, 393
 *
 * @param nbf         Number of basis functions
 * @param diis_dim    Number of DIIS vectors to store
 * @param error_vecs  Array of error vectors [diis_dim][nbf*nbf]
 * @param fock_vecs   Array of Fock matrices [diis_dim][nbf*nbf]
 * @param n_stored    Current number of stored vectors
 * @param F           On input: current Fock; on output: DIIS-extrapolated Fock
 * @return            0 = success, -1 = DIIS skipped
 */
int qchem_diis_extrapolate(int nbf, int diis_dim,
                            double **error_vecs, double **fock_vecs,
                            int n_stored, double *F);

/* ==========================================================================
 * L5: Convergence Helpers
 * ========================================================================== */

/**
 * @brief Compute RMS change in density matrix
 *
 * Delta_D = sqrt( sum_{mu,nu} (D_new[mu,nu] - D_old[mu,nu])^2 / nbf^2 )
 */
double qchem_density_rms_change(int nbf, const double *D_new, const double *D_old);

/**
 * @brief Orthogonalization matrix X = S^{-1/2} via canonical orthogonalization
 *
 * Diagonalizes S: U^T S U = s (eigenvalues)
 * X = U * s^{-1/2} * U^T
 *
 * Drops eigenvectors with eigenvalues < lindep_thresh.
 *
 * @param nbf         Dimension of overlap matrix
 * @param S           Symmetric overlap matrix [nbf*nbf], row-major
 * @param X           Output orthogonalization matrix [nbf*nbf]
 * @param lindep_thresh  Linear dependence threshold (e.g., 1e-6)
 * @return            Effective number of basis functions after dropping
 */
int qchem_orthogonalizer(int nbf, const double *S, double *X,
                          double lindep_thresh);

/**
 * @brief Solve generalized eigenvalue problem F C = S C epsilon
 *
 *   1. F' = X^T F X   (transform to orthogonal basis)
 *   2. Diagonalize F' -> C', epsilon
 *   3. C = X C'       (back-transform)
 *
 * Uses QR algorithm via Householder + Francis iteration.
 *
 * @param nbf     Dimension
 * @param F       Fock matrix [nbf*nbf], row-major
 * @param X       Orthogonalization matrix [nbf*nbf]
 * @param C       Output eigenvectors (MO coeffs) [nbf*nbf], column-major
 * @param eps     Output eigenvalues (orbital energies) [nbf], ascending
 * @return        0 = success
 */
int qchem_diagonalize_fock(int nbf, const double *F, const double *X,
                            double *C, double *eps);

/**
 * @brief Compute dipole moment from density matrix and dipole integrals
 *
 * mu_k = - sum_{mu,nu} D_{mu,nu} * <mu| r_k |nu> + sum_A Z_A * R_{A,k}
 *
 * @param nbf   Number of basis functions
 * @param D     Density matrix [nbf*nbf], row-major
 * @param Dx,Dy,Dz  Dipole integrals in Bohr
 * @param mol   Molecule (for nuclear contribution)
 * @param dipole Output: [dx, dy, dz] in Debye
 */
void qchem_dipole_moment(int nbf, const double *D,
                          const double *Dx, const double *Dy, const double *Dz,
                          const QCHEM_Molecule *mol, double *dipole);

#endif /* QCHEM_SCF_H */
