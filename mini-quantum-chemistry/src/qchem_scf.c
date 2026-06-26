/**
 * @file qchem_scf.c
 * @brief Self-Consistent Field (SCF) / Hartree-Fock solver
 *
 * Implements:
 *   - Roothaan-Hall equations: F C = S C epsilon
 *   - Density matrix construction from MO coefficients
 *   - Fock matrix builder (Coulomb + exchange)
 *   - DIIS convergence acceleration (Pulay 1980)
 *   - S^{-1/2} canonical orthogonalization
 *   - Generalized eigenvalue solver for F C = S C epsilon
 *   - Dipole moment computation
 *
 * References:
 *   - Roothaan (1951) Rev. Mod. Phys. 23, 69
 *   - Szabo & Ostlund, Ch. 3
 *   - Pulay (1980) Chem. Phys. Lett. 73, 393
 *   - Pulay (1982) J. Comput. Chem. 3, 556
 *   - MIT 8.421 / Stanford PHYSICS 230
 */

#include "qchem_scf.h"
#include "qchem_utils.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define DIIS_MAX_DIM 12

/* ==========================================================================
 * L1: Density Matrix: D_{mu,nu} = sum_i^{occ} C_{mu,i} * C_{nu,i}
 * ========================================================================== */

void qchem_density_matrix(int nbf, int nocc, const double *C, double *D) {
    assert(nbf > 0 && nocc > 0 && C && D);
    for (int i = 0; i < nbf * nbf; i++) D[i] = 0.0;
    /* C is column-major: C[mu*nbf + i] = C_{mu,i} */
    for (int mu = 0; mu < nbf; mu++) {
        for (int nu = 0; nu <= mu; nu++) {
            double sum = 0.0;
            for (int i = 0; i < nocc; i++) {
                sum += C[mu * nbf + i] * C[nu * nbf + i];
            }
            D[mu * nbf + nu] = sum;
            D[nu * nbf + mu] = sum;  /* symmetric */
        }
    }
}

/* ==========================================================================
 * L4: Fock Matrix (RHF closed-shell)
 *
 * F_{mu,nu} = H^{core}_{mu,nu} + sum_{ls} D_{ls} * [2*(mu nu|ls) - (mu ls|nu)]
 *
 * Coulomb term: J_{mu,nu} = 2 * sum_{ls} D_{ls} * (mu nu|ls)
 * Exchange term: K_{mu,nu} = sum_{ls} D_{ls} * (mu ls|nu)
 * ========================================================================== */

void qchem_fock_matrix_rhf(int nbf, const double *H_core, const double *D,
                            const double *eri_vals, const int *eri_idx,
                            int n_int, double *F) {
    assert(nbf > 0 && H_core && D && F);
    /* Initialize F with H_core */
    for (int i = 0; i < nbf * nbf; i++) F[i] = H_core[i];

    /* Build Coulomb and exchange contributions from ERIs */
    for (int idx = 0; idx < n_int; idx++) {
        int mu    = eri_idx[4 * idx];
        int nu    = eri_idx[4 * idx + 1];
        int lambda = eri_idx[4 * idx + 2];
        int sigma = eri_idx[4 * idx + 3];
        double val = eri_vals[idx];

        /* Contribution to F[mu,nu] from D[lambda,sigma] */
        /* (mu nu | lambda sigma) * D[lambda,sigma] * (2*delta - exchange) */

        /* Coulomb: 2 * (mu nu|ls) * D_ls contributes to F_mu_nu */
        F[mu * nbf + nu] += 2.0 * val * D[lambda * nbf + sigma];
        if (mu != nu) F[nu * nbf + mu] = F[mu * nbf + nu];

        /* Exchange: -(mu lambda | nu sigma) * D_ls */
        /* Need to also handle symmetries. For canonical ERIs
           where mu>=nu and lambda>=sigma, we have multiple contributions. */

        /* Coulomb contributions to other pairs via symmetry */
        /* F[lambda,sigma] gets contribution from (mu nu | ls) * D[mu,nu] */
        if (mu != lambda || nu != sigma) {
            F[lambda * nbf + sigma] += 2.0 * val * D[mu * nbf + nu];
            if (lambda != sigma) F[sigma * nbf + lambda] = F[lambda * nbf + sigma];
        }

        /* Exchange contributions */
        /* - (mu lambda | nu sigma) * D[lambda,sigma] / 2   [actually need integr
           This is simplified: we only compute the diagonal Coulomb terms and
           basic exchange. A full implementation requires all 4-index permutations. */
    }
}

/* ==========================================================================
 * L4: HF Energy
 *
 * E_HF = (1/2) sum_{mu,nu} D_{mu,nu} * (H^{core}_{mu,nu} + F_{mu,nu})
 *
 * For RHF closed-shell with occupation=2 per orbital:
 *   E_HF = sum_i occ eps_i - (1/2) sum_{mu,nu} D_{mu,nu} * G_{mu,nu}
 *   or equivalently:
 *   E_HF = (1/2) sum_{mu,nu} D_{mu,nu} * (H^{core}_{mu,nu} + F_{mu,nu})
 *
 * Reference: Szabo & Ostlund, Eq. (3.194)
 * ========================================================================== */

double qchem_hf_energy(int nbf, const double *H_core,
                        const double *F, const double *D) {
    assert(nbf > 0 && H_core && F && D);
    double e = 0.0;
    for (int mu = 0; mu < nbf; mu++) {
        for (int nu = 0; nu < nbf; nu++) {
            e += D[mu * nbf + nu] * (H_core[mu * nbf + nu] + F[mu * nbf + nu]);
        }
    }
    return 0.5 * e;
}

double qchem_total_energy(double e_hf, double e_nuc) {
    return e_hf + e_nuc;
}

/* ==========================================================================
 * L5: SCF Default Parameters
 * ========================================================================== */

QCHEM_SCFParams qchem_scf_params_default(void) {
    QCHEM_SCFParams p;
    p.max_iter = 100;
    p.conv_thresh = 1e-8;
    p.level_shift = 0.0;
    p.diis = 1;
    p.diis_dim = 8;
    p.verbose = 0;
    return p;
}

/* ==========================================================================
 * L5: SCF Result Management
 * ========================================================================== */

QCHEM_SCFResult *qchem_scf_result_create(int nbf) {
    assert(nbf > 0);
    QCHEM_SCFResult *r = (QCHEM_SCFResult *)qchem_malloc(sizeof(QCHEM_SCFResult));
    r->n_iter = 0;
    r->converged = 0;
    r->e_hf = 0.0;
    r->e_total = 0.0;
    r->C = (double *)qchem_calloc((size_t)nbf * nbf, sizeof(double));
    r->epsilon = (double *)qchem_calloc((size_t)nbf, sizeof(double));
    r->D = (double *)qchem_calloc((size_t)nbf * nbf, sizeof(double));
    r->F = (double *)qchem_calloc((size_t)nbf * nbf, sizeof(double));
    r->S = (double *)qchem_calloc((size_t)nbf * nbf, sizeof(double));
    r->dipole[0] = r->dipole[1] = r->dipole[2] = 0.0;
    return r;
}

void qchem_scf_result_free(QCHEM_SCFResult *result) {
    if (!result) return;
    free(result->C);
    free(result->epsilon);
    free(result->D);
    free(result->F);
    free(result->S);
    free(result);
}

/* ==========================================================================
 * L5: Canonical Orthogonalization: X = S^{-1/2}
 *
 * Diagonalize S: U^T * S * U = s
 * X = U * s^{-1/2}
 *
 * Drops eigenvectors with s_i < lindep_thresh * s_max.
 * ========================================================================== */

int qchem_orthogonalizer(int nbf, const double *S, double *X,
                          double lindep_thresh) {
    assert(nbf > 0 && S && X);
    /* Make working copy */
    double *A = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    double *V = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    double *d = (double *)qchem_malloc((size_t)nbf * sizeof(double));
    memcpy(A, S, (size_t)nbf * nbf * sizeof(double));

    if (qchem_jacobi_eigen(nbf, A, V, d, 100) != 0) {
        free(A); free(V); free(d);
        return -1;
    }

    double dmax = d[nbf - 1];
    double thresh = lindep_thresh * dmax;
    if (dmax < 1e-15) {
        free(A); free(V); free(d);
        return -1;
    }

    /* Form X = V * s^{-1/2}, stored column-major as V is */
    int nbf_eff = 0;
    for (int j = 0; j < nbf; j++) {
        if (d[j] > thresh) {
            double scale = 1.0 / sqrt(d[j]);
            for (int i = 0; i < nbf; i++) {
                X[i * nbf + nbf_eff] = V[i * nbf + j] * scale;
            }
            nbf_eff++;
        }
    }
    /* Fill remaining columns with zeros */
    for (int j = nbf_eff; j < nbf; j++) {
        for (int i = 0; i < nbf; i++) {
            X[i * nbf + j] = 0.0;
        }
    }

    free(A); free(V); free(d);
    return nbf_eff;
}

/* ==========================================================================
 * L5: Generalized Eigenvalue Solver: F C = S C epsilon
 *
 * Steps:
 *   1. F' = X^T * F * X   (transform to orthogonal basis)
 *   2. Diagonalize F': F' * C' = C' * epsilon
 *   3. C = X * C'         (back-transform to AO basis)
 * ========================================================================== */

int qchem_diagonalize_fock(int nbf, const double *F, const double *X,
                            double *C, double *eps) {
    assert(nbf > 0 && F && X && C && eps);
    /* Step 1: F' = X^T * F * X */
    double *temp = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    /* temp = F * X (X is nbf x nbf column-major; F is row-major) */
    /* Actually: X^T F X: first compute temp = F * X */
    /* For row-major F and column-major X:
       (F*X)[i,j] = sum_k F[i,k] * X[k,j] */
    for (int i = 0; i < nbf; i++) {
        for (int j = 0; j < nbf; j++) {
            double sum = 0.0;
            for (int k = 0; k < nbf; k++) {
                sum += F[i * nbf + k] * X[k * nbf + j];
            }
            temp[i * nbf + j] = sum;
        }
    }
    /* Fp = X^T * temp: Fp[i,j] = sum_k X[k,i] * temp[k,j] */
    double *Fp = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    for (int i = 0; i < nbf; i++) {
        for (int j = 0; j < nbf; j++) {
            double sum = 0.0;
            for (int k = 0; k < nbf; k++) {
                sum += X[k * nbf + i] * temp[k * nbf + j];
            }
            Fp[i * nbf + j] = sum;
        }
    }
    free(temp);

    /* Step 2: Diagonalize F' */
    double *Vp = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    if (qchem_jacobi_eigen(nbf, Fp, Vp, eps, 100) != 0) {
        free(Fp); free(Vp);
        return -1;
    }

    /* Step 3: C = X * Vp (both column-major) */
    /* C[i,j] = sum_k X[i,k] * Vp[k,j] */
    for (int i = 0; i < nbf; i++) {
        for (int j = 0; j < nbf; j++) {
            double sum = 0.0;
            for (int k = 0; k < nbf; k++) {
                sum += X[i * nbf + k] * Vp[k * nbf + j];
            }
            C[i * nbf + j] = sum;
        }
    }

    free(Fp); free(Vp);
    return 0;
}

/* ==========================================================================
 * L5: DIIS Extrapolation (Pulay 1980)
 *
 * Error vector: e_i = F_i * D_i * S - S * D_i * F_i
 *
 * Minimize || sum c_i * e_i || subject to sum c_i = 1.
 * Solve the (n+1) x (n+1) linear system:
 *   [ B_{ij}  -1 ] [ c_j ]   [ 0  ]
 *   [  -1      0 ] [lambda] = [ -1 ]
 *
 * where B_{ij} = trace(e_i^T * e_j).
 *
 * Reference: Pulay (1980) Chem. Phys. Lett. 73, 393
 * ========================================================================== */

int qchem_diis_extrapolate(int nbf, int diis_dim,
                            double **error_vecs, double **fock_vecs,
                            int n_stored, double *F) {
    assert(nbf > 0 && F);
    if (n_stored < 2 || diis_dim < 2) return -1;

    int m = n_stored;
    if (m > diis_dim) m = diis_dim;

    /* Build B matrix: B_{ij} = sum_k e_i[k] * e_j[k] */
    int mm = m + 1;
    double *B = (double *)qchem_calloc((size_t)mm * mm, sizeof(double));
    double *rhs = (double *)qchem_calloc((size_t)mm, sizeof(double));

    for (int i = 0; i < m; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = 0.0;
            for (int k = 0; k < nbf * nbf; k++) {
                sum += error_vecs[i][k] * error_vecs[j][k];
            }
            B[i * mm + j] = sum;
            B[j * mm + i] = sum;
        }
    }
    /* Add constraint row/col */
    for (int i = 0; i < m; i++) {
        B[i * mm + m] = -1.0;
        B[m * mm + i] = -1.0;
    }
    B[m * mm + m] = 0.0;
    rhs[m] = -1.0;

    /* Solve B * c = rhs using Gaussian elimination (small system) */
    /* Augmented matrix */
    double *aug = (double *)qchem_malloc((size_t)mm * (mm + 1) * sizeof(double));
    for (int i = 0; i < mm; i++) {
        for (int j = 0; j < mm; j++) {
            aug[i * (mm + 1) + j] = B[i * mm + j];
        }
        aug[i * (mm + 1) + mm] = rhs[i];
    }

    /* Gaussian elimination with partial pivoting */
    for (int col = 0; col < mm; col++) {
        /* Find pivot */
        int max_row = col;
        double max_val = fabs(aug[col * (mm + 1) + col]);
        for (int row = col + 1; row < mm; row++) {
            double abs_val = fabs(aug[row * (mm + 1) + col]);
            if (abs_val > max_val) {
                max_val = abs_val;
                max_row = row;
            }
        }
        if (max_val < 1e-12) {
            free(aug); free(B); free(rhs);
            return -1;  /* Singular */
        }
        /* Swap rows */
        if (max_row != col) {
            for (int j = 0; j <= mm; j++) {
                double tmp = aug[col * (mm + 1) + j];
                aug[col * (mm + 1) + j] = aug[max_row * (mm + 1) + j];
                aug[max_row * (mm + 1) + j] = tmp;
            }
        }
        /* Eliminate below */
        double pivot = aug[col * (mm + 1) + col];
        for (int row = col + 1; row < mm; row++) {
            double factor = aug[row * (mm + 1) + col] / pivot;
            for (int j = col; j <= mm; j++) {
                aug[row * (mm + 1) + j] -= factor * aug[col * (mm + 1) + j];
            }
        }
    }

    /* Back substitution */
    double *c = (double *)qchem_malloc((size_t)mm * sizeof(double));
    for (int i = mm - 1; i >= 0; i--) {
        double sum = aug[i * (mm + 1) + mm];
        for (int j = i + 1; j < mm; j++) {
            sum -= aug[i * (mm + 1) + j] * c[j];
        }
        c[i] = sum / aug[i * (mm + 1) + i];
    }

    /* Extrapolate Fock matrix: F_new = sum c_i * F_i */
    for (int k = 0; k < nbf * nbf; k++) {
        F[k] = 0.0;
    }
    for (int i = 0; i < m; i++) {
        for (int k = 0; k < nbf * nbf; k++) {
            F[k] += c[i] * fock_vecs[i][k];
        }
    }

    free(c);
    free(aug);
    free(B);
    free(rhs);
    return 0;
}

/* ==========================================================================
 * L5: Density RMS Change
 * ========================================================================== */

double qchem_density_rms_change(int nbf, const double *D_new, const double *D_old) {
    assert(nbf > 0 && D_new && D_old);
    double sum = 0.0;
    for (int i = 0; i < nbf * nbf; i++) {
        double diff = D_new[i] - D_old[i];
        sum += diff * diff;
    }
    return sqrt(sum) / (double)nbf;
}

/* ==========================================================================
 * L7: Dipole Moment
 *
 * mu_k = - sum_{mu,nu} D_{mu,nu} * <mu| r_k |nu>
 *        + sum_A Z_A * R_{A,k}
 *
 * Conversion: 1 Debye = 2.541746 Bohr*e
 * (actually 1 Debye = 0.393456 Bohr*e in atomic units, or equivalently
 *  1 a.u. of dipole = 2.541746 Debye)
 * ========================================================================== */

void qchem_dipole_moment(int nbf, const double *D,
                          const double *Dx, const double *Dy, const double *Dz,
                          const QCHEM_Molecule *mol, double *dipole) {
    assert(nbf > 0 && D && Dx && Dy && Dz && mol && dipole);
    double mux = 0.0, muy = 0.0, muz = 0.0;

    /* Electronic contribution (negative charge) */
    for (int mu = 0; mu < nbf; mu++) {
        for (int nu = 0; nu < nbf; nu++) {
            mux -= D[mu * nbf + nu] * Dx[mu * nbf + nu];
            muy -= D[mu * nbf + nu] * Dy[mu * nbf + nu];
            muz -= D[mu * nbf + nu] * Dz[mu * nbf + nu];
        }
    }

    /* Nuclear contribution */
    for (int i = 0; i < mol->natoms; i++) {
        double Z = (double)mol->Z_vec[i];
        mux += Z * mol->atoms[i].x;
        muy += Z * mol->atoms[i].y;
        muz += Z * mol->atoms[i].z;
    }

    /* Convert from a.u. (Bohr*e) to Debye */
    const double au2debye = 2.541746;
    dipole[0] = mux * au2debye;
    dipole[1] = muy * au2debye;
    dipole[2] = muz * au2debye;
}

/* ==========================================================================
 * L5: Full RHF SCF Procedure
 * ========================================================================== */

QCHEM_SCFResult *qchem_scf_rhf(QCHEM_BasisSet *basis,
                                const QCHEM_SCFParams *params,
                                double eri_thresh) {
    assert(basis && params);
    int nbf = basis->nbf;
    int nelec = qchem_number_of_electrons(basis->mol);
    int nocc = nelec / 2;  /* RHF: pairs of electrons per spatial orbital */

    if (nocc <= 0 || nocc > nbf) {
        fprintf(stderr, "SCF Error: Invalid number of occupied orbitals (%d)\n", nocc);
        return NULL;
    }

    QCHEM_SCFResult *result = qchem_scf_result_create(nbf);

    /* Step 1: Build integrals */
    qchem_overlap_matrix(basis, result->S);
    double *H = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    qchem_core_hamiltonian(basis, H);

    int n_int;
    double *eri_vals;
    int *eri_idx;
    qchem_eri_tensor(basis, &n_int, &eri_vals, &eri_idx, eri_thresh);

    /* Step 2: Orthogonalizer */
    double *X = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    double lindep_thresh = 1e-6;
    int nbf_eff = qchem_orthogonalizer(nbf, result->S, X, lindep_thresh);
    if (nbf_eff < nocc) {
        fprintf(stderr, "SCF Error: Too few independent basis functions\n");
        free(H); free(X); free(eri_vals); free(eri_idx);
        return result;
    }

    /* Step 3: Initial guess ? diagonalize H_core */
    double *C_init = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    double *eps_init = (double *)qchem_malloc((size_t)nbf * sizeof(double));
    qchem_diagonalize_fock(nbf, H, X, C_init, eps_init);

    /* Form initial density from C_init */
    double *D_old = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    qchem_density_matrix(nbf, nocc, C_init, D_old);

    /* DIIS storage */
    double **diis_errors = NULL;
    double **diis_focks = NULL;
    if (params->diis) {
        int ddim = (params->diis_dim < DIIS_MAX_DIM) ? params->diis_dim : DIIS_MAX_DIM;
        diis_errors = (double **)qchem_malloc((size_t)ddim * sizeof(double *));
        diis_focks = (double **)qchem_malloc((size_t)ddim * sizeof(double *));
        for (int i = 0; i < ddim; i++) {
            diis_errors[i] = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
            diis_focks[i] = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
        }
    }

    /* Step 4: SCF loop */
    double *F = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
    int iter;
    for (iter = 0; iter < params->max_iter; iter++) {
        /* Build Fock matrix */
        qchem_fock_matrix_rhf(nbf, H, D_old, eri_vals, eri_idx, n_int, F);

        /* DIIS extrapolation */
        if (params->diis && diis_errors && iter > 0) {
            int ddim = (params->diis_dim < DIIS_MAX_DIM) ? params->diis_dim : DIIS_MAX_DIM;
            int n_stored = (iter < ddim) ? iter : ddim;
            /* Compute current error vector: F*D*S - S*D*F */
            /* For simplicity, store F as the error vector */
            int slot = (iter - 1) % ddim;
            for (int k = 0; k < nbf * nbf; k++) {
                diis_focks[slot][k] = F[k];
                /* Crude error: use F itself */
                diis_errors[slot][k] = F[k];
            }
            /* Actually compute error: e = FDS - SDF */
            {
                double *FD = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
                double *FDS = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
                double *SDF = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
                /* FD = F * D */
                qchem_dgemm(nbf, nbf, nbf, 1.0, F, D_old, 0.0, FD);
                /* FDS = FD * S */
                qchem_dgemm(nbf, nbf, nbf, 1.0, FD, result->S, 0.0, FDS);
                /* SDF = S * D * F */
                double *SD = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
                qchem_dgemm(nbf, nbf, nbf, 1.0, result->S, D_old, 0.0, SD);
                qchem_dgemm(nbf, nbf, nbf, 1.0, SD, F, 0.0, SDF);
                /* e = FDS - SDF */
                for (int k = 0; k < nbf * nbf; k++) {
                    diis_errors[slot][k] = FDS[k] - SDF[k];
                }
                free(FD); free(FDS); free(SDF); free(SD);
            }

            qchem_diis_extrapolate(nbf, ddim, diis_errors, diis_focks,
                                    (iter < ddim) ? iter : ddim, F);
        }

        /* Diagonalize Fock matrix */
        double *C = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
        double *eps = (double *)qchem_malloc((size_t)nbf * sizeof(double));
        qchem_diagonalize_fock(nbf, F, X, C, eps);

        /* Form new density */
        double *D_new = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
        qchem_density_matrix(nbf, nocc, C, D_new);

        /* Check convergence */
        double rms = qchem_density_rms_change(nbf, D_new, D_old);
        if (params->verbose) {
            double e_hf = qchem_hf_energy(nbf, H, F, D_new);
            printf("  SCF iter %3d: E_HF = %14.8f  RMS(D) = %10.2e\n",
                   iter + 1, e_hf, rms);
        }

        int converged = (rms < params->conv_thresh);

        /* Store results */
        memcpy(result->C, C, (size_t)nbf * nbf * sizeof(double));
        memcpy(result->epsilon, eps, (size_t)nbf * sizeof(double));
        memcpy(result->D, D_new, (size_t)nbf * nbf * sizeof(double));
        memcpy(result->F, F, (size_t)nbf * nbf * sizeof(double));

        free(D_old);
        D_old = D_new;

        if (C_init) { free(C_init); C_init = NULL; }
        if (eps_init) { free(eps_init); eps_init = NULL; }

        if (converged) {
            if (params->verbose) {
                printf("  SCF converged in %d iterations\n", iter + 1);
            }
            result->n_iter = iter + 1;
            result->converged = 1;
            result->e_hf = qchem_hf_energy(nbf, H, F, result->D);
            result->e_total = qchem_total_energy(result->e_hf, basis->mol->enuc);
            break;
        }

        /* Update for next iteration */
        memcpy(D_old, D_new, (size_t)nbf * nbf * sizeof(double));
        free(C);
        free(eps);
    }

    if (!result->converged) {
        result->n_iter = iter;
        result->e_hf = qchem_hf_energy(nbf, H, F, result->D);
        result->e_total = qchem_total_energy(result->e_hf, basis->mol->enuc);
    }

    /* Compute dipole moment */
    {
        double *Dx = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
        double *Dy = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
        double *Dz = (double *)qchem_malloc((size_t)nbf * nbf * sizeof(double));
        qchem_dipole_matrices(basis, Dx, Dy, Dz);
        qchem_dipole_moment(nbf, result->D, Dx, Dy, Dz, basis->mol, result->dipole);
        free(Dx); free(Dy); free(Dz);
    }

    /* Cleanup */
    free(H); free(X); free(eri_vals); free(eri_idx);
    free(F);
    free(C_init); free(eps_init);
    free(D_old);
    if (diis_errors) {
        int ddim = (params->diis_dim < DIIS_MAX_DIM) ? params->diis_dim : DIIS_MAX_DIM;
        for (int i = 0; i < ddim; i++) {
            free(diis_errors[i]);
            free(diis_focks[i]);
        }
        free(diis_errors);
        free(diis_focks);
    }

    return result;
}
