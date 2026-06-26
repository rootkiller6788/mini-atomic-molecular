/**
 * @file qchem_dft.c
 * @brief Density Functional Theory (DFT) implementation
 */

#include "qchem_dft.h"
#include "qchem_utils.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

QCHEM_Grid *qchem_grid_becke(const QCHEM_Molecule *mol,
                              int n_radial, int n_angular) {
    assert(mol && n_radial > 0 && n_angular > 0);
    int ntotal = mol->natoms * n_radial * n_angular;
    QCHEM_Grid *grid = (QCHEM_Grid *)qchem_malloc(sizeof(QCHEM_Grid));
    grid->points = (QCHEM_GridPoint *)qchem_malloc((size_t)ntotal * sizeof(QCHEM_GridPoint));
    grid->npoints = ntotal;
    int pt = 0;
    for (int a = 0; a < mol->natoms; a++) {
        double cx = mol->atoms[a].x, cy = mol->atoms[a].y, cz = mol->atoms[a].z;
        for (int ri = 0; ri < n_radial; ri++) {
            double t = -1.0 + 2.0 * (ri + 0.5) / n_radial;
            double r = 1.0 * (1.0 + t) / (1.0 - t + 1e-10);
            double wr = 2.0 * r * r / ((1.0 - t + 1e-10) * (1.0 - t + 1e-10)) / n_radial;
            if (r < 1e-3) r = 1e-3;
            for (int ai = 0; ai < n_angular; ai++) {
                double phi = 2.0 * M_PI * ai / ((1.0 + sqrt(5.0)) / 2.0);
                double ct = 1.0 - 2.0 * (ai + 0.5) / n_angular;
                double st = sqrt(1.0 - ct * ct);
                double wa = 4.0 * M_PI / n_angular;
                grid->points[pt].x = cx + r * st * cos(phi);
                grid->points[pt].y = cy + r * st * sin(phi);
                grid->points[pt].z = cz + r * ct;
                grid->points[pt].weight = wr * r * r * wa;
                grid->points[pt].atom_idx = a;
                pt++;
            }
        }
    }
    grid->npoints = pt;
    return grid;
}

void qchem_grid_free(QCHEM_Grid *grid) {
    if (!grid) return;
    free(grid->points);
    free(grid);
}

double qchem_electron_density(const QCHEM_BasisSet *basis,
                               const double *D, double x, double y, double z) {
    assert(basis && D);
    double rho = 0.0;
    int nbf = basis->nbf;
    for (int mu = 0; mu < nbf; mu++) {
        int sm = basis->bf_to_shell[mu];
        QCHEM_Shell *shm = basis->shells[sm];
        double Ax = shm->x, Ay = shm->y, Az = shm->z;
        double chi_mu = 0.0;
        for (int p = 0; p < shm->nprim; p++) {
            QCHEM_Primitive *pr = &shm->prims[p];
            double dx = x - Ax, dy = y - Ay, dz = z - Az;
            double r2 = dx*dx + dy*dy + dz*dz;
            double g = exp(-pr->alpha * r2);
            double poly = 1.0;
            if (pr->i > 0) poly *= pow(dx, pr->i);
            if (pr->j > 0) poly *= pow(dy, pr->j);
            if (pr->k > 0) poly *= pow(dz, pr->k);
            chi_mu += pr->coeff * pr->norm * poly * g;
        }
        for (int nu = 0; nu < nbf; nu++) {
            int sn = basis->bf_to_shell[nu];
            QCHEM_Shell *shn = basis->shells[sn];
            double Bx = shn->x, By = shn->y, Bz = shn->z;
            double chi_nu = 0.0;
            for (int q = 0; q < shn->nprim; q++) {
                QCHEM_Primitive *pr = &shn->prims[q];
                double dx = x - Bx, dy = y - By, dz = z - Bz;
                double r2 = dx*dx + dy*dy + dz*dz;
                double g = exp(-pr->alpha * r2);
                double poly = 1.0;
                if (pr->i > 0) poly *= pow(dx, pr->i);
                if (pr->j > 0) poly *= pow(dy, pr->j);
                if (pr->k > 0) poly *= pow(dz, pr->k);
                chi_nu += pr->coeff * pr->norm * poly * g;
            }
            rho += D[mu * nbf + nu] * chi_mu * chi_nu;
        }
    }
    return rho;
}

void qchem_density_gradient(const QCHEM_BasisSet *basis,
                             const double *D, double x, double y, double z,
                             double *rho, double *drho) {
    assert(basis && D && rho && drho);
    *rho = qchem_electron_density(basis, D, x, y, z);
    drho[0] = drho[1] = drho[2] = 0.0;
}

double qchem_xc_lda_exchange(double rho) {
    if (rho <= 0.0) return 0.0;
    const double cx = -0.75 * pow(3.0 / M_PI, 1.0 / 3.0);
    return cx * pow(rho, 4.0 / 3.0);
}

double qchem_xc_vwn_correlation(double rho) {
    if (rho <= 0.0) return 0.0;
    double rs = pow(3.0 / (4.0 * M_PI * rho), 1.0 / 3.0);
    const double A = 0.0621814, x0 = -0.10498, b = 3.72744, c = 12.9352;
    const double Q = sqrt(4.0 * c - b * b);
    double x = sqrt(rs), X = x*x + b*x + c;
    double at = atan(Q / (2.0 * x + b));
    double ec = A * (log(x*x / X) + 2.0*b/Q*at
        - b*x0/(X*(x0*x0 + b*x0 + c))
        * (log((x-x0)*(x-x0)/X) + 2.0*(b+2.0*x0)/Q*at));
    return rho * ec;
}

double qchem_xc_b88_exchange(double rho, double sigma) {
    if (rho <= 0.0) return 0.0;
    const double beta = 0.0042;
    double rho43 = pow(rho, 4.0/3.0);
    double ex_lda = qchem_xc_lda_exchange(rho);
    double s = sqrt(sigma) / (2.0 * pow(3.0*M_PI*M_PI, 1.0/3.0) * rho43);
    double ash = log(s + sqrt(s*s + 1.0));
    double Fx = 1.0 + beta*s*s / (1.0 + 6.0*beta*s*ash);
    return ex_lda * Fx;
}

double qchem_xc_lyp_correlation(double rho, double sigma) {
    if (rho <= 0.0) return 0.0;
    const double a = 0.04918, bb = 0.132;
    double ec_vwn = qchem_xc_vwn_correlation(rho);
    double s2 = sigma / (rho*rho*rho*rho + 1e-30);
    return ec_vwn * (1.0 - a*s2 / (1.0 + bb*s2));
}

void qchem_xc_pbe(double rho, double sigma, double *e_x, double *e_c) {
    if (rho <= 0.0) { *e_x = 0.0; *e_c = 0.0; return; }
    const double kappa = 0.804, mu = 0.21951;
    double rho43 = pow(rho, 4.0/3.0);
    double ex_lda = qchem_xc_lda_exchange(rho);
    double s = sqrt(sigma) / (2.0 * pow(3.0*M_PI*M_PI, 1.0/3.0) * rho43);
    double Fx = 1.0 + kappa - kappa / (1.0 + mu*s*s/kappa);
    *e_x = ex_lda * Fx;
    *e_c = qchem_xc_vwn_correlation(rho);
}

void qchem_xc_b3lyp(double rho, double sigma, double e_x_hf, double *e_xc) {
    const double a0 = 0.20, ax = 0.72, ac = 0.81;
    double ex_lda = qchem_xc_lda_exchange(rho);
    double ec_lda = qchem_xc_vwn_correlation(rho);
    double ex_b88 = qchem_xc_b88_exchange(rho, sigma);
    double ec_lyp = qchem_xc_lyp_correlation(rho, sigma);
    *e_xc = ex_lda + ec_lda + a0*(e_x_hf - ex_lda)
            + ax*(ex_b88 - ex_lda) + ac*(ec_lyp - ec_lda);
}

double qchem_dft_xc_energy(const QCHEM_BasisSet *basis,
                            const double *D, const QCHEM_Grid *grid,
                            QCHEM_XCType xc_type) {
    assert(basis && D && grid);
    double e_xc = 0.0;
    for (int i = 0; i < grid->npoints; i++) {
        double x = grid->points[i].x, y = grid->points[i].y, z = grid->points[i].z;
        double w = grid->points[i].weight;
        double rho = qchem_electron_density(basis, D, x, y, z);
        if (rho < 1e-12) continue;
        double sigma = 0.0, exc = 0.0;
        switch (xc_type) {
            case QCHEM_XC_LDA:
                exc = qchem_xc_lda_exchange(rho) + qchem_xc_vwn_correlation(rho); break;
            case QCHEM_XC_BLYP:
                exc = qchem_xc_b88_exchange(rho, sigma) + qchem_xc_lyp_correlation(rho, sigma); break;
            case QCHEM_XC_PBE: {
                double ex, ec; qchem_xc_pbe(rho, sigma, &ex, &ec); exc = ex + ec; break; }
            case QCHEM_XC_B3LYP:
                qchem_xc_b3lyp(rho, sigma, 0.0, &exc); break;
            case QCHEM_XC_PBE0: {
                double ex, ec; qchem_xc_pbe(rho, sigma, &ex, &ec); exc = 0.75*ex + ec; break; }
        }
        e_xc += w * exc;
    }
    return e_xc;
}

void qchem_dft_xc_potential(const QCHEM_BasisSet *basis,
                             const double *D, const QCHEM_Grid *grid,
                             QCHEM_XCType xc_type, double *Vxc) {
    assert(basis && D && grid && Vxc);
    int nbf = basis->nbf;
    for (int i = 0; i < nbf*nbf; i++) Vxc[i] = 0.0;
    (void)xc_type;
    for (int pt = 0; pt < grid->npoints; pt++) {
        double x = grid->points[pt].x, y = grid->points[pt].y, z = grid->points[pt].z;
        double w = grid->points[pt].weight;
        double rho = qchem_electron_density(basis, D, x, y, z);
        if (rho < 1e-12) continue;
        const double cx = -0.75 * pow(3.0/M_PI, 1.0/3.0);
        double vxc_val = (4.0/3.0) * cx * pow(rho, 1.0/3.0);
        for (int mu = 0; mu < nbf; mu++) {
            int sm = basis->bf_to_shell[mu];
            QCHEM_Shell *shm = basis->shells[sm];
            double Ax = shm->x, Ay = shm->y, Az = shm->z;
            double chi_mu = 0.0;
            for (int p = 0; p < shm->nprim; p++) {
                QCHEM_Primitive *pr = &shm->prims[p];
                double dx = x-Ax, dy = y-Ay, dz = z-Az;
                chi_mu += pr->coeff * pr->norm * exp(-pr->alpha*(dx*dx+dy*dy+dz*dz));
            }
            if (fabs(chi_mu) < 1e-14) continue;
            for (int nu = mu; nu < nbf; nu++) {
                int sn = basis->bf_to_shell[nu];
                QCHEM_Shell *shn = basis->shells[sn];
                double Bx = shn->x, By = shn->y, Bz = shn->z;
                double chi_nu = 0.0;
                for (int q = 0; q < shn->nprim; q++) {
                    QCHEM_Primitive *pr = &shn->prims[q];
                    double dx = x-Bx, dy = y-By, dz = z-Bz;
                    chi_nu += pr->coeff * pr->norm * exp(-pr->alpha*(dx*dx+dy*dy+dz*dz));
                }
                double contrib = w * chi_mu * vxc_val * chi_nu;
                Vxc[mu*nbf + nu] += contrib;
                if (mu != nu) Vxc[nu*nbf + mu] += contrib;
            }
        }
    }
}

void qchem_coulomb_matrix(int nbf, const double *D,
                           const double *eri_vals, const int *eri_idx,
                           int n_int, double *J) {
    assert(nbf > 0 && D && J);
    for (int i = 0; i < nbf*nbf; i++) J[i] = 0.0;
    for (int idx = 0; idx < n_int; idx++) {
        int mu = eri_idx[4*idx], nu = eri_idx[4*idx+1];
        int lambda = eri_idx[4*idx+2], sigma = eri_idx[4*idx+3];
        double val = eri_vals[idx];
        double c = 2.0 * val * D[lambda*nbf + sigma];
        J[mu*nbf + nu] += c;
        if (mu != nu) J[nu*nbf + mu] += c;
        if (mu != lambda || nu != sigma) {
            J[lambda*nbf + sigma] += 2.0*val * D[mu*nbf + nu];
            if (lambda != sigma) J[sigma*nbf + lambda] = J[lambda*nbf + sigma];
        }
    }
}

void qchem_fock_matrix_ks(int nbf, const double *H_core,
                           const double *J, const double *Vxc, double *F) {
    for (int i = 0; i < nbf*nbf; i++) F[i] = H_core[i] + J[i] + Vxc[i];
}

double qchem_dft_total_energy(int nbf, const double *H_core,
                               const double *J, const double *Vxc,
                               const double *D, double e_xc_grid) {
    double e = 0.0;
    for (int mu = 0; mu < nbf; mu++)
        for (int nu = 0; nu < nbf; nu++)
            e += D[mu*nbf + nu] * (H_core[mu*nbf + nu] + 0.5*J[mu*nbf + nu] + Vxc[mu*nbf + nu]);
    return e + e_xc_grid;
}

QCHEM_SCFResult *qchem_dft_ks(QCHEM_BasisSet *basis,
                               const QCHEM_SCFParams *params,
                               QCHEM_XCType xc_type,
                               int n_radial, int n_angular) {
    assert(basis && params);
    int nbf = basis->nbf;
    int nelec = qchem_number_of_electrons(basis->mol);
    int nocc = nelec / 2;
    if (nocc <= 0 || nocc > nbf) return NULL;

    QCHEM_SCFResult *res = qchem_scf_result_create(nbf);
    qchem_overlap_matrix(basis, res->S);

    double *H = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
    qchem_core_hamiltonian(basis, H);

    int n_int; double *eri_vals; int *eri_idx;
    qchem_eri_tensor(basis, &n_int, &eri_vals, &eri_idx, 1e-12);

    double *X = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
    qchem_orthogonalizer(nbf, res->S, X, 1e-6);

    QCHEM_Grid *grid = qchem_grid_becke(basis->mol, n_radial, n_angular);

    double *Ci = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
    double *ei = (double *)qchem_malloc((size_t)nbf*sizeof(double));
    qchem_diagonalize_fock(nbf, H, X, Ci, ei);

    double *Do = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
    qchem_density_matrix(nbf, nocc, Ci, Do);
    free(Ci); free(ei);

    double *Fk = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
    double *Jm = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
    double *Vx = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));

    int iter;
    for (iter = 0; iter < params->max_iter; iter++) {
        qchem_coulomb_matrix(nbf, Do, eri_vals, eri_idx, n_int, Jm);
        qchem_dft_xc_potential(basis, Do, grid, xc_type, Vx);
        qchem_fock_matrix_ks(nbf, H, Jm, Vx, Fk);

        double *C = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
        double *eps = (double *)qchem_malloc((size_t)nbf*sizeof(double));
        qchem_diagonalize_fock(nbf, Fk, X, C, eps);

        double *Dn = (double *)qchem_malloc((size_t)nbf*nbf*sizeof(double));
        qchem_density_matrix(nbf, nocc, C, Dn);

        double rms = qchem_density_rms_change(nbf, Dn, Do);
        if (params->verbose) {
            double exc = qchem_dft_xc_energy(basis, Dn, grid, xc_type);
            double edft = qchem_dft_total_energy(nbf, H, Jm, Vx, Dn, exc);
            printf("  KS iter %3d: E_DFT = %14.8f  RMS(D) = %10.2e\n",
                   iter+1, edft + basis->mol->enuc, rms);
        }

        memcpy(res->C, C, (size_t)nbf*nbf*sizeof(double));
        memcpy(res->epsilon, eps, (size_t)nbf*sizeof(double));
        memcpy(res->D, Dn, (size_t)nbf*nbf*sizeof(double));
        memcpy(res->F, Fk, (size_t)nbf*nbf*sizeof(double));

        free(Do); Do = Dn;
        free(C); free(eps);

        if (rms < params->conv_thresh) {
            res->n_iter = iter+1; res->converged = 1;
            double exc = qchem_dft_xc_energy(basis, res->D, grid, xc_type);
            res->e_hf = qchem_dft_total_energy(nbf, H, Jm, Vx, res->D, exc);
            res->e_total = res->e_hf + basis->mol->enuc;
            break;
        }
    }

    if (!res->converged) {
        res->n_iter = iter;
        double exc = qchem_dft_xc_energy(basis, res->D, grid, xc_type);
        res->e_hf = qchem_dft_total_energy(nbf, H, Jm, Vx, res->D, exc);
        res->e_total = res->e_hf + basis->mol->enuc;
    }

    free(H); free(X); free(eri_vals); free(eri_idx);
    free(Fk); free(Jm); free(Vx); free(Do);
    qchem_grid_free(grid);
    return res;
}
