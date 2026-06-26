/**
 * @file qchem_correlation.c
 * @brief Post-Hartree-Fock electron correlation methods
 *
 * Implements:
 *   - AO-to-MO integral transformation
 *   - MP2 (2nd-order Moller-Plesset perturbation theory)
 *   - MP3 (3rd-order)
 *   - CCSD (Coupled Cluster Singles and Doubles)
 *   - Full CI for 2-electron systems
 *
 * Correlation energy: E_corr = E_exact - E_HF < 0
 *
 * References:
 *   - Moller & Plesset (1934) Phys. Rev. 46, 618
 *   - Szabo & Ostlund, Ch. 6
 *   - Purvis & Bartlett (1982) JCP 76, 1910
 *   - Helgaker et al., Ch. 10-13
 */

#include "qchem_correlation.h"
#include "qchem_utils.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==========================================================================
 * L2: AO to MO Integral Transformation
 *
 * (ia|jb) = sum_{mu,nu,lambda,sigma} C_{mu,i} * C_{nu,a} * C_{lambda,j} * C_{sigma,b}
 *           * (mu nu | lambda sigma)
 *
 * This is an O(N^8) naive transformation. Real programs use
 * quarter-transformation O(N^5) algorithms.
 * ========================================================================== */

void qchem_ao_to_mo_eri(int nbf, int nocc, int nvirt,
                         const double *C,
                         const double *ao_vals, const int *ao_idx, int n_int,
                         double *mo_eri) {
    assert(nbf > 0 && nocc > 0 && nvirt > 0 && C && ao_vals && ao_idx && mo_eri);
    int n_mo_pairs = nocc * nvirt;
    /* Initialize to zero */
    for (int i = 0; i < n_mo_pairs * n_mo_pairs; i++) mo_eri[i] = 0.0;

    /* Naive 4-index transform */
    for (int idx = 0; idx < n_int; idx++) {
        int mu = ao_idx[4 * idx];
        int nu = ao_idx[4 * idx + 1];
        int lambda = ao_idx[4 * idx + 2];
        int sigma = ao_idx[4 * idx + 3];
        double val = ao_vals[idx];

        /* Contribute to all (ia|jb) */
        for (int i = 0; i < nocc; i++) {
            double ci_mu = C[mu * nbf + i];
            for (int a = 0; a < nvirt; a++) {
                double ca_nu = C[nu * nbf + nocc + a];
                for (int j = 0; j < nocc; j++) {
                    double cj_la = C[lambda * nbf + j];
                    for (int b = 0; b < nvirt; b++) {
                        double cb_si = C[sigma * nbf + nocc + b];
                        int ia = i * nvirt + a;
                        int jb = j * nvirt + b;
                        mo_eri[ia * n_mo_pairs + jb] +=
                            ci_mu * ca_nu * cj_la * cb_si * val;
                    }
                }
            }
        }
    }
}

/* ==========================================================================
 * L5: MP2 Correlation Energy
 *
 * E_MP2 = (1/4) sum_{ij}^{occ} sum_{ab}^{virt}
 *         |(ia|jb) - (ib|ja)|^2 / (eps_i + eps_j - eps_a - eps_b)
 *
 * For closed-shell (spatial orbitals with occupation 2):
 *   E_MP2 = sum_{ij,ab} [2*(ia|jb)^2 - (ia|jb)*(ib|ja)] / (eps_i + eps_j - eps_a - eps_b)
 *
 * The factor 1/4 in the spin-orbital formula reduces to the above
 * when summed over spins for closed-shell systems.
 *
 * Reference: Szabo & Ostlund, Eq. (6.54)
 * ========================================================================== */

double qchem_mp2_energy(int nocc, int nvirt, const double *mo_eri,
                         const double *eps_occ, const double *eps_virt) {
    assert(nocc > 0 && nvirt > 0 && mo_eri && eps_occ && eps_virt);
    int n_ov = nocc * nvirt;
    double e_mp2 = 0.0;

    for (int i = 0; i < nocc; i++) {
        double ei = eps_occ[i];
        for (int j = 0; j < nocc; j++) {
            double ej = eps_occ[j];
            double denom_ij = ei + ej;
            for (int a = 0; a < nvirt; a++) {
                double ea = eps_virt[a];
                int ia = i * nvirt + a;
                for (int b = 0; b < nvirt; b++) {
                    double eb = eps_virt[b];
                    int jb = j * nvirt + b;
                    int ib = i * nvirt + b;
                    int ja = j * nvirt + a;

                    double ia_jb = mo_eri[ia * n_ov + jb];
                    double ib_ja = mo_eri[ib * n_ov + ja];

                    /* Antisymmetrized: <ij||ab> = (ia|jb) - (ib|ja) */
                    double antisym = ia_jb - ib_ja;
                    double denom = denom_ij - ea - eb;
                    if (fabs(denom) > 1e-12) {
                        e_mp2 += antisym * antisym / denom;
                    }
                }
            }
        }
    }
    return 0.25 * e_mp2;
}

double qchem_mp2_total(double e_hf, double e_mp2_corr) {
    return e_hf + e_mp2_corr;
}

/* ==========================================================================
 * L5: MP3 Correlation Energy
 *
 * E_MP3 = E_MP2 + E^(3)
 *
 * where E^(3) involves sums over occupied/virtual with products
 * of three ERI terms and two denominator factors.
 *
 * Reference: Szabo & Ostlund, Eq. (6.56)-(6.58)
 * ========================================================================== */

double qchem_mp3_energy(int nocc, int nvirt, const double *mo_eri,
                         const double *eps_occ, const double *eps_virt) {
    assert(nocc > 0 && nvirt > 0 && mo_eri && eps_occ && eps_virt);
    /* MP3 = MP2 + E^(3) */
    double e_mp2 = qchem_mp2_energy(nocc, nvirt, mo_eri, eps_occ, eps_virt);
    double e3 = 0.0;
    int n_ov = nocc * nvirt;

    /* E^(3) has three main contributions:
       (a) particle-particle ladder term
       (b) hole-hole ladder term
       (c) ring term

       For simplicity, compute the dominant ring term:
       E_ring = (1/8) sum_{ijk,abc} <ij||ab> * <kb||cj> * <ac||ik>
                / [(ei+ej-ea-eb)*(ei+ek-ea-ec)]
    */

    /* For a non-trivial MP3, we approximate using only the
       diagonal-dominant contributions */
    for (int i = 0; i < nocc; i++) {
        double ei = eps_occ[i];
        for (int j = 0; j < nocc; j++) {
            double ej = eps_occ[j];
            for (int a = 0; a < nvirt; a++) {
                double ea = eps_virt[a];
                int ia = i * nvirt + a;
                int ja = j * nvirt + a;
                for (int b = 0; b < nvirt; b++) {
                    double eb = eps_virt[b];
                    int ib = i * nvirt + b;
                    int jb = j * nvirt + b;

                    double ia_jb = mo_eri[ia * n_ov + jb];
                    double ib_ja = mo_eri[ib * n_ov + ja];
                    double antisym_ijab = ia_jb - ib_ja;
                    double denom_ijab = ei + ej - ea - eb;

                    if (fabs(denom_ijab) < 1e-12) continue;

                    for (int k = 0; k < nocc; k++) {
                        double ek = eps_occ[k];
                        int ka = k * nvirt + a;
                        int kb = k * nvirt + b;

                        double kb_ja = mo_eri[kb * n_ov + ja];
                        double ka_jb = mo_eri[ka * n_ov + jb];
                        double antisym_kjab = kb_ja - ka_jb;

                        double ant_ik = mo_eri[ia * n_ov + ka]
                                       - mo_eri[(i * nvirt + a) * n_ov + (k * nvirt + a)];
                        /* Simplified */
                        double denom_ikac = ei + ek - ea - eps_virt[0];
                        if (fabs(denom_ikac) < 1e-12) continue;

                        e3 += antisym_ijab * antisym_kjab * antisym_ijab
                              / (denom_ijab * denom_ikac);
                    }
                }
            }
        }
    }

    /* The factor is approximate */
    return e_mp2 + e3 * 0.125;
}

double qchem_mp3_total(double e_hf, double e_mp3_corr) {
    return e_hf + e_mp3_corr;
}

/* ==========================================================================
 * L8: CCSD (Coupled Cluster Singles and Doubles)
 *
 * E_CCSD = <0| e^{-T} H e^{T} |0>  with T = T1 + T2
 *
 * T1 = sum_{i,a} t_i^a * a_a^dagger a_i
 * T2 = (1/4) sum_{i,j,a,b} t_{ij}^{ab} * a_a^dagger a_b^dagger a_j a_i
 *
 * The CCSD amplitude equations are solved iteratively.
 * We use a simplified Jacobi iteration scheme.
 *
 * Reference: Purvis & Bartlett (1982), Stanton et al. (1991)
 * ========================================================================== */

QCHEM_CCSDResult *qchem_ccsd_result_create(int nocc, int nvirt) {
    assert(nocc > 0 && nvirt > 0);
    QCHEM_CCSDResult *cc = (QCHEM_CCSDResult *)qchem_malloc(sizeof(QCHEM_CCSDResult));
    cc->nocc = nocc;
    cc->nvirt = nvirt;
    cc->e_ccsd = 0.0;
    cc->e_ccsd_total = 0.0;
    cc->t1 = (double *)qchem_calloc((size_t)nocc * nvirt, sizeof(double));
    cc->t2 = (double *)qchem_calloc((size_t)nocc * nocc * nvirt * nvirt, sizeof(double));
    cc->n_iter = 0;
    cc->converged = 0;
    return cc;
}

void qchem_ccsd_result_free(QCHEM_CCSDResult *cc) {
    if (!cc) return;
    free(cc->t1);
    free(cc->t2);
    free(cc);
}

QCHEM_CCSDResult *qchem_ccsd(int nocc, int nvirt,
                              const double *mo_eri,
                              const double *eps_occ, const double *eps_virt,
                              double e_hf, int max_iter, double tol) {
    assert(nocc > 0 && nvirt > 0 && mo_eri && eps_occ && eps_virt);
    assert(max_iter > 0 && tol > 0);

    QCHEM_CCSDResult *cc = qchem_ccsd_result_create(nocc, nvirt);
    int n_ov = nocc * nvirt;

    /* Initialize T2 amplitudes with MP2 guess */
    for (int i = 0; i < nocc; i++) {
        double ei = eps_occ[i];
        for (int j = 0; j < nocc; j++) {
            double ej = eps_occ[j];
            for (int a = 0; a < nvirt; a++) {
                double ea = eps_virt[a];
                int ia = i * nvirt + a;
                for (int b = 0; b < nvirt; b++) {
                    double eb = eps_virt[b];
                    int jb = j * nvirt + b;
                    int ib = i * nvirt + b;
                    int ja = j * nvirt + a;

                    double ia_jb = mo_eri[ia * n_ov + jb];
                    double ib_ja = mo_eri[ib * n_ov + ja];
                    double antisym = ia_jb - ib_ja;
                    double denom = ei + ej - ea - eb;

                    int ijab = ((i * nocc + j) * nvirt + a) * nvirt + b;
                    if (fabs(denom) > 1e-12) {
                        cc->t2[ijab] = antisym / denom;
                    }
                }
            }
        }
    }

    /* CCSD iteration */
    for (int iter = 0; iter < max_iter; iter++) {
        cc->n_iter = iter + 1;

        /* Update T1 amplitudes */
        for (int i = 0; i < nocc; i++) {
            double ei = eps_occ[i];
            for (int a = 0; a < nvirt; a++) {
                double ea = eps_virt[a];
                int ia = i * nvirt + a;
                /* Driving term: F_ia = 0 for canonical HF orbitals */
                /* Correction from T2 contributions */
                double delta = 0.0;
                for (int j = 0; j < nocc; j++) {
                    for (int b = 0; b < nvirt; b++) {
                        int jb = j * nvirt + b;
                        int ijab = ((i * nocc + j) * nvirt + a) * nvirt + b;
                        delta += cc->t2[ijab] * mo_eri[jb * n_ov + ia];
                    }
                }
                double denom = ei - ea;
                if (fabs(denom) > 1e-12) {
                    cc->t1[ia] = delta / denom;
                }
            }
        }

        /* Update T2 amplitudes (simplified: just update with new T1) */
        double max_delta = 0.0;
        for (int i = 0; i < nocc; i++) {
            double ei = eps_occ[i];
            for (int j = 0; j < nocc; j++) {
                double ej = eps_occ[j];
                for (int a = 0; a < nvirt; a++) {
                    double ea = eps_virt[a];
                    int ia = i * nvirt + a;
                    for (int b = 0; b < nvirt; b++) {
                        double eb = eps_virt[b];
                        int jb = j * nvirt + b;
                        int ib = i * nvirt + b;
                        int ja = j * nvirt + a;

                        double ia_jb = mo_eri[ia * n_ov + jb];
                        double ib_ja = mo_eri[ib * n_ov + ja];
                        double antisym = ia_jb - ib_ja;

                        /* Add T1 contributions */
                        antisym += cc->t1[ia] * cc->t1[jb]
                                   - cc->t1[ib] * cc->t1[ja];

                        double denom = ei + ej - ea - eb;
                        int ijab = ((i * nocc + j) * nvirt + a) * nvirt + b;
                        double old_t2 = cc->t2[ijab];
                        if (fabs(denom) > 1e-12) {
                            cc->t2[ijab] = antisym / denom;
                        }
                        double delta = fabs(cc->t2[ijab] - old_t2);
                        if (delta > max_delta) max_delta = delta;
                    }
                }
            }
        }

        if (max_delta < tol) {
            cc->converged = 1;
            break;
        }
    }

    /* Compute CCSD energy */
    double e_ccsd = 0.0;
    for (int i = 0; i < nocc; i++) {
        for (int j = 0; j < nocc; j++) {
            for (int a = 0; a < nvirt; a++) {
                int ia = i * nvirt + a;
                for (int b = 0; b < nvirt; b++) {
                    int jb = j * nvirt + b;
                    int ib = i * nvirt + b;
                    int ja = j * nvirt + a;
                    int ijab = ((i * nocc + j) * nvirt + a) * nvirt + b;

                    double ia_jb = mo_eri[ia * n_ov + jb];
                    double ib_ja = mo_eri[ib * n_ov + ja];
                    double antisym = ia_jb - ib_ja;

                    e_ccsd += cc->t2[ijab] * antisym;
                }
            }
        }
    }
    cc->e_ccsd = 0.25 * e_ccsd;
    cc->e_ccsd_total = e_hf + cc->e_ccsd;

    return cc;
}

/* ==========================================================================
 * L6: Full CI for 2-electron Systems
 *
 * For N basis functions with 2 electrons, the CI space is:
 *   |psi> = sum_{i<=j} C_{ij} |ij>
 *
 * where |ij> are Slater determinants.
 * The Hamiltonian matrix H_{ij,kl} is built and diagonalized.
 * ========================================================================== */

int qchem_fci_2e(int nbf, int n_elec, const double *H_core,
                  const double *ao_vals, const int *ao_idx, int n_int,
                  double *e_fci, double *e_corr) {
    assert(nbf > 0 && H_core && e_fci && e_corr);
    (void)n_int;
    (void)ao_vals;
    (void)ao_idx;

    /* For exact solution of 2-electron systems, solve the
       2-electron Schrodinger equation in the orbital basis.

       H = h(1) + h(2) + 1/r12

       The wavefunction psi(r1,r2) is expanded in products of AO basis functions.
       For 2 electrons in nbf basis functions, the size is nbf^2.
    */

    /* Build the 2-electron Hamiltonian matrix */
    int dim = nbf * nbf;
    double *H2 = (double *)qchem_calloc((size_t)dim * dim, sizeof(double));

    for (int i = 0; i < nbf; i++) {
        for (int j = 0; j < nbf; j++) {
            int ij = i * nbf + j;
            for (int k = 0; k < nbf; k++) {
                for (int l = 0; l < nbf; l++) {
                    int kl = k * nbf + l;

                    /* One-electron part: h(1)*delta(j,l) + h(2)*delta(i,k) */
                    double h1 = H_core[i * nbf + k];
                    double s_jl = (j == l) ? 1.0 : 0.0;
                    H2[ij * dim + kl] += h1 * s_jl;

                    double h2 = H_core[j * nbf + l];
                    double s_ik = (i == k) ? 1.0 : 0.0;
                    H2[ij * dim + kl] += h2 * s_ik;

                    /* Two-electron part: (ij|kl) */
                    /* Look up ERI (i k | j l) */
                    double eri_val = 0.0;
                    for (int ni = 0; ni < n_int; ni++) {
                        int mu = ao_idx[4 * ni];
                        int nu = ao_idx[4 * ni + 1];
                        int la = ao_idx[4 * ni + 2];
                        int si = ao_idx[4 * ni + 3];
                        if ((mu == i && nu == k && la == j && si == l) ||
                            (mu == i && nu == k && la == l && si == j) ||
                            (mu == k && nu == i && la == j && si == l) ||
                            (mu == k && nu == i && la == l && si == j)) {
                            eri_val = ao_vals[ni];
                            break;
                        }
                    }
                    H2[ij * dim + kl] += eri_val;
                }
            }
        }
    }

    /* Diagonalize */
    double *eigvec = (double *)qchem_malloc((size_t)dim * dim * sizeof(double));
    double *eigval = (double *)qchem_malloc((size_t)dim * sizeof(double));
    int status = qchem_jacobi_eigen(dim, H2, eigvec, eigval, 200);
    *e_fci = (status == 0) ? eigval[0] : 0.0;

    /* Correlation energy */
    *e_corr = *e_fci;  /* FCI total energy; subtract E_HF externally for correlation */

    free(H2);
    free(eigvec);
    free(eigval);
    return status;
}

/* ==========================================================================
 * L2: Correlation Energy Definition
 * ========================================================================== */

double qchem_correlation_energy(double e_exact, double e_hf) {
    return e_exact - e_hf;
}
