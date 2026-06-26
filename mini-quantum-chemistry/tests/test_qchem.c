/**
 * @file test_qchem.c
 * @brief Test suite for mini-quantum-chemistry library
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "qchem_molecule.h"
#include "qchem_basis.h"
#include "qchem_integrals.h"
#include "qchem_scf.h"
#include "qchem_correlation.h"
#include "qchem_dft.h"
#include "qchem_utils.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %-30s ... ", #name); } while(0)
#define PASS() do { tests_passed++; printf("PASSED\n"); } while(0)
#define CHECK(cond) do { if (!(cond)) { printf("FAILED at %s:%d: %s\n", __FILE__, __LINE__, #cond); return; } } while(0)

static void test_periodic_table(void) {
    TEST(periodic_table);
    CHECK(strcmp(qchem_element_symbol(1), "H") == 0);
    CHECK(strcmp(qchem_element_symbol(6), "C") == 0);
    CHECK(strcmp(qchem_element_symbol(8), "O") == 0);
    CHECK(qchem_valence_electrons(6) == 4);
    CHECK(qchem_valence_electrons(8) == 6);
    CHECK(fabs(qchem_atomic_mass(6) - 12.0107) < 0.1);
    PASS();
}

static void test_atom_molecule(void) {
    TEST(atom_molecule);
    QCHEM_Atom h = qchem_atom_init(1, 0.0, 0.0, 0.0);
    CHECK(h.Z == 1);
    QCHEM_Atom o = qchem_atom_init(8, 0.0, 0.0, 1.0);
    double d = qchem_atom_distance(&h, &o);
    CHECK(fabs(d - 1.0) < 1e-12);
    QCHEM_Molecule *h2 = qchem_build_h2();
    CHECK(h2 != NULL);
    CHECK(h2->natoms == 2);
    double enuc = qchem_nuclear_repulsion(h2);
    CHECK(enuc > 0.0);
    qchem_molecule_free(h2);
    PASS();
}

static void test_point_group(void) {
    TEST(point_group);
    QCHEM_Molecule *ch4 = qchem_build_ch4();
    const char *pg = qchem_point_group_detect(ch4);
    CHECK(strcmp(pg, "Td") == 0);
    qchem_molecule_free(ch4);
    PASS();
}

static void test_ncart(void) {
    TEST(ncart);
    CHECK(qchem_ncart(0) == 1);
    CHECK(qchem_ncart(1) == 3);
    CHECK(qchem_ncart(2) == 6);
    PASS();
}

static void test_gaussian_norm(void) {
    TEST(gaussian_norm);
    double n = qchem_gaussian_norm(1.0, 0, 0, 0);
    CHECK(n > 0.0);
    PASS();
}

static void test_basis_set(void) {
    TEST(basis_set);
    QCHEM_Molecule *h2 = qchem_build_h2();
    QCHEM_BasisSet *basis = qchem_basis_sto3g(h2);
    CHECK(basis != NULL);
    int nbf = qchem_basis_count_bf(basis);
    CHECK(nbf >= 2);
    qchem_basis_build_maps(basis);
    double *S = (double *)malloc((size_t)nbf * nbf * sizeof(double));
    qchem_overlap_matrix(basis, S);
    double diag_sum = 0.0;
    for (int i = 0; i < nbf; i++) diag_sum += S[i * nbf + i];
    CHECK(diag_sum > 0.0);
    free(S);
    qchem_basis_free(basis);
    qchem_molecule_free(h2);
    PASS();
}

static void test_boys_function(void) {
    TEST(boys_function);
    double f0 = qchem_boys_function(0, 0.0);
    CHECK(fabs(f0 - 1.0) < 1e-10);
    double f1 = qchem_boys_function(1, 0.0);
    CHECK(fabs(f1 - 1.0/3.0) < 1e-10);
    PASS();
}

static void test_one_electron(void) {
    TEST(one_electron);
    QCHEM_Molecule *h2 = qchem_build_h2();
    QCHEM_BasisSet *basis = qchem_basis_sto3g(h2);
    qchem_basis_build_maps(basis);
    int nbf = basis->nbf;
    double *H = (double *)malloc((size_t)nbf * nbf * sizeof(double));
    qchem_core_hamiltonian(basis, H);
    CHECK(H[0] != 0.0);
    free(H);
    qchem_basis_free(basis);
    qchem_molecule_free(h2);
    PASS();
}

static void test_eri(void) {
    TEST(eri);
    QCHEM_Molecule *he = qchem_build_he();
    QCHEM_BasisSet *basis = qchem_basis_sto3g(he);
    qchem_basis_build_maps(basis);
    int n_int;
    double *eri_vals;
    int *eri_idx;
    qchem_eri_tensor(basis, &n_int, &eri_vals, &eri_idx, 1e-12);
    CHECK(n_int > 0);
    free(eri_vals);
    free(eri_idx);
    qchem_basis_free(basis);
    qchem_molecule_free(he);
    PASS();
}

static void test_scf_rhf(void) {
    TEST(scf_rhf);
    QCHEM_Molecule *h2 = qchem_build_h2();
    QCHEM_BasisSet *basis = qchem_basis_sto3g(h2);
    qchem_basis_build_maps(basis);
    QCHEM_SCFParams params = qchem_scf_params_default();
    params.max_iter = 50;
    params.verbose = 0;
    QCHEM_SCFResult *result = qchem_scf_rhf(basis, &params, 1e-12);
    CHECK(result != NULL);
    if (result) {
        CHECK(result->e_hf < 0.0);
        CHECK(result->e_total < 0.0);
        qchem_scf_result_free(result);
    }
    qchem_basis_free(basis);
    qchem_molecule_free(h2);
    PASS();
}

static void test_correlation(void) {
    TEST(correlation);
    double e_hf = -1.0, e_exact = -1.1;
    double e_corr = qchem_correlation_energy(e_exact, e_hf);
    CHECK(fabs(e_corr + 0.1) < 1e-10);
    PASS();
}

static void test_xc_functionals(void) {
    TEST(xc_functionals);
    double rho = 0.1;
    double ex_lda = qchem_xc_lda_exchange(rho);
    CHECK(ex_lda < 0.0);
    double ec_vwn = qchem_xc_vwn_correlation(rho);
    CHECK(ec_vwn < 0.0);
    double ex_b88 = qchem_xc_b88_exchange(rho, 0.0);
    CHECK(ex_b88 < 0.0);
    double ex, ec;
    qchem_xc_pbe(rho, 0.0, &ex, &ec);
    CHECK(ex < 0.0);
    PASS();
}

static void test_linalg(void) {
    TEST(linalg);
    int n = 3;
    double *A = (double *)calloc((size_t)n * n, sizeof(double));
    A[0] = 4.0; A[1] = 1.0; A[2] = 2.0;
    A[3] = 1.0; A[4] = 3.0; A[5] = 0.0;
    A[6] = 2.0; A[7] = 0.0; A[8] = 2.0;
    double *V = (double *)malloc((size_t)n * n * sizeof(double));
    double *d = (double *)malloc((size_t)n * sizeof(double));
    int ret = qchem_jacobi_eigen(n, A, V, d, 100);
    CHECK(ret == 0);
    free(A); free(V); free(d);
    PASS();
}

static void test_molecule_factory(void) {
    TEST(molecule_factory);
    QCHEM_Molecule *h2o = qchem_build_h2o();
    CHECK(h2o->natoms == 3);
    qchem_molecule_free(h2o);
    QCHEM_Molecule *n2 = qchem_build_n2();
    CHECK(n2->natoms == 2);
    qchem_molecule_free(n2);
    PASS();
}

int main(void) {
    printf("=== mini-quantum-chemistry Test Suite ===\n\n");
    test_periodic_table();
    test_atom_molecule();
    test_point_group();
    test_ncart();
    test_gaussian_norm();
    test_basis_set();
    test_boys_function();
    test_one_electron();
    test_eri();
    test_scf_rhf();
    test_correlation();
    test_xc_functionals();
    test_linalg();
    test_molecule_factory();
    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
