/**
 * @file example_mp2.c
 * @brief MP2 correlation energy for H2
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "qchem_molecule.h"
#include "qchem_basis.h"
#include "qchem_integrals.h"
#include "qchem_scf.h"
#include "qchem_correlation.h"

int main(void) {
    printf("=== H2 MP2 Correlation Energy ===\n\n");
    QCHEM_Molecule *h2 = qchem_build_h2();

    QCHEM_BasisSet *basis = qchem_basis_sto3g(h2);
    qchem_basis_build_maps(basis);
    printf("Basis: STO-3G, nbf=%d\n", basis->nbf);

    /* Run HF first */
    QCHEM_SCFParams params = qchem_scf_params_default();
    params.verbose = 0;
    QCHEM_SCFResult *hf = qchem_scf_rhf(basis, &params, 1e-12);

    if (hf && hf->converged) {
        printf("E(HF) = %14.8f Hartree\n", hf->e_total);

        int nocc = qchem_number_of_electrons(h2) / 2;
        int nvirt = basis->nbf - nocc;
        printf("Occupied: %d, Virtual: %d\n", nocc, nvirt);

        if (nvirt > 0) {
            /* Get AO ERIs */
            int n_int;
            double *eri_vals;
            int *eri_idx;
            qchem_eri_tensor(basis, &n_int, &eri_vals, &eri_idx, 1e-12);

            /* Transform to MO basis */
            double *mo_eri = (double *)calloc(
                (size_t)nocc * nvirt * nocc * nvirt, sizeof(double));
            qchem_ao_to_mo_eri(basis->nbf, nocc, nvirt,
                               hf->C, eri_vals, eri_idx, n_int, mo_eri);

            /* Compute MP2 energy */
            double *eps_occ = (double *)malloc((size_t)nocc * sizeof(double));
            double *eps_virt = (double *)malloc((size_t)nvirt * sizeof(double));
            for (int i = 0; i < nocc; i++) eps_occ[i] = hf->epsilon[i];
            for (int a = 0; a < nvirt; a++) eps_virt[a] = hf->epsilon[nocc + a];

            double e_mp2 = qchem_mp2_energy(nocc, nvirt, mo_eri, eps_occ, eps_virt);
            printf("E(MP2 corr) = %14.8f Hartree\n", e_mp2);
            printf("E(MP2 total)= %14.8f Hartree\n", qchem_mp2_total(hf->e_total, e_mp2));

            free(mo_eri);
            free(eps_occ);
            free(eps_virt);
            free(eri_vals);
            free(eri_idx);
        }
        qchem_scf_result_free(hf);
    }
    qchem_basis_free(basis);
    qchem_molecule_free(h2);
    return 0;
}
