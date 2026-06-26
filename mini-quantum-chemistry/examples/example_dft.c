/**
 * @file example_dft.c
 * @brief Kohn-Sham DFT calculation on N2
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "qchem_molecule.h"
#include "qchem_basis.h"
#include "qchem_integrals.h"
#include "qchem_scf.h"
#include "qchem_dft.h"

int main(void) {
    printf("=== N2 Kohn-Sham DFT / STO-3G ===\n\n");
    QCHEM_Molecule *n2 = qchem_build_n2();
    printf("Molecule: N2, R(NN)=2.074 Bohr\n");
    printf("Electrons: %d\n", qchem_number_of_electrons(n2));

    QCHEM_BasisSet *basis = qchem_basis_sto3g(n2);
    qchem_basis_build_maps(basis);
    printf("Basis: STO-3G, %d functions\n", basis->nbf);

    QCHEM_SCFParams params = qchem_scf_params_default();
    params.max_iter = 100;
    params.verbose = 1;

    printf("\n--- LDA (SVWN) ---\n");
    QCHEM_SCFResult *r_lda = qchem_dft_ks(basis, &params, QCHEM_XC_LDA, 5, 6);
    if (r_lda && r_lda->converged) {
        printf("LDA: E=%14.8f Hartree\n", r_lda->e_total);
        qchem_scf_result_free(r_lda);
    }

    printf("\n--- PBE ---\n");
    QCHEM_SCFResult *r_pbe = qchem_dft_ks(basis, &params, QCHEM_XC_PBE, 5, 6);
    if (r_pbe && r_pbe->converged) {
        printf("PBE: E=%14.8f Hartree\n", r_pbe->e_total);
        qchem_scf_result_free(r_pbe);
    }

    qchem_basis_free(basis);
    qchem_molecule_free(n2);
    return 0;
}
