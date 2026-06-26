/**
 * @file example_h2o.c
 * @brief Water molecule: RHF/STO-3G with dipole moment
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "qchem_molecule.h"
#include "qchem_basis.h"
#include "qchem_integrals.h"
#include "qchem_scf.h"

int main(void) {
    printf("=== H2O Hartree-Fock / STO-3G ===\n\n");
    QCHEM_Molecule *h2o = qchem_build_h2o();
    printf("Molecule: H2O\n");
    printf("Atoms: %d, Electrons: %d\n", h2o->natoms, qchem_number_of_electrons(h2o));
    printf("Point group: %s\n", qchem_point_group_detect(h2o));

    QCHEM_BasisSet *basis = qchem_basis_sto3g(h2o);
    qchem_basis_build_maps(basis);
    printf("Basis functions: %d\n", basis->nbf);

    QCHEM_SCFParams params = qchem_scf_params_default();
    params.verbose = 0;
    params.max_iter = 100;

    QCHEM_SCFResult *result = qchem_scf_rhf(basis, &params, 1e-12);
    if (result && result->converged) {
        printf("\n=== Results ===\n");
        printf("Iterations: %d\n", result->n_iter);
        printf("E(HF)    = %14.8f Hartree\n", result->e_hf);
        printf("E(total) = %14.8f Hartree\n", result->e_total);
        printf("Dipole: mu_x=%8.4f mu_y=%8.4f mu_z=%8.4f Debye\n",
               result->dipole[0], result->dipole[1], result->dipole[2]);
        double mu = sqrt(result->dipole[0]*result->dipole[0]
                        + result->dipole[1]*result->dipole[1]
                        + result->dipole[2]*result->dipole[2]);
        printf("|mu| = %8.4f Debye (exp: ~1.85 Debye)\n", mu);
        qchem_scf_result_free(result);
    }
    qchem_basis_free(basis);
    qchem_molecule_free(h2o);
    return 0;
}
