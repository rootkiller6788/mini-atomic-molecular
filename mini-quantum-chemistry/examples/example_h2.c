/**
 * @file example_h2.c
 * @brief Hartree-Fock calculation on H2 molecule (canonical example)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "qchem_molecule.h"
#include "qchem_basis.h"
#include "qchem_integrals.h"
#include "qchem_scf.h"

int main(void) {
    printf("=== H2 Hartree-Fock / STO-3G ===\n\n");
    QCHEM_Molecule *h2 = qchem_build_h2();
    printf("Molecule: H2, R(HH)=1.401 Bohr\n");
    printf("Nuclear repulsion: %12.8f Hartree\n", qchem_nuclear_repulsion(h2));

    QCHEM_BasisSet *basis = qchem_basis_sto3g(h2);
    qchem_basis_build_maps(basis);
    printf("Basis: STO-3G, %d functions\n", basis->nbf);

    QCHEM_SCFParams params = qchem_scf_params_default();
    params.verbose = 1;
    params.max_iter = 50;

    QCHEM_SCFResult *result = qchem_scf_rhf(basis, &params, 1e-12);
    if (result && result->converged) {
        printf("\n=== Results ===\n");
        printf("SCF converged in %d iterations\n", result->n_iter);
        printf("E(HF)   = %14.8f Hartree\n", result->e_hf);
        printf("E(total)= %14.8f Hartree\n", result->e_total);
        printf("Orbital energies (Hartree):\n");
        for (int i = 0; i < basis->nbf && i < 10; i++) {
            printf("  MO %2d: %14.8f\n", i+1, result->epsilon[i]);
        }
        printf("Dipole moment: (%8.4f, %8.4f, %8.4f) Debye\n",
               result->dipole[0], result->dipole[1], result->dipole[2]);
        qchem_scf_result_free(result);
    } else {
        printf("SCF did not converge.\n");
    }

    qchem_basis_free(basis);
    qchem_molecule_free(h2);
    return 0;
}
