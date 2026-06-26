/**
 * @file example_he.c
 * @brief Helium atom: RHF vs correlation energy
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
    printf("=== Helium Atom: RHF & Correlation ===\n\n");
    QCHEM_Molecule *he = qchem_build_he();
    printf("Molecule: He, R=0 (single atom)\n");

    QCHEM_BasisSet *basis = qchem_basis_631g(he);
    qchem_basis_build_maps(basis);
    printf("Basis: 6-31G, %d functions\n", basis->nbf);

    QCHEM_SCFParams params = qchem_scf_params_default();
    params.verbose = 0;
    params.max_iter = 100;

    QCHEM_SCFResult *result = qchem_scf_rhf(basis, &params, 1e-12);
    if (result && result->converged) {
        printf("E(HF)   = %14.8f Hartree\n", result->e_hf);
        printf("E(total)= %14.8f Hartree\n", result->e_total);
        /* Correlation energy for He should be ~0.04 Hartree */
        double e_corr = qchem_correlation_energy(-2.903724, result->e_total);
        printf("E_corr (est) = %12.8f Hartree\n", e_corr);
        qchem_scf_result_free(result);
    }
    qchem_basis_free(basis);
    qchem_molecule_free(he);
    return 0;
}
