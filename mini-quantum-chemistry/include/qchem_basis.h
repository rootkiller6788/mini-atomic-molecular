/**
 * @file qchem_basis.h
 * @brief Gaussian basis set definitions for ab initio quantum chemistry
 *
 * Covers:
 *   - Primitive Cartesian Gaussian functions
 *   - Contracted shells (basis functions)
 *   - Standard basis set families: STO-nG, Pople, Dunning
 *   - Overlap matrix computation
 *
 * References:
 *   - Szabo & Ostlund, Ch. 3
 *   - Jensen, Ch. 5 "Basis Sets"
 *   - Hehre, Stewart & Pople (1969) JCP 51, 2657
 *   - Dunning (1989) JCP 90, 1007
 *   - Obara & Saika (1986) JCP 84, 3963
 */

#ifndef QCHEM_BASIS_H
#define QCHEM_BASIS_H

#include "qchem_molecule.h"

/* ==========================================================================
 * L1: Primitive Gaussian Function
 * ========================================================================== */

/**
 * @brief Single primitive Cartesian Gaussian function
 *
 * chi(r) = (x-X)^i * (y-Y)^j * (z-Z)^k * exp(-alpha * |r-R|^2)
 *
 * where i+j+k = l determines the angular momentum.
 * The normalization constant norm is precomputed so that
 * <chi | chi> = 1.
 */
typedef struct {
    double alpha;
    double coeff;
    int    i, j, k;
    int    l;
    double norm;
} QCHEM_Primitive;

double qchem_gaussian_norm(double alpha, int i, int j, int k);

/* ==========================================================================
 * L1: Contracted Gaussian Shell
 * ========================================================================== */

typedef struct {
    QCHEM_ShellType type;
    int             nprim;
    int             ncontr;
    QCHEM_Primitive *prims;
    double          *coeffs;
    double          x, y, z;
    int             atom_idx;
} QCHEM_Shell;

QCHEM_Shell *qchem_shell_create(QCHEM_ShellType type, int nprim,
                                 double x, double y, double z);
void qchem_shell_free(QCHEM_Shell *shell);
void qchem_shell_set_primitive(QCHEM_Shell *shell, int idx,
                                double alpha, double coeff, int i, int j, int k);

/* ==========================================================================
 * L1: Basis Set
 * ========================================================================== */

typedef struct {
    QCHEM_Shell   **shells;
    int             nshells;
    int             nbf;
    int            *shell_to_bf;
    int            *bf_to_atom;
    int            *bf_to_l;
    int            *bf_to_shell;
    QCHEM_Molecule *mol;
    char            name[64];
} QCHEM_BasisSet;

QCHEM_BasisSet *qchem_basis_create(QCHEM_Molecule *mol, const char *name);
void qchem_basis_free(QCHEM_BasisSet *basis);
int qchem_basis_add_shell(QCHEM_BasisSet *basis, QCHEM_Shell *shell);
void qchem_basis_build_maps(QCHEM_BasisSet *basis);
int qchem_basis_count_bf(QCHEM_BasisSet *basis);

/* ==========================================================================
 * L2: Standard Basis Set Factories
 * ========================================================================== */

QCHEM_BasisSet *qchem_basis_sto3g(QCHEM_Molecule *mol);
QCHEM_BasisSet *qchem_basis_321g(QCHEM_Molecule *mol);
QCHEM_BasisSet *qchem_basis_631g(QCHEM_Molecule *mol);
QCHEM_BasisSet *qchem_basis_631gs(QCHEM_Molecule *mol);
QCHEM_BasisSet *qchem_basis_631gss(QCHEM_Molecule *mol);
QCHEM_BasisSet *qchem_basis_ccpvdz(QCHEM_Molecule *mol);

int qchem_sto3g_params(int Z, int shell_type, double *alpha, double *coeff);
int qchem_631g_params(int Z, int shell_type, int is_valence_outer,
                       double *alpha, double *coeff);

/* ==========================================================================
 * L4: Overlap Integrals
 * ========================================================================== */

double qchem_overlap_primitive(const QCHEM_Primitive *a,
                                const QCHEM_Primitive *b,
                                double Ax, double Ay, double Az,
                                double Bx, double By, double Bz);
void qchem_overlap_matrix(QCHEM_BasisSet *basis, double *S);

#endif /* QCHEM_BASIS_H */
