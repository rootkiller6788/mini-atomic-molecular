/**
 * @file qchem_molecule.h
 * @brief Molecular geometry and atomic data structures for quantum chemistry
 *
 * References:
 *   - MIT 8.421 Atomic and Optical Physics I
 *   - Szabo & Ostlund, "Modern Quantum Chemistry" (1996)
 *   - Jensen, "Introduction to Computational Chemistry" (2017)
 */

#ifndef QCHEM_MOLECULE_H
#define QCHEM_MOLECULE_H

#include <stddef.h>

/* ==========================================================================
 * L1: Physical Constants (CODATA 2018)
 * ========================================================================== */

#define QCHEM_HBAR        1.054571817e-34
#define QCHEM_ME          9.1093837015e-31
#define QCHEM_E_CHARGE    1.602176634e-19
#define QCHEM_EPS0        8.8541878128e-12
#define QCHEM_BOHR        5.29177210903e-11
#define QCHEM_HARTREE     4.3597447222071e-18
#define QCHEM_NA          6.02214076e23
#define QCHEM_KB          1.380649e-23
#define QCHEM_C           2.99792458e8

/* ==========================================================================
 * L1: Periodic Table Data
 * ========================================================================== */

#define QCHEM_MAX_Z       118
#define QCHEM_NELEMENTS   118
#define QCHEM_SYMBOL_LEN  12

double qchem_atomic_mass(int Z);
const char *qchem_element_symbol(int Z);
double qchem_covalent_radius(int Z);
double qchem_vdw_radius(int Z);
int qchem_valence_electrons(int Z);
const char *qchem_ground_term_symbol(int Z);

/* ==========================================================================
 * L1: Atom Definition
 * ========================================================================== */

typedef struct {
    int    Z;
    double x, y, z;
    double charge;
    double mass;
    char   symbol[QCHEM_SYMBOL_LEN];
} QCHEM_Atom;

QCHEM_Atom qchem_atom_init(int Z, double x, double y, double z);
double qchem_atom_distance(const QCHEM_Atom *a, const QCHEM_Atom *b);

/* ==========================================================================
 * L1: Molecule Definition
 * ========================================================================== */

typedef struct {
    QCHEM_Atom *atoms;
    int         natoms;
    int         natoms_cap;
    int         charge;
    int         spin_mult;
    double      enuc;
    double      *coords;
    double      *mass_vec;
    int         *Z_vec;
} QCHEM_Molecule;

QCHEM_Molecule *qchem_molecule_create(int max_atoms);
void qchem_molecule_free(QCHEM_Molecule *mol);
int qchem_molecule_add_atom(QCHEM_Molecule *mol, int Z,
                             double x, double y, double z);
void qchem_molecule_set_state(QCHEM_Molecule *mol, int charge, int spin_mult);
double qchem_nuclear_repulsion(const QCHEM_Molecule *mol);
int qchem_number_of_electrons(const QCHEM_Molecule *mol);
QCHEM_Molecule *qchem_molecule_clone(const QCHEM_Molecule *mol);
void qchem_molecule_translate(QCHEM_Molecule *mol, double dx, double dy, double dz);
void qchem_center_of_mass(const QCHEM_Molecule *mol, double *cx, double *cy, double *cz);
void qchem_inertia_tensor(const QCHEM_Molecule *mol, double I[3][3]);
const char *qchem_point_group_detect(const QCHEM_Molecule *mol);
void qchem_molecule_print_xyz(const QCHEM_Molecule *mol);
QCHEM_Molecule *qchem_molecule_from_xyz(const char *filepath);
int qchem_molecule_to_xyz(const char *filepath, const QCHEM_Molecule *mol);
QCHEM_Molecule *qchem_build_h2(void);
QCHEM_Molecule *qchem_build_he(void);
QCHEM_Molecule *qchem_build_h2o(void);
QCHEM_Molecule *qchem_build_n2(void);
QCHEM_Molecule *qchem_build_ch4(void);
QCHEM_Molecule *qchem_build_nh3(void);

/* ==========================================================================
 * L1: Basis Shell Type
 * ========================================================================== */

typedef enum {
    QCHEM_SHELL_S = 0,
    QCHEM_SHELL_P = 1,
    QCHEM_SHELL_D = 2,
    QCHEM_SHELL_F = 3,
    QCHEM_SHELL_G = 4,
    QCHEM_SHELL_SP = -1
} QCHEM_ShellType;

int qchem_ncart(int l);

#endif /* QCHEM_MOLECULE_H */
