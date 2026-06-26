/**
 * @file qchem_molecule.c
 * @brief Periodic table data, atom/molecule construction, XYZ I/O
 *
 * Contains the complete periodic table database (masses, radii,
 * valence electrons, ground term symbols) and routines for
 * molecular geometry manipulation.
 *
 * References:
 *   - CRC Handbook of Chemistry and Physics (2024)
 *   - NIST Atomic Spectra Database
 *   - Szabo & Ostlund, Ch. 2
 */

#include "qchem_molecule.h"
#include "qchem_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Case-insensitive string comparison (replacement for strcasecmp) */
static int strcasecmp_local(const char *a, const char *b) {
    while (*a && *b) {
        char ca = (*a >= 'A' && *a <= 'Z') ? (*a + 32) : *a;
        char cb = (*b >= 'A' && *b <= 'Z') ? (*b + 32) : *b;
        if (ca != cb) return (int)ca - (int)cb;
        a++; b++;
    }
    return (int)(*a - *b);
}

/* ==========================================================================
 * L1: Periodic Table Data
 * ========================================================================== */

/** Element data structure (internal) */
typedef struct {
    int    Z;
    char   symbol[QCHEM_SYMBOL_LEN];
    double mass;
    double cov_radius;
    double vdw_radius;
    int    valence;
    const char *term_symbol;
} ElementData;

/**
 * Complete periodic table: Z=1 (H) through Z=118 (Og).
 * Masses from IUPAC 2021; radii from Pyykko (2012) and Bondi (1964);
 * term symbols from NIST.
 */
static const ElementData periodic_table[QCHEM_NELEMENTS + 1] = {
    {0, "X", 0.0, 0.0, 0.0, 0, "0S"},
    {1, "H", 1.00794, 0.604, 2.267, 1, "2S_1/2"},
    {2, "He", 4.002602, 0.529, 2.645, 2, "1S_0"},
    {3, "Li", 6.941, 2.418, 3.439, 1, "2S_1/2"},
    {4, "Be", 9.012182, 1.814, 2.891, 2, "1S_0"},
    {5, "B", 10.811, 1.587, 3.628, 3, "2P_1/2"},
    {6, "C", 12.0107, 1.436, 3.212, 4, "3P_0"},
    {7, "N", 14.0067, 1.361, 2.929, 5, "4S_3/2"},
    {8, "O", 15.9994, 1.285, 2.872, 6, "3P_2"},
    {9, "F", 18.9984032, 1.209, 2.777, 7, "2P_3/2"},
    {10, "Ne", 20.1797, 1.134, 2.910, 8, "1S_0"},
    {11, "Na", 22.98977, 2.929, 4.292, 1, "2S_1/2"},
    {12, "Mg", 24.3050, 2.645, 3.269, 2, "1S_0"},
    {13, "Al", 26.98154, 2.456, 3.477, 3, "2P_1/2"},
    {14, "Si", 28.0855, 2.154, 3.968, 4, "3P_0"},
    {15, "P", 30.97376, 2.078, 3.401, 5, "4S_3/2"},
    {16, "S", 32.065, 2.002, 3.401, 6, "3P_2"},
    {17, "Cl", 35.453, 1.927, 3.307, 7, "2P_3/2"},
    {18, "Ar", 39.948, 1.852, 3.552, 8, "1S_0"},
    /* Transition metals and beyond use approximate values */
    {19, "K", 39.0983, 3.721, 5.197, 1, "2S_1/2"},
    {20, "Ca", 40.078, 3.326, 4.366, 2, "1S_0"},
    {21, "Sc", 44.95591, 2.721, 3.987, 3, "2D_3/2"},
    {22, "Ti", 47.867, 2.494, 3.798, 4, "3F_2"},
    {23, "V", 50.9415, 2.380, 3.722, 5, "4F_3/2"},
    {24, "Cr", 51.9961, 2.267, 3.590, 6, "7S_3"},
    {25, "Mn", 54.93804, 2.267, 3.590, 7, "6S_5/2"},
    {26, "Fe", 55.845, 2.078, 3.533, 8, "5D_4"},
    {27, "Co", 58.93320, 2.002, 3.514, 9, "4F_9/2"},
    {28, "Ni", 58.6934, 1.927, 3.439, 10, "3F_4"},
    {29, "Cu", 63.546, 2.267, 3.533, 11, "2S_1/2"},
    {30, "Zn", 65.38, 2.229, 3.533, 12, "1S_0"},
    {31, "Ga", 69.723, 2.305, 3.854, 3, "2P_1/2"},
    {32, "Ge", 72.64, 2.191, 3.987, 4, "3P_0"},
    {33, "As", 74.92160, 2.116, 3.495, 5, "4S_3/2"},
    {34, "Se", 78.96, 2.040, 3.590, 6, "3P_2"},
    {35, "Br", 79.904, 1.965, 3.495, 7, "2P_3/2"},
    {36, "Kr", 83.798, 1.889, 3.817, 8, "1S_0"},
    /* Elements 37-118: use approximate data */
    {37, "Rb", 85.4678, 4.158, 5.727, 1, "2S_1/2"},
    {38, "Sr", 87.62, 3.647, 4.725, 2, "1S_0"},
    {39, "Y", 88.90584, 3.042, 4.252, 3, "2D_3/2"},
    {40, "Zr", 91.224, 2.796, 4.044, 4, "3F_2"},
    {41, "Nb", 92.90637, 2.683, 4.025, 5, "6D_1/2"},
    {42, "Mo", 95.95, 2.570, 3.949, 6, "7S_3"},
    {43, "Tc", 98.0, 2.456, 3.873, 7, "6S_5/2"},
    {44, "Ru", 101.07, 2.343, 3.798, 8, "5F_5"},
    {45, "Rh", 102.90550, 2.267, 3.741, 9, "4F_9/2"},
    {46, "Pd", 106.42, 2.154, 3.571, 10, "1S_0"},
    {47, "Ag", 107.8682, 2.494, 3.817, 11, "2S_1/2"},
    {48, "Cd", 112.414, 2.456, 3.893, 12, "1S_0"},
    {49, "In", 114.818, 2.683, 4.120, 3, "2P_1/2"},
    {50, "Sn", 118.710, 2.570, 4.101, 4, "3P_0"},
    {51, "Sb", 121.760, 2.494, 4.044, 5, "4S_3/2"},
    {52, "Te", 127.60, 2.380, 3.911, 6, "3P_2"},
    {53, "I", 126.90447, 2.305, 3.741, 7, "2P_3/2"},
    {54, "Xe", 131.293, 2.191, 4.082, 8, "1S_0"},
    {55, "Cs", 132.90545, 4.536, 6.314, 1, "2S_1/2"},
    {56, "Ba", 137.327, 3.911, 5.349, 2, "1S_0"},
    /* Lanthanides 57-71 */
    {57, "La", 138.9055, 3.175, 4.593, 3, "2D_3/2"},
    {58, "Ce", 140.116, 3.061, 4.536, 4, "1G_4"},
    {59, "Pr", 140.90766, 2.985, 4.479, 5, "4I_9/2"},
    {60, "Nd", 144.242, 2.910, 4.423, 6, "5I_4"},
    {61, "Pm", 145.0, 2.834, 4.366, 7, "6H_5/2"},
    {62, "Sm", 150.36, 2.759, 4.309, 8, "7F_0"},
    {63, "Eu", 151.964, 2.721, 4.290, 9, "8S_7/2"},
    {64, "Gd", 157.25, 2.645, 4.233, 10, "9D_2"},
    {65, "Tb", 158.92535, 2.570, 4.176, 11, "6H_15/2"},
    {66, "Dy", 162.500, 2.532, 4.120, 12, "5I_8"},
    {67, "Ho", 164.93033, 2.456, 4.063, 13, "4I_15/2"},
    {68, "Er", 167.259, 2.418, 4.006, 14, "3H_6"},
    {69, "Tm", 168.93422, 2.343, 3.949, 15, "2F_7/2"},
    {70, "Yb", 173.045, 2.305, 3.911, 16, "1S_0"},
    {71, "Lu", 174.9668, 2.267, 3.854, 3, "2D_3/2"},
    /* 5d transition metals */
    {72, "Hf", 178.49, 2.532, 3.987, 4, "3F_2"},
    {73, "Ta", 180.94788, 2.456, 3.949, 5, "4F_3/2"},
    {74, "W", 183.84, 2.380, 3.893, 6, "5D_0"},
    {75, "Re", 186.207, 2.305, 3.836, 7, "6S_5/2"},
    {76, "Os", 190.23, 2.267, 3.779, 8, "5D_4"},
    {77, "Ir", 192.217, 2.191, 3.722, 9, "4F_9/2"},
    {78, "Pt", 195.084, 2.154, 3.703, 10, "3D_3"},
    {79, "Au", 196.96657, 2.343, 3.685, 11, "2S_1/2"},
    {80, "Hg", 200.59, 2.267, 3.760, 12, "1S_0"},
    {81, "Tl", 204.3833, 2.796, 4.195, 3, "2P_1/2"},
    {82, "Pb", 207.2, 2.721, 4.101, 4, "3P_0"},
    {83, "Bi", 208.98040, 2.645, 4.063, 5, "4S_3/2"},
    {84, "Po", 209.0, 2.570, 4.044, 6, "3P_2"},
    {85, "At", 210.0, 2.494, 4.006, 7, "2P_3/2"},
    {86, "Rn", 222.0, 2.418, 4.157, 8, "1S_0"},
    {87, "Fr", 223.0, 4.914, 6.579, 1, "2S_1/2"},
    {88, "Ra", 226.0, 4.158, 5.425, 2, "1S_0"},
    /* Actinides 89-103 */
    {89, "Ac", 227.0, 3.288, 4.668, 3, "2D_3/2"},
    {90, "Th", 232.03806, 3.175, 4.574, 4, "3F_2"},
    {91, "Pa", 231.03588, 3.061, 4.536, 5, "4K_11/2"},
    {92, "U", 238.02891, 2.985, 4.479, 6, "5L_6"},
    {93, "Np", 237.0, 2.910, 4.423, 7, "6L_11/2"},
    {94, "Pu", 244.0, 2.834, 4.366, 8, "7F_0"},
    {95, "Am", 243.0, 2.759, 4.347, 9, "8S_7/2"},
    {96, "Cm", 247.0, 2.721, 4.290, 10, "9D_2"},
    {97, "Bk", 247.0, 2.645, 4.233, 11, "8H_17/2"},
    {98, "Cf", 251.0, 2.570, 4.176, 12, "5I_8"},
    {99, "Es", 252.0, 2.532, 4.120, 13, "4I_15/2"},
    {100, "Fm", 257.0, 2.456, 4.063, 14, "3H_6"},
    {101, "Md", 258.0, 2.418, 4.006, 15, "2F_7/2"},
    {102, "No", 259.0, 2.343, 3.949, 16, "1S_0"},
    {103, "Lr", 262.0, 2.305, 3.911, 3, "2P_1/2"},
    /* Super-heavy elements 104-118 */
    {104, "Rf", 267.0, 2.267, 3.873, 4, "3F_2"},
    {105, "Db", 268.0, 2.229, 3.836, 5, "4F_3/2"},
    {106, "Sg", 269.0, 2.191, 3.798, 6, "5D_0"},
    {107, "Bh", 270.0, 2.154, 3.760, 7, "6S_5/2"},
    {108, "Hs", 270.0, 2.116, 3.722, 8, "5D_4"},
    {109, "Mt", 278.0, 2.078, 3.685, 9, "4F_9/2"},
    {110, "Ds", 281.0, 2.040, 3.647, 10, "3D_3"},
    {111, "Rg", 282.0, 2.002, 3.609, 11, "2S_1/2"},
    {112, "Cn", 285.0, 1.965, 3.571, 12, "1S_0"},
    {113, "Nh", 286.0, 2.570, 3.930, 3, "2P_1/2"},
    {114, "Fl", 289.0, 2.494, 3.893, 4, "3P_0"},
    {115, "Mc", 290.0, 2.418, 3.854, 5, "4S_3/2"},
    {116, "Lv", 293.0, 2.343, 3.817, 6, "3P_2"},
    {117, "Ts", 294.0, 2.267, 3.779, 7, "2P_3/2"},
    {118, "Og", 294.0, 2.191, 3.741, 8, "1S_0"},
};

/* ==========================================================================
 * L1: Periodic Table Query Functions
 * ========================================================================== */

double qchem_atomic_mass(int Z) {
    if (Z < 0 || Z > QCHEM_MAX_Z) return 0.0;
    return periodic_table[Z].mass;
}

const char *qchem_element_symbol(int Z) {
    if (Z < 0 || Z > QCHEM_MAX_Z) return "??";
    return periodic_table[Z].symbol;
}

double qchem_covalent_radius(int Z) {
    if (Z < 0 || Z > QCHEM_MAX_Z) return 0.0;
    return periodic_table[Z].cov_radius;
}

double qchem_vdw_radius(int Z) {
    if (Z < 0 || Z > QCHEM_MAX_Z) return 0.0;
    return periodic_table[Z].vdw_radius;
}

int qchem_valence_electrons(int Z) {
    if (Z < 0 || Z > QCHEM_MAX_Z) return 0;
    return periodic_table[Z].valence;
}

const char *qchem_ground_term_symbol(int Z) {
    if (Z < 0 || Z > QCHEM_MAX_Z) return "??";
    return periodic_table[Z].term_symbol;
}

/* ==========================================================================
 * L1: Atom Functions
 * ========================================================================== */

QCHEM_Atom qchem_atom_init(int Z, double x, double y, double z) {
    assert(Z >= 0 && Z <= QCHEM_MAX_Z);
    QCHEM_Atom atom;
    atom.Z = Z;
    atom.x = x;
    atom.y = y;
    atom.z = z;
    atom.charge = (double)Z;
    atom.mass = (Z > 0) ? periodic_table[Z].mass : 0.0;
    strncpy(atom.symbol, periodic_table[Z].symbol, QCHEM_SYMBOL_LEN - 1);
    atom.symbol[QCHEM_SYMBOL_LEN - 1] = '\0';
    return atom;
}

double qchem_atom_distance(const QCHEM_Atom *a, const QCHEM_Atom *b) {
    assert(a && b);
    double dx = a->x - b->x;
    double dy = a->y - b->y;
    double dz = a->z - b->z;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

/* ==========================================================================
 * L1: Molecule Functions
 * ========================================================================== */

QCHEM_Molecule *qchem_molecule_create(int max_atoms) {
    assert(max_atoms > 0);
    QCHEM_Molecule *mol = (QCHEM_Molecule *)qchem_malloc(sizeof(QCHEM_Molecule));
    mol->atoms = (QCHEM_Atom *)qchem_malloc((size_t)max_atoms * sizeof(QCHEM_Atom));
    mol->natoms = 0;
    mol->natoms_cap = max_atoms;
    mol->charge = 0;
    mol->spin_mult = 1;
    mol->enuc = 0.0;
    mol->coords = (double *)qchem_malloc((size_t)max_atoms * 3 * sizeof(double));
    mol->mass_vec = (double *)qchem_malloc((size_t)max_atoms * sizeof(double));
    mol->Z_vec = (int *)qchem_malloc((size_t)max_atoms * sizeof(int));
    return mol;
}

void qchem_molecule_free(QCHEM_Molecule *mol) {
    if (!mol) return;
    free(mol->atoms);
    free(mol->coords);
    free(mol->mass_vec);
    free(mol->Z_vec);
    free(mol);
}

int qchem_molecule_add_atom(QCHEM_Molecule *mol, int Z,
                             double x, double y, double z) {
    assert(mol);
    if (mol->natoms >= mol->natoms_cap) return -1;
    int idx = mol->natoms;
    mol->atoms[idx] = qchem_atom_init(Z, x, y, z);
    mol->coords[3 * idx]     = x;
    mol->coords[3 * idx + 1] = y;
    mol->coords[3 * idx + 2] = z;
    mol->mass_vec[idx] = mol->atoms[idx].mass;
    mol->Z_vec[idx] = Z;
    mol->natoms++;
    /* Update nuclear repulsion incrementally */
    /* Actually recompute is simpler and more reliable */
    mol->enuc = 0.0;
    return 0;
}

void qchem_molecule_set_state(QCHEM_Molecule *mol, int charge, int spin_mult) {
    assert(mol);
    mol->charge = charge;
    mol->spin_mult = spin_mult;
}

double qchem_nuclear_repulsion(const QCHEM_Molecule *mol) {
    assert(mol);
    double e_nuc = 0.0;
    for (int i = 0; i < mol->natoms; i++) {
        for (int j = i + 1; j < mol->natoms; j++) {
            double r = qchem_atom_distance(&mol->atoms[i], &mol->atoms[j]);
            if (r < 1e-12) continue;  /* avoid division by zero */
            e_nuc += (double)(mol->Z_vec[i] * mol->Z_vec[j]) / r;
        }
    }
    return e_nuc;
}

int qchem_number_of_electrons(const QCHEM_Molecule *mol) {
    assert(mol);
    int ne = 0;
    for (int i = 0; i < mol->natoms; i++) {
        ne += mol->Z_vec[i];
    }
    ne -= mol->charge;
    return ne;
}

QCHEM_Molecule *qchem_molecule_clone(const QCHEM_Molecule *mol) {
    assert(mol);
    QCHEM_Molecule *new_mol = qchem_molecule_create(mol->natoms_cap);
    memcpy(new_mol->atoms, mol->atoms, (size_t)mol->natoms * sizeof(QCHEM_Atom));
    new_mol->natoms = mol->natoms;
    new_mol->charge = mol->charge;
    new_mol->spin_mult = mol->spin_mult;
    new_mol->enuc = mol->enuc;
    memcpy(new_mol->coords, mol->coords, (size_t)mol->natoms * 3 * sizeof(double));
    memcpy(new_mol->mass_vec, mol->mass_vec, (size_t)mol->natoms * sizeof(double));
    memcpy(new_mol->Z_vec, mol->Z_vec, (size_t)mol->natoms * sizeof(int));
    return new_mol;
}

void qchem_molecule_translate(QCHEM_Molecule *mol, double dx, double dy, double dz) {
    assert(mol);
    for (int i = 0; i < mol->natoms; i++) {
        mol->atoms[i].x += dx;
        mol->atoms[i].y += dy;
        mol->atoms[i].z += dz;
        mol->coords[3 * i]     = mol->atoms[i].x;
        mol->coords[3 * i + 1] = mol->atoms[i].y;
        mol->coords[3 * i + 2] = mol->atoms[i].z;
    }
}

void qchem_center_of_mass(const QCHEM_Molecule *mol, double *cx, double *cy, double *cz) {
    assert(mol);
    double total_mass = 0.0;
    *cx = *cy = *cz = 0.0;
    for (int i = 0; i < mol->natoms; i++) {
        double m = mol->mass_vec[i];
        if (m <= 0.0) m = 1.0;  /* default mass for ghost */
        *cx += m * mol->atoms[i].x;
        *cy += m * mol->atoms[i].y;
        *cz += m * mol->atoms[i].z;
        total_mass += m;
    }
    if (total_mass > 0.0) {
        *cx /= total_mass;
        *cy /= total_mass;
        *cz /= total_mass;
    }
}

void qchem_inertia_tensor(const QCHEM_Molecule *mol, double I[3][3]) {
    assert(mol);
    double cx, cy, cz;
    qchem_center_of_mass(mol, &cx, &cy, &cz);
    /* Initialize to zero */
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            I[i][j] = 0.0;
    for (int a = 0; a < mol->natoms; a++) {
        double m = mol->mass_vec[a];
        if (m <= 0.0) m = 1.0;
        double x = mol->atoms[a].x - cx;
        double y = mol->atoms[a].y - cy;
        double z = mol->atoms[a].z - cz;
        I[0][0] += m * (y * y + z * z);
        I[1][1] += m * (x * x + z * z);
        I[2][2] += m * (x * x + y * y);
        I[0][1] -= m * x * y;
        I[0][2] -= m * x * z;
        I[1][2] -= m * y * z;
    }
    I[1][0] = I[0][1];
    I[2][0] = I[0][2];
    I[2][1] = I[1][2];
}

/* ==========================================================================
 * L1: Point Group Detection (simplified)
 * ========================================================================== */

const char *qchem_point_group_detect(const QCHEM_Molecule *mol) {
    assert(mol);
    int natoms = mol->natoms;
    if (natoms == 0) return "C1";
    if (natoms == 1) return "Kh";  /* Atom: spherical symmetry */

    /* Check for diatomics */
    if (natoms == 2) {
        /* Homonuclear? */
        if (mol->Z_vec[0] == mol->Z_vec[1]) return "Dinfh";
        else return "Cinfv";
    }

    /* Check for center of inversion (crude test) */
    double cx, cy, cz;
    qchem_center_of_mass(mol, &cx, &cy, &cz);
    int has_inversion = 1;
    double tol = 0.1;  /* Bohr */
    for (int i = 0; i < natoms && has_inversion; i++) {
        double rx = mol->atoms[i].x - cx;
        double ry = mol->atoms[i].y - cy;
        double rz = mol->atoms[i].z - cz;
        int found = 0;
        for (int j = 0; j < natoms; j++) {
            if (mol->Z_vec[i] != mol->Z_vec[j]) continue;
            double sx = mol->atoms[j].x - cx;
            double sy = mol->atoms[j].y - cy;
            double sz = mol->atoms[j].z - cz;
            if (fabs(rx + sx) < tol && fabs(ry + sy) < tol && fabs(rz + sz) < tol) {
                found = 1;
                break;
            }
        }
        if (!found) { has_inversion = 0; break; }
    }
    /* Check for Td (tetrahedral, no inversion center) */
    if (natoms == 5) {
        /* Central atom + 4 identical ligands = Td */
        int central_Z = mol->Z_vec[0];
        int all_same = 1;
        for (int i = 1; i < natoms; i++) {
            if (mol->Z_vec[i] != mol->Z_vec[1]) { all_same = 0; break; }
        }
        if (all_same) return "Td";
    }

    if (has_inversion) {
        if (natoms == 7) return "Oh";    /* octahedral */
        return "Ci";
    }

    /* Check for C2v (example: H2O) */
    if (natoms == 3) {
        /* Central atom + 2 identical = C2v */
        if (mol->Z_vec[1] == mol->Z_vec[2]) return "C2v";
    }

    /* Default: no symmetry detected */
    return "C1";
}

/* ==========================================================================
 * L1: XYZ Format I/O
 * ========================================================================== */

void qchem_molecule_print_xyz(const QCHEM_Molecule *mol) {
    assert(mol);
    printf("%d\n", mol->natoms);
    printf("charge=%d spin_mult=%d Enuc=%.10f\n",
           mol->charge, mol->spin_mult, mol->enuc);
    for (int i = 0; i < mol->natoms; i++) {
        printf("%-4s %14.8f %14.8f %14.8f\n",
               mol->atoms[i].symbol,
               mol->atoms[i].x,
               mol->atoms[i].y,
               mol->atoms[i].z);
    }
}

QCHEM_Molecule *qchem_molecule_from_xyz(const char *filepath) {
    assert(filepath);
    FILE *fp = fopen(filepath, "r");
    if (!fp) {
        fprintf(stderr, "Cannot open XYZ file: %s\n", filepath);
        return NULL;
    }
    int natoms;
    if (fscanf(fp, "%d", &natoms) != 1 || natoms <= 0) {
        fclose(fp);
        return NULL;
    }
    /* Skip comment line */
    char buf[256];
    fgets(buf, sizeof(buf), fp);  /* consume newline after natoms */
    fgets(buf, sizeof(buf), fp);  /* comment line */

    QCHEM_Molecule *mol = qchem_molecule_create(natoms);
    for (int i = 0; i < natoms; i++) {
        char sym[QCHEM_SYMBOL_LEN];
        double x, y, z;
        if (fscanf(fp, "%s %lf %lf %lf", sym, &x, &y, &z) != 4) {
            qchem_molecule_free(mol);
            fclose(fp);
            return NULL;
        }
        /* Find atomic number from symbol */
        int Z = 0;
        for (int j = 1; j <= QCHEM_MAX_Z; j++) {
            if (strcmp(sym, periodic_table[j].symbol) == 0) {
                Z = j;
                break;
            }
        }
        if (Z == 0) {
            /* Try case-insensitive match */
            for (int j = 1; j <= QCHEM_MAX_Z; j++) {
                if (strcasecmp_local(sym, periodic_table[j].symbol) == 0) {
                    Z = j;
                    break;
                }
            }
        }
        qchem_molecule_add_atom(mol, Z, x, y, z);
    }
    fclose(fp);
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

int qchem_molecule_to_xyz(const char *filepath, const QCHEM_Molecule *mol) {
    assert(filepath && mol);
    FILE *fp = fopen(filepath, "w");
    if (!fp) return -1;
    fprintf(fp, "%d\n", mol->natoms);
    fprintf(fp, "Generated by mini-quantum-chemistry\n");
    for (int i = 0; i < mol->natoms; i++) {
        fprintf(fp, "%-4s %14.8f %14.8f %14.8f\n",
                mol->atoms[i].symbol,
                mol->atoms[i].x,
                mol->atoms[i].y,
                mol->atoms[i].z);
    }
    fclose(fp);
    return 0;
}

/* ==========================================================================
 * L6: Canonical Molecule Factory Functions
 *
 * Geometries taken from NIST CCCBDB experimental data.
 * All coordinates in Bohr (atomic units).
 * ========================================================================== */

QCHEM_Molecule *qchem_build_h2(void) {
    QCHEM_Molecule *mol = qchem_molecule_create(2);
    double r = 1.401;  /* H-H bond length in Bohr (0.741 A) */
    qchem_molecule_add_atom(mol, 1, 0.0, 0.0, -r / 2.0);
    qchem_molecule_add_atom(mol, 1, 0.0, 0.0,  r / 2.0);
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

QCHEM_Molecule *qchem_build_he(void) {
    QCHEM_Molecule *mol = qchem_molecule_create(1);
    qchem_molecule_add_atom(mol, 2, 0.0, 0.0, 0.0);
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

QCHEM_Molecule *qchem_build_h2o(void) {
    QCHEM_Molecule *mol = qchem_molecule_create(3);
    double r_oh = 1.809;       /* Bohr (0.957 A) */
    double angle = 104.5 * M_PI / 180.0;  /* radians */
    double half_angle = angle / 2.0;
    /* O at origin, H atoms in yz plane */
    qchem_molecule_add_atom(mol, 8, 0.0, 0.0, 0.0);
    qchem_molecule_add_atom(mol, 1, 0.0,
                             r_oh * sin(half_angle),
                             r_oh * cos(half_angle));
    qchem_molecule_add_atom(mol, 1, 0.0,
                            -r_oh * sin(half_angle),
                             r_oh * cos(half_angle));
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

QCHEM_Molecule *qchem_build_n2(void) {
    QCHEM_Molecule *mol = qchem_molecule_create(2);
    double r = 2.074;  /* N-N triple bond (1.098 A) */
    qchem_molecule_add_atom(mol, 7, 0.0, 0.0, -r / 2.0);
    qchem_molecule_add_atom(mol, 7, 0.0, 0.0,  r / 2.0);
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

QCHEM_Molecule *qchem_build_ch4(void) {
    QCHEM_Molecule *mol = qchem_molecule_create(5);
    double r_ch = 2.050;  /* Bohr (1.085 A) */
    /* Tetrahedral: the 4 corners of a tetrahedron */
    double a = r_ch / sqrt(3.0);
    qchem_molecule_add_atom(mol, 6, 0.0, 0.0, 0.0);
    qchem_molecule_add_atom(mol, 1,  a,  a,  a);
    qchem_molecule_add_atom(mol, 1, -a, -a,  a);
    qchem_molecule_add_atom(mol, 1, -a,  a, -a);
    qchem_molecule_add_atom(mol, 1,  a, -a, -a);
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

QCHEM_Molecule *qchem_build_nh3(void) {
    QCHEM_Molecule *mol = qchem_molecule_create(4);
    double r_nh = 1.913;  /* Bohr (1.012 A) */
    double angle = 106.7 * M_PI / 180.0;
    /* N at origin, z-axis = C3 axis */
    qchem_molecule_add_atom(mol, 7, 0.0, 0.0, 0.0);
    double z_h = r_nh * cos(angle);
    double r_plane = r_nh * sin(angle);
    for (int i = 0; i < 3; i++) {
        double phi = 2.0 * M_PI * i / 3.0;
        qchem_molecule_add_atom(mol, 1,
                                 r_plane * cos(phi),
                                 r_plane * sin(phi),
                                 z_h);
    }
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

QCHEM_Molecule *qchem_build_c2h4(void) {
    QCHEM_Molecule *mol = qchem_molecule_create(6);
    double r_cc = 2.513;   /* C=C double bond (1.330 A) */
    double r_ch = 2.042;   /* C-H bond (1.081 A) */
    double hch_angle = 117.4 * M_PI / 180.0;
    /* C atoms along z-axis */
    double cz1 = -r_cc / 2.0;
    double cz2 =  r_cc / 2.0;
    qchem_molecule_add_atom(mol, 6, 0.0, 0.0, cz1);
    qchem_molecule_add_atom(mol, 6, 0.0, 0.0, cz2);
    /* H atoms: for each C, two H in plane at +/- half-angle */
    double hx = r_ch * sin(hch_angle / 2.0);
    double hz = r_ch * cos(hch_angle / 2.0);
    qchem_molecule_add_atom(mol, 1,  hx, 0.0, cz1 - hz);
    qchem_molecule_add_atom(mol, 1, -hx, 0.0, cz1 - hz);
    qchem_molecule_add_atom(mol, 1,  hx, 0.0, cz2 + hz);
    qchem_molecule_add_atom(mol, 1, -hx, 0.0, cz2 + hz);
    mol->enuc = qchem_nuclear_repulsion(mol);
    return mol;
}

/* ==========================================================================
 * L1: Shell Angular Momentum Counting
 * ========================================================================== */

int qchem_ncart(int l) {
    assert(l >= 0);
    return (l + 1) * (l + 2) / 2;
}
