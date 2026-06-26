/**
 * @file molecular_basis.h
 * @brief Core data structures for molecular representation
 *
 * Defines fundamental types: Atom, Bond, Molecule, Potential Energy Surface.
 * Covers L1 (Definitions): molecular geometry, bond parameters, coordinates.
 *
 * Reference: MIT 8.421 Atomic and Optical Physics II
 *            Herzberg, "Molecular Spectra and Molecular Structure"
 *            Demtröder, "Molecular Physics"
 */

#ifndef MOLECULAR_BASIS_H
#define MOLECULAR_BASIS_H

#include <stddef.h>

/*============================================================================
 * L1: Core Definitions — Atomic & Molecular Primitives
 *============================================================================*/

#define MOLECULE_MAX_ATOMS 256
#define MOLECULE_MAX_BONDS 512
#define POINT_GROUP_NAME_MAX 16

/**
 * @brief Cartesian coordinate in 3D (atomic units or Angstroms)
 */
typedef struct {
    double x, y, z;
} Vec3;

/**
 * @brief 3x3 symmetric matrix for inertia tensor
 */
typedef struct {
    double xx, yy, zz;
    double xy, xz, yz;
} InertiaTensor;

/**
 * @brief Single atom in a molecule
 */
typedef struct {
    int    atomic_number;
    double mass;
    double position[3];
    double charge;
    char   symbol[3];
} Atom;

/**
 * @brief Chemical bond between two atoms
 */
typedef struct {
    int    atom_i;
    int    atom_j;
    double bond_order;
    double equilibrium_len;
    double force_constant;
} Bond;

/**
 * @brief Complete molecular system
 */
typedef struct {
    int    num_atoms;
    int    num_bonds;
    Atom   atoms[MOLECULE_MAX_ATOMS];
    Bond   bonds[MOLECULE_MAX_BONDS];
    double total_mass;
    double com[3];
    char   point_group[POINT_GROUP_NAME_MAX];
    int    charge;
    int    multiplicity;
} Molecule;

/*============================================================================
 * L1: PES Structures
 *============================================================================*/

/**
 * @brief Single point on a potential energy surface
 */
typedef struct {
    int    num_atoms;
    double geometry[MOLECULE_MAX_ATOMS][3];
    double energy;
    double gradient[MOLECULE_MAX_ATOMS][3];
} PESPoint;

/**
 * @brief 1D scan along a single internal coordinate
 */
typedef struct {
    int     num_points;
    double *coordinate;
    double *energy;
    double  equilibrium_value;
    double  barrier_height;
} PESScan1D;

/**
 * @brief 2D grid scan of potential energy surface
 */
typedef struct {
    int     nx, ny;
    double *x_values;
    double *y_values;
    double *energy;
    int     num_minima;
    int     num_saddles;
} PESGrid2D;

/**
 * @brief Hessian matrix at a stationary point
 */
typedef struct {
    int     dim;
    double *matrix;
    double *eigenvalues;
    double *eigenvectors;
} Hessian;

/*============================================================================
 * L2: Core Geometry Operations
 *============================================================================*/

double vec3_distance(const double a[3], const double b[3]);
double vec3_dot(const double a[3], const double b[3]);
void   vec3_cross(const double a[3], const double b[3], double result[3]);
double vec3_normalize(double v[3]);
double bond_angle(const double ri[3], const double rj[3], const double rk[3]);
double dihedral_angle(const double ri[3], const double rj[3],
                      const double rk[3], const double rl[3]);
void   molecule_center_of_mass(Molecule *mol);
InertiaTensor molecule_inertia_tensor(const Molecule *mol, int com_origin);
int    rotor_classification(const InertiaTensor *I, double tolerance);
void   principal_moments(const InertiaTensor *I, double I_principal[3]);
void   cartesian_to_internal(const Molecule *mol,
                             const int *bond_list, int num_bonds,
                             const int *angle_list, int num_angles,
                             const int *dihedral_list, int num_dihedrals,
                             double *internals);
int    molecule_detect_bonds(Molecule *mol);
double covalent_radius(int Z);
void   molecular_formula(const Molecule *mol, char *formula, size_t max_len);
double molecular_mass(Molecule *mol);

#endif /* MOLECULAR_BASIS_H */
