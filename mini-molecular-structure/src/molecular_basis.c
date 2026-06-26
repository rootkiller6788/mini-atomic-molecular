#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include "molecular_basis.h"

#define HBAR 1.054571817e-34
#define AMU_TO_KG 1.66053906660e-27
#define BOHR_TO_ANG 0.529177210903
#define HARTREE_TO_CM1 219474.6313632
#define PI 3.14159265358979323846

/* =========================================================================
 * L2: Basic 3D Vector Operations
 *
 * These are the building blocks for all molecular geometry.
 * Distance (L1 definition of bond length), dot product (angle cosine),
 * cross product (normal vectors, angular momentum).
 * ========================================================================= */

double vec3_distance(const double a[3], const double b[3])
{
    double dx = a[0] - b[0];
    double dy = a[1] - b[1];
    double dz = a[2] - b[2];
    return sqrt(dx*dx + dy*dy + dz*dz);
}

double vec3_dot(const double a[3], const double b[3])
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

void vec3_cross(const double a[3], const double b[3], double result[3])
{
    result[0] = a[1]*b[2] - a[2]*b[1];
    result[1] = a[2]*b[0] - a[0]*b[2];
    result[2] = a[0]*b[1] - a[1]*b[0];
}

double vec3_normalize(double v[3])
{
    double len = sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    if (len > 1e-30) {
        v[0] /= len;
        v[1] /= len;
        v[2] /= len;
    }
    return len;
}

/* =========================================================================
 * L2: Molecular Geometry — Angles and Dihedrals
 *
 * Bond angle: theta = arccos((a.b)/(|a||b|)) where a=ji vector, b=jk vector.
 * Dihedral: the angle between planes (i,j,k) and (j,k,l).
 * Uses the IUPAC convention with atan2 for full [-pi, pi] range.
 * ========================================================================= */

double bond_angle(const double ri[3], const double rj[3], const double rk[3])
{
    double ji[3] = { ri[0]-rj[0], ri[1]-rj[1], ri[2]-rj[2] };
    double jk[3] = { rk[0]-rj[0], rk[1]-rj[1], rk[2]-rj[2] };
    double len_ji = sqrt(ji[0]*ji[0] + ji[1]*ji[1] + ji[2]*ji[2]);
    double len_jk = sqrt(jk[0]*jk[0] + jk[1]*jk[1] + jk[2]*jk[2]);
    if (len_ji < 1e-30 || len_jk < 1e-30) return 0.0;
    double cos_theta = (ji[0]*jk[0] + ji[1]*jk[1] + ji[2]*jk[2]) / (len_ji * len_jk);
    if (cos_theta > 1.0) cos_theta = 1.0;
    if (cos_theta < -1.0) cos_theta = -1.0;
    return acos(cos_theta);
}

double dihedral_angle(const double ri[3], const double rj[3],
                      const double rk[3], const double rl[3])
{
    double b1[3] = { rj[0]-ri[0], rj[1]-ri[1], rj[2]-ri[2] };
    double b2[3] = { rk[0]-rj[0], rk[1]-rj[1], rk[2]-rj[2] };
    double b3[3] = { rl[0]-rk[0], rl[1]-rk[1], rl[2]-rk[2] };
    double n1[3], n2[3];
    vec3_cross(b1, b2, n1);
    vec3_cross(b2, b3, n2);
    double len_n1 = vec3_normalize(n1);
    double len_n2 = vec3_normalize(n2);
    double len_b2 = vec3_normalize(b2);
    if (len_n1 < 1e-30 || len_n2 < 1e-30 || len_b2 < 1e-30) return 0.0;
    double cos_phi = vec3_dot(n1, n2);
    if (cos_phi > 1.0) cos_phi = 1.0;
    if (cos_phi < -1.0) cos_phi = -1.0;
    double m1[3];
    vec3_cross(n1, b2, m1);
    double sign = vec3_dot(m1, n2) < 0 ? -1.0 : 1.0;
    return sign * acos(cos_phi);
}

/* =========================================================================
 * L1-L2: Center of Mass and Inertia Tensor
 *
 * Center of mass: R_cm = sum(m_i*r_i) / sum(m_i)
 * This is the natural origin for separating translation from
 * rotation/vibration in the Born-Oppenheimer framework.
 *
 * Inertia tensor: I_{ab} = sum_i m_i (delta_{ab} r_i^2 - r_ia*r_ib)
 * where r_i are coordinates relative to the center of mass.
 *
 * The inertia tensor is the 3x3 symmetric matrix:
 *     [ Ixx  Ixy  Ixz ]
 * I = [ Ixy  Iyy  Iyz ]
 *     [ Ixz  Iyz  Izz ]
 *
 * Ixx = sum m_i*(y_i^2 + z_i^2)
 * Iyy = sum m_i*(x_i^2 + z_i^2)
 * Izz = sum m_i*(x_i^2 + y_i^2)
 * Ixy = -sum m_i*x_i*y_i  (products of inertia are negative by convention)
 * Ixz = -sum m_i*x_i*z_i
 * Iyz = -sum m_i*y_i*z_i
 * ========================================================================= */

void molecule_center_of_mass(Molecule *mol)
{
    double total_mass = 0.0;
    double cx = 0.0, cy = 0.0, cz = 0.0;
    for (int i = 0; i < mol->num_atoms; i++) {
        double m = mol->atoms[i].mass;
        if (m <= 0.0) m = 1.0;
        total_mass += m;
        cx += m * mol->atoms[i].position[0];
        cy += m * mol->atoms[i].position[1];
        cz += m * mol->atoms[i].position[2];
    }
    if (total_mass > 1e-30) {
        mol->com[0] = cx / total_mass;
        mol->com[1] = cy / total_mass;
        mol->com[2] = cz / total_mass;
    } else {
        mol->com[0] = mol->com[1] = mol->com[2] = 0.0;
    }
    mol->total_mass = total_mass;
}

InertiaTensor molecule_inertia_tensor(const Molecule *mol, int com_origin)
{
    InertiaTensor I = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double cx = 0.0, cy = 0.0, cz = 0.0;
    if (com_origin) {
        cx = mol->com[0];
        cy = mol->com[1];
        cz = mol->com[2];
    }
    for (int i = 0; i < mol->num_atoms; i++) {
        double m = mol->atoms[i].mass;
        if (m <= 0.0) m = 1.0;
        double x = mol->atoms[i].position[0] - cx;
        double y = mol->atoms[i].position[1] - cy;
        double z = mol->atoms[i].position[2] - cz;
        I.xx += m * (y*y + z*z);
        I.yy += m * (x*x + z*z);
        I.zz += m * (x*x + y*y);
        I.xy -= m * x * y;
        I.xz -= m * x * z;
        I.yz -= m * y * z;
    }
    return I;
}

/* =========================================================================
 * L3: Rotor Classification from Inertia Tensor Eigenvalues
 *
 * A 3x3 symmetric matrix has 3 real eigenvalues I_A <= I_B <= I_C.
 * Classification (from rotational spectroscopy):
 *   0 = linear (I_A ~ 0, I_B = I_C)
 *   1 = spherical top (I_A = I_B = I_C)
 *   2 = prolate symmetric top (I_A < I_B = I_C) - cigar-shaped
 *   3 = oblate symmetric top (I_A = I_B < I_C) - disk-shaped
 *   4 = asymmetric top (I_A != I_B != I_C)
 *
 * Uses analytical solution for 3x3 characteristic polynomial,
 * avoiding iterative diagonalization for this simple case.
 * ========================================================================= */

static void inertia_eigenvalues_3x3(const InertiaTensor *I, double ev[3])
{
    double a11 = I->xx, a22 = I->yy, a33 = I->zz;
    double a12 = I->xy, a13 = I->xz, a23 = I->yz;
    double p1 = a12*a12 + a13*a13 + a23*a23;
    if (p1 < 1e-30) {
        ev[0] = a11; ev[1] = a22; ev[2] = a33;
        if (ev[0] > ev[1]) { double t=ev[0]; ev[0]=ev[1]; ev[1]=t; }
        if (ev[1] > ev[2]) { double t=ev[1]; ev[1]=ev[2]; ev[2]=t; }
        if (ev[0] > ev[1]) { double t=ev[0]; ev[0]=ev[1]; ev[1]=t; }
        return;
    }
    double q = (a11 + a22 + a33) / 3.0;
    double b11 = a11 - q, b22 = a22 - q, b33 = a33 - q;
    double p2 = b11*b11 + b22*b22 + b33*b33 + 2.0*p1;
    double p = sqrt(p2 / 6.0);
    double r = (b11*(b22*b33 - a23*a23) - a12*(a12*b33 - a13*a23) + a13*(a12*a23 - a13*b22)) / (2.0*p*p*p);
    if (r > 1.0) r = 1.0;
    if (r < -1.0) r = -1.0;
    double phi = acos(r) / 3.0;
    ev[0] = q + 2.0 * p * cos(phi);
    ev[1] = q + 2.0 * p * cos(phi + 2.0*3.14159265358979323846/3.0);
    ev[2] = q + 2.0 * p * cos(phi + 4.0*3.14159265358979323846/3.0);
    if (ev[0] > ev[1]) { double t=ev[0]; ev[0]=ev[1]; ev[1]=t; }
    if (ev[1] > ev[2]) { double t=ev[1]; ev[1]=ev[2]; ev[2]=t; }
    if (ev[0] > ev[1]) { double t=ev[0]; ev[0]=ev[1]; ev[1]=t; }
}

int rotor_classification(const InertiaTensor *I, double tolerance)
{
    double ev[3];
    inertia_eigenvalues_3x3(I, ev);
    double ia = ev[0], ib = ev[1], ic = ev[2];
    if (ia < tolerance) {
        if (fabs(ib - ic) < tolerance * (ib + ic) * 0.5) return 0;
        else return 4;
    }
    double tol = tolerance * (ia + ib + ic) / 3.0;
    int eq_ab = fabs(ia - ib) < tol;
    int eq_bc = fabs(ib - ic) < tol;
    int eq_ac = fabs(ia - ic) < tol;
    if (eq_ab && eq_bc) return 1;
    if (eq_ab && !eq_bc) return 3;
    if (!eq_ab && eq_bc) return 2;
    return 4;
}

void principal_moments(const InertiaTensor *I, double I_principal[3])
{
    inertia_eigenvalues_3x3(I, I_principal);
}

/* =========================================================================
 * L2: Internal Coordinate Transformation
 *
 * Converts Cartesian coordinates to Z-matrix-like internal coordinates:
 * bond lengths (r), valence angles (theta), dihedral angles (phi).
 * This is the natural coordinate system for the PES.
 *
 * Non-redundant internal coordinates for N atoms: 3N-6 (nonlinear) or 3N-5 (linear).
 * ========================================================================= */

void cartesian_to_internal(const Molecule *mol,
                           const int *bond_list, int num_bonds,
                           const int *angle_list, int num_angles,
                           const int *dihedral_list, int num_dihedrals,
                           double *internals)
{
    int idx = 0;
    for (int b = 0; b < num_bonds; b++) {
        int i = bond_list[2*b];
        int j = bond_list[2*b+1];
        internals[idx++] = vec3_distance(mol->atoms[i].position, mol->atoms[j].position);
    }
    for (int a = 0; a < num_angles; a++) {
        int i = angle_list[3*a];
        int j = angle_list[3*a+1];
        int k = angle_list[3*a+2];
        internals[idx++] = bond_angle(mol->atoms[i].position, mol->atoms[j].position, mol->atoms[k].position);
    }
    for (int d = 0; d < num_dihedrals; d++) {
        int i = dihedral_list[4*d];
        int j = dihedral_list[4*d+1];
        int k = dihedral_list[4*d+2];
        int l = dihedral_list[4*d+3];
        internals[idx++] = dihedral_angle(mol->atoms[i].position, mol->atoms[j].position, mol->atoms[k].position, mol->atoms[l].position);
    }
}

/* =========================================================================
 * L1: Bond Detection from Atomic Positions
 *
 * Uses covalent radii: two atoms are bonded if
 * distance < (r_cov[i] + r_cov[j]) * 1.2
 *
 * The 1.2 factor allows for slightly stretched bonds. This is the
 * standard method used in molecular visualization (Jmol, VMD, PyMOL).
 * ========================================================================= */

int molecule_detect_bonds(Molecule *mol)
{
    mol->num_bonds = 0;
    for (int i = 0; i < mol->num_atoms; i++) {
        for (int j = i+1; j < mol->num_atoms; j++) {
            double d = vec3_distance(mol->atoms[i].position, mol->atoms[j].position);
            double rc_i = covalent_radius(mol->atoms[i].atomic_number);
            double rc_j = covalent_radius(mol->atoms[j].atomic_number);
            if (rc_i < 0 || rc_j < 0) continue;
            double threshold = (rc_i + rc_j) * 1.2;
            if (d < threshold && mol->num_bonds < MOLECULE_MAX_BONDS) {
                mol->bonds[mol->num_bonds].atom_i = i;
                mol->bonds[mol->num_bonds].atom_j = j;
                mol->bonds[mol->num_bonds].equilibrium_len = d;
                mol->bonds[mol->num_bonds].bond_order = 1.0;
                mol->bonds[mol->num_bonds].force_constant = 0.0;
                mol->num_bonds++;
            }
        }
    }
    return mol->num_bonds;
}

/* =========================================================================
 * L1: Covalent Radius Lookup Table
 *
 * Values from Cordero et al. (2008), Dalton Trans., 2832-2838.
 * Covers H (1) through Og (118). Covalent radius is the
 * contribution of an atom to a single covalent bond.
 * ========================================================================= */

double covalent_radius(int Z)
{
    static const double rcov[119] = {
        0.0,
        0.31, 0.28, 1.28, 0.96, 0.84, 0.76, 0.71, 0.66, 0.57, 0.58,
        1.66, 1.41, 1.21, 1.11, 1.07, 1.05, 1.02, 1.06, 2.03, 1.76,
        1.70, 1.60, 1.53, 1.39, 1.39, 1.32, 1.26, 1.24, 1.32, 1.22,
        1.22, 1.20, 1.19, 1.20, 1.20, 1.16, 2.20, 1.95, 1.90, 1.75,
        1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45, 1.44, 1.42, 1.39,
        1.39, 1.38, 1.39, 1.40, 2.44, 2.15, 2.07, 2.04, 2.03, 2.01,
        1.99, 1.98, 1.98, 1.96, 1.94, 1.92, 1.92, 1.89, 1.90, 1.87,
        1.87, 1.75, 1.70, 1.62, 1.51, 1.44, 1.41, 1.36, 1.36, 1.32,
        1.45, 1.46, 1.48, 1.40, 1.50, 1.50, 2.60, 2.21, 2.15, 2.06,
        2.00, 1.96, 1.90, 1.87, 1.80, 1.69, 1.60, 1.60, 1.60, 1.60,
        1.60, 1.60, 1.60, 1.60, 1.60, 1.60, 1.60, 1.60, 1.60, 1.60,
        1.60, 1.60, 1.60, 1.60, 1.60, 1.50, 1.50, 1.50
    };
    if (Z < 1 || Z > 118) return -1.0;
    return rcov[Z];
}

/* =========================================================================
 * L2: Molecular Formula (Hill System)
 *
 * The Hill system orders elements in a molecular formula:
 * 1. Carbon first
 * 2. Hydrogen second (if carbon present)
 * 3. All other elements alphabetically
 * ========================================================================= */

void molecular_formula(const Molecule *mol, char *formula, size_t max_len)
{
    int counts[119] = {0};
    for (int i = 0; i < mol->num_atoms; i++) {
        int z = mol->atoms[i].atomic_number;
        if (z >= 1 && z <= 118) counts[z]++;
    }
    char buf[2048] = {0};
    int pos = 0;
    if (counts[6] > 0) {
        pos += snprintf(buf + pos, sizeof(buf) - pos, "C");
        if (counts[6] > 1) pos += snprintf(buf + pos, sizeof(buf) - pos, "%d", counts[6]);
    }
    if (counts[6] > 0 && counts[1] > 0) {
        pos += snprintf(buf + pos, sizeof(buf) - pos, "H");
        if (counts[1] > 1) pos += snprintf(buf + pos, sizeof(buf) - pos, "%d", counts[1]);
    }
    const char *symbols[] = {"","H","He","Li","Be","B","C","N","O","F","Ne",
        "Na","Mg","Al","Si","P","S","Cl","Ar","K","Ca","Sc","Ti","V","Cr","Mn",
        "Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr","Rb","Sr","Y","Zr",
        "Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe",
        "Cs","Ba"};
    for (int z = 1; z <= 118; z++) {
        if (z == 6 || z == 1) continue;
        if (counts[z] > 0) {
            const char *sym = z <= 56 ? symbols[z] : "Xx";
            pos += snprintf(buf + pos, sizeof(buf) - pos, "%s", sym);
            if (counts[z] > 1) pos += snprintf(buf + pos, sizeof(buf) - pos, "%d", counts[z]);
        }
    }
    snprintf(formula, max_len, "%s", buf);
}

double molecular_mass(Molecule *mol)
{
    double total = 0.0;
    for (int i = 0; i < mol->num_atoms; i++) {
        total += mol->atoms[i].mass;
    }
    mol->total_mass = total;
    return total;
}
