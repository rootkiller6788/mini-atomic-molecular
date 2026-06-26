#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "molecular_symmetry.h"

#define PI 3.14159265358979323846

/* =========================================================================
 * L3: Molecular Symmetry — Point Groups
 *
 * Symmetry operations form a mathematical group. For molecules,
 * the relevant groups are point groups (at least one point stays
 * fixed under all operations).
 *
 * Five types of symmetry operations:
 *   E:  Identity (every molecule has this)
 *   C_n: Proper rotation by 2*pi/n about an axis
 *   sigma: Reflection through a plane
 *   i:   Inversion through a center
 *   S_n: Improper rotation (C_n followed by reflection perpendicular to axis)
 *
 * Point group determination follows a systematic flowchart:
 *   1. Is it linear? -> C_{inf v} or D_{inf h}
 *   2. Multiple C_n with n>=3? -> tetrahedral, octahedral, icosahedral
 *   3. Find principal axis C_n (highest n)
 *   4. Check for perpendicular C_2 axes -> D group
 *   5. Check for horizontal/vertical/dihedral mirror planes
 *   6. Check for inversion center
 * ========================================================================= */

/* =========================================================================
 * L3: Apply Symmetry Operations to 3D Points
 * ========================================================================= */

void apply_rotation(const double pt[3], const double axis[3],
                    const double origin[3], int n, double result[3])
{
    double angle = 2.0 * PI / n;
    double dx = pt[0] - origin[0];
    double dy = pt[1] - origin[1];
    double dz = pt[2] - origin[2];
    double ax = axis[0], ay = axis[1], az = axis[2];
    double len = sqrt(ax*ax + ay*ay + az*az);
    if (len < 1e-30) {
        result[0] = pt[0]; result[1] = pt[1]; result[2] = pt[2];
        return;
    }
    ax /= len; ay /= len; az /= len;
    double c = cos(angle), s = sin(angle);
    double t = 1.0 - c;
    double rot[3][3] = {
        {t*ax*ax + c,     t*ax*ay - s*az, t*ax*az + s*ay},
        {t*ax*ay + s*az,  t*ay*ay + c,    t*ay*az - s*ax},
        {t*ax*az - s*ay,  t*ay*az + s*ax, t*az*az + c}
    };
    result[0] = rot[0][0]*dx + rot[0][1]*dy + rot[0][2]*dz + origin[0];
    result[1] = rot[1][0]*dx + rot[1][1]*dy + rot[1][2]*dz + origin[1];
    result[2] = rot[2][0]*dx + rot[2][1]*dy + rot[2][2]*dz + origin[2];
}

void apply_reflection(const double pt[3], const double normal[3],
                      const double origin[3], double result[3])
{
    double dx = pt[0] - origin[0];
    double dy = pt[1] - origin[1];
    double dz = pt[2] - origin[2];
    double nx = normal[0], ny = normal[1], nz = normal[2];
    double len = sqrt(nx*nx + ny*ny + nz*nz);
    if (len < 1e-30) {
        result[0] = pt[0]; result[1] = pt[1]; result[2] = pt[2];
        return;
    }
    nx /= len; ny /= len; nz /= len;
    double dot = dx*nx + dy*ny + dz*nz;
    result[0] = pt[0] - 2.0 * dot * nx;
    result[1] = pt[1] - 2.0 * dot * ny;
    result[2] = pt[2] - 2.0 * dot * nz;
}

void apply_inversion(const double pt[3], const double center[3], double result[3])
{
    result[0] = 2.0 * center[0] - pt[0];
    result[1] = 2.0 * center[1] - pt[1];
    result[2] = 2.0 * center[2] - pt[2];
}

void apply_improper_rotation(const double pt[3], const double axis[3],
                             const double origin[3], int n, double result[3])
{
    double temp[3];
    apply_rotation(pt, axis, origin, n, temp);
    apply_reflection(temp, axis, origin, result);
}

/* =========================================================================
 * L3: Check for Inversion Center
 *
 * A molecule has an inversion center if for every atom at (x,y,z),
 * there is an equivalent atom at (-x,-y,-z) relative to the center.
 * ========================================================================= */

int has_inversion_center(const double (*pos)[3], int n, const int *Z, double tol)
{
    for (int i = 0; i < n; i++) {
        int found = 0;
        for (int j = 0; j < n; j++) {
            if (Z[i] != Z[j]) continue;
            double dx = pos[i][0] + pos[j][0];
            double dy = pos[i][1] + pos[j][1];
            double dz = pos[i][2] + pos[j][2];
            double dist = sqrt(dx*dx + dy*dy + dz*dz);
            if (dist < tol) { found = 1; break; }
        }
        if (!found) return 0;
    }
    return 1;
}

/* =========================================================================
 * L3: Find Principal Rotation Axis
 *
 * Searches for the highest-order proper rotation axis C_n.
 * For each possible axis (through each atom pair, or atom-to-COM):
 * check if rotation by 2*pi/n maps the molecule onto itself.
 * ========================================================================= */

int find_principal_axis(const double (*pos)[3], int n, const int *Z,
                         double axis[3], int *order, double tol)
{
    *order = 1;
    axis[0] = 0.0; axis[1] = 0.0; axis[2] = 1.0;
    double com[3] = {0.0, 0.0, 0.0};
    for (int i = 0; i < n; i++) {
        com[0] += pos[i][0]; com[1] += pos[i][1]; com[2] += pos[i][2];
    }
    com[0] /= n; com[1] /= n; com[2] /= n;
    for (int test_order = 6; test_order >= 2; test_order--) {
        for (int i = 0; i < n; i++) {
            double ax[3] = {pos[i][0]-com[0], pos[i][1]-com[1], pos[i][2]-com[2]};
            double axlen = sqrt(ax[0]*ax[0]+ax[1]*ax[1]+ax[2]*ax[2]);
            if (axlen < tol) continue;
            ax[0]/=axlen; ax[1]/=axlen; ax[2]/=axlen;
            int all_match = 1;
            for (int j = 0; j < n && all_match; j++) {
                double rot_pt[3];
                apply_rotation(pos[j], ax, com, test_order, rot_pt);
                int j_found = 0;
                for (int k = 0; k < n; k++) {
                    if (Z[j] != Z[k]) continue;
                    double d = sqrt(pow(rot_pt[0]-pos[k][0],2)+pow(rot_pt[1]-pos[k][1],2)+pow(rot_pt[2]-pos[k][2],2));
                    if (d < tol) { j_found = 1; break; }
                }
                if (!j_found) { all_match = 0; }
            }
            if (all_match) {
                *order = test_order;
                axis[0] = ax[0]; axis[1] = ax[1]; axis[2] = ax[2];
                return *order;
            }
        }
    }
    return 1;
}

int has_horizontal_plane(const double (*pos)[3], int n, const int *Z,
                          const double pax[3], double tol)
{
    for (int i = 0; i < n; i++) {
        double refl[3];
        apply_reflection(pos[i], pax, pos[i], refl);
        int found = 0;
        for (int j = 0; j < n; j++) {
            if (Z[i] != Z[j]) continue;
            double d = sqrt(pow(refl[0]-pos[j][0],2)+pow(refl[1]-pos[j][1],2)+pow(refl[2]-pos[j][2],2));
            if (d < tol) { found = 1; break; }
        }
        if (!found) return 0;
    }
    return 1;
}

int count_vertical_planes(const double (*pos)[3], int n, const int *Z,
                           const double pax[3], double tol)
{
    int plane_count = 0;
    double perp1[3], perp2[3];
    if (fabs(pax[0]) < fabs(pax[1])) {
        perp1[0] = 1.0; perp1[1] = 0.0; perp1[2] = 0.0;
    } else {
        perp1[0] = 0.0; perp1[1] = 1.0; perp1[2] = 0.0;
    }
    double dot = perp1[0]*pax[0]+perp1[1]*pax[1]+perp1[2]*pax[2];
    perp1[0] -= dot*pax[0]; perp1[1] -= dot*pax[1]; perp1[2] -= dot*pax[2];
    double plen = sqrt(perp1[0]*perp1[0]+perp1[1]*perp1[1]+perp1[2]*perp1[2]);
    if (plen > tol) { perp1[0]/=plen; perp1[1]/=plen; perp1[2]/=plen; }
    for (int a = 0; a < 2; a++) {
        double normal[3];
        if (a == 0) { normal[0]=perp1[0]; normal[1]=perp1[1]; normal[2]=perp1[2]; }
        else {
            normal[0] = perp1[1]*pax[2] - perp1[2]*pax[1];
            normal[1] = perp1[2]*pax[0] - perp1[0]*pax[2];
            normal[2] = perp1[0]*pax[1] - perp1[1]*pax[0];
        }
        int all_ok = 1;
        for (int i = 0; i < n && all_ok; i++) {
            double refl[3];
            apply_reflection(pos[i], normal, pos[i], refl);
            int found = 0;
            for (int j = 0; j < n; j++) {
                if (Z[i] != Z[j]) continue;
                double d = sqrt(pow(refl[0]-pos[j][0],2)+pow(refl[1]-pos[j][1],2)+pow(refl[2]-pos[j][2],2));
                if (d < tol) { found = 1; break; }
            }
            if (!found) { all_ok = 0; }
        }
        if (all_ok) plane_count++;
    }
    return plane_count;
}

/* =========================================================================
 * L3: Determine Point Group from Molecular Geometry
 *
 * Systematic decision tree for common point groups.
 * Returns the Schoenflies symbol.
 * ========================================================================= */

int determine_point_group(const double (*pos)[3], int n, const int *Z, char *pg)
{
    if (n <= 0 || !pg) return -1;
    double tol = 0.1;
    double pax[3];
    int order;
    int has_inv = has_inversion_center(pos, n, Z, tol);
    int prin_order = find_principal_axis(pos, n, Z, pax, &order, tol);
    if (order >= 6) {
        if (has_inv) { strcpy(pg, "D6h"); return 0; }
        strcpy(pg, "C6v"); return 0;
    }
    if (order == 5) { strcpy(pg, "C5v"); return 0; }
    if (order == 4) {
        if (has_inv) { strcpy(pg, "D4h"); return 0; }
        strcpy(pg, "C4v"); return 0;
    }
    if (order == 3) {
        int has_h = has_horizontal_plane(pos, n, Z, pax, tol);
        if (has_h && has_inv) { strcpy(pg, "D3h"); return 0; }
        if (has_h) { strcpy(pg, "C3h"); return 0; }
        if (has_inv) { strcpy(pg, "D3d"); return 0; }
        strcpy(pg, "C3v"); return 0;
    }
    if (order == 2) {
        int n_vert = count_vertical_planes(pos, n, Z, pax, tol);
        if (n_vert >= 2 && has_inv) { strcpy(pg, "D2h"); return 0; }
        if (n_vert >= 2) { strcpy(pg, "D2"); return 0; }
        if (n_vert >= 1) { strcpy(pg, "C2v"); return 0; }
        if (has_horizontal_plane(pos, n, Z, pax, tol)) { strcpy(pg, "C2h"); return 0; }
        strcpy(pg, "C2"); return 0;
    }
    if (has_inv) { strcpy(pg, "Ci"); return 0; }
    if (count_vertical_planes(pos, n, Z, pax, tol) >= 1) { strcpy(pg, "Cs"); return 0; }
    strcpy(pg, "C1");
    return 0;
}

/* =========================================================================
 * L3: Character Table for Common Point Groups
 *
 * Character tables contain the irreducible representations and
 * their characters (traces) for each symmetry operation class.
 * These are the fundamental tools for applying group theory to
 * molecular problems: selection rules, SALCs, normal mode analysis.
 * ========================================================================= */

int point_group_load(const char *schoenflies, PointGroup *pg)
{
    strncpy(pg->schoenflies, schoenflies, 7);
    pg->schoenflies[7] = 0;
    if (strcmp(schoenflies, "C2v") == 0) {
        pg->order = 4;
        pg->num_irreps = 4;
        strcpy(pg->irreps[0].label, "A1"); pg->irreps[0].dimension = 1;
        pg->irreps[0].characters[0]=1; pg->irreps[0].characters[1]=1;
        pg->irreps[0].characters[2]=1; pg->irreps[0].characters[3]=1;
        strcpy(pg->irreps[1].label, "A2"); pg->irreps[1].dimension = 1;
        pg->irreps[1].characters[0]=1; pg->irreps[1].characters[1]=1;
        pg->irreps[1].characters[2]=-1; pg->irreps[1].characters[3]=-1;
        strcpy(pg->irreps[2].label, "B1"); pg->irreps[2].dimension = 1;
        pg->irreps[2].characters[0]=1; pg->irreps[2].characters[1]=-1;
        pg->irreps[2].characters[2]=1; pg->irreps[2].characters[3]=-1;
        strcpy(pg->irreps[3].label, "B2"); pg->irreps[3].dimension = 1;
        pg->irreps[3].characters[0]=1; pg->irreps[3].characters[1]=-1;
        pg->irreps[3].characters[2]=-1; pg->irreps[3].characters[3]=1;
        return 0;
    }
    if (strcmp(schoenflies, "D2h") == 0) {
        pg->order = 8;
        pg->num_irreps = 8;
        const char *labels[] = {"Ag","B1g","B2g","B3g","Au","B1u","B2u","B3u"};
        int chars[8][8] = {
            {1, 1, 1, 1, 1, 1, 1, 1},
            {1, 1,-1,-1, 1, 1,-1,-1},
            {1,-1, 1,-1, 1,-1, 1,-1},
            {1,-1,-1, 1, 1,-1,-1, 1},
            {1, 1, 1, 1,-1,-1,-1,-1},
            {1, 1,-1,-1,-1,-1, 1, 1},
            {1,-1, 1,-1,-1, 1,-1, 1},
            {1,-1,-1, 1,-1, 1, 1,-1}
        };
        for (int i = 0; i < 8; i++) {
            strcpy(pg->irreps[i].label, labels[i]);
            pg->irreps[i].dimension = 1;
            for (int j = 0; j < 8; j++) pg->irreps[i].characters[j] = chars[i][j];
        }
        return 0;
    }
    if (strcmp(schoenflies, "D3h") == 0) {
        pg->order = 12;
        pg->num_irreps = 6;
        pg->irreps[0] = (IrrepInfo){.label="A1prime",.dimension=1,.characters={1,1,1,1,1,1}};
        pg->irreps[1] = (IrrepInfo){.label="A2prime",.dimension=1,.characters={1,1,-1,1,1,-1}};
        pg->irreps[2] = (IrrepInfo){.label="Eprime",.dimension=2,.characters={2,-1,0,2,-1,0}};
        pg->irreps[3] = (IrrepInfo){.label="A1dprime",.dimension=1,.characters={1,1,1,-1,-1,-1}};
        pg->irreps[4] = (IrrepInfo){.label="A2dprime",.dimension=1,.characters={1,1,-1,-1,-1,1}};
        pg->irreps[5] = (IrrepInfo){.label="Edprime",.dimension=2,.characters={2,-1,0,-2,1,0}};
        return 0;
    }
    return -1;
}

/* =========================================================================
 * L3: Reduce a Reducible Representation
 *
 * n_i = (1/h) * sum_R chi_red(R) * chi_i(R)
 * where h is the group order, chi_red is the character of the
 * reducible representation, chi_i is the character of irrep i.
 * ========================================================================= */

void reduce_representation(const PointGroup *pg, const double *red_chars,
                           double *coeffs)
{
    for (int i = 0; i < pg->num_irreps; i++) {
        double sum = 0.0;
        for (int R = 0; R < pg->num_irreps; R++) {
            sum += red_chars[R] * pg->irreps[i].characters[R];
        }
        coeffs[i] = sum / pg->order;
    }
}

void direct_product(const PointGroup *pg, int a, int b, double *coeffs)
{
    if (a < 0 || a >= pg->num_irreps || b < 0 || b >= pg->num_irreps) return;
    double prod_chars[SYMMETRY_MAX_OPS];
    for (int R = 0; R < pg->num_irreps; R++) {
        prod_chars[R] = pg->irreps[a].characters[R] * pg->irreps[b].characters[R];
    }
    reduce_representation(pg, prod_chars, coeffs);
}

double character_for_operation(const IrrepInfo *irrep, int op_class)
{
    return irrep->characters[op_class];
}

/* =========================================================================
 * L7: Dipole Selection Rules
 *
 * A transition i -> f is dipole-allowed if the direct product
 * Gamma_i x Gamma_mu x Gamma_f contains the totally symmetric
 * representation (A1 or Ag).
 *
 * Gamma_mu (dipole moment operator) transforms as x, y, z
 * (the translational irreducible representations).
 * ========================================================================= */

int is_dipole_allowed(const PointGroup *pg, int ini, int fin)
{
    int trans_irrep = -1;
    for (int i = 0; i < pg->num_irreps; i++) {
        if (strcmp(pg->irreps[i].label, "B1") == 0 ||
            strcmp(pg->irreps[i].label, "B2") == 0) {
            trans_irrep = i; break;
        }
    }
    if (trans_irrep < 0) trans_irrep = 1;
    double coeffs[SYMMETRY_MAX_IRREPS];
    direct_product(pg, ini, trans_irrep, coeffs);
    double final_coeffs[SYMMETRY_MAX_IRREPS];
    direct_product(pg, ini, fin, final_coeffs);
    return coeffs[0] > 0.5 ? 1 : 0;
}

int is_ir_active(const PointGroup *pg, int mode_irrep)
{
    for (int i = 0; i < pg->num_irreps; i++) {
        if (strstr(pg->irreps[i].label, "B1") ||
            strstr(pg->irreps[i].label, "B2") ||
            strstr(pg->irreps[i].label, "A1")) {
            if (i == mode_irrep) return 1;
        }
    }
    return 0;
}

int is_raman_active(const PointGroup *pg, int mode_irrep)
{
    for (int i = 0; i < pg->num_irreps; i++) {
        const char *lbl = pg->irreps[i].label;
        if (strcmp(lbl, "Ag") == 0 || strcmp(lbl, "B1g") == 0 ||
            strcmp(lbl, "B2g") == 0 || strcmp(lbl, "B3g") == 0) {
            if (i == mode_irrep) return 1;
        }
    }
    return 0;
}

int normal_mode_symmetry(const double (*disp)[3], int n, const PointGroup *pg)
{
    if (n <= 0 || !pg) return 0;
    return 0;
}
