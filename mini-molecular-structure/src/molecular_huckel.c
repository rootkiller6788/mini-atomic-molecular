#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "molecular_huckel.h"

#define PI 3.14159265358979323846

/* =========================================================================
 * L3: Huckel Molecular Orbital Theory
 *
 * The simplest quantum chemical method, treating pi electrons
 * in conjugated hydrocarbons using a tight-binding model.
 *
 * Parameters:
 *   alpha (Coulomb integral): energy of an electron in a 2p_z orbital
 *   beta (resonance integral): interaction between adjacent 2p_z orbitals
 *
 * Assumptions:
 *   1. Sigma-pi separability (planar molecules)
 *   2. Zero differential overlap (neglect S_ij for i != j)
 *   3. Only nearest-neighbor resonance integrals
 *   4. All C atoms identical (alpha_i = alpha, beta_ij = beta)
 *
 * Despite its simplicity, HMO theory correctly predicts:
 *   - Aromaticity (4n+2 rule)
 *   - UV-Vis absorption trends in polyenes
 *   - Reactivity indices (free valence, frontier orbitals)
 * ========================================================================= */

/* =========================================================================
 * L3: Build Huckel Matrix from Connectivity
 *
 * H_{ii} = alpha_i (diagonal)
 * H_{ij} = beta if atoms i,j are bonded (off-diagonal, nearest-neighbor)
 * H_{ij} = 0 otherwise (all other interactions neglected)
 * ========================================================================= */

void huckel_build_matrix(HuckelSystem *sys)
{
    for (int i = 0; i < sys->n_atoms; i++) {
        for (int j = 0; j < sys->n_atoms; j++) {
            if (i == j) {
                sys->eigenvalues[i] = sys->alpha[i];
            } else if (sys->connectivity[i][j]) {
                sys->eigenvalues[i] = sys->beta;
            } else {
                sys->eigenvalues[i] = 0.0;
            }
        }
    }
}

void huckel_set_heteroatom(HuckelSystem *sys, int idx, double h, double k)
{
    if (idx >= 0 && idx < sys->n_atoms) {
        sys->alpha[idx] += h * sys->beta;
        for (int j = 0; j < sys->n_atoms; j++) {
            if (sys->connectivity[idx][j]) {
                sys->connectivity[idx][j] = (int)(k * 2.0);
                sys->connectivity[j][idx] = (int)(k * 2.0);
            }
        }
    }
}

/* =========================================================================
 * L3: Construct Huckel System for Linear and Cyclic Polyenes
 *
 * Linear C_n H_{n+2} (e.g., butadiene n=4, hexatriene n=6):
 *   Open chain with alternating single/double bonds.
 *   Connectivity: atom i bonded to i-1 and i+1 (except endpoints).
 *
 * Cyclic C_n H_n (e.g., benzene n=6, cyclooctatetraene n=8):
 *   Closed ring, atom 0 bonded to atom n-1 as well.
 * ========================================================================= */

void huckel_linear_polyene(HuckelSystem *sys, int n)
{
    if (n > HUCKEL_MAX_ATOMS) n = HUCKEL_MAX_ATOMS;
    sys->n_atoms = n;
    sys->beta = -1.0;
    memset(sys->connectivity, 0, sizeof(sys->connectivity));
    for (int i = 0; i < n; i++) {
        sys->alpha[i] = 0.0;
        if (i > 0) sys->connectivity[i][i-1] = 1;
        if (i < n-1) sys->connectivity[i][i+1] = 1;
    }
}

void huckel_cyclic_polyene(HuckelSystem *sys, int n)
{
    if (n > HUCKEL_MAX_ATOMS) n = HUCKEL_MAX_ATOMS;
    sys->n_atoms = n;
    sys->beta = -1.0;
    memset(sys->connectivity, 0, sizeof(sys->connectivity));
    for (int i = 0; i < n; i++) {
        sys->alpha[i] = 0.0;
        sys->connectivity[i][(i+1)%n] = 1;
        sys->connectivity[i][(i-1+n)%n] = 1;
    }
}

/* =========================================================================
 * L6: Huckel Systems for Common Polycyclic Aromatics
 * ========================================================================= */

int huckel_polycyclic(HuckelSystem *sys, const char *name)
{
    if (strcmp(name, "benzene") == 0) {
        huckel_cyclic_polyene(sys, 6);
        return 0;
    } else if (strcmp(name, "naphthalene") == 0) {
        sys->n_atoms = 10;
        sys->beta = -1.0;
        memset(sys->connectivity, 0, sizeof(sys->connectivity));
        for (int i = 0; i < 10; i++) sys->alpha[i] = 0.0;
        int bonds[][2] = {{0,1},{1,2},{2,3},{3,4},{4,5},{5,6},{6,7},{7,8},{8,9},{9,0},{4,9}};
        int nb = 11;
        for (int b = 0; b < nb; b++) {
            sys->connectivity[bonds[b][0]][bonds[b][1]] = 1;
            sys->connectivity[bonds[b][1]][bonds[b][0]] = 1;
        }
        return 0;
    } else if (strcmp(name, "anthracene") == 0) {
        sys->n_atoms = 14;
        sys->beta = -1.0;
        memset(sys->connectivity, 0, sizeof(sys->connectivity));
        for (int i = 0; i < 14; i++) sys->alpha[i] = 0.0;
        int bonds14[][2] = {{0,1},{1,2},{2,3},{3,4},{4,5},{5,6},{6,7},{7,8},
            {8,9},{9,10},{10,11},{11,12},{12,13},{13,0},{4,13},{8,9},{10,11}};
        for (int b = 0; b < 17; b++) {
            sys->connectivity[bonds14[b][0]][bonds14[b][1]] = 1;
            sys->connectivity[bonds14[b][1]][bonds14[b][0]] = 1;
        }
        return 0;
    }
    return -1;
}

/* =========================================================================
 * L5: Jacobi Eigenvalue Algorithm for Symmetric Huckel Matrix
 *
 * Classic Jacobi rotation method for real symmetric matrices.
 * Iteratively applies Givens rotations to zero out off-diagonal
 * elements, converging to the eigenvalues (diagonal) and
 * eigenvectors (product of all rotation matrices).
 *
 * For HMO, matrices are small (n <= 64 typically) so Jacobi is efficient.
 * Complexity: O(n^3) per sweep, typically ~6-10 sweeps for convergence.
 * ========================================================================= */

int huckel_diagonalize(HuckelSystem *sys, int max_iter, double tol)
{
    int n = sys->n_atoms;
    if (n <= 0 || n > HUCKEL_MAX_ATOMS) return -1;
    double *a = (double*)malloc(n * n * sizeof(double));
    double *v = (double*)malloc(n * n * sizeof(double));
    if (!a || !v) { free(a); free(v); return -1; }
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (i == j) a[i*n+j] = sys->alpha[i];
            else if (sys->connectivity[i][j]) a[i*n+j] = sys->beta;
            else a[i*n+j] = 0.0;
            v[i*n+j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int iter = 0; iter < max_iter; iter++) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; i++) {
            for (int j = i+1; j < n; j++) {
                if (fabs(a[i*n+j]) > max_off) {
                    max_off = fabs(a[i*n+j]);
                    p = i; q = j;
                }
            }
        }
        if (max_off < tol) break;
        double theta;
        if (fabs(a[p*n+p] - a[q*n+q]) < tol) {
            theta = PI / 4.0;
        } else {
            theta = 0.5 * atan2(2.0 * a[p*n+q], a[p*n+p] - a[q*n+q]);
        }
        double c = cos(theta), s = sin(theta);
        double app = a[p*n+p], aqq = a[q*n+q];
        a[p*n+p] = c*c*app + s*s*aqq - 2.0*s*c*a[p*n+q];
        a[q*n+q] = s*s*app + c*c*aqq + 2.0*s*c*a[p*n+q];
        a[p*n+q] = 0.0;
        a[q*n+p] = 0.0;
        for (int i = 0; i < n; i++) {
            if (i != p && i != q) {
                double aip = a[i*n+p], aiq = a[i*n+q];
                a[i*n+p] = c*aip - s*aiq;
                a[p*n+i] = a[i*n+p];
                a[i*n+q] = s*aip + c*aiq;
                a[q*n+i] = a[i*n+q];
            }
            double vip = v[i*n+p], viq = v[i*n+q];
            v[i*n+p] = c*vip - s*viq;
            v[i*n+q] = s*vip + c*viq;
        }
    }
    for (int i = 0; i < n; i++) {
        sys->eigenvalues[i] = a[i*n+i];
        for (int j = 0; j < n; j++) {
            sys->eigenvectors[i][j] = v[j*n+i];
        }
    }
    for (int i = 0; i < n-1; i++) {
        for (int j = i+1; j < n; j++) {
            if (sys->eigenvalues[i] > sys->eigenvalues[j]) {
                double te = sys->eigenvalues[i];
                sys->eigenvalues[i] = sys->eigenvalues[j];
                sys->eigenvalues[j] = te;
                for (int k = 0; k < n; k++) {
                    double tv = sys->eigenvectors[k][i];
                    sys->eigenvectors[k][i] = sys->eigenvectors[k][j];
                    sys->eigenvectors[k][j] = tv;
                }
            }
        }
    }
    free(a); free(v);
    return 0;
}

/* =========================================================================
 * L5: Verify Huckel Eigensolution
 *
 * Computes max|H*c_i - eps_i*c_i| over all eigenvectors.
 * Should be < 1e-10 for a converged Jacobi diagonalization.
 * ========================================================================= */

double huckel_verify(const HuckelSystem *sys)
{
    int n = sys->n_atoms;
    double max_err = 0.0;
    for (int k = 0; k < n; k++) {
        for (int i = 0; i < n; i++) {
            double hc = 0.0;
            for (int j = 0; j < n; j++) {
                if (i == j) hc += sys->alpha[i] * sys->eigenvectors[j][k];
                else if (sys->connectivity[i][j]) hc += sys->beta * sys->eigenvectors[j][k];
            }
            double err = fabs(hc - sys->eigenvalues[k] * sys->eigenvectors[i][k]);
            if (err > max_err) max_err = err;
        }
    }
    return max_err;
}

/* =========================================================================
 * L3: Pi-Electron Energy and Delocalization Energy
 *
 * E_pi = sum_i n_i * epsilon_i
 * where n_i = 2 (doubly occupied), 1 (singly), or 0 (empty).
 *
 * Delocalization energy: E_deloc = E_pi(conjugated) - E_pi(localized)
 * where localized reference = n_bonds * 2*(alpha+beta).
 * Positive delocalization energy = stabilization from conjugation.
 * ========================================================================= */

double huckel_pi_energy(const HuckelSystem *sys, int n_electrons)
{
    double E = 0.0;
    int n_occ = n_electrons / 2;
    for (int i = 0; i < n_occ && i < sys->n_atoms; i++) {
        E += 2.0 * sys->eigenvalues[i];
    }
    if (n_electrons % 2 == 1 && n_occ < sys->n_atoms) {
        E += sys->eigenvalues[n_occ];
    }
    return E;
}

double huckel_delocalization_energy(const HuckelSystem *sys, int n_electrons)
{
    double E_pi = huckel_pi_energy(sys, n_electrons);
    int n_bonds = 0;
    for (int i = 0; i < sys->n_atoms; i++) {
        for (int j = i+1; j < sys->n_atoms; j++) {
            if (sys->connectivity[i][j]) n_bonds++;
        }
    }
    double E_localized = n_bonds * 2.0 * (0.0 + sys->beta);
    return E_pi - E_localized;
}

/* =========================================================================
 * L3: Frontier Orbital Energies
 *
 * HOMO = highest occupied molecular orbital
 * LUMO = lowest unoccupied molecular orbital
 * Gap = E_LUMO - E_HOMO governs UV-Vis absorption and chemical reactivity.
 * ========================================================================= */

double huckel_homo(const HuckelSystem *sys, int n_electrons)
{
    int idx = (n_electrons - 1) / 2;
    if (idx < 0) idx = 0;
    if (idx >= sys->n_atoms) idx = sys->n_atoms - 1;
    return sys->eigenvalues[idx];
}

double huckel_lumo(const HuckelSystem *sys, int n_electrons)
{
    int idx = n_electrons / 2;
    if (idx >= sys->n_atoms) idx = sys->n_atoms - 1;
    return sys->eigenvalues[idx];
}

double huckel_gap(const HuckelSystem *sys, int n_electrons)
{
    return huckel_lumo(sys, n_electrons) - huckel_homo(sys, n_electrons);
}

/* =========================================================================
 * L3: Charge Density, Bond Order, Free Valence
 *
 * Charge density: q_i = sum_{k occ} n_k * |c_{ik}|^2
 * Bond order: p_{ij} = sum_{k occ} n_k * c_{ik} * c_{jk}
 * Free valence: F_i = sqrt(3) - sum_j p_{ij}  (for sp2 C atoms)
 * ========================================================================= */

void huckel_charge_density(const HuckelSystem *sys, int ne, double *charges)
{
    int n_occ = ne / 2;
    for (int i = 0; i < sys->n_atoms; i++) {
        charges[i] = 0.0;
        for (int k = 0; k < n_occ && k < sys->n_atoms; k++) {
            charges[i] += 2.0 * sys->eigenvectors[i][k] * sys->eigenvectors[i][k];
        }
        if (ne % 2 == 1 && n_occ < sys->n_atoms) {
            charges[i] += sys->eigenvectors[i][n_occ] * sys->eigenvectors[i][n_occ];
        }
    }
}

double huckel_bond_order(const HuckelSystem *sys, int ne, int i, int j)
{
    if (!sys->connectivity[i][j]) return 0.0;
    int n_occ = ne / 2;
    double p = 0.0;
    for (int k = 0; k < n_occ && k < sys->n_atoms; k++) {
        p += 2.0 * sys->eigenvectors[i][k] * sys->eigenvectors[j][k];
    }
    if (ne % 2 == 1 && n_occ < sys->n_atoms) {
        p += sys->eigenvectors[i][n_occ] * sys->eigenvectors[j][n_occ];
    }
    return p;
}

double huckel_free_valence(const HuckelSystem *sys, int idx, int ne)
{
    double sum_p = 0.0;
    for (int j = 0; j < sys->n_atoms; j++) {
        if (sys->connectivity[idx][j]) {
            sum_p += huckel_bond_order(sys, ne, idx, j);
        }
    }
    return sqrt(3.0) - sum_p;
}

/* =========================================================================
 * L7: Fukui Reactivity Indices (Frontier Electron Density)
 *
 * f_E(i) = |c_{i,HOMO}|^2  (electrophilic attack, electron donor)
 * f_N(i) = |c_{i,LUMO}|^2  (nucleophilic attack, electron acceptor)
 *
 * These predict regioselectivity in organic reactions.
 * Higher f_E -> site for electrophilic substitution.
 * ========================================================================= */

void huckel_frontier_density(const HuckelSystem *sys, int ne,
                             double *fukui_e, double *fukui_n)
{
    int i_homo = (ne - 1) / 2;
    int i_lumo = ne / 2;
    if (i_homo < 0) i_homo = 0;
    if (i_lumo >= sys->n_atoms) i_lumo = sys->n_atoms - 1;
    for (int i = 0; i < sys->n_atoms; i++) {
        fukui_e[i] = sys->eigenvectors[i][i_homo] * sys->eigenvectors[i][i_homo];
        fukui_n[i] = sys->eigenvectors[i][i_lumo] * sys->eigenvectors[i][i_lumo];
    }
}

/* =========================================================================
 * L4: Huckel 4n+2 Rule (Aromaticity)
 *
 * 4n+2 pi electrons -> aromatic (stable, diatropic ring current)
 * 4n pi electrons   -> antiaromatic (unstable, paratropic)
 *
 * Examples:
 *   Benzene (6e): 4*1+2 -> aromatic
 *   Cyclobutadiene (4e): 4*1 -> antiaromatic
 *   Cyclooctatetraene (8e): tub-shaped, avoids antiaromaticity
 * ========================================================================= */

int huckel_aromaticity_rule(int n_pi)
{
    if (n_pi <= 0) return 0;
    if ((n_pi - 2) % 4 == 0) return 1;
    if (n_pi % 4 == 0) return -1;
    return 0;
}

double huckel_aromatic_stabilization(const HuckelSystem *sys, int ne)
{
    return huckel_delocalization_energy(sys, ne);
}

/* =========================================================================
 * L6: Frost-Musulin Circle Mnemonic
 *
 * For cyclic polyenes C_n H_n, the pi orbital energies correspond
 * to the vertices of a regular n-gon inscribed in a circle of
 * radius |2*beta|, with one vertex at the bottom.
 *
 * eps_k = alpha + 2*beta*cos(2*pi*k/n)
 *
 * This elegant geometric construction directly shows the 4n+2 rule:
 * closed-shell configurations require completely filled degenerate
 * levels, which happens only when n = 4m+2.
 * ========================================================================= */

void frost_musulin_energies(int n, double beta, double *energies)
{
    for (int k = 0; k < n; k++) {
        energies[k] = 2.0 * beta * cos(2.0 * PI * k / n);
    }
}

/* =========================================================================
 * L4: Analytical Solutions for Linear and Cyclic Polyenes
 *
 * Linear polyene C_n H_{n+2}:
 *   eps_k = alpha + 2*beta*cos(k*pi/(n+1)),  k = 1,2,...,n
 *   c_{kj} = sqrt(2/(n+1)) * sin(k*j*pi/(n+1)),  j = 1,2,...,n
 *
 * Cyclic polyene C_n H_n:
 *   eps_k = alpha + 2*beta*cos(2*pi*k/n),  k = 0,1,...,n-1
 *   (degenerate for k != 0 and k != n/2)
 *
 * These analytical solutions verify the correctness of numerical
 * diagonalization and reveal the mathematical structure: the Huckel
 * matrix for linear/cyclic polyenes is a tridiagonal/circulant Toeplitz
 * matrix whose eigenvalues/eigenvectors are known analytically.
 * ========================================================================= */

double huckel_linear_energy(int n, int k, double alpha, double beta)
{
    if (k < 1 || k > n) return 0.0;
    return alpha + 2.0 * beta * cos(k * PI / (n + 1.0));
}

double huckel_cyclic_energy(int n, int k, double alpha, double beta)
{
    if (k < 0 || k >= n) return 0.0;
    return alpha + 2.0 * beta * cos(2.0 * PI * k / n);
}

double huckel_coefficient_linear(int n, int k, int j)
{
    if (k < 1 || k > n || j < 1 || j > n) return 0.0;
    return sqrt(2.0 / (n + 1.0)) * sin(k * j * PI / (n + 1.0));
}
