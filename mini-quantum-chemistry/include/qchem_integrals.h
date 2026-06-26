/**
 * @file qchem_integrals.h
 * @brief Molecular integrals for Gaussian-based quantum chemistry
 *
 * Implements all one-electron and two-electron integrals using
 * Cartesian Gaussians and the Obara-Saika recurrence relations.
 *
 * References:
 *   - Szabo & Ostlund, Ch. 3, Appendix A
 *   - Obara & Saika (1986) JCP 84, 3963
 *   - Helgaker, Jorgensen & Olsen, Ch. 9
 */

#ifndef QCHEM_INTEGRALS_H
#define QCHEM_INTEGRALS_H

#include "qchem_basis.h"

/* ==========================================================================
 * L3: Boys Function F_n(x)
 * ========================================================================== */

/**
 * @brief Compute the Boys function F_n(x) for Coulomb integrals
 *
 * F_n(x) = integral_0^1 t^{2n} * exp(-x * t^2) dt
 *
 * Appears in ERI and nuclear attraction integral evaluation.
 * Uses downward recurrence for numerical stability.
 *
 * @param n  Order: 0 <= n <= 20
 * @param x  Argument: x >= 0
 * @return   F_n(x) value
 */
double qchem_boys_function(int n, double x);

/* ==========================================================================
 * L4: One-Electron Integrals
 * ========================================================================== */

/**
 * @brief Kinetic energy integral between two primitive Gaussians
 *
 * T_ab = <a | -1/2 * nabla^2 | b>   (Hartree)
 */
double qchem_kinetic_primitive(const QCHEM_Primitive *a,
                                const QCHEM_Primitive *b,
                                double Ax, double Ay, double Az,
                                double Bx, double By, double Bz);

/**
 * @brief Build kinetic energy matrix T for a basis set
 *
 * T[mu,nu] = <mu| -1/2 nabla^2 |nu>, dimension nbf x nbf, row-major.
 */
void qchem_kinetic_matrix(QCHEM_BasisSet *basis, double *T);

/**
 * @brief Nuclear attraction integral for one nucleus
 *
 * V_ab(C) = <a | -Z_C / |r - R_C| | b>   (Hartree)
 *
 * @param Cx,Cy,Cz  Nuclear position (Bohr)
 * @param Z_C       Nuclear charge
 */
double qchem_nuclear_attraction_primitive(const QCHEM_Primitive *a,
                                           const QCHEM_Primitive *b,
                                           double Ax, double Ay, double Az,
                                           double Bx, double By, double Bz,
                                           double Cx, double Cy, double Cz,
                                           double Z_C);

/**
 * @brief Build nuclear attraction matrix summed over all nuclei
 *
 * V[mu,nu] = sum_C <mu| -Z_C / |r - R_C| |nu>
 */
void qchem_nuclear_attraction_matrix(QCHEM_BasisSet *basis, double *V);

/**
 * @brief Build core Hamiltonian H_core = T + V
 *
 * H_core[mu,nu] = T[mu,nu] + V[mu,nu]
 */
void qchem_core_hamiltonian(QCHEM_BasisSet *basis, double *H);

/* ==========================================================================
 * L4: Two-Electron Repulsion Integrals (ERI)
 * ========================================================================== */

/**
 * @brief Compute a single ERI over primitive Gaussians (chemist notation)
 *
 * (ab|cd) = int int chi_a(r1) chi_b(r1) (1/r12) chi_c(r2) chi_d(r2) dr1 dr2
 *
 * Uses the Obara-Saika recurrence relations.
 *
 * @return ERI value in Hartree
 */
double qchem_eri_primitive(const QCHEM_Primitive *a,
                            const QCHEM_Primitive *b,
                            const QCHEM_Primitive *c,
                            const QCHEM_Primitive *d,
                            double Ax, double Ay, double Az,
                            double Bx, double By, double Bz,
                            double Cx, double Cy, double Cz,
                            double Dx, double Dy, double Dz);

/**
 * @brief Contracted two-electron integral summing over primitives
 */
double qchem_eri_contracted(const QCHEM_Shell *shA, int contrA,
                             const QCHEM_Shell *shB, int contrB,
                             const QCHEM_Shell *shC, int contrC,
                             const QCHEM_Shell *shD, int contrD);

/**
 * @brief Build ERI tensor with Cauchy-Schwarz screening
 *
 * Computes all unique (mu nu | lambda sigma) integrals.
 * Stores values and packed 4-index labels.
 *
 * Cauchy-Schwarz: |(mu nu|ls)| <= sqrt( (mu nu|mu nu) * (ls|ls) )
 *
 * @param threshold  Screening threshold (e.g., 1e-10)
 */
void qchem_eri_tensor(QCHEM_BasisSet *basis, int *n_int,
                       double **values, int **indices, double threshold);

/* ==========================================================================
 * L7: Dipole Moment Integrals
 * ========================================================================== */

/**
 * @brief Dipole moment integral component <a | r_k | b> (Bohr)
 * @param k  0=x, 1=y, 2=z
 */
double qchem_dipole_primitive(const QCHEM_Primitive *a,
                               const QCHEM_Primitive *b,
                               double Ax, double Ay, double Az,
                               double Bx, double By, double Bz,
                               int k);

/**
 * @brief Build dipole matrices for x, y, z components
 */
void qchem_dipole_matrices(QCHEM_BasisSet *basis,
                            double *Dx, double *Dy, double *Dz);

#endif /* QCHEM_INTEGRALS_H */
