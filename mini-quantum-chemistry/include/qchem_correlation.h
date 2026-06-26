/**
 * @file qchem_correlation.h
 * @brief Post-Hartree-Fock electron correlation methods
 *
 * Implements methods for computing electron correlation energy
 * beyond the mean-field Hartree-Fock approximation.
 *
 * Methods covered:
 *   - MP2 (Moller-Plesset 2nd-order perturbation theory)
 *   - MP3 (3rd-order)
 *   - CCSD (Coupled Cluster Singles and Doubles)
 *   - Full CI in minimal basis (for small systems)
 *
 * Correlation energy definition:
 *   E_corr = E_exact - E_HF
 *
 * References:
 *   - Moller & Plesset (1934) Phys. Rev. 46, 618
 *   - Szabo & Ostlund, Ch. 6 "Electron Correlation"
 *   - Helgaker et al., Ch. 10-13
 *   - Purvis & Bartlett (1982) JCP 76, 1910
 *   - MIT 8.421 / Stanford PHYSICS 330 (QFT methods for many-body)
 */

#ifndef QCHEM_CORRELATION_H
#define QCHEM_CORRELATION_H

#include "qchem_scf.h"

/* ==========================================================================
 * L2: Orbital Space Transformation
 * ========================================================================== */

/**
 * @brief Transform ERIs from AO to MO basis
 *
 * (ia|jb) = sum_{mu,nu,lambda,sigma} C_{mu,i} C_{nu,a} C_{lambda,j} C_{sigma,b}
 *           * (mu nu | lambda sigma)
 *
 * where i,j = occupied, a,b = virtual.
 *
 * @param nbf     Number of AOs
 * @param nocc    Number of occupied MOs
 * @param nvirt   Number of virtual MOs
 * @param C       MO coefficients [nbf*nbf], column-major
 * @param ao_vals AO-basis ERI values
 * @param ao_idx  AO-basis ERI packed indices [4*n_int]
 * @param n_int   Number of AO ERIs
 * @param mo_eri  Output: MO-basis ERIs (ia|jb), size [nocc*nvirt * nocc*nvirt]
 */
void qchem_ao_to_mo_eri(int nbf, int nocc, int nvirt,
                         const double *C,
                         const double *ao_vals, const int *ao_idx, int n_int,
                         double *mo_eri);

/* ==========================================================================
 * L5: MP2 Correlation Energy
 * ========================================================================== */

/**
 * @brief Compute MP2 correlation energy
 *
 * E_MP2 = (1/4) * sum_{i,j}^{occ} sum_{a,b}^{virt}
 *         |<ij||ab>|^2 / (eps_i + eps_j - eps_a - eps_b)
 *
 * where <ij||ab> = (ia|jb) - (ib|ja) is the antisymmetrized integral.
 *
 * Assumes spin-restricted closed-shell formalism with spatial orbitals.
 * The factor 1/4 accounts for the two spin cases per spatial orbital pair.
 *
 * Reference: Szabo & Ostlund, Eq. (6.54)
 *
 * @param nocc       Number of occupied spatial orbitals
 * @param nvirt      Number of virtual spatial orbitals
 * @param mo_eri     MO-basis ERIs (ia|jb), size [nocc*nvirt * nocc*nvirt]
 * @param eps_occ    Occupied orbital energies [nocc]
 * @param eps_virt   Virtual orbital energies [nvirt]
 * @return           MP2 correlation energy (Hartree)
 */
double qchem_mp2_energy(int nocc, int nvirt, const double *mo_eri,
                         const double *eps_occ, const double *eps_virt);

/**
 * @brief Compute MP2 total energy
 *
 * E_total(MP2) = E_HF + E_MP2
 */
double qchem_mp2_total(double e_hf, double e_mp2_corr);

/* ==========================================================================
 * L5: MP3 Correlation Energy
 * ========================================================================== */

/**
 * @brief Compute MP3 correlation energy
 *
 * E_MP3 = E_MP2 + E^(3)
 *
 * where E^(3) involves double sums over occupied/virtual with
 * more complex denominator products.
 *
 * Reference: Szabo & Ostlund, Eq. (6.56)-(6.58)
 *
 * @param nocc       Number of occupied spatial orbitals
 * @param nvirt      Number of virtual spatial orbitals
 * @param mo_eri     MO-basis ERIs (ia|jb)
 * @param eps_occ    Occupied orbital energies [nocc]
 * @param eps_virt   Virtual orbital energies [nvirt]
 * @return           MP3 correlation energy (Hartree)
 */
double qchem_mp3_energy(int nocc, int nvirt, const double *mo_eri,
                         const double *eps_occ, const double *eps_virt);

/**
 * @brief Compute MP3 total energy
 */
double qchem_mp3_total(double e_hf, double e_mp3_corr);

/* ==========================================================================
 * L8: CCSD (Coupled Cluster Singles and Doubles)
 * ========================================================================== */

/**
 * @brief CCSD amplitudes and energy result
 */
typedef struct {
    int     nocc;          /**< Number of occupied orbitals */
    int     nvirt;         /**< Number of virtual orbitals */
    double  e_ccsd;        /**< CCSD correlation energy (Hartree) */
    double  e_ccsd_total;  /**< Total CCSD energy (Hartree) */
    double  *t1;           /**< T1 amplitudes [nocc*nvirt] */
    double  *t2;           /**< T2 amplitudes [nocc*nocc*nvirt*nvirt] */
    int     n_iter;        /**< Number of CC iterations */
    int     converged;     /**< 1 if converged */
} QCHEM_CCSDResult;

/**
 * @brief Allocate CCSD result
 */
QCHEM_CCSDResult *qchem_ccsd_result_create(int nocc, int nvirt);

/**
 * @brief Free CCSD result
 */
void qchem_ccsd_result_free(QCHEM_CCSDResult *cc);

/**
 * @brief Run CCSD calculation
 *
 * Solves the coupled cluster equations:
 *   E_CC = <0| exp(-T) H exp(T) |0>
 *
 * where T = T1 + T2:
 *   T1 = sum_{i,a} t_i^a a_a^dagger a_i
 *   T2 = (1/4) sum_{i,j,a,b} t_{ij}^{ab} a_a^dagger a_b^dagger a_j a_i
 *
 * Uses Jacobi iteration on the CCSD amplitude equations.
 *
 * Reference: Purvis & Bartlett (1982), Stanton et al. (1991)
 *
 * @param nocc     Number of occupied orbitals
 * @param nvirt    Number of virtual orbitals
 * @param mo_eri   MO-basis ERIs (ia|jb)
 * @param eps_occ  Occupied orbital energies
 * @param eps_virt Virtual orbital energies
 * @param e_hf     Hartree-Fock reference energy
 * @param max_iter Maximum iterations (e.g., 100)
 * @param tol      Convergence tolerance (e.g., 1e-8)
 * @return         CCSD result (caller frees)
 */
QCHEM_CCSDResult *qchem_ccsd(int nocc, int nvirt,
                              const double *mo_eri,
                              const double *eps_occ, const double *eps_virt,
                              double e_hf, int max_iter, double tol);

/* ==========================================================================
 * L6: Full CI in Minimal Basis
 * ========================================================================== */

/**
 * @brief Full Configuration Interaction for minimal (2-electron) systems
 *
 * For a 2-electron system in N basis functions, the FCI space
 * consists of all Slater determinants from distributing 2 electrons
 * among 2*N spin-orbitals.
 *
 * The FCI Hamiltonian matrix is constructed and diagonalized.
 *
 * @param nbf       Number of spatial basis functions
 * @param n_elec    Number of electrons (typically 2)
 * @param H_core    AO core Hamiltonian [nbf*nbf]
 * @param ao_vals   AO ERIs values
 * @param ao_idx    AO ERI indices [4*n_int]
 * @param n_int     Number of AO ERIs
 * @param e_fci     Output: FCI total energy (Hartree)
 * @param e_corr    Output: Correlation energy = E_FCI - E_HF
 * @return          0 = success
 */
int qchem_fci_2e(int nbf, int n_elec, const double *H_core,
                  const double *ao_vals, const int *ao_idx, int n_int,
                  double *e_fci, double *e_corr);

/**
 * @brief Compute correlation energy as E_exact - E_HF
 *
 * Definition: E_corr = E_exact - E_HF
 * Always negative: electron correlation lowers the total energy.
 */
double qchem_correlation_energy(double e_exact, double e_hf);

#endif /* QCHEM_CORRELATION_H */
