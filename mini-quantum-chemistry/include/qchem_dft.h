/**
 * @file qchem_dft.h
 * @brief Density Functional Theory (DFT) implementation
 *
 * Implements Kohn-Sham DFT with various exchange-correlation functionals.
 *
 * Kohn-Sham equations:
 *   [-1/2 * nabla^2 + v_eff(r)] * psi_i(r) = eps_i * psi_i(r)
 *
 *   v_eff(r) = v_ext(r) + v_H(r) + v_xc(r)
 *
 * where:
 *   v_ext = nuclear attraction potential
 *   v_H   = Hartree (Coulomb) potential from electron density
 *   v_xc  = exchange-correlation potential = delta E_xc / delta rho
 *
 * E_DFT = T_s[rho] + E_ne[rho] + J[rho] + E_xc[rho]
 *
 * References:
 *   - Kohn & Sham (1965) Phys. Rev. 140, A1133
 *   - Hohenberg & Kohn (1964) Phys. Rev. 136, B864
 *   - Becke (1988) Phys. Rev. A 38, 3098
 *   - Lee, Yang & Parr (1988) Phys. Rev. B 37, 785
 *   - Perdew, Burke & Ernzerhof (1996) PRL 77, 3865
 *   - MIT 8.421 / Caltech Ph 230
 */

#ifndef QCHEM_DFT_H
#define QCHEM_DFT_H

#include "qchem_scf.h"

/* ==========================================================================
 * L2: Electron Density on Grid
 * ========================================================================== */

/**
 * @brief Numerical integration grid point
 */
typedef struct {
    double x, y, z;     /**< Cartesian coordinates (Bohr) */
    double weight;      /**< Integration weight */
    int    atom_idx;    /**< Nearest atom for atom-centered grids */
} QCHEM_GridPoint;

/**
 * @brief Numerical integration grid (Becke multi-center)
 */
typedef struct {
    QCHEM_GridPoint *points;  /**< Array of grid points */
    int              npoints; /**< Number of grid points */
} QCHEM_Grid;

/**
 * @brief Create a Becke-style multi-center integration grid
 *
 * Combines atom-centered Lebedev angular grids with
 * radial quadrature (e.g., Euler-Maclaurin).
 *
 * @param mol       Molecule
 * @param n_radial  Number of radial points per atom
 * @param n_angular Number of angular (Lebedev) points
 * @return          Allocated grid (caller frees)
 */
QCHEM_Grid *qchem_grid_becke(const QCHEM_Molecule *mol,
                              int n_radial, int n_angular);

/**
 * @brief Free integration grid
 */
void qchem_grid_free(QCHEM_Grid *grid);

/**
 * @brief Evaluate electron density rho(r) at a grid point
 *
 * rho(r) = sum_{mu,nu} D_{mu,nu} * chi_mu(r) * chi_nu(r)
 *
 * @param basis  Basis set
 * @param D      Density matrix [nbf*nbf], row-major
 * @param x,y,z  Grid point coordinates (Bohr)
 * @return       Electron density rho (Bohr^{-3})
 */
double qchem_electron_density(const QCHEM_BasisSet *basis,
                               const double *D, double x, double y, double z);

/**
 * @brief Evaluate electron density and its gradient at a grid point
 *
 * @param basis  Basis set
 * @param D      Density matrix
 * @param x,y,z  Grid point
 * @param rho    Output: density
 * @param drho   Output: density gradient [3]
 */
void qchem_density_gradient(const QCHEM_BasisSet *basis,
                             const double *D, double x, double y, double z,
                             double *rho, double *drho);

/* ==========================================================================
 * L5: Exchange-Correlation Functionals
 * ========================================================================== */

/**
 * @brief XC functional family
 */
typedef enum {
    QCHEM_XC_LDA,       /**< Local Density Approximation (Slater exchange + VWN correlation) */
    QCHEM_XC_BLYP,      /**< Becke 88 exchange + Lee-Yang-Parr correlation */
    QCHEM_XC_B3LYP,     /**< Becke 3-parameter hybrid (20 percent HF exchange) */
    QCHEM_XC_PBE,       /**< Perdew-Burke-Ernzerhof GGA */
    QCHEM_XC_PBE0       /**< PBE hybrid (25 percent HF exchange) */
} QCHEM_XCType;

/**
 * @brief XC energy and potential on a grid
 */
typedef struct {
    double exc;         /**< Exchange-correlation energy density */
    double vxc;         /**< Exchange-correlation potential (scalar part) */
    double vxc_sigma;   /**< Derivative wrt reduced density gradient sigma */
} QCHEM_XCResult;

/**
 * @brief LDA exchange energy density
 *
 * e_x(rho) = -(3/4) * (3/pi)^(1/3) * rho^(4/3)
 *
 * Slater's X_alpha exchange with alpha = 2/3.
 *
 * @param rho  Electron density
 * @return     Exchange energy per unit volume (Hartree / Bohr^3)
 */
double qchem_xc_lda_exchange(double rho);

/**
 * @brief VWN (Vosko-Wilk-Nusair) LDA correlation energy density
 *
 * Reference: Vosko, Wilk & Nusair (1980) Can. J. Phys. 58, 1200
 *
 * @param rho  Electron density
 * @return     Correlation energy per unit volume (Hartree/Bohr^3)
 */
double qchem_xc_vwn_correlation(double rho);

/**
 * @brief Becke 88 GGA exchange enhancement factor
 *
 * F_x(s) = 1 + beta * s^2 / (1 + 6 * beta * s * arcsinh(s))
 *
 * where s = |grad rho| / (2 * (3*pi^2)^(1/3) * rho^(4/3)) is the
 * reduced density gradient.
 *
 * Reference: Becke (1988) Phys. Rev. A 38, 3098, Eq. (25)
 *
 * @param rho   Density
 * @param sigma |grad rho|^2
 * @return      Exchange energy density enhancement factor
 */
double qchem_xc_b88_exchange(double rho, double sigma);

/**
 * @brief LYP GGA correlation energy
 *
 * Reference: Lee, Yang & Parr (1988) Phys. Rev. B 37, 785
 *
 * @param rho   Density
 * @param sigma |grad rho|^2
 * @return      Correlation energy density (Hartree/Bohr^3)
 */
double qchem_xc_lyp_correlation(double rho, double sigma);

/**
 * @brief PBE GGA exchange-correlation
 *
 * Reference: Perdew, Burke & Ernzerhof (1996) PRL 77, 3865
 *
 * @param rho   Density
 * @param sigma |grad rho|^2
 * @param e_x   Output: exchange energy density
 * @param e_c   Output: correlation energy density
 */
void qchem_xc_pbe(double rho, double sigma, double *e_x, double *e_c);

/**
 * @brief B3LYP hybrid functional
 *
 * E_xc = E_xc(LDA) + a0*(E_x(HF) - E_x(LDA)) + a_x*(E_x(B88) - E_x(LDA))
 *        + a_c*(E_c(LYP) - E_c(LDA))
 *
 * with a0=0.20, a_x=0.72, a_c=0.81 (Becke 1993).
 *
 * @param rho         Density
 * @param sigma       |grad rho|^2
 * @param e_x_hf      Exact HF exchange energy density for this point
 * @param e_xc        Output: XC energy density
 */
void qchem_xc_b3lyp(double rho, double sigma, double e_x_hf, double *e_xc);

/* ==========================================================================
 * L5: Numerical Integration of XC Energy
 * ========================================================================== */

/**
 * @brief Compute XC energy by numerical integration over grid
 *
 * E_xc = sum_{grid points} w_i * e_xc(rho(r_i), sigma(r_i)) * rho(r_i)
 *
 * where w_i is the quadrature weight.
 *
 * @param basis   Basis set
 * @param D       Density matrix [nbf*nbf]
 * @param grid    Integration grid
 * @param xc_type XC functional to use
 * @return        XC energy (Hartree)
 */
double qchem_dft_xc_energy(const QCHEM_BasisSet *basis,
                            const double *D, const QCHEM_Grid *grid,
                            QCHEM_XCType xc_type);

/**
 * @brief Build XC contribution to the Kohn-Sham (Fock) matrix
 *
 * V_xc[mu,nu] = integral chi_mu(r) * v_xc(r) * chi_nu(r) dr
 *
 * Evaluated by numerical integration on the Becke grid.
 *
 * @param basis   Basis set
 * @param D       Density matrix
 * @param grid    Integration grid
 * @param xc_type XC functional
 * @param Vxc     Output XC potential matrix [nbf*nbf], row-major
 */
void qchem_dft_xc_potential(const QCHEM_BasisSet *basis,
                             const double *D, const QCHEM_Grid *grid,
                             QCHEM_XCType xc_type, double *Vxc);

/* ==========================================================================
 * L6: Kohn-Sham DFT Solver
 * ========================================================================== */

/**
 * @brief Run Kohn-Sham DFT calculation
 *
 * Self-consistent field procedure identical to Hartree-Fock,
 * but replacing the exchange term with an XC functional.
 *
 * Kohn-Sham Fock matrix:
 *   F_KS = H_core + J[D] + V_xc[D]
 *
 * where J[D] is the Coulomb (Hartree) matrix from the density.
 *
 * @param basis       Basis set with molecule
 * @param params      SCF convergence parameters
 * @param xc_type     Exchange-correlation functional
 * @param n_radial    Radial grid points per atom
 * @param n_angular   Angular grid points
 * @return            SCF result with KS orbital energies
 */
QCHEM_SCFResult *qchem_dft_ks(QCHEM_BasisSet *basis,
                               const QCHEM_SCFParams *params,
                               QCHEM_XCType xc_type,
                               int n_radial, int n_angular);

/**
 * @brief Compute Hartree (Coulomb) matrix J from density
 *
 * J[mu,nu] = sum_{lambda,sigma} D_{lambda,sigma} * (mu nu | lambda sigma)
 *
 * @param nbf       Number of basis functions
 * @param D         Density matrix [nbf*nbf]
 * @param eri_vals  ERI values
 * @param eri_idx   ERI indices [4*n_int]
 * @param n_int     Number of ERIs
 * @param J         Output Coulomb matrix [nbf*nbf], row-major
 */
void qchem_coulomb_matrix(int nbf, const double *D,
                           const double *eri_vals, const int *eri_idx,
                           int n_int, double *J);

/**
 * @brief Compute KS Fock matrix F_KS = H_core + J + V_xc
 */
void qchem_fock_matrix_ks(int nbf, const double *H_core,
                           const double *J, const double *Vxc, double *F);

/**
 * @brief Compute DFT total energy
 *
 * E_DFT = sum_{mu,nu} D_{mu,nu} * (H_core + 0.5*J + V_xc)_{mu,nu} + E_xc
 *
 * (accounts for double-counting correction in DFT energy expression)
 */
double qchem_dft_total_energy(int nbf, const double *H_core,
                               const double *J, const double *Vxc,
                               const double *D, double e_xc_grid);

#endif /* QCHEM_DFT_H */
