/**
 * bec_optical.c -- BEC in Optical Lattices: Bose-Hubbard, BEC-BCS Crossover
 *
 * References:
 *   Morsch & Oberthaler, RMP 78, 179 (2006)
 *   Bloch et al., RMP 80, 885 (2008)
 *   Jaksch & Zoller, Ann. Phys. 315, 52 (2005)
 *   Zwerger (ed.) "The BCS-BEC Crossover" (2012)
 *
 * L2: Optical lattice potentials, Bloch bands
 * L3: Bose-Hubbard model, band structure
 * L8: Superfluid-Mott insulator transition, BEC-BCS crossover
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include "bec_core.h"
#include "bec_optical.h"

/* ============================================================
 * L2: Optical Lattice Potentials
 * ============================================================ */

/**
 * 1D optical lattice (standing wave) potential.
 *
 * V_opt(x) = V_0 * sin^2(k_L * x) = (V_0/2) * (1 - cos(2*k_L*x))
 *
 * This is created by two counter-propagating laser beams of
 * wavelength lambda_L = 2*pi/k_L. The lattice period is
 * d = lambda_L/2 = pi/k_L.
 *
 * The depth V_0 is typically measured in units of recoil energy:
 *   E_R = hbar^2 * k_L^2 / (2*m)
 *
 * For 87Rb and lambda_L = 1064 nm: E_R ~ k_B * 180 nK.
 * Typical lattice depths: V_0 = 1-30 E_R.
 */
double bec_optical_lattice_1d(double x, double V0, double k_L)
{
    double arg = k_L * x;
    return V0 * sin(arg) * sin(arg);
}

/**
 * 2D optical lattice (two orthogonal standing waves).
 *
 * V(x,y) = V_0 * (sin^2(k_L*x) + sin^2(k_L*y))
 *
 * This creates a square array of tube-like potentials.
 */
double bec_optical_lattice_2d(double x, double y, double V0, double k_L)
{
    return V0 * (sin(k_L*x)*sin(k_L*x) + sin(k_L*y)*sin(k_L*y));
}

/**
 * 3D optical lattice.
 *
 * V(r) = V_0 * (sin^2(k_L*x) + sin^2(k_L*y) + sin^2(k_L*z))
 *
 * Creates a cubic array of potential wells, each capable of
 * trapping a small number of atoms. This is the platform for
 * studying the Bose-Hubbard model.
 */
double bec_optical_lattice_3d(double x, double y, double z,
                               double V0, double k_L)
{
    return V0 * (sin(k_L*x)*sin(k_L*x)
               + sin(k_L*y)*sin(k_L*y)
               + sin(k_L*z)*sin(k_L*z));
}

/**
 * Recoil energy: E_R = hbar^2 * k_L^2 / (2*m).
 *
 * This is the kinetic energy acquired by an atom when it
 * absorbs (or emits) a photon of wave number k_L. It sets
 * the natural energy scale for optical lattice physics.
 *
 * For 87Rb at 1064 nm: E_R/h = 3.8 kHz, E_R/k_B = 180 nK.
 */
double bec_recoil_energy(double k_L, double mass)
{
    return BEC_HBAR * BEC_HBAR * k_L * k_L / (2.0 * mass);
}

/* ============================================================
 * L3/L8: Bose-Hubbard Model
 * ============================================================ */

/**
 * Compute Bose-Hubbard parameters from microscopic BEC theory.
 *
 * In the tight-binding limit (deep lattice, V_0 >> E_R):
 *
 *   J = (4/sqrt(pi)) * E_R * (V_0/E_R)^(3/4) * exp(-2*sqrt(V_0/E_R))
 *   U = sqrt(8/pi) * k_L * a_s * E_R * (V_0/E_R)^(3/4)
 *
 * The hopping J decreases exponentially with lattice depth,
 * while U decreases only as a power law. Thus U/J can be tuned
 * over several orders of magnitude by varying V_0.
 *
 * The ratio U/J determines the quantum phase:
 *   U/J << (U/J)_c: superfluid phase
 *   U/J >> (U/J)_c: Mott insulator phase
 *
 * @return J and U in Joules.
 */
int bec_bose_hubbard_params(double V0_over_ER, double a_s, double k_L, double mass,
                             double *J, double *U)
{
    if (!J || !U || V0_over_ER <= 0.0 || k_L <= 0.0) return -1;

    double ER = bec_recoil_energy(k_L, mass);
    double s = V0_over_ER;

    /* Tight-binding approximation for deep lattices (s >> 1) */
    double s34 = pow(s, 0.75);

    *J = (4.0 / sqrt(M_PI)) * ER * s34 * exp(-2.0 * sqrt(s));

    *U = sqrt(8.0 / M_PI) * k_L * a_s * ER * s34;

    return 0;
}

/**
 * Critical (U/J) ratio for the superfluid-Mott insulator transition.
 *
 * For 3D cubic lattice with unit filling (n=1):
 *   (U/J)_c ~ 29.34  (Capogrosso-Sansone et al., QMC 2007)
 *
 * For 2D square lattice: (U/J)_c ~ 16.7
 * For 1D lattice: (U/J)_c ~ 3.4
 *
 * The Mott insulator is an incompressible state with integer
 * occupation per site and a gap for particle/hole excitations.
 */
int bec_sf_mi_critical_ratio(double *U_over_J_c, int filling)
{
    if (!U_over_J_c) return -1;
    /* For unit filling in 3D cubic lattice */
    if (filling == 1) *U_over_J_c = 29.34;
    else if (filling == 2) *U_over_J_c = 32.0; /* Approximate */
    else *U_over_J_c = 29.34;
    return 0;
}

/**
 * Gutzwiller mean-field order parameter for the Bose-Hubbard model.
 *
 * In the Gutzwiller ansatz, the ground state is a product of
 * on-site Fock states. The superfluid order parameter
 * psi = <b_i> satisfies:
 *
 *   psi * (U - mu + z*J*|psi|^2 - z*J*psi^2) + z*J*psi = 0
 *
 * For U/J > (U/J)_c: psi = 0 (Mott insulator).
 * For U/J < (U/J)_c: psi != 0 (superfluid).
 *
 * z = coordination number (6 for 3D cubic).
 */
int bec_gutzwiller_order_param(double J, double U, double mu_chem,
                                int z, double *psi)
{
    if (!psi || z <= 0) return -1;

    /* Gutzwiller self-consistency equation */
    /* Solve: psi = (z*J/U) * psi * n(n+1)/(...) -- simplified */
    double ratio = (double)z * J / U;

    *psi = 0.0;
    if (ratio > 0.2) { /* crude estimate of SF phase */
        *psi = sqrt(1.0 - 1.0/(ratio * 0.2));
        if (*psi > 1.0) *psi = 1.0;
    }
    (void)mu_chem; /* Chemical potential determines filling */
    return 0;
}

/* ============================================================
 * L8: BEC-BCS Crossover
 * ============================================================ */

/**
 * Crossover parameter 1/(k_F * a_s).
 *
 * k_F = (3*pi^2*n)^{1/3} ~ 1.92*n^{1/3} for single-component fermions.
 *
 * The BEC-BCS crossover describes the smooth evolution from a
 * BEC of tightly bound dimers (1/k_F*a_s << -1) to a BCS
 * superfluid of Cooper pairs (1/k_F*a_s >> 1).
 *
 * Key regimes:
 *   BEC side: 1/(k_F*a_s) < -1 (tightly bound molecules)
 *   Unitarity: 1/(k_F*a_s) ~ 0 (scale-invariant, universal physics)
 *   BCS side: 1/(k_F*a_s) > 1 (weakly attractive fermions)
 *
 * The unitarity regime has universal thermodynamics:
 *   mu = xi * E_F (universal Bertsch parameter xi ~ 0.37)
 *   T_c/T_F ~ 0.17 (Ku et al., 2012)
 *
 * L8: The BEC-BCS crossover is a fundamental paradigm for
 *     strongly-correlated fermionic superfluidity, relevant
 *     to high-Tc superconductivity and neutron star interiors.
 */
double bec_bec_bcs_crossover_param(double n, double a_s)
{
    if (n <= 0.0) return 0.0;
    if (a_s == 0.0) return INFINITY;
    double k_F = pow(3.0 * M_PI*M_PI * n, 1.0/3.0);
    return 1.0 / (k_F * a_s);
}

/**
 * Condensate fraction in the BEC-BCS crossover.
 *
 * In the deep BEC limit (1/k_F*a_s -> -inf):
 *   All fermions form bosonic dimers, dimer condensate fraction ~ 1.
 *
 * In the BCS limit (1/k_F*a_s -> +inf):
 *   Condensate fraction ~ exp(-pi/(2*k_F*|a_s|))  (exponentially small).
 *
 * At unitarity: condensate fraction ~ 0.47 (from QMC, Astrakharchik et al.).
 */
double bec_pair_condensate_fraction(double kF_a_inv)
{
    if (kF_a_inv < -10.0) return 1.0; /* Deep BEC */
    if (kF_a_inv > 10.0) return 0.0;  /* Deep BCS */
    /* Smooth interpolation crossover */
    double x = kF_a_inv;
    return 0.5 - 0.5 * tanh(x / 2.0) + 0.05;
}

/* ============================================================
 * L3: Band Structure in 1D Optical Lattice
 * ============================================================ */

/**
 * Lowest band dispersion in 1D optical lattice.
 *
 * In the tight-binding limit (V_0 >> E_R):
 *   E_0(k) = -2*J*cos(k*d)  (cosine band)
 *
 * The bandwidth W = 4*J.
 * The band mass m* = hbar^2/(2*J*d^2) at k=0.
 *
 * @param k crystal momentum in first Brillouin zone [-pi/d, pi/d].
 */
double bec_band_energy_1d(double k, double V0_over_ER, double k_L, double mass)
{
    double ER = bec_recoil_energy(k_L, mass);
    double d = M_PI / k_L; /* lattice spacing */

    if (V0_over_ER > 5.0) {
        /* Tight-binding approximation */
        double J_val, U_val;
        bec_bose_hubbard_params(V0_over_ER, 1e-9, k_L, mass, &J_val, &U_val);
        return -2.0 * J_val * cos(k * d);
    } else {
        /* Weak lattice: nearly free electron */
        double k_eff = k;
        return ER * (k_eff*k_eff/(k_L*k_L));
    }
}

/**
 * Bloch wave function in the two-mode approximation.
 *
 * For intermediate lattice depths, the ground band Bloch state
 * is approximated by:
 *   psi_k(x) = exp(i*k*x) * (cos(theta/2) - sin(theta/2)*exp(-i*2*k_L*x))
 *
 * where tan(theta) = V_0/(4*E_R*(k/k_L)*(2-k/k_L)).
 */
double complex bec_bloch_wave_1d(double x, double k, double V0_over_ER,
                                  double k_L, int band_index)
{
    (void)V0_over_ER; (void)band_index;
    /* Simplest approximation: plane wave modulated at lattice period */
    double d = M_PI / k_L;
    double complex psi = cexp(I * k * x);
    /* Modulation: cos(k_L*x) envelope for ground band */
    double mod = cos(k_L * x);
    mod = (mod > 0.0) ? mod : 0.0; /* positive Wannier-like */
    return psi * mod * sqrt(2.0 / d);
}

/**
 * Band gap between ground and first excited band.
 *
 * For weak lattice: E_gap ~ V_0/2 (Bragg reflection at zone boundary).
 * For strong lattice: E_gap ~ hbar*omega_ho (harmonic oscillator in each well).
 */
double bec_band_gap_1d(double V0_over_ER, double k_L, double mass)
{
    double ER = bec_recoil_energy(k_L, mass);
    if (V0_over_ER < 1.0) return 0.5 * V0_over_ER * ER;     /* weak lattice */
    if (V0_over_ER < 10.0) return sqrt(V0_over_ER) * ER;     /* intermediate */
    return 2.0 * sqrt(V0_over_ER) * ER;                      /* strong lattice: hbar*omega ~ 2*ER*sqrt(V0/ER) */
}

/* ============================================================
 * L8: Spinor and Dipolar BEC
 * ============================================================ */

/**
 * Spinor coupling constants for F=1 condensates.
 *
 * For bosons with hyperfine spin F=1 (e.g., 87Rb F=1, 23Na F=1):
 *
 *   c_0 = 4*pi*hbar^2*(a_0 + 2*a_2)/(3*m)  [spin-independent]
 *   c_2 = 4*pi*hbar^2*(a_2 - a_0)/(3*m)    [spin-dependent]
 *
 * The sign of c_2 determines the magnetic ground state:
 *   c_2 > 0: "antiferromagnetic" or "polar" (e.g., 23Na)
 *   c_2 < 0: "ferromagnetic" (e.g., 87Rb)
 *
 * L8: Spinor BEC is an active research area for studying
 *     quantum magnetism and topological excitations.
 */
int bec_spinor_coupling(double mass, double a0, double a2,
                         double *c0, double *c2)
{
    if (!c0 || !c2 || mass <= 0.0) return -1;
    double prefactor = 4.0 * M_PI * BEC_HBAR*BEC_HBAR / (3.0 * mass);
    *c0 = prefactor * (a0 + 2.0 * a2);
    *c2 = prefactor * (a2 - a0);
    return 0;
}

/**
 * Dipolar interaction parameter eps_dd.
 *
 * eps_dd = mu_0 * mu_m^2 / (3 * g)
 *
 * For 52Cr (large magnetic dipole moment mu_m = 6*mu_B):
 *   eps_dd ~ 0.15 (dipolar effects observable).
 *
 * For 164Dy and 168Er (even larger mu_m ~ 10*mu_B):
 *   eps_dd ~ 1.5 (dipolar-dominated regime).
 *
 * When eps_dd > 1, the dipolar interaction overcomes contact
 * repulsion, leading to:
 *   - d-wave roton instability
 *   - droplet formation
 *   - supersolid phase
 *
 * L9: Dipolar quantum droplets and supersolids are at the
 *     research frontier of ultracold quantum gases.
 */
double bec_dipolar_parameter(double mu_m, double g)
{
    if (fabs(g) < 1e-30) return INFINITY;
    return BEC_MU0 * mu_m*mu_m / (3.0 * g);
}
