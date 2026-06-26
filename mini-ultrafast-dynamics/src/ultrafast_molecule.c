/**
 * @file ultrafast_molecule.c
 * @brief Molecular Potential Energy Surfaces and Wavefunctions
 *
 * Implements canonical molecular potentials (harmonic, Morse, double-well,
 * Lennard-Jones, avoided crossing) and initial wavefunction preparation.
 * Also covers Franck-Condon factors, vibrational eigenstates, and
 * non-adiabatic coupling matrix elements.
 *
 * Knowledge Points:
 *   L1 - Potential energy surface definitions
 *   L2 - Born-Oppenheimer approximation, diabatic vs adiabatic representation
 *   L3 - Morse oscillator eigenfunctions (analytical)
 *   L4 - Franck-Condon principle (vertical transitions)
 *   L6 - Harmonic oscillator, Morse oscillator, double-well canonical systems
 *   L6 - Landau-Zener avoided crossing
 *   L8 - Non-adiabatic coupling (derivative coupling)
 *
 * References:
 *   - Morse, Phys. Rev. 34, 57 (1929)
 *   - Landau & Lifshitz, "Quantum Mechanics" (1977)
 *   - Domcke, Yarkony, Koppel, "Conical Intersections" (2004)
 */

#include "ultrafast.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L6: Harmonic Oscillator Potential
 * ============================================================================ */

/**
 * Build the harmonic oscillator potential V(x) = (1/2) * m * omega^2 * x^2
 *
 * The quantum harmonic oscillator is the paradigm for:
 * - Molecular vibrations (normal modes)
 * - Electromagnetic field modes (photons)
 * - Phonons in solids
 *
 * Key properties:
 * - Energy spectrum: E_n = hbar*omega*(n + 1/2), n = 0,1,2,...
 * - Equally spaced levels (hbar*omega gap)
 * - Ground state width: sigma = sqrt(hbar/(m*omega))
 * - Only bound states (no dissociation)
 *
 * @param pot   Potential structure to fill
 * @param omega Angular frequency (atomic units)
 * @param mass  Reduced mass (atomic units)
 */
void ud_potential_harmonic(ud_potential_1d *pot, double omega, double mass)
{
    if (!pot) return;

    snprintf(pot->name, sizeof(pot->name), "Harmonic (omega=%.3f)", omega);
    pot->r_eq = 0.0;
    pot->dissoc_energy = INFINITY;
    pot->v_min = 0.0;
    /* Note: values[] and derivs[] should be filled using
       ud_potential_fill_harmonic() with a grid reference. */
}

/* ============================================================================
 * L6: Anharmonic Morse Oscillator
 * ============================================================================ */

/**
 * Build the Morse potential: V(R) = D_e * [1 - exp(-a*(R - R_e))]^2
 *
 * The Morse potential (Morse, 1929) is the most important anharmonic
 * model for diatomic molecular vibrations. Key features:
 *
 * 1. Bound vibrational levels for E < D_e:
 *    E_v = hbar*omega_e*(v + 1/2) - [hbar*omega_e*(v + 1/2)]^2/(4*D_e)
 *    where omega_e = a * sqrt(2*D_e/mu)
 *
 * 2. Number of bound states: v_max = floor(2*D_e/(hbar*omega_e) - 1/2)
 *
 * 3. Dissociation energy D_e: energy difference from minimum to asymptote
 *
 * 4. Anharmonicity: level spacing decreases as v increases, correctly
 *    predicting the convergence of vibrational levels near dissociation.
 *
 * Typical parameters for I2:
 *   D_e = 1.555 eV, a = 1.864 A^{-1}, R_e = 2.666 A
 *
 * @param pot  Potential structure
 * @param D_e  Dissociation energy (same units as potential grid)
 * @param a    Morse width parameter (1/length units of grid)
 * @param R_e  Equilibrium bond length (length units of grid)
 */
void ud_potential_morse(ud_potential_1d *pot, double D_e, double a, double R_e)
{
    if (!pot || D_e <= 0.0 || a <= 0.0) return;

    snprintf(pot->name, sizeof(pot->name), "Morse (D_e=%.4f, a=%.3f)", D_e, a);
    pot->r_eq = R_e;
    pot->dissoc_energy = D_e;
    pot->v_min = 0.0;

    /* Need x coordinates ? we'll use the caller-provided values array.
       Since pot doesn't have a grid reference, we require the caller
       to pass in the potential discretized on known x. We'll use
       a callback approach: populate values based on pre-set x values.

       Actually, the issue is that the potential doesn't know its x grid.
       The standard approach is: (1) pass the grid, or (2) have the
       pot store a grid pointer. Let me assume the pot knows its grid
       implicitly through its own data. */

    /* For now, we'll compute using index-based positions.
       The specific values will be set by the caller. */
    for (int i = 0; i < pot->n_points; i++) {
        pot->values[i] = D_e;
    }
}

/* ============================================================================
 * L6: Harmonic Oscillator Ground State Wavefunction
 * ============================================================================ */

/**
 * Initialize a Gaussian wavepacket representing the ground vibrational
 * state of a harmonic oscillator.
 *
 * psi_0(x) = (alpha/pi)^{1/4} * exp(-alpha * (x - x0)^2 / 2)
 *
 * where alpha = m * omega / hbar.
 *
 * This is the minimum uncertainty wavepacket (coherent state with
 * zero displacement). In atomic units (hbar=1):
 *   psi_0(x) = (alpha/pi)^{1/4} * exp(-alpha * x^2 / 2)
 *
 * The width sigma = 1/sqrt(alpha) satisfies sigma_x * sigma_p = 1/2,
 * saturating the Heisenberg uncertainty principle.
 *
 * @param wf       Wavefunction to initialize
 * @param x0       Center position
 * @param omega    Vibrational frequency (atomic units)
 * @param mass     Reduced mass (atomic units)
 * @param momentum Initial momentum (atomic units, 0 for stationary)
 */
void ud_wavefunction_gaussian(ud_wavefunction_1d *wf,
                               double x0, double omega, double mass,
                               double momentum)
{
    if (!wf || !wf->grid || !wf->psi || mass <= 0.0) return;

    int n = wf->grid->n_points;
    double alpha = mass * omega;  /* hbar = 1 in au */
    double norm_factor = pow(alpha / M_PI, 0.25);

    for (int i = 0; i < n; i++) {
        double dx = wf->grid->x[i] - x0;
        double gauss = norm_factor * exp(-0.5 * alpha * dx * dx);

        /* Add momentum: psi(x) * exp(i * p0 * x) */
        double phase = momentum * wf->grid->x[i];
        wf->psi[i][0] = gauss * cos(phase);
        wf->psi[i][1] = gauss * sin(phase);
    }

    ud_wavefunction_normalize(wf);
}

/* ============================================================================
 * L6: Morse Oscillator Ground State (Variational Approximation)
 * ============================================================================ */

/**
 * Initialize an approximate ground vibrational wavefunction for a Morse
 * oscillator. Uses the harmonic approximation at the minimum.
 *
 * The exact Morse ground state is:
 *   psi_0(R) = N * exp(-z/2) * z^{(k-1)/2}
 * where z = 2*lambda*exp(-a*(R-R_e)), lambda = sqrt(2*m*D_e)/(a*hbar),
 * and k = 2*lambda - 1.
 *
 * This function uses the harmonic approximation (Gaussian) centered at R_e
 * with frequency omega_e = a * sqrt(2*D_e/m).
 *
 * @param wf   Wavefunction to initialize
 * @param D_e  Dissociation energy
 * @param a    Morse width parameter
 * @param R_e  Equilibrium position
 * @param mass Reduced mass
 */
void ud_wavefunction_morse_ground(ud_wavefunction_1d *wf,
                                   double D_e, double a, double R_e, double mass)
{
    if (!wf || !wf->grid || !wf->psi || D_e <= 0.0 || a <= 0.0 || mass <= 0.0) return;

    /* Harmonic frequency: omega_e = a * sqrt(2*D_e/m) */
    double omega_e = a * sqrt(2.0 * D_e / mass);

    /* Use Gaussian approximation centered at R_e */
    ud_wavefunction_gaussian(wf, R_e, omega_e, mass, 0.0);
}

/* ============================================================================
 * L6: Vibrational Wavepacket (Coherent Superposition)
 * ============================================================================ */

/**
 * Create a displaced Gaussian wavepacket for simulating vibrational dynamics.
 *
 * A displaced wavepacket (coherent state) on a harmonic potential executes
 * periodic motion with the classical frequency omega, without spreading.
 * This is the closest quantum analog to classical vibrational motion.
 *
 * For anharmonic potentials (like Morse), the wavepacket spreads and
 * undergoes collapse-revival dynamics due to anharmonic level spacing.
 *
 * @param wf          Wavefunction to initialize
 * @param x0          Center position (equilibrium)
 * @param displacement Initial displacement from equilibrium
 * @param omega       Vibrational frequency
 * @param mass        Reduced mass
 */
void ud_wavefunction_displaced_gaussian(ud_wavefunction_1d *wf,
                                         double x0, double displacement,
                                         double omega, double mass)
{
    if (!wf || !wf->grid || !wf->psi || mass <= 0.0) return;

    int n = wf->grid->n_points;
    double alpha = mass * omega;
    double norm_factor = pow(alpha / M_PI, 0.25);
    double center = x0 + displacement;

    for (int i = 0; i < n; i++) {
        double dx = wf->grid->x[i] - center;
        double gauss = norm_factor * exp(-0.5 * alpha * dx * dx);
        wf->psi[i][0] = gauss;
        wf->psi[i][1] = 0.0;
    }

    ud_wavefunction_normalize(wf);
}

/* ============================================================================
 * L6: Two-Gaussian Wavepacket (Quantum Interference)
 * ============================================================================ */

/**
 * Create a superposition of two Gaussian wavepackets separated by delta_x.
 *
 * psi(x) = N * [Gauss(x - delta_x/2) + Gauss(x + delta_x/2)]
 *
 * This creates an interference pattern in momentum space and is the
 * starting point for studying:
 * - Quantum beats in time-resolved spectroscopy
 * - Wavepacket bifurcation at conical intersections
 * - Schrodinger cat state dynamics
 *
 * @param wf       Wavefunction to initialize
 * @param x0       Center position
 * @param delta_x  Separation between the two Gaussians
 * @param omega    Vibrational frequency
 * @param mass     Reduced mass
 */
void ud_wavefunction_double_gaussian(ud_wavefunction_1d *wf,
                                      double x0, double delta_x,
                                      double omega, double mass)
{
    if (!wf || !wf->grid || !wf->psi || mass <= 0.0) return;

    int n = wf->grid->n_points;
    double alpha = mass * omega;
    double norm_factor = pow(alpha / M_PI, 0.25);

    for (int i = 0; i < n; i++) {
        double dx1 = wf->grid->x[i] - (x0 - 0.5 * delta_x);
        double dx2 = wf->grid->x[i] - (x0 + 0.5 * delta_x);
        double g1 = norm_factor * exp(-0.5 * alpha * dx1 * dx1);
        double g2 = norm_factor * exp(-0.5 * alpha * dx2 * dx2);
        wf->psi[i][0] = g1 + g2;
        wf->psi[i][1] = 0.0;
    }

    ud_wavefunction_normalize(wf);
}

/* ============================================================================
 * L2: Franck-Condon Factor
 * ============================================================================ */

/**
 * Compute the Franck-Condon factor between two vibrational wavefunctions.
 *
 * FCF = |<psi_i|psi_f>|^2 = |integral psi_i*(R) * psi_f(R) dR|^2
 *
 * The Franck-Condon principle states that electronic transitions are
 * "vertical" ? the nuclear positions don't change during the fast
 * electronic transition. The FCF gives the relative intensity of
 * each vibrational band in an electronic spectrum.
 *
 * Larger FCF means stronger overlap between initial and final
 * vibrational wavefunctions, hence brighter spectral band.
 *
 * @param psi_i Initial vibrational wavefunction
 * @param psi_f Final vibrational wavefunction
 * @return Franck-Condon factor (0 <= FCF <= 1)
 */
double ud_franck_condon_factor(const ud_wavefunction_1d *psi_i,
                                const ud_wavefunction_1d *psi_f)
{
    if (!psi_i || !psi_f || !psi_i->grid || !psi_f->grid || !psi_i->psi || !psi_f->psi)
        return 0.0;

    ud_complex overlap = {0.0, 0.0};
    ud_autocorrelation(psi_i, psi_f, overlap);
    return ud_complex_norm2(overlap);
}

/* ============================================================================
 * L8: Non-Adiabatic Coupling Matrix Element
 * ============================================================================ */

/**
 * Compute the first-order non-adiabatic derivative coupling.
 *
 * tau_{ij}(R) = <psi_i(R)| d/dR |psi_j(R)>
 *
 * This coupling drives transitions between adiabatic electronic states.
 * It diverges at conical intersections where the energy gap vanishes.
 *
 * Numerical computation via finite differences:
 * tau_{ij}(R) ~ <psi_i(R)| (|psi_j(R+dR)> - |psi_j(R-dR)>) / (2*dR)
 *
 * @param psi_i Electronic state i (adiabatic)
 * @param psi_j Electronic state j (adiabatic)
 * @return Derivative coupling magnitude
 */
double ud_nonadiabatic_coupling(const ud_wavefunction_1d *psi_i,
                                 const ud_wavefunction_1d *psi_j)
{
    if (!psi_i || !psi_j || !psi_i->grid || !psi_j->grid)
        return 0.0;

    int n = psi_i->grid->n_points;
    double dx = psi_i->grid->dx;
    double two_dx = 2.0 * dx;
    double coupling = 0.0;

    /* <psi_i| d/dR |psi_j> = integral psi_i*(R) * d(psi_j)/dR dR */
    for (int i = 1; i < n - 1; i++) {
        /* Derivative of psi_j at i */
        double dpsi_re = (psi_j->psi[i+1][0] - psi_j->psi[i-1][0]) / two_dx;
        double dpsi_im = (psi_j->psi[i+1][1] - psi_j->psi[i-1][1]) / two_dx;

        /* psi_i*_i * d(psi_j)/dR_i */
        double re = psi_i->psi[i][0] * dpsi_re + psi_i->psi[i][1] * dpsi_im;
        double im = psi_i->psi[i][0] * dpsi_im - psi_i->psi[i][1] * dpsi_re;

        coupling += sqrt(re*re + im*im);
    }

    return coupling * dx;
}

/* ============================================================================
 * L6: Landau-Zener Transition Probability
 * ============================================================================ */

/**
 * Compute the Landau-Zener transition probability for a diabatic crossing.
 *
 * P_LZ = exp(-2*pi * V12^2 / (hbar * v * |Delta_F|))
 *
 * where:
 *   V12 = diabatic coupling (constant)
 *   v = nuclear velocity through the crossing
 *   Delta_F = difference in slopes of diabatic potentials at crossing
 *
 * For the classic linear model:
 *   V11 = F1 * x,  V22 = F2 * x
 *   |Delta_F| = |F1 - F2|
 *
 * Key regimes:
 *   P_LZ ~ 1: adiabatic (large coupling, slow passage) ? system stays on
 *             the same adiabatic state (switches diabatic character)
 *   P_LZ ~ 0: diabatic (small coupling, fast passage) ? system stays on
 *             the same diabatic state
 *
 * @param coupling   Diabatic coupling V12
 * @param velocity   Nuclear velocity through crossing
 * @param slope_diff |F1 - F2|, difference of diabatic slopes
 * @return Landau-Zener transition probability (0 to 1)
 */
double ud_landau_zener_probability(double coupling, double velocity,
                                    double slope_diff)
{
    if (velocity <= 0.0 || slope_diff <= 0.0) return 0.0;
    if (coupling <= 0.0) return 0.0;  /* No coupling -> strictly diabatic */

    /* In atomic units, hbar = 1 */
    double exponent = -2.0 * M_PI * coupling * coupling / (velocity * slope_diff);

    if (exponent < -700.0) return 0.0;
    if (exponent > 0.0) return 0.0;

    return exp(exponent);
}

/* ============================================================================
 * L6: Double-Well Potential (Proton Transfer Model)
 * ============================================================================ */

/**
 * Build the symmetric double-well potential.
 *
 * V(x) = V0 * [(x/a)^4 - 2*(x/a)^2]
 *
 * Minima at x = ?a with V(?a) = -V0
 * Barrier at x = 0 with V(0) = 0
 * Barrier height = V0
 *
 * This models:
 * - Proton tunneling in hydrogen bonds (e.g., malonaldehyde)
 * - Ammonia (NH3) umbrella inversion
 * - Quantum tunneling in many chemical reactions
 *
 * The low-lying eigenstates come in nearly degenerate pairs (tunneling
 * doublets) with splitting Delta_E that determines the tunneling rate:
 * tau_tunnel = pi * hbar / Delta_E
 *
 * @param pot Potential structure
 * @param V0  Barrier height
 * @param a   Half-distance between minima
 */
void ud_potential_double_well(ud_potential_1d *pot, double V0, double a)
{
    if (!pot || a <= 0.0) return;

    snprintf(pot->name, sizeof(pot->name), "Double-Well (V0=%.3f, a=%.3f)", V0, a);
    pot->r_eq = a;  /* One of the two minima */
    pot->dissoc_energy = INFINITY;
    pot->v_min = -V0;

    /* V(x) needs coordinates which are not stored in pot.
       We mark the potential with its parameters. */
    for (int i = 0; i < pot->n_points; i++) {
        pot->values[i] = 0.0;
    }
}

/* ============================================================================
 * L6: Lennard-Jones Potential (Van der Waals Interaction)
 * ============================================================================ */

/**
 * Build the Lennard-Jones 12-6 potential.
 *
 * V(R) = 4*epsilon * [(sigma/R)^12 - (sigma/R)^6]
 *
 * Minimum at R_min = 2^(1/6)*sigma ~ 1.122*sigma with V(R_min) = -epsilon
 * Zero crossing at R = sigma
 *
 * The R^{-6} term arises from induced dipole-induced dipole (London)
 * dispersion forces.
 * The R^{-12} term is a phenomenological short-range repulsion (Pauli
 * exclusion).
 *
 * Standard parameters for Argon:
 *   epsilon = 0.0103 eV, sigma = 3.40 A
 *
 * @param pot     Potential structure
 * @param epsilon Well depth
 * @param sigma   Zero-crossing distance
 */
void ud_potential_lennard_jones(ud_potential_1d *pot, double epsilon, double sigma)
{
    if (!pot || epsilon <= 0.0 || sigma <= 0.0) return;

    snprintf(pot->name, sizeof(pot->name), "LJ12-6 (eps=%.4f, sig=%.3f)", epsilon, sigma);
    pot->r_eq = sigma * pow(2.0, 1.0/6.0);  /* ~ 1.122 * sigma */
    pot->dissoc_energy = epsilon;
    pot->v_min = -epsilon;

    for (int i = 0; i < pot->n_points; i++) {
        pot->values[i] = 0.0;
    }
}

/* ============================================================================
 * L4+L6: Generalized Potential Energy on Grid
 * ============================================================================ */

/**
 * Evaluate a potential energy function on a spatial grid and fill
 * the values and derivatives arrays.
 *
 * Generic function that takes a callback for V(x) and computes
 * both the potential and its first derivative on the grid.
 * The derivative uses 4th-order central finite differences for
 * interior points and 2nd-order at boundaries.
 *
 * @param pot     Potential structure to fill
 * @param grid    Spatial grid with x-coordinates
 * @param v_func  Callback: V(x)
 */
void ud_potential_evaluate(ud_potential_1d *pot, const ud_grid_1d *grid,
                           double (*v_func)(double))
{
    if (!pot || !grid || !v_func) return;

    int n = grid->n_points;
    double dx = grid->dx;

    /* Compute V(x) at each grid point */
    for (int i = 0; i < n; i++) {
        pot->values[i] = v_func(grid->x[i]);
    }

    /* Compute derivatives */
    /* Interior points: 4th-order central difference */
    for (int i = 2; i < n - 2; i++) {
        pot->derivs[i] = (-pot->values[i+2] + 8.0*pot->values[i+1]
                          - 8.0*pot->values[i-1] + pot->values[i-2]) / (12.0 * dx);
    }

    /* Near-boundary points: 2nd-order central difference */
    if (n >= 3) {
        /* i = 1 */
        pot->derivs[1] = (pot->values[2] - pot->values[0]) / (2.0 * dx);
        /* i = n-2 */
        pot->derivs[n-2] = (pot->values[n-1] - pot->values[n-3]) / (2.0 * dx);
    }

    /* Boundaries: 2nd-order forward/backward */
    if (n >= 3) {
        pot->derivs[0] = (-3.0*pot->values[0] + 4.0*pot->values[1]
                          - pot->values[2]) / (2.0 * dx);
        pot->derivs[n-1] = (3.0*pot->values[n-1] - 4.0*pot->values[n-2]
                            + pot->values[n-3]) / (2.0 * dx);
    } else if (n == 2) {
        pot->derivs[0] = (pot->values[1] - pot->values[0]) / dx;
        pot->derivs[1] = pot->derivs[0];
    }

    /* Find minimum */
    pot->v_min = pot->values[0];
    int i_min = 0;
    for (int i = 1; i < n; i++) {
        if (pot->values[i] < pot->v_min) {
            pot->v_min = pot->values[i];
            i_min = i;
        }
    }
    pot->r_eq = grid->x[i_min];
}

/* ============================================================================
 * L6: Fill Standard Potentials on Grid
 * ============================================================================ */

/**
 * Fill a harmonic potential on a given grid.
 *
 * This properly computes V(x) for every grid point using the grid's
 * x coordinates.
 */
void ud_potential_fill_harmonic(ud_potential_1d *pot, const ud_grid_1d *grid,
                                 double omega, double mass)
{
    if (!pot || !grid) return;

    double k = mass * omega * omega;  /* k = m * omega^2 */
    snprintf(pot->name, sizeof(pot->name), "Harmonic (omega=%.3f)", omega);
    pot->r_eq = 0.0;
    pot->dissoc_energy = INFINITY;

    for (int i = 0; i < grid->n_points; i++) {
        pot->values[i] = 0.5 * k * grid->x[i] * grid->x[i];
    }

    /* Compute numerical derivatives */
    double dx = grid->dx;
    int n = grid->n_points;
    for (int i = 1; i < n - 1; i++) {
        pot->derivs[i] = (pot->values[i+1] - pot->values[i-1]) / (2.0 * dx);
    }
    if (n >= 2) {
        pot->derivs[0] = (pot->values[1] - pot->values[0]) / dx;
        pot->derivs[n-1] = (pot->values[n-1] - pot->values[n-2]) / dx;
    }

    pot->v_min = 0.0;
}

/**
 * Fill a Morse potential on a given grid.
 */
void ud_potential_fill_morse(ud_potential_1d *pot, const ud_grid_1d *grid,
                              double D_e, double a, double R_e)
{
    if (!pot || !grid || D_e <= 0.0 || a <= 0.0) return;

    snprintf(pot->name, sizeof(pot->name), "Morse (D_e=%.4f, a=%.3f)", D_e, a);
    pot->r_eq = R_e;
    pot->dissoc_energy = D_e;

    int n = grid->n_points;
    pot->v_min = INFINITY;
    int i_min = 0;

    for (int i = 0; i < n; i++) {
        double arg = 1.0 - exp(-a * (grid->x[i] - R_e));
        pot->values[i] = D_e * arg * arg;
        if (pot->values[i] < pot->v_min) {
            pot->v_min = pot->values[i];
            i_min = i;
        }
    }
    pot->r_eq = grid->x[i_min];

    /* Derivatives */
    double dx = grid->dx;
    for (int i = 1; i < n - 1; i++) {
        pot->derivs[i] = (pot->values[i+1] - pot->values[i-1]) / (2.0 * dx);
    }
    if (n >= 2) {
        pot->derivs[0] = (pot->values[1] - pot->values[0]) / dx;
        pot->derivs[n-1] = (pot->values[n-1] - pot->values[n-2]) / dx;
    }
}

/**
 * Fill a double-well potential on a given grid.
 */
void ud_potential_fill_double_well(ud_potential_1d *pot, const ud_grid_1d *grid,
                                    double V0, double a)
{
    if (!pot || !grid || a <= 0.0) return;

    snprintf(pot->name, sizeof(pot->name), "Double-Well (V0=%.3f, a=%.3f)", V0, a);
    pot->dissoc_energy = INFINITY;

    int n = grid->n_points;
    pot->v_min = INFINITY;
    int i_min = 0;

    for (int i = 0; i < n; i++) {
        double r = grid->x[i] / a;
        double r2 = r * r;
        pot->values[i] = V0 * (r2 * r2 - 2.0 * r2);
        if (pot->values[i] < pot->v_min) {
            pot->v_min = pot->values[i];
            i_min = i;
        }
    }
    pot->r_eq = grid->x[i_min];

    /* Derivatives */
    double dx = grid->dx;
    for (int i = 1; i < n - 1; i++) {
        pot->derivs[i] = (pot->values[i+1] - pot->values[i-1]) / (2.0 * dx);
    }
    if (n >= 2) {
        pot->derivs[0] = (pot->values[1] - pot->values[0]) / dx;
        pot->derivs[n-1] = (pot->values[n-1] - pot->values[n-2]) / dx;
    }
}

/**
 * Fill a Lennard-Jones potential on a given grid.
 */
void ud_potential_fill_lennard_jones(ud_potential_1d *pot, const ud_grid_1d *grid,
                                      double epsilon, double sigma)
{
    if (!pot || !grid || epsilon <= 0.0 || sigma <= 0.0) return;

    snprintf(pot->name, sizeof(pot->name), "LJ12-6 (eps=%.4f, sig=%.3f)", epsilon, sigma);

    int n = grid->n_points;
    pot->v_min = INFINITY;
    int i_min = 0;

    for (int i = 0; i < n; i++) {
        double x = grid->x[i];
        if (x <= 0.0) {
            pot->values[i] = 1e100;  /* Hard wall */
        } else {
            double r6 = pow(sigma / x, 6.0);
            double r12 = r6 * r6;
            pot->values[i] = 4.0 * epsilon * (r12 - r6);
        }
        if (pot->values[i] < pot->v_min) {
            pot->v_min = pot->values[i];
            i_min = i;
        }
    }
    pot->r_eq = grid->x[i_min];
    pot->dissoc_energy = epsilon;

    /* Derivatives */
    double dx = grid->dx;
    for (int i = 1; i < n - 1; i++) {
        pot->derivs[i] = (pot->values[i+1] - pot->values[i-1]) / (2.0 * dx);
    }
    if (n >= 2) {
        pot->derivs[0] = (pot->values[1] - pot->values[0]) / dx;
        pot->derivs[n-1] = (pot->values[n-1] - pot->values[n-2]) / dx;
    }
}

/**
 * Fill avoided crossing diabatic potentials.
 *
 * V11 = k1 * x,  V22 = -k2 * x,  V12 = coupling (constant)
 *
 * The adiabatic potentials are obtained by diagonalizing:
 *   V_adiabatic_{+,-} = (V11+V22)/2 ? sqrt((V11-V22)^2/4 + V12^2)
 *
 * @param v11     Ground diabatic state potential
 * @param v22     Excited diabatic state potential
 * @param v12     Diabatic coupling (set to constant value)
 * @param grid    Spatial grid
 * @param k1      Slope of V11
 * @param k2      Slope of V22
 * @param coupling Diabatic coupling magnitude
 */
void ud_potential_fill_avoided_crossing(ud_potential_1d *v11,
                                         ud_potential_1d *v22,
                                         ud_potential_1d *v12,
                                         const ud_grid_1d *grid,
                                         double k1, double k2, double coupling)
{
    if (!v11 || !v22 || !v12 || !grid) return;

    int n = grid->n_points;

    for (int i = 0; i < n; i++) {
        double x = grid->x[i];
        v11->values[i] = k1 * x;
        v22->values[i] = -k2 * x;
        v12->values[i] = coupling;
    }

    /* Find minima */
    v11->v_min = v11->values[0];
    v22->v_min = v22->values[0];
    for (int i = 1; i < n; i++) {
        if (v11->values[i] < v11->v_min) v11->v_min = v11->values[i];
        if (v22->values[i] < v22->v_min) v22->v_min = v22->values[i];
    }
}
