#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "molecular_quantum.h"

#define PI 3.14159265358979323846
#define HBAR 1.054571817e-34
#define C_LIGHT 2.99792458e8
#define KB 1.380649e-23
#define AMU_TO_KG 1.66053906660e-27

/* =========================================================================
 * L2: Born-Oppenheimer Approximation
 *
 * The foundation of molecular quantum mechanics. Since nuclei are
 * much heavier than electrons (m_p / m_e = 1836), electronic motion
 * is much faster. The electronic Schrodinger equation is solved at
 * fixed nuclear geometry, producing a PES on which nuclei move.
 *
 * Total molecular wavefunction: Psi(r,R) = psi_el(r;R) * chi_nuc(R)
 *
 * Total BO energy: E_total = E_electronic(R) + T_nuclear
 *
 * Validity condition: energy gap to next electronic state >> hbar*omega_vib
 * Breaks down at conical intersections and avoided crossings.
 * ========================================================================= */

void born_oppenheimer_energy(double E_el, double T_nuc, double *E_total)
{
    *E_total = E_el + T_nuc;
}

int bo_approximation_valid(double energy_gap, double vib_energy)
{
    if (energy_gap <= 0.0) return -1;
    double ratio = energy_gap / vib_energy;
    if (ratio > 10.0) return 1;
    if (ratio > 3.0) return 0;
    return -1;
}

/* =========================================================================
 * L3: Quantum Harmonic Oscillator
 *
 * E_v = hbar*omega * (v + 1/2)
 *
 * Zero-point energy E_0 = hbar*omega/2 is a pure quantum effect.
 * This has profound consequences:
 *   - Helium remains liquid at T=0 under saturated vapor pressure
 *   - Isotope effects in chemical kinetics (H vs D tunneling)
 *   - Limits to molecular cooling techniques
 *
 * Typical vibrational temperatures theta_v = hbar*omega/k_B:
 *   H2: 6330 K, N2: 3390 K, O2: 2270 K, I2: 310 K
 * ========================================================================= */

double harmonic_oscillator_energy(double omega_e, int v, double hbar_scaled)
{
    if (v < 0) return 0.0;
    return hbar_scaled * omega_e * (v + 0.5);
}

/* =========================================================================
 * L2: Anharmonic Oscillator (Morse Model)
 *
 * E_v = omega_e*(v + 1/2) - omega_e_x_e*(v + 1/2)^2 [cm-1]
 *
 * The anharmonicity constant omega_e_x_e is typically 0.5-5% of omega_e.
 * Level spacing Delta G(v+1/2) = omega_e - 2*omega_e_x_e*(v+1)
 * decreases linearly with v (Birge-Sponer linear plot).
 *
 * Example: CO: omega_e=2169.8 cm-1, omega_e_x_e=13.29 cm-1
 *          v=0: E_0=1077.6, v=1: E_1=3200.4, v=2: E_2=5270.5
 * ========================================================================= */

double anharmonic_oscillator_energy(double we, double wexe, int v)
{
    if (v < 0) return 0.0;
    double vph = v + 0.5;
    return we * vph - wexe * vph * vph;
}

/* =========================================================================
 * L4: Birge-Sponer Extrapolation
 *
 * D_e = omega_e^2 / (4 * omega_e_x_e)
 *
 * The area under the Birge-Sponer plot (Delta G vs v+1/2)
 * gives the dissociation energy D_0 (from v=0).
 * D_e = D_0 + G(0) where G(0) = omega_e/2 - omega_e_x_e/4.
 *
 * This linear extrapolation was historically important for
 * determining dissociation energies before laser spectroscopy.
 * ========================================================================= */

double birge_sponer_dissociation(double we, double wexe)
{
    if (wexe <= 0.0) return INFINITY;
    return (we * we) / (4.0 * wexe);
}

/* =========================================================================
 * L3: Hermite Polynomials (Physicist Convention)
 *
 * H_0(x) = 1
 * H_1(x) = 2x
 * H_{n+1}(x) = 2x*H_n(x) - 2n*H_{n-1}(x)
 *
 * Hermite polynomials arise naturally in the quantum harmonic
 * oscillator wavefunctions. They form an orthogonal basis on
 * (-inf, inf) with weight function exp(-x^2).
 *
 * First few: H_0=1, H_1=2x, H_2=4x^2-2, H_3=8x^3-12x, H_4=16x^4-48x^2+12
 * ========================================================================= */

double hermite_polynomial(int n, double x)
{
    if (n < 0) return 0.0;
    if (n == 0) return 1.0;
    if (n == 1) return 2.0 * x;
    double h0 = 1.0;
    double h1 = 2.0 * x;
    double h = 0.0;
    for (int k = 2; k <= n; k++) {
        h = 2.0 * x * h1 - 2.0 * (k - 1) * h0;
        h0 = h1;
        h1 = h;
    }
    return h;
}

/* =========================================================================
 * L3: Harmonic Oscillator Wavefunction
 *
 * psi_v(x) = (1 / sqrt(2^v * v!)) * (alpha/pi)^(1/4) * H_v(alpha*x) * exp(-alpha^2*x^2/2)
 *
 * where alpha = sqrt(mu*omega/hbar).
 * Normalization: integral_{-inf}^{inf} |psi_v(x)|^2 dx = 1.
 *
 * These wavefunctions are the building blocks for computing
 * Franck-Condon factors, transition dipole moments, and
 * expectation values in vibrational spectroscopy.
 * ========================================================================= */

double harmonic_wavefunction(double x, int v, double alpha)
{
    if (v < 0 || alpha <= 0.0) return 0.0;
    double factorial = 1.0;
    for (int i = 1; i <= v; i++) factorial *= i;
    double norm = 1.0 / sqrt(pow(2.0, v) * factorial);
    norm *= pow(alpha / PI, 0.25);
    double xi = alpha * x;
    double Hv = hermite_polynomial(v, xi);
    double gaussian = exp(-0.5 * xi * xi);
    return norm * Hv * gaussian;
}

/* =========================================================================
 * L4: Rigid Rotor Energy Levels
 *
 * F(J) = B * J * (J+1)  [cm-1]
 *
 * Degeneracy g_J = 2J+1 from magnetic quantum number m_J.
 * The rotational constant B = h/(8*pi^2*c*I) depends inversely
 * on the moment of inertia I = mu*r_e^2.
 *
 * Typical B values (cm-1):
 *   H2: 60.85, D2: 30.43, N2: 2.010, O2: 1.446, CO: 1.931, I2: 0.037
 *
 * Rotational temperatures theta_rot = hcB/k_B:
 *   H2: 87.5 K, N2: 2.89 K, I2: 0.053 K
 * ========================================================================= */

double rigid_rotor_energy(double B, int J)
{
    if (J < 0) return 0.0;
    return B * J * (J + 1);
}

/* =========================================================================
 * L4: Centrifugal Distortion Correction
 *
 * F(J) = B*J*(J+1) - D*J^2*(J+1)^2 + H*J^3*(J+1)^3 - ...
 *
 * As J increases, centrifugal forces stretch the bond,
 * increasing the effective moment of inertia and decreasing B_eff.
 * The distortion constant D ~ 4*B^3/omega_e^2 for diatomics.
 *
 * Example CO: B=1.931 cm-1, D=6.12e-6 cm-1
 *   J=0: F=0, J=10: F=212.4-0.07=212.3, J=50: F=4924-38=4886 cm-1
 * ========================================================================= */

double centrifugal_distortion_energy(double B, double D, int J)
{
    if (J < 0) return 0.0;
    double jj1 = (double)J * (J + 1);
    return B * jj1 - D * jj1 * jj1;
}

/* =========================================================================
 * L3: Rotational Constant from Moment of Inertia
 *
 * B = h / (8*pi^2*c*I)
 *
 * For I in amu*Angstrom^2: B [cm-1] = 16.85763 / I [amu*A^2]
 *
 * This conversion factor is fundamental to rotational spectroscopy.
 * A larger molecule (larger I) has smaller B and more closely
 * spaced rotational lines.
 * ========================================================================= */

double rotational_constant_from_inertia(double I)
{
    if (I <= 0.0) return 0.0;
    double h = 6.62607015e-34;
    double factor = 8.0 * PI * PI * C_LIGHT;
    return h / (factor * I) / 100.0;
}

/* =========================================================================
 * L4: Rotational Partition Function
 *
 * q_rot = sum_{J=0}^{inf} (2J+1) * exp(-B*J*(J+1)*h*c/(k_B*T))
 *
 * For T >> theta_rot/sigma: q_rot ~ T/(sigma*theta_rot)
 * The symmetry number sigma accounts for indistinguishable orientations:
 *   Heteronuclear diatomics (HCl, CO): sigma = 1
 *   Homonuclear diatomics (H2, N2, O2): sigma = 2
 *   H2O: sigma = 2, NH3: sigma = 3, CH4: sigma = 12, C6H6: sigma = 12
 *
 * At room temperature, most molecules have q_rot >> 1, meaning
 * many rotational levels are thermally populated.
 * ========================================================================= */

double rotational_partition_function(double B, double T, int sigma, int max_J)
{
    if (T <= 0.0 || sigma <= 0 || max_J <= 0) return 0.0;
    double kT_cm = KB * T / (6.62607015e-34 * C_LIGHT * 100.0);
    double q = 0.0;
    for (int J = 0; J <= max_J; J++) {
        double E_J = B * J * (J + 1);
        double weight = (2.0 * J + 1.0);
        q += weight * exp(-E_J / kT_cm);
    }
    return q / sigma;
}

/* =========================================================================
 * L5: Most Populated Rotational Level
 *
 * J_max = floor( sqrt(k_B*T / (2*h*c*B)) - 0.5 )
 *
 * Derived from d/dJ[(2J+1)*exp(-B*J*(J+1)*h*c/(k_B*T))] = 0.
 * Used to predict rotational spectrum intensity distribution.
 *
 * Example: CO at 300 K, B=1.931 cm-1: J_max = 7
 *          H2 at 300 K, B=60.85 cm-1:  J_max = 0 (only J=0,1 populated)
 * ========================================================================= */

int most_populated_J(double B, double T)
{
    if (B <= 0.0 || T <= 0.0) return 0;
    double kT_J = KB * T / (6.62607015e-34 * C_LIGHT * 100.0);
    double Jmax = sqrt(kT_J / (2.0 * B)) - 0.5;
    if (Jmax < 0.0) return 0;
    return (int)floor(Jmax);
}

/* =========================================================================
 * L4: Franck-Condon Factors (Harmonic Oscillator Model)
 *
 * FC = |<v_final | v_initial>|^2
 *
 * For harmonic oscillators with displaced equilibrium positions:
 *   FC(0, v) = (S^v / v!) * exp(-S)
 * where S = (mu*omega/(2*hbar)) * (Delta r_e)^2 is the Huang-Rhys factor.
 *
 * More generally, using analytic formulas (Hutchisson 1930):
 *   <v|w> = exp(-S/2) * sqrt(v!*w!) * sum_{k=max(0,v-w)}^{v} 
 *           [(-1)^{w-v+k} * S^{(2k+w-v)/2} / (k!*(v-k)!*(w-v+k)!)]
 *
 * The Franck-Condon principle: electronic transitions are vertical
 * on the PES (nuclei do not move during the fast electronic transition).
 * FC factors govern relative intensities in electronic spectroscopy.
 * ========================================================================= */

double franck_condon_factor_harmonic(double S, int vpp, int vp)
{
    if (vpp < 0 || vp < 0 || S < 0.0) return 0.0;
    if (S < 1e-30) return (vpp == vp) ? 1.0 : 0.0;
    double exp_factor = exp(-S);
    if (vpp == 0 && vp == 0) return exp_factor;
    if (vpp == 0) {
        double fc = exp_factor;
        for (int i = 1; i <= vp; i++) fc *= S / i;
        return fc;
    }
    if (vp == 0) {
        double fc = exp_factor;
        for (int i = 1; i <= vpp; i++) fc *= S / i;
        return fc;
    }
    int vmin = (vpp < vp) ? vpp : vp;
    int vmax = (vpp > vp) ? vpp : vp;
    double fc = 0.0;
    for (int k = 0; k <= vmin; k++) {
        int j = vmax - vmin + k;
        double term = 1.0;
        double powS = pow(sqrt(S), vmax - vmin + 2*k);
        int sign = ((vmax - vmin + 2*k) % 2 == 0) ? 1 : -1;
        for (int i = 1; i <= k; i++) term /= i;
        for (int i = 1; i <= vpp - k; i++) term /= i;
        for (int i = 1; i <= vp - k; i++) term /= i;
        fc += sign * powS * term;
    }
    fc *= sqrt(1.0);
    for (int i = 1; i <= vpp; i++) fc *= sqrt(i);
    for (int i = 1; i <= vp; i++) fc *= sqrt(i);
    fc *= exp(-S/2.0);
    return fc * fc;
}

/* =========================================================================
 * L5: Numerical Franck-Condon Factor by Simpson Integration
 *
 * FC = |integral_{xmin}^{xmax} psi_a*(x) * psi_b(x) dx|^2
 *
 * Uses composite Simpson rule (requires odd number of points).
 * This general method works for arbitrary wavefunctions
 * (different potentials, Duschinsky rotation, anharmonicity).
 * ========================================================================= */

double franck_condon_factor_numerical(
    double (*psi_a)(double, void*), void *pa,
    double (*psi_b)(double, void*), void *pb,
    double xmin, double xmax, int n)
{
    if (n < 3 || (n % 2) == 0) return 0.0;
    double dx = (xmax - xmin) / (n - 1);
    double integral = 0.0;
    for (int i = 0; i < n; i++) {
        double x = xmin + i * dx;
        double fa = psi_a(x, pa);
        double fb = psi_b(x, pb);
        double val = fa * fb;
        if (i == 0 || i == n-1) {
            integral += val;
        } else if (i % 2 == 1) {
            integral += 4.0 * val;
        } else {
            integral += 2.0 * val;
        }
    }
    integral *= dx / 3.0;
    return integral * integral;
}

/* =========================================================================
 * L2: Vibrational Partition Function (Harmonic)
 *
 * q_vib = exp(-theta_v/(2T)) / (1 - exp(-theta_v/T))
 *
 * At low T (T << theta_v): q_vib ~ exp(-theta_v/(2T)) (only v=0 populated)
 * At high T (T >> theta_v): q_vib ~ T/theta_v (classical equipartition)
 * ========================================================================= */

double vibrational_partition_function(double theta_v, double T)
{
    if (T <= 0.0 || theta_v <= 0.0) return 0.0;
    double x = theta_v / T;
    double numerator = exp(-0.5 * x);
    double denominator = 1.0 - exp(-x);
    if (denominator < 1e-30) return 1e100;
    return numerator / denominator;
}

/* =========================================================================
 * L2: Reduced Mass of Two-Body System
 *
 * mu = m1*m2 / (m1 + m2)
 *
 * Reduces the two-body problem to an effective one-body problem.
 * The center of mass moves as a free particle (translational energy),
 * while the relative coordinate obeys a one-body Schrodinger equation
 * with reduced mass mu. This is the foundation of diatomic spectroscopy.
 * ========================================================================= */

double reduced_mass(double m1, double m2)
{
    if (m1 <= 0.0 || m2 <= 0.0) return 0.0;
    return (m1 * m2) / (m1 + m2);
}

double isotope_shift_frequency(double we_ref, double mu_ref, double mu_iso)
{
    if (mu_ref <= 0.0 || mu_iso <= 0.0) return 0.0;
    return we_ref * sqrt(mu_ref / mu_iso);
}
