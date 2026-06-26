/**
 * bec_thermodynamics.c -- Statistical Mechanics of Bose-Einstein Condensation
 *
 * References:
 *   Pathria & Beale, Ch. 7-8; Huang, Ch. 12
 *   Pethick & Smith, Ch. 2; Pitaevskii & Stringari, Ch. 3
 *
 * L1: Bose-Einstein distribution, critical temperature, fugacity
 * L2: BEC as second-order phase transition
 * L3: Polylogarithm functions, density of states
 * L4: Thermodynamic identities, equation of state
 * L6: Heat capacity cusp, condensate fraction, semiclassical approximation
 * L8: Tc shift from interactions, finite-size effects
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "bec_core.h"
#include "bec_thermodynamics.h"

/* ============================================================
 * L1/L4: Bose-Einstein Distribution
 * ============================================================ */

/**
 * Bose-Einstein occupation number.
 *
 * n(eps) = 1 / (exp((eps - mu)/(k_B*T)) - 1)
 *
 * For T < T_c, mu -> 0^- and the ground state occupation diverges:
 *   N_0 = limp_{mu->0^-} 1/(exp(-mu/k_B*T) - 1) ~ k_B*T/|mu| = O(N).
 *
 * This macroscopic occupation of a single quantum state
 * (the ground state of the trap) is the defining feature of BEC.
 *
 * Note: for eps - mu < 0, the distribution is negative,
 * indicating that the occupation must be treated separately
 * for the condensate.
 */
double bec_bose_distribution(double epsilon, double mu, double T, double k_B)
{
    if (T <= 0.0) return 0.0;
    if (epsilon < mu) return 0.0; /* Below chemical potential - invalid for thermal */
    double x = (epsilon - mu) / (k_B * T);
    if (x < 1e-10) return 1.0 / x; /* Small-x expansion: 1/x */
    return 1.0 / (exp(x) - 1.0);
}

/**
 * Critical temperature for ideal Bose gas in a 3D harmonic trap.
 *
 * k_B*T_c = hbar*omega_bar * (N/zeta(3))^(1/3)
 *
 * Derivation: In the semiclassical approximation, the total number
 * of atoms in excited states when mu=0 is:
 *   N_ex = integral_0^inf g(eps)/(exp(eps/k_B*T_c)-1) deps
 *   = zeta(3) * (k_B*T_c/(hbar*omega_bar))^3
 *
 * Setting N_ex = N gives T_c.
 *
 * For 87Rb with omega_bar = 2*pi*100 Hz, N = 10^6:
 *   T_c ~ 500 nK (nano-Kelvin).
 *
 * This is the temperature scale at which BEC was first observed
 * (Anderson et al., JILA 1995; Davis et al., MIT 1995).
 */
double bec_critical_temperature_harmonic(double N, double omega_bar)
{
    if (N <= 0.0 || omega_bar <= 0.0) return 0.0;
    /* zeta(3) ~ 1.202056903159594 */
    const double zeta3 = 1.202056903159594;
    return BEC_HBAR * omega_bar * pow(N / zeta3, 1.0/3.0) / BEC_KB;
}

/**
 * Critical temperature for ideal Bose gas in a 3D box.
 *
 * k_B*T_c = (2*pi*hbar^2/m) * (n/zeta(3/2))^(2/3)
 *
 * This is the classic Einstein (1925) result.
 *
 * For liquid 4He at saturated vapor pressure:
 *   n = 2.2*10^28 m^{-3}, m = 6.65*10^{-27} kg,
 *   T_c^ideal ~ 3.1 K (but actual lambda transition at T_lambda = 2.17 K
 *   due to strong interaction effects).
 */
double bec_critical_temperature_box(double n, double m, double k_B)
{
    if (n <= 0.0 || m <= 0.0) return 0.0;
    const double zeta32 = 2.612375348685488; /* zeta(3/2) */
    (void)k_B;
    double factor = 2.0 * M_PI * BEC_HBAR*BEC_HBAR / m;
    return factor * pow(n / zeta32, 2.0/3.0) / BEC_KB;
}

/**
 * Condensate fraction for ideal gas in harmonic trap.
 *
 * N_0/N = 1 - (T/T_c)^3  for T < T_c.
 *
 * The T^3 dependence reflects the g(eps) ~ eps^2 density of states
 * in the 3D harmonic trap. The fraction drops to 50% at T/T_c = 0.794.
 *
 * This simple formula neglects interactions (which shift T_c by ~-20%
 * for typical parameters) and finite-size effects (which round the
 * sharp transition).
 */
double bec_condensate_fraction_ideal(double T, double Tc)
{
    if (Tc <= 0.0) return 0.0;
    if (T >= Tc) return 0.0;
    return 1.0 - pow(T / Tc, 3.0);
}

/* ============================================================
 * L3: Polylogarithm (Bose Function)
 * ============================================================ */

/**
 * Polylogarithm Li_s(z) = sum_{k=1}^{inf} z^k / k^s.
 *
 * Special values:
 *   Li_s(1) = zeta(s) for s > 1 (Riemann zeta function).
 *   Li_0(z) = z/(1-z).
 *   Li_1(z) = -ln(1-z).
 *
 * For BEC thermodynamics:
 *   Li_{3/2}(z): gives the density of the thermal cloud in a 3D box.
 *   Li_3(z): gives the particle number in a 3D harmonic trap.
 *   Li_2(z): relevant for 2D systems.
 *
 * Implementation uses series expansion for |z| < 1.
 * For z close to 1, use asymptotic expansion.
 *
 * Complexity: O(max_terms).
 */
double bec_polylog(double z, double s, int max_terms)
{
    if (max_terms <= 0) max_terms = 100;
    if (fabs(z) < 1e-30) return 0.0;

    double sum = 0.0;
    double zk = z;

    for (int k = 1; k <= max_terms; k++) {
        double term = zk / pow((double)k, s);
        sum += term;
        if (fabs(term) < 1e-16 * fabs(sum)) break;
        zk *= z;
    }
    return sum;
}

/**
 * Bose function g_nu(z) = Li_nu(z).
 */
double bec_bose_function(double z, double nu, int max_terms)
{
    return bec_polylog(z, nu, max_terms);
}

/**
 * Fugacity above T_c for harmonic trap.
 *
 * For T > T_c, mu < 0 and z = exp(mu/k_B*T) < 1.
 * The fugacity is determined by:
 *   N = (k_B*T/(hbar*omega_bar))^3 * Li_3(z)
 *
 * Solving for z requires inverting Li_3(z), which we do by
 * Newton-Raphson iteration.
 */
double bec_fugacity_above_Tc(double T, double Tc)
{
    if (T <= Tc) return 1.0; /* Below Tc: z=1 */
    /* For T > T_c, use approximation z ~ exp(-(T/T_c-1)) */
    /* More accurate: solve Li_3(z) = zeta(3)*(Tc/T)^3 */
    double ratio = Tc / T;
    double target = 1.202056903159594 * ratio*ratio*ratio;

    /* Newton-Raphson for Li_3(z) = target */
    double z = 0.5;
    for (int iter = 0; iter < 50; iter++) {
        double Li3 = bec_polylog(z, 3.0, 200);
        double Li2 = bec_polylog(z, 2.0, 200); /* d/dz Li_3(z) = Li_2(z)/z */
        double f = Li3 - target;
        if (fabs(f) < 1e-10) break;
        double df = (z > 1e-10) ? Li2 / z : 0.0;
        if (fabs(df) < 1e-15) break;
        z -= f / df;
        if (z >= 1.0) z = 1.0 - 1e-10;
        if (z <= 0.0) z = 1e-10;
    }
    return z;
}

/* ============================================================
 * L6: Thermodynamic Functions
 * ============================================================ */

/**
 * Total energy of ideal Bose gas in harmonic trap.
 *
 * For T < T_c:
 *   E/(N*k_B*T_c) = 3 * zeta(4)/zeta(3) * (T/T_c)^4
 *
 * zeta(4)/zeta(3) ~ 0.902.
 *
 * The energy scales as T^4 vs T^3 for N_0, reflecting the
 * higher energy weighting in the thermal distribution.
 */
double bec_energy_harmonic(double T, double Tc, double N)
{
    if (Tc <= 0.0 || N <= 0.0) return 0.0;
    if (T >= Tc) {
        /* Above Tc: approximate by classical equipartition */
        return 3.0 * N * BEC_KB * T;
    }
    const double zeta4 = 1.082323233711138; /* pi^4/90 */
    const double zeta3 = 1.202056903159594;
    return 3.0 * (zeta4/zeta3) * N * BEC_KB * Tc * pow(T/Tc, 4.0);
}

/**
 * Heat capacity C_V = dE/dT.
 *
 * For T < T_c: C_V/(N*k_B) = 12*zeta(4)/zeta(3)*(T/T_c)^3 ~ 10.8*(T/T_c)^3.
 * For T = T_c: maximum, then drops toward 3N*k_B (classical value).
 *
 * The cusp in C_V at T_c is the thermodynamic signature of
 * the BEC phase transition. The discontinuity in dC_V/dT
 * classifies BEC as a second-order (continuous) phase transition.
 */
double bec_heat_capacity_harmonic(double T, double Tc, double N)
{
    if (Tc <= 0.0 || N <= 0.0) return 0.0;
    if (T >= Tc) return 3.0 * N * BEC_KB; /* classical limit */
    const double zeta4 = 1.082323233711138;
    const double zeta3 = 1.202056903159594;
    return 12.0 * (zeta4/zeta3) * N * BEC_KB * pow(T/Tc, 3.0);
}

/**
 * Pressure of interacting BEC at T=0.
 *
 * P = (1/2)*g*n^2 (from the GPE energy functional).
 *
 * For the ideal gas at T>0: P = (2/3)*E/V (for box).
 */
double bec_pressure_t0(double n, double g)
{
    return 0.5 * g * n * n;
}

/**
 * Mean-field shift of T_c due to interactions.
 *
 * Delta T_c / T_c^0 ~ -c * n^(1/3) * a_s
 *
 * For a 3D harmonic trap, the leading-order shift is:
 *   Delta T_c / T_c^0 ~ -1.33 * a_s/lambda_dB(T_c)
 *
 * This negative shift means that repulsive interactions (a_s > 0)
 * suppress the transition temperature. The physical reason is
 * that interactions increase the effective mass of excitations,
 * making it harder for atoms to condense.
 *
 * L8: The Tc shift has been a subject of intense theoretical
 *     and experimental study. The leading-order result was
 *     confirmed by Monte Carlo simulations (Kashurnikov et al., 2001).
 */
double bec_tc_shift_interaction(double n, double a_s, double m, double k_B)
{
    if (n <= 0.0 || m <= 0.0) return 0.0;
    (void)k_B;
    (void)k_B; /* lambda_dB = BEC_HBAR * sqrt(2.0*M_PI/(m*BEC_KB)) */
    /* Approximate T_c for density scale */
    double Tc0 = bec_critical_temperature_box(n, m, BEC_KB);
    /* thermal de Broglie at Tc */
    double lambda_Tc = BEC_HBAR * sqrt(2.0*M_PI/(m*BEC_KB*Tc0));
    return -1.33 * a_s / lambda_Tc * Tc0;
}

/* ============================================================
 * L1/L6: Density of States and Dimensionality
 * ============================================================ */

/**
 * Density of states in d dimensions for a harmonic trap.
 *
 * g(eps) = eps^{d-1} / ((d-1)! * prod_i hbar*omega_i)
 *
 * For d=3: g(eps) = eps^2 / (2*(hbar*omega_bar)^3)  [isotropic]
 *
 * For d=2: g(eps) = eps / ((hbar*omega_bar)^2)  [constant slope]
 * For d=1: g(eps) = 1 / (hbar*omega_bar)  [constant]
 *
 * The integrated density of states:
 *   G(eps) = integral_0^eps g(E) dE = eps^d / (d! * prod_i hbar*omega_i)
 *
 * BEC occurs when integral g(eps)/(exp(eps/kT)-1) deps converges
 * as mu -> 0. This requires d > 1 for harmonic trap.
 */
double bec_density_of_states_harmonic(double epsilon, double omega_bar, int d)
{
    if (epsilon < 0.0) return 0.0;
    double hbar_omega = BEC_HBAR * omega_bar;
    double eps_over_hw = epsilon / hbar_omega;
    double prefactor = 1.0;

    switch (d) {
        case 1:
            return 1.0 / hbar_omega;
        case 2:
            return eps_over_hw / (hbar_omega * 1.0);
        case 3:
            return eps_over_hw*eps_over_hw / (2.0 * hbar_omega);
        default:
            prefactor = pow(eps_over_hw, d-1);
            for (int i = 1; i < d; i++) prefactor /= (double)i;
            return prefactor / hbar_omega;
    }
}

/**
 * Check if BEC is possible.
 *
 * Hohenberg theorem: No BEC in a homogeneous 1D or 2D system
 * at finite temperature (in thermodynamic limit).
 *
 * Mermin-Wagner theorem: No spontaneous breaking of continuous
 * symmetry in 2D at finite T, so no true ODLRO in 2D.
 *
 * However, BEC IS possible in:
 *   - 3D box or harmonic trap
 *   - 2D harmonic trap (finite-size gap)
 *   - 1D harmonic trap (same reason)
 *
 * Returns 1 if BEC possible, 0 otherwise.
 */
int bec_is_possible(int dimension, int trap_type)
{
    /* trap_type: 0=box, 1=harmonic */
    if (dimension == 3) return 1;

    if (trap_type == 1) {
        /* Harmonic trap allows BEC in any dimension */
        return (dimension >= 1) ? 1 : 0;
    } else {
        /* Box trap: BEC only in 3D */
        return (dimension == 3) ? 1 : 0;
    }
}

/**
 * Semiclassical thermal cloud density.
 *
 * n_th(r) = Li_{3/2}(z*exp(-V_ext(r)/k_B*T)) / lambda_dB^3
 *
 * where lambda_dB = h/sqrt(2*pi*m*k_B*T) is the thermal
 * de Broglie wavelength.
 *
 * This formula provides the density profile of the non-condensed
 * atoms in the presence of the condensate (mean-field potential).
 * It is used in the Hartree-Fock-Bogoliubov theory for
 * finite-temperature BEC.
 *
 * For lambda_dB ~ n^{-1/3}, quantum degeneracy becomes important
 * and the semiclassical approximation breaks down.
 */
double bec_thermal_density_semiclassical(double V_ext, double mu,
                                          double T, double m, double k_B)
{
    if (T <= 0.0 || m <= 0.0) return 0.0;

    double lambda_dB = BEC_HBAR * sqrt(2.0 * M_PI / (m * k_B * T));
    double z_local = exp((mu - V_ext) / (k_B * T));

    if (z_local >= 1.0) return INFINITY; /* Below local Tc */

    return bec_polylog(z_local, 1.5, 200) / (lambda_dB*lambda_dB*lambda_dB);
}
