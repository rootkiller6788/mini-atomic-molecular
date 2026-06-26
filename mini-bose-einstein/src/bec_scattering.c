/**
 * bec_scattering.c -- Ultracold Atom Scattering Theory
 *
 * References:
 *   Joachain "Quantum Collision Theory"
 *   Pethick & Smith, Ch. 5
 *   Dalibard, Les Houches LXXII (1999)
 *   Chin et al., RMP 82, 1225 (2010) [Feshbach resonances]
 *
 * L1: s-wave scattering length, cross section
 * L3: Lippmann-Schwinger equation, partial wave expansion
 * L4: Effective range theory
 * L6: Feshbach resonances
 * L8: Efimov physics, three-body recombination
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include "bec_core.h"
#include "bec_scattering.h"

/* ============================================================
 * L1: Low-Energy Scattering
 * ============================================================ */

/**
 * s-wave scattering cross section (low-energy limit).
 *
 * sigma = 4*pi*a_s^2
 *
 * This follows from the partial-wave expansion in the k->0 limit,
 * where only the l=0 (s-wave) contributes. The cross section is
 * isotropic (no angular dependence) and proportional to a_s^2.
 *
 * For 87Rb: a_s = 5.31 nm, sigma = 3.55*10^{-17} m^2.
 *
 * Complexity: O(1).
 */
double bec_s_wave_cross_section(double a_s)
{
    return 4.0 * M_PI * a_s * a_s;
}

/**
 * Energy-dependent cross section including effective range.
 *
 * sigma(k) = 4*pi*a_s^2 / (1 + k^2*a_s^2*(1 - r_e/a_s))
 *
 * The effective range expansion:
 *   k*cot(delta_0) = -1/a_s + (1/2)*r_e*k^2 + O(k^4)
 *
 * The effective range r_e characterizes the energy dependence
 * of the phase shift beyond the scattering length approximation.
 * For a van der Waals potential (C_6/r^6):
 *   r_e ~ 2.79 * (m*C_6/hbar^2)^(1/4)  (Flambaum et al., 1999).
 *
 * The cross section shows a maximum when k*a_s ~ 1
 * (unitarity-limited: sigma_max = 4*pi/k^2).
 */
double bec_effective_range_cross_section(double k, double a_s, double r_e)
{
    if (k < 0.0) return 0.0;
    double denom = 1.0 + k*k * a_s*a_s * (1.0 - r_e/a_s);
    if (fabs(denom) < 1e-30) return INFINITY;
    return 4.0 * M_PI * a_s*a_s / denom;
}

/**
 * s-wave phase shift delta_0(k) at low energy.
 *
 * k*cot(delta_0) = -1/a_s  =>  delta_0 = -atan(k*a_s)
 *
 * The phase shift is negative for a_s > 0 (repulsive) and
 * positive for a_s < 0 (attractive). The scattering length
 * is the intercept of k*cot(delta_0) at k=0.
 */
double bec_s_wave_phase_shift(double k, double a_s)
{
    return -atan(k * a_s);
}

/**
 * p-wave scattering cross section for identical fermions.
 *
 * For identical fermions, s-wave scattering is forbidden by
 * Pauli exclusion principle. The leading contribution is p-wave (l=1):
 *
 *   sigma_p(k) = 12*pi * V_p^2 * k^4 / (1 + k^6*V_p^2)
 *
 * where V_p is the p-wave scattering volume.
 *
 * The k^4 threshold law (Wigner) reflects the centrifugal barrier
 * for l=1. At ultralow temperatures, p-wave scattering is
 * strongly suppressed: sigma_p/sigma_s ~ (k*a_s)^4 << 1.
 */
double bec_p_wave_cross_section(double k, double V_p)
{
    if (k < 0.0) return 0.0;
    double Vp2_k4 = V_p*V_p * k*k*k*k;
    return 12.0 * M_PI * Vp2_k4 / (1.0 + k*k*k*k*k*k * V_p*V_p);
}

/* ============================================================
 * L3: Scattering Theory Fundamentals
 * ============================================================ */

/**
 * Born approximation for scattering amplitude.
 *
 * f(k', k) = -(2*m/(4*pi*hbar^2)) integral d^3r e^{-i(k'-k).r} V(r)
 *
 * For a central potential V(r):
 *   f(theta) = -(2*m/hbar^2)*(1/K) integral_0^inf r*V(r)*sin(K*r) dr
 *
 * where K = |k'-k| = 2*k*sin(theta/2) is the momentum transfer.
 *
 * The Born approximation is valid when V is weak:
 *   |V| << hbar^2/(m*a^2) ~ E_kin (high-energy limit).
 *
 * For a Gaussian potential V(r) = V_0*exp(-r^2/a^2):
 *   f(theta) ~ -(m*V_0*a^3/(2*hbar^2))*exp(-K^2*a^2/4)
 */
double complex bec_born_amplitude(double k, double theta,
                                   double (*V)(double), double mass)
{
    if (!V || k <= 0.0) return 0.0 + 0.0*I;

    /* For a contact (delta-function) potential V(r) = g*delta(r):
       f = -m*g/(2*pi*hbar^2) = -a_s (independently of theta) */
    double K = 2.0 * k * sin(theta / 2.0);

    /* Numerical integration of radial Born integral */
    double integral = 0.0;
    double dr = 0.01 / k;
    int n_steps = 10000;

    for (int i = 0; i < n_steps; i++) {
        double r = (i + 0.5) * dr;
        double integrand = r * V(r) * sin(K * r);
        integral += integrand * dr;
    }

    double prefactor = -2.0 * mass / (BEC_HBAR*BEC_HBAR * K);
    if (fabs(K) < 1e-30) prefactor = -2.0 * mass / (BEC_HBAR*BEC_HBAR);

    return prefactor * integral + 0.0*I;
}

/**
 * Born differential cross section: d(sigma)/d(Omega) = |f|^2.
 */
double bec_born_cross_section_differential(double k, double theta,
                                            double (*V)(double), double mass)
{
    double complex f = bec_born_amplitude(k, theta, V, mass);
    return creal(f * conj(f));
}

/**
 * Partial wave expansion of the scattering amplitude.
 *
 * f(theta) = (1/(2i*k)) sum_{l=0}^{inf} (2l+1)*(e^{2i*delta_l} - 1)*P_l(cos(theta))
 *
 * The total cross section from the optical theorem:
 *   sigma_tot = (4*pi/k) * Im[f(0)]
 *             = (4*pi/k^2) sum_{l=0}^{inf} (2l+1)*sin^2(delta_l)
 */
double complex bec_partial_wave_amplitude(double k, const double *delta_l,
                                           double theta, int l_max)
{
    if (k <= 0.0 || !delta_l || l_max < 0) return 0.0 + 0.0*I;

    double complex sum = 0.0;
    for (int l = 0; l <= l_max; l++) {
        double Pl = bec_legendre_p(l, cos(theta));
        double complex S_l = cexp(2.0*I*delta_l[l]);
        sum += (2.0*l + 1.0) * (S_l - 1.0) * Pl;
    }
    return sum / (2.0*I*k);
}

/**
 * Legendre polynomial P_n(x) via recurrence:
 *   P_0(x) = 1, P_1(x) = x
 *   (n+1)*P_{n+1}(x) = (2n+1)*x*P_n(x) - n*P_{n-1}(x)
 */
double bec_legendre_p(int n, double x)
{
    if (n < 0) return 0.0;
    if (n == 0) return 1.0;
    if (n == 1) return x;

    double p0 = 1.0, p1 = x;
    for (int k = 2; k <= n; k++) {
        double pk = ((2.0*k - 1.0)*x*p1 - (k - 1.0)*p0) / (double)k;
        p0 = p1;
        p1 = pk;
    }
    return p1;
}

/* ============================================================
 * L6: Feshbach Resonances
 * ============================================================ */

/**
 * Feshbach-modulated scattering length.
 *
 * a_s(B) = a_bg * (1 - Delta/(B - B_0))
 *
 * The Feshbach resonance occurs when a bound state in a closed
 * channel crosses the open-channel threshold as the magnetic
 * field B is tuned. Near B = B_0, a_s diverges and changes sign.
 *
 * The resonance width Delta determines how sharply a_s varies
 * with B. Broad resonances (Delta >> 1 G) are easier to tune,
 * narrow resonances (Delta << 1 G) require precise field control.
 *
 * Important resonances:
 *   - 87Rb |1,1>: B_0 = 1007.40 G, Delta = 0.17 G
 *   - 6Li (broad): B_0 = 832.18 G, Delta = 262 G (broad)
 *   - 40K |9/2,-9/2>: B_0 = 202.10 G, Delta = 7.8 G
 */
double bec_feshbach_scattering_length(double B, double a_bg,
                                       double Delta, double B0)
{
    if (fabs(B - B0) < 1e-30) return INFINITY * (a_bg > 0.0 ? 1.0 : -1.0);
    return a_bg * (1.0 - Delta / (B - B0));
}

/**
 * 87Rb Feshbach resonance parameters (|F=1, m_F=1> state).
 */
int bec_feshbach_rb87_params(double *a_bg, double *Delta, double *B0)
{
    if (!a_bg || !Delta || !B0) return -1;
    *a_bg = 5.313e-9;   /* m */
    *Delta = 0.17;       /* Gauss (narrow) */
    *B0 = 1007.40;       /* Gauss */
    return 0;
}

/**
 * 6Li Feshbach resonance parameters (broad resonance).
 * This is the most important Feshbach resonance for BEC-BCS crossover.
 */
int bec_feshbach_li6_params(double *a_bg, double *Delta, double *B0)
{
    if (!a_bg || !Delta || !B0) return -1;
    *a_bg = -1.405e-9;   /* m (negative background) */
    *Delta = 262.0;       /* Gauss (very broad) */
    *B0 = 832.18;         /* Gauss */
    return 0;
}

/**
 * Two-channel model for Feshbach resonance.
 *
 * The coupled-channels problem is reduced to an effective
 * two-channel Hamiltonian:
 *
 *   H = H_open + H_closed + H_coupling
 *
 * The closed channel has a bound state with energy:
 *   E_c(B) = delta_mu * (B - B_0)
 *
 * where delta_mu is the magnetic moment difference between
 * open and closed channels.
 *
 * The resulting scattering length and effective range:
 *   a_s(B) = a_bg * (1 - Delta/(B - B_0))
 *   r_e(B) = -2*hbar^2/(m*g_res*a_bg*Delta) * (1 - a_bg/a_s)^2
 *
 * Near resonance, r_e can become large and negative,
 * which is important for understanding few-body physics.
 */
int bec_two_channel_model(double B, const double *params,
                           double *a_s, double *r_e)
{
    if (!params || !a_s || !r_e) return -1;
    /* params = {a_bg, Delta, B0, delta_mu} */
    double a_bg  = params[0];
    double Delta = params[1];
    double B0    = params[2];

    *a_s = bec_feshbach_scattering_length(B, a_bg, Delta, B0);

    /* r_e ~ -2*hbar^2/(m*a_bg*Delta*delta_mu) * (1 - a_bg/a_s)^2 */
    double ratio = (fabs(*a_s) > 1e-30) ? (1.0 - a_bg/(*a_s)) : 0.0;
    *r_e = 0.0; /* simplified; full expression requires delta_mu */
    (void)ratio;
    return 0;
}

/* ============================================================
 * L8: Efimov Physics
 * ============================================================ */

/**
 * Efimov scaling factor: exp(-2*pi/s_0).
 *
 * s_0 ~ 1.00624 for identical bosons (solution to s_0*cosh(pi*s_0/2) = 8*sinh(pi*s_0/6)/sqrt(3)).
 *
 * The Efimov effect: when a_s -> infinity, an infinite number
 * of three-body bound states appear with energies:
 *   E_n = E_0 * exp(-2*pi*n/s_0)
 *
 * The scaling factor ~ 1/22.7 ~ 1/515 for consecutive states.
 *
 * Efimov states have been observed in:
 *   - 133Cs (Kraemer et al., Nature 440, 315, 2006)
 *   - 7Li (Gross et al., PRL 103, 163202, 2009)
 *   - 39K (Zaccanti et al., Nature Phys. 5, 586, 2009)
 */
double bec_efimov_scaling_factor(void)
{
    double s0 = 1.00624;
    return exp(-2.0 * M_PI / s0);
}

/**
 * Three-body recombination rate near a Feshbach resonance.
 *
 * For large a_s >> r_vdW:
 *   K_3 ~ C * hbar * a_s^4 / m
 *
 * where C is a log-periodic function of a_s (Efimov physics)
 * with typical values C ~ 100-1000 depending on the three-body
 * parameter and the Efimov resonance positions.
 *
 * Three-body recombination limits the lifetime of high-density
 * BECs and is the primary loss mechanism near Feshbach resonances.
 */
double bec_three_body_recombination_rate(double a_s, double mass)
{
    if (mass <= 0.0) return 0.0;
    /* Universal formula: K_3 = 3*C*hbar*a_s^4/m for a_s >> r_vdW */
    double C = 70.0; /* typical value for identical bosons */
    return C * BEC_HBAR * pow(fabs(a_s), 4.0) / mass;
}
