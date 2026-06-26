#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "molecular_spectroscopy.h"

#define PI 3.14159265358979323846
#define HBAR 1.054571817e-34
#define C_LIGHT 2.99792458e8
#define KB 1.380649e-23

/* =========================================================================
 * L6: Rotational Spectroscopy — Rigid Rotor Transitions
 *
 * Selection rule: Delta J = +/- 1 (for Sigma states, dipole allowed).
 *
 * R-branch (Delta J = +1):  nu_R(J) = 2*B*(J+1)
 * P-branch (Delta J = -1):  nu_P(J) = -2*B*J
 *
 * The rotational spectrum consists of equally spaced lines
 * with spacing 2*B. This is the fingerprint for identifying
 * diatomic molecules in the gas phase (microwave/mm-wave).
 * ========================================================================= */

double rotational_transition_energy(double B, int J_lower)
{
    if (J_lower < 0 || B <= 0.0) return 0.0;
    return 2.0 * B * (J_lower + 1.0);
}

double rotational_r_branch(double B, int J)
{
    return rotational_transition_energy(B, J);
}

double rotational_p_branch(double B, int J)
{
    if (J <= 0) return 0.0;
    return 2.0 * B * J;
}

/* =========================================================================
 * L6: Honl-London Factors for Rotational Line Intensities
 *
 * For Sigma-Sigma transitions:
 *   P-branch (Delta J = -1): I ~ (J-1) / (2J-1)
 *   R-branch (Delta J = +1): I ~ (J+1) / (2J+1)
 *
 * These factors arise from the angular momentum coupling
 * between the rotational wavefunctions and the transition
 * dipole moment operator. They determine the intensity
 * alternation pattern in rotational spectra.
 * ========================================================================= */

double rotational_line_intensity(int J_lower, int Delta_J)
{
    if (J_lower < 0) return 0.0;
    if (Delta_J == -1 && J_lower >= 1) {
        return (double)(J_lower) / (2.0 * J_lower + 1.0);
    } else if (Delta_J == 1) {
        return (double)(J_lower + 1) / (2.0 * J_lower + 1.0);
    }
    return 0.0;
}

/* =========================================================================
 * L6: Nuclear Spin Statistics
 *
 * For homonuclear diatomics, nuclear spin determines which
 * rotational levels are allowed (Pauli principle):
 *   Fermionic nuclei (half-integer spin, e.g., H-1, I=1/2):
 *     Ortho (symmetric nuclear spin, weight g_o) + even J
 *     Para (antisymmetric nuclear spin, weight g_p) + odd J
 *   Bosonic nuclei (integer spin, e.g., D-2, I=1): reversed
 *
 * Nuclear spin weight: g_ns = (2*I+1)*(I+1) for ortho, (2*I+1)*I for para.
 * ========================================================================= */

double nuclear_spin_weight(int I, int J, int is_homonuclear)
{
    if (!is_homonuclear) return 1.0;
    double total = 2.0 * I + 1.0;
    double g_ortho, g_para;
    if (I % 2 == 1) {
        g_ortho = total * (I + 1.0);
        g_para  = total * (double)I;
    } else {
        g_para  = total * (I + 1.0);
        g_ortho = total * (double)I;
    }
    return (J % 2 == 0) ? g_para : g_ortho;
}

/* =========================================================================
 * L6: Vibrational Spectroscopy
 *
 * Fundamental transition (v=0 -> v=1):
 *   Harmonic: nu_01 = omega_e
 *   Anharmonic: nu_01 = omega_e - 2*omega_e_x_e
 *
 * First overtone (v=0 -> v=2):
 *   Anharmonic: nu_02 = 2*omega_e - 6*omega_e_x_e
 *
 * Hot band (v=1 -> v=2):
 *   nu_12 = omega_e - 4*omega_e_x_e
 *
 * The difference between fundamental and hot band (= 2*omega_e_x_e)
 * directly measures the anharmonicity constant.
 * ========================================================================= */

double fundamental_transition_harmonic(double omega_e)
{
    return omega_e;
}

double fundamental_transition_anharmonic(double we, double wexe)
{
    return we - 2.0 * wexe;
}

double overtone_transition(double we, double wexe, int Delta_v)
{
    if (Delta_v <= 0) return 0.0;
    double E0 = we * 0.5 - wexe * 0.25;
    double vf = Delta_v;
    double Ef = we * (vf + 0.5) - wexe * (vf + 0.5) * (vf + 0.5);
    return Ef - E0;
}

double hot_band_transition(double we, double wexe)
{
    double E1 = we * 1.5 - wexe * 2.25;
    double E2 = we * 2.5 - wexe * 6.25;
    return E2 - E1;
}

/* =========================================================================
 * L6: Ro-Vibrational Spectroscopy
 *
 * Combines vibrational and rotational energy:
 * T(v,J) = G(v) + F_v(J)
 *
 * where G(v) = we*(v+1/2) - wexe*(v+1/2)^2 (vibrational)
 *       F_v(J) = B_v*J*(J+1) with B_v = B_e - alpha_e*(v+1/2)
 *
 * R-branch: Delta v = +1, Delta J = +1: nu = nu_0 + 2*B_1 + (3*B_1 - B_0)*J + (B_1 - B_0)*J^2
 * P-branch: Delta v = +1, Delta J = -1: nu = nu_0 - (B_1 + B_0)*J + (B_1 - B_0)*J^2
 * ========================================================================= */

double rovibrational_transition(double we, double wexe, double B0, double B1,
                                 int vl, int Jl, int Dv, int DJ)
{
    double G_l = we*(vl+0.5) - wexe*(vl+0.5)*(vl+0.5);
    double G_u = we*(vl+Dv+0.5) - wexe*(vl+Dv+0.5)*(vl+Dv+0.5);
    double F_l = B0 * Jl * (Jl + 1);
    double F_u = B1 * (Jl + DJ) * (Jl + DJ + 1);
    return (G_u + F_u) - (G_l + F_l);
}

double rovibrational_r_branch(double nu0, double B0, double B1, int J)
{
    return nu0 + 2.0*B1 + (3.0*B1 - B0)*J + (B1 - B0)*J*J;
}

double rovibrational_p_branch(double nu0, double B0, double B1, int J)
{
    if (J <= 0) return 0.0;
    return nu0 - (B1 + B0)*J + (B1 - B0)*J*J;
}

double rovibrational_q_branch(double nu0, double B0, double B1, int J)
{
    return nu0 + (B1 - B0)*J*(J+1);
}

/* =========================================================================
 * L6: Band Origin and Fortrat Parabola
 *
 * Band origin nu_0: pure vibrational transition (without rotation).
 * Fortrat parabola: plots R and P branch positions vs J,
 * forming a parabola that helps visualize the ro-vibrational
 * band structure and determine rotational constants.
 * ========================================================================= */

double band_origin(double we, double wexe, int vl, int Dv)
{
    if (Dv <= 0) return 0.0;
    double G_l = we*(vl+0.5) - wexe*(vl+0.5)*(vl+0.5);
    double vu = vl + Dv;
    double G_u = we*(vu+0.5) - wexe*(vu+0.5)*(vu+0.5);
    return G_u - G_l;
}

void fortrat_parabola(double B0, double B1, double nu0,
                      double *r_branch, double *p_branch, int max_J)
{
    for (int J = 0; J < max_J; J++) {
        r_branch[J] = rovibrational_r_branch(nu0, B0, B1, J);
        if (J > 0) {
            p_branch[J-1] = rovibrational_p_branch(nu0, B0, B1, J);
        }
    }
}

/* =========================================================================
 * L6: Electronic Spectroscopy — Vertical Transitions
 *
 * nu = T_e + G(v_prime) - G(v_doubleprime)
 *
 * T_e: electronic term value (energy difference between
 *      potential minima of the two electronic states).
 * G(v): vibrational energy in each electronic state.
 *
 * Absorption from v=0 of ground state to various v of excited
 * state produces a vibrational progression whose intensities
 * are given by Franck-Condon factors.
 * ========================================================================= */

double vertical_transition_energy(double Te, double we_p, double wexe_p,
                                   double we_pp, double wexe_pp,
                                   int vp, int vpp)
{
    double G_p  = we_p*(vp+0.5)  - wexe_p*(vp+0.5)*(vp+0.5);
    double G_pp = we_pp*(vpp+0.5)- wexe_pp*(vpp+0.5)*(vpp+0.5);
    return Te + G_p - G_pp;
}

/* =========================================================================
 * L7: Absorption Cross-Section and Oscillator Strength
 *
 * Integrated absorption cross-section:
 *   sigma_int = (pi*e^2)/(2*epsilon_0*m_e*c) * f_osc
 *             = 2.654e-2 * f_osc  [cm^2/s * cm-1]
 *
 * Oscillator strength f_osc ~ 1 for fully allowed transitions,
 * ~ 10^-2 for vibronically allowed, ~ 10^-5 for spin-forbidden.
 * ========================================================================= */

double oscillator_strength(double transition_dipole, double wavenumber)
{
    double factor = (8.0 * PI * PI * 9.1093837e-31 * C_LIGHT * 100.0) /
                    (3.0 * 1.6021766e-19 * 6.62607015e-34);
    return factor * wavenumber * transition_dipole * transition_dipole;
}

double absorption_cross_section(double f_osc, double linewidth, double wavenum)
{
    double sigma_int = 2.654e-2 * f_osc;
    double gamma = linewidth / (2.0 * PI);
    double lorentzian = (gamma / PI) / ((wavenum - 0.0)*(wavenum - 0.0) + gamma*gamma);
    return sigma_int * lorentzian;
}

/* =========================================================================
 * L7: Raman Spectroscopy
 *
 * Raman shift: Stokes lines at nu_incident - nu_vibrational
 *               Anti-Stokes lines at nu_incident + nu_vibrational
 *
 * Stokes lines are much stronger at room temperature because
 * most molecules start in v=0 (Boltzmann factor).
 * Anti-Stokes intensity / Stokes intensity = exp(-hc*nu_vib/kT) << 1.
 *
 * Depolarization ratio rho = I_perp / I_parallel.
 * For totally symmetric modes: rho < 0.75 (polarized).
 * For non-totally symmetric modes: rho = 0.75 (depolarized).
 * ========================================================================= */

double raman_shift(double incident, double vibrational, int is_stokes)
{
    return is_stokes ? (incident - vibrational) : (incident + vibrational);
}

double depolarization_ratio(double gamma_sq, double alpha_sq)
{
    if (alpha_sq < 1e-30) return 0.75;
    return (3.0 * gamma_sq) / (45.0 * alpha_sq + 4.0 * gamma_sq);
}

/* =========================================================================
 * L7: Spectral Simulation — Stick Spectrum Generation
 *
 * Generates (wavenumber, intensity) pairs for rotational spectrum.
 * Intensity = (2J+1) * exp(-E_J/kT) * Honl-London factor * nuclear spin weight.
 * ========================================================================= */

void generate_rotational_spectrum(double B, double T, int max_J,
                                   double *wavenums, double *intens, int *n_lines)
{
    double kT_cm = KB * T / (6.62607015e-34 * C_LIGHT * 100.0);
    *n_lines = 0;
    for (int J = 0; J < max_J; J++) {
        double E_J = B * J * (J + 1);
        double boltz = exp(-E_J / kT_cm);
        double weight = (2.0 * J + 1.0) * boltz;
        wavenums[*n_lines] = rotational_r_branch(B, J);
        intens[*n_lines] = weight * (J + 1.0) / (2.0 * J + 1.0);
        (*n_lines)++;
        if (J > 0 && *n_lines < 1000) {
            wavenums[*n_lines] = rotational_p_branch(B, J);
            intens[*n_lines] = weight * (double)J / (2.0 * J + 1.0);
            (*n_lines)++;
        }
    }
}

/* =========================================================================
 * L5: Gaussian Broadening of Stick Spectrum
 *
 * Convolves stick spectrum with Gaussian to simulate experimental
 * line broadening (Doppler, pressure, instrumental).
 *
 * I(nu) = sum_k I_k * exp( -(nu - nu_k)^2 / (2*sigma^2) )
 * where sigma = FWHM / (2*sqrt(2*ln(2))).
 * ========================================================================= */

void broaden_spectrum(const double *sticks_w, const double *sticks_i, int n_sticks,
                      double fwhm, double w_start, double w_end, double dw,
                      double *spectrum, int n_points)
{
    double sigma = fwhm / (2.0 * sqrt(2.0 * log(2.0)));
    double norm = 1.0 / (sigma * sqrt(2.0 * PI));
    for (int i = 0; i < n_points; i++) {
        spectrum[i] = 0.0;
        double w = w_start + i * dw;
        for (int k = 0; k < n_sticks; k++) {
            double dw_k = w - sticks_w[k];
            spectrum[i] += sticks_i[k] * norm * exp(-0.5*dw_k*dw_k/(sigma*sigma));
        }
    }
}
