/**
 * spectroscopy_light_matter.c ? Rabi, AC Stark, Optical Bloch Equations
 *
 * Reference: Allen & Eberly (1987), Cohen-Tannoudji et al. (1992),
 *            Scully & Zubairy (1997)
 */

#include "spectroscopy_light_matter.h"
#include <math.h>
#include <complex.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Rabi Oscillations
 *
 * For a two-level atom driven by E(t) = E_0 cos(?t),
 * the Hamiltonian in the rotating frame (RWA) is:
 *
 *   H_RWA = -?? |e??e| + (??_R/2) (|e??g| + |g??e|)
 *
 * The state |?(t)? = c_g(t)|g? + c_e(t)|e? evolves as:
 *   c_e(t) = -i (?_R/?') sin(?'t/2) * e^{i? t/2}
 *           - (?/?') sin(?'t/2) * c_e(0) + ...
 *
 * Excited population:
 *   P_e(t) = (?_R/?')? sin?(?'t/2)
 *
 * where ?' = ?(?_R? + ??) is the generalized Rabi frequency.
 * ============================================================ */

double rabi_generalized_frequency(double Omega_R, double detuning)
{
    return sqrt(Omega_R * Omega_R + detuning * detuning);
}

double rabi_excited_population(double Omega_R, double t, double detuning)
{
    double Omega_prime = rabi_generalized_frequency(Omega_R, detuning);

    if (Omega_prime < 1e-100) {
        /* Degenerate case: ?_R = 0 and ? = 0 ? no evolution */
        return 0.0;
    }

    double ratio = Omega_R / Omega_prime;
    double phase = 0.5 * Omega_prime * t;
    double sin_half = sin(phase);

    return (ratio * ratio) * (sin_half * sin_half);
}

double rabi_pi_pulse_time(double Omega_R)
{
    /* On resonance, full population inversion after ? pulse
     * ?_R * t_? = ? ? t_? = ? / ?_R */
    if (Omega_R <= 0.0) return INFINITY;
    return M_PI / Omega_R;
}

double rabi_pi_half_pulse_time(double Omega_R)
{
    /* ?/2 pulse creates equal superposition */
    if (Omega_R <= 0.0) return INFINITY;
    return 0.5 * M_PI / Omega_R;
}

/* ============================================================
 * AC Stark Shift (Autler-Townes / Light Shift)
 *
 * The dressed-state energies for a two-level atom in a strong
 * driving field are:
 *
 *   E_? = (?/2) [ -? ? ?(?_R? + ??) ]
 *
 * AC Stark shift of the ground state:
 *   ?E_g = (?/2) [ ?(?_R? + ??) - |?| ]  (sign: +1 for ground)
 *
 * AC Stark shift of the excited state:
 *   ?E_e = -(?/2) [ ?(?_R? + ??) - |?| ]  (sign: -1 for excited)
 *
 * For large detuning |?| ? ?_R:
 *   ?E_g ? + ? ?_R? / (4|?|)
 *   ?E_e ? - ? ?_R? / (4|?|)
 *
 * These shifts are essential for optical dipole traps and
 * optical lattices.
 * ============================================================ */

double ac_stark_shift(double Omega_R, double detuning, int sign)
{
    /* sign = +1 ? ground state
     * sign = -1 ? excited state
     *
     * ?E = sign * (?/2) * [?(?_R? + ??) - |?|] */
    double Omega_prime = sqrt(Omega_R * Omega_R + detuning * detuning);
    double abs_det = fabs(detuning);
    double shift_rad_per_s = 0.5 * (Omega_prime - abs_det);

    /* Convert from angular frequency shift to energy:
     * ?E = ? * ?? */
    return sign * SPEC_HBAR * shift_rad_per_s;
}

double ac_stark_shift_approx(double Omega_R, double detuning, int sign)
{
    /* Large detuning approximation: |?| ? ?_R
     * ?E ? sign * ? ?_R? / (4?) */
    return sign * SPEC_HBAR * Omega_R * Omega_R / (4.0 * detuning);
}

/* ============================================================
 * Optical Bloch Equations (OBE)
 *
 * The density matrix for a two-level system evolves as:
 *
 * d?_gg/dt =  ? ?_ee + i(?_R/2)(?_ge - ?_eg)
 * d?_ee/dt = -? ?_ee - i(?_R/2)(?_ge - ?_eg)
 * d?_ge/dt = -(? + i?) ?_ge - i(?_R/2)(?_ee - ?_gg)
 * d?_eg/dt = -(? - i?) ?_eg + i(?_R/2)(?_ee - ?_gg)  (= conj of above)
 *
 * where ? = ?/2 + ?_deph (total coherence decay)
 *       ? = ?_laser - ?_0 (detuning)
 *
 * These are the master equation for an open quantum system
 * with spontaneous emission (Lindblad form).
 * ============================================================ */

void bloch_derivatives(const TwoLevelAtom *atom, double detuning,
                       double *drho_gg, double *drho_ee,
                       double *drho_ge_re, double *drho_ge_im)
{
    double Omega_R = atom->Omega_R;
    double Gamma   = atom->Gamma;
    double gamma   = 0.5 * Gamma + atom->gamma_deph;
    double rho_gg  = atom->rho_gg;
    double rho_ee  = atom->rho_ee;
    double rho_ge_re = creal(atom->rho_ge);
    double rho_ge_im = cimag(atom->rho_ge);

    /* Imaginary part of the Rabi coupling: i(?_R/2)(?_ge - ?_eg)
     * ?_ge - ?_eg = (re+im) - (re-im) = 2i * im ? purely imaginary
     * So i * (?_ge - ?_eg) = i * (2i * im) = -2 * im */
    double coupling_term = Omega_R * rho_ge_im;

    /* Population equations */
    *drho_gg =  Gamma * rho_ee - coupling_term;
    *drho_ee = -Gamma * rho_ee + coupling_term;

    /* Coherence equation:
     * d?_ge/dt = -? ?_ge - i ? ?_ge - i(?_R/2)(?_ee - ?_gg)
     *
     * Real: -? re + ? im + 0
     * Imag: -? im - ? re - (?_R/2)(?_ee - ?_gg) */
    *drho_ge_re = -gamma * rho_ge_re + detuning * rho_ge_im;
    *drho_ge_im = -gamma * rho_ge_im - detuning * rho_ge_re
                  - 0.5 * Omega_R * (rho_ee - rho_gg);
}

/* ============================================================
 * RK4 Integration of Optical Bloch Equations
 * ============================================================ */

static void bloch_copy(TwoLevelAtom *dst, const TwoLevelAtom *src)
{
    dst->rho_gg   = src->rho_gg;
    dst->rho_ee   = src->rho_ee;
    dst->rho_ge   = src->rho_ge;
    dst->Omega_R  = src->Omega_R;
    dst->Gamma    = src->Gamma;
    dst->gamma_deph = src->gamma_deph;
}

static void bloch_add_scaled(TwoLevelAtom *dst, const TwoLevelAtom *a,
                              double dr_gg, double dr_ee,
                              double dr_ge_re, double dr_ge_im,
                              double scale)
{
    dst->rho_gg = a->rho_gg + scale * dr_gg;
    dst->rho_ee = a->rho_ee + scale * dr_ee;
    double re = creal(a->rho_ge) + scale * dr_ge_re;
    double im = cimag(a->rho_ge) + scale * dr_ge_im;
    dst->rho_ge = re + im * I;
}

void bloch_step_rk4(TwoLevelAtom *atom, double detuning, double dt)
{
    TwoLevelAtom k2, k3, k4, tmp;
    double k1_gg, k1_ee, k1_re, k1_im;
    double k2_gg, k2_ee, k2_re, k2_im;
    double k3_gg, k3_ee, k3_re, k3_im;
    double k4_gg, k4_ee, k4_re, k4_im;

    TwoLevelAtom a0;
    bloch_copy(&a0, atom);

    /* k1 */
    bloch_derivatives(&a0, detuning,
                      &k1_gg, &k1_ee, &k1_re, &k1_im);

    /* k2: step to t + dt/2 */
    bloch_add_scaled(&tmp, &a0, k1_gg, k1_ee, k1_re, k1_im, 0.5 * dt);
    bloch_copy(&k2, &tmp);
    k2.Omega_R = atom->Omega_R;
    k2.Gamma = atom->Gamma;
    k2.gamma_deph = atom->gamma_deph;
    bloch_derivatives(&k2, detuning,
                      &k2_gg, &k2_ee, &k2_re, &k2_im);

    /* k3: step to t + dt/2 */
    bloch_add_scaled(&tmp, &a0, k2_gg, k2_ee, k2_re, k2_im, 0.5 * dt);
    bloch_copy(&k3, &tmp);
    k3.Omega_R = atom->Omega_R;
    k3.Gamma = atom->Gamma;
    k3.gamma_deph = atom->gamma_deph;
    bloch_derivatives(&k3, detuning,
                      &k3_gg, &k3_ee, &k3_re, &k3_im);

    /* k4: step to t + dt */
    bloch_add_scaled(&tmp, &a0, k3_gg, k3_ee, k3_re, k3_im, dt);
    bloch_copy(&k4, &tmp);
    k4.Omega_R = atom->Omega_R;
    k4.Gamma = atom->Gamma;
    k4.gamma_deph = atom->gamma_deph;
    bloch_derivatives(&k4, detuning,
                      &k4_gg, &k4_ee, &k4_re, &k4_im);

    /* RK4 combination */
    double dgg = (k1_gg + 2.0*k2_gg + 2.0*k3_gg + k4_gg) / 6.0;
    double dee = (k1_ee + 2.0*k2_ee + 2.0*k3_ee + k4_ee) / 6.0;
    double dre = (k1_re + 2.0*k2_re + 2.0*k3_re + k4_re) / 6.0;
    double dim = (k1_im + 2.0*k2_im + 2.0*k3_im + k4_im) / 6.0;

    atom->rho_gg = a0.rho_gg + dt * dgg;
    atom->rho_ee = a0.rho_ee + dt * dee;
    atom->rho_ge = (a0.rho_ge) + dt * (dre + dim * I);

    /* Ensure physical bounds (tolerance for numerical errors) */
    if (atom->rho_gg < 0.0) atom->rho_gg = 0.0;
    if (atom->rho_ee < 0.0) atom->rho_ee = 0.0;
    if (atom->rho_gg > 1.0) atom->rho_gg = 1.0;
    if (atom->rho_ee > 1.0) atom->rho_ee = 1.0;

    double total = atom->rho_gg + atom->rho_ee;
    if (fabs(total - 1.0) > 1e-12 && total > 0.0) {
        atom->rho_gg /= total;
        atom->rho_ee /= total;
    }
}

/* ============================================================
 * Steady-State Solution of Optical Bloch Equations
 *
 * Setting d?/dt = 0 yields:
 *
 *   ?_ee(ss) = (s/2) / (1 + s + 4??/??)
 *   ?_gg(ss) = 1 - ?_ee(ss)
 *   ?_ge(ss) = i(?_R/2)(?_ee - ?_gg) / (? - i?)
 *
 * where s = 2?_R?/(? ?) is the saturation parameter.
 * For purely radiative broadening (? = ?/2):
 *   s = 4?_R?/?? = I/I_sat
 * ============================================================ */

void bloch_steady_state(double Omega_R, double detuning,
                        double Gamma, double gamma_deph,
                        double *rho_ee_ss, double *rho_gg_ss,
                        _Complex double *rho_ge_ss)
{
    double gamma = 0.5 * Gamma + gamma_deph;
    double s = 2.0 * Omega_R * Omega_R / (Gamma * gamma);
    double det_factor = 4.0 * detuning * detuning / (Gamma * Gamma);

    double rho_ee = (0.5 * s) / (1.0 + s + det_factor);

    *rho_ee_ss = rho_ee;
    *rho_gg_ss = 1.0 - rho_ee;

    /* Coherence: ?_ge = i(?_R/2)(?_ee - ?_gg) / (? - i?) */
    double pop_diff = rho_ee - (1.0 - rho_ee);
    double denom = gamma * gamma + detuning * detuning;
    double re_ge = (Omega_R * 0.5 * pop_diff * detuning) / denom;
    double im_ge = (Omega_R * 0.5 * pop_diff * gamma) / denom;
    *rho_ge_ss = re_ge + im_ge * I;
}

double bloch_steady_excited(double Omega_R, double detuning,
                            double Gamma, double gamma_deph)
{
    double rho_ee, rho_gg;
    _Complex double rho_ge;
    bloch_steady_state(Omega_R, detuning, Gamma, gamma_deph,
                       &rho_ee, &rho_gg, &rho_ge);
    return rho_ee;
}

/* ============================================================
 * Fermi Golden Rule for Spectroscopy
 * ============================================================ */

double fermi_golden_rule_rate(double matrix_element_sq,
                               double density_of_states)
{
    /* W_{i?f} = (2?/?) |?f|H'|i?|? ?(E_f)
     * Dirac (1927), "The quantum theory of emission and absorption
     * of radiation", Proc. R. Soc. A 114, 243 */
    return (2.0 * M_PI / SPEC_HBAR) * matrix_element_sq
           * density_of_states;
}

double dipole_transition_rate(double omega_fi, double dipole_sq)
{
    /* Spontaneous emission rate (Einstein A coefficient):
     * A_{fi} = (?_fi?/ (3? ?_0 ? c?)) |?_fi|?
     *
     * This is the electric dipole contribution to A21.
     * For typical optical transitions:
     *   ? = 500 nm, |?_fi| ? e a0 ? 8e-30 C?m
     *   ? A ? 10^8 s?? */
    double omega3 = omega_fi * omega_fi * omega_fi;
    double prefactor = omega3
                       / (3.0 * M_PI * SPEC_EPSILON_0
                          * SPEC_HBAR * SPEC_C_LIGHT
                          * SPEC_C_LIGHT * SPEC_C_LIGHT);
    return prefactor * dipole_sq;
}

double dipole_matrix_element_hydrogenic(int n_upper, int l_upper,
                                         int n_lower, int l_lower)
{
    /* Selection rule: ?l = ?1
     * Return 0 if selection rule violated */
    int delta_l = l_upper - l_lower;
    if (delta_l != 1 && delta_l != -1) return 0.0;

    /* Hydrogenic radial integral approximation.
     * For large n, ?n',l?1| r |n,l? ~ (3/2) n? a0.
     * More precisely, for n?n, l?l?1 (?n=0):
     *   |?nl?1| r |nl?| ? (3/2) n ?(n? - l?>) a0
     * where l_> = max(l, l') */
    double n_mean = 0.5 * (n_upper + n_lower);
    int l_max = (l_upper > l_lower) ? l_upper : l_lower;
    double n2_l2 = n_mean * n_mean - l_max * l_max;

    /* Fallback: for small n, use simplified estimate */
    double radial = (n2_l2 > 0.0) ?
                    1.5 * n_mean * sqrt(n2_l2) * SPEC_A0 :
                    n_mean * n_mean * SPEC_A0;

    return SPEC_E_CHARGE * radial;
}

/* ============================================================
 * RWA Validity Check
 * ============================================================ */

int rwa_validity_check(double omega_0, double Omega_R, double detuning)
{
    /* RWA is valid when ?_R ? ?_0 and |?| ? ?_0
     * Typical condition: both < 10% of transition frequency */
    double ratio_rabi = Omega_R / omega_0;
    double ratio_det  = fabs(detuning) / omega_0;

    return (ratio_rabi < 0.1 && ratio_det < 0.1) ? 1 : 0;
}
