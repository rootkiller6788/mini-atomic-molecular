/**
 * spectroscopy_raman.c ? Raman Spectroscopy
 *
 * Reference: Long (2002), Ferraro et al. (2003), Placzek (1934)
 */

#include "spectroscopy_raman.h"
#include <math.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================
 * Raman Shifts
 * ============================================================ */

double raman_stokes_shift(double nu_incident, double nu_vib)
{
    /* ?_S = ?_0 - ?_vib (Stokes: photon loses energy to vibration)
     * Example: ?_0 = 5.64?10?? Hz (532 nm)
     *          ?_vib = 4.5?10?? Hz (~1500 cm??)
     *          ? ?_S ? 5.19?10?? Hz (~578 nm) */
    return nu_incident - nu_vib;
}

double raman_antistokes_shift(double nu_incident, double nu_vib)
{
    /* ?_AS = ?_0 + ?_vib (anti-Stokes: photon gains energy)
     * Requires thermally populated excited vibrational states.
     * Much weaker than Stokes at room temperature. */
    return nu_incident + nu_vib;
}

double raman_shift_wavenumber(double nu_incident, double nu_scattered)
{
    /* Raman shift in wavenumber [cm??]:
     * ??? = ??_incident - ??_scattered
     *     = (1/?_inc - 1/?_scat) * 10??
     * Positive ??? means Stokes (red shift) */
    double sigma_inc = nu_incident / (SPEC_C_LIGHT * 100.0);   /* cm?? */
    double sigma_scat = nu_scattered / (SPEC_C_LIGHT * 100.0); /* cm?? */
    return sigma_inc - sigma_scat;
}

/* ============================================================
 * Raman Intensity Ratio (Stokes / anti-Stokes)
 *
 * From Placzek polarizability theory:
 *
 * I_AS / I_S = (?_AS / ?_S)? exp(-? ?_vib / k_B T)
 *
 * The factor (?_AS/?_S)? comes from the ?? dependence of
 * dipole radiation. The Boltzmann factor reflects the relative
 * population of the v=1 state:
 *
 * N(v=1) / N(v=0) = exp(-? ?_vib / k_B T)
 *
 * For C-C stretch (~1000 cm??) at 300 K:
 *   ??/kT ? 4.8 ? exp(-4.8) ? 0.008 ? I_AS/I_S ? 0.01
 *
 * This strong temperature dependence makes the ratio a useful
 * thermometer (CARS thermometry in combustion).
 * ============================================================ */

double raman_intensity_ratio(double nu_0, double nu_vib, double T)
{
    double nu_S = nu_0 - nu_vib;
    double nu_AS = nu_0 + nu_vib;

    /* ?? factor */
    double freq_factor = nu_AS / nu_S;
    double freq_pow4 = freq_factor * freq_factor;
    freq_pow4 *= freq_pow4;

    /* Boltzmann factor */
    double boltz = exp(-SPEC_H_PLANCK * nu_vib / (SPEC_K_B * T));

    return freq_pow4 * boltz;
}

/* ============================================================
 * Raman Cross-Section
 *
 * The differential Raman cross-section in Placzek's theory:
 *
 * d?/d? = (??/???) (?_S)? |??_{??}/?Q|? (?/(2 ? ?_vib))
 *
 * where ??/?Q is the polarizability derivative.
 *
 * Typical values: d?/d? ? 10??? to 10??? m?/sr
 * Compare Rayleigh: ~10??? m?/sr
 *              Fluorescence: ~10??? m?/sr (much larger)
 *
 * This is why Raman signals are weak (~10?? to 10?? of incident)
 * and require intense lasers + sensitive detectors.
 * ============================================================ */

double raman_cross_section(double nu_0, double nu_vib, double dalpha_dQ,
                            int is_stokes)
{
    double nu_scat;
    if (is_stokes) {
        nu_scat = nu_0 - nu_vib;
    } else {
        nu_scat = nu_0 + nu_vib;
    }

    /* d?/d? = (??/???) ?_scat? |??/?Q|? (?/(2 ? ?_vib))
     *
     * Note: reduced_mass and omega_vib are needed for the
     * harmonic oscillator zero-point amplitude.
     * We include a simplified form with just the key scaling. */
    double prefactor = (M_PI * M_PI)
                       / (SPEC_EPSILON_0 * SPEC_EPSILON_0);
    double nu4 = nu_scat * nu_scat;
    nu4 *= nu4;

    /* The factor ?/(2 ? ?_vib) = (?Q_zp)? = ?/(2 k)^{1/2}
     * For estimate, ?Q_zp ? ?(?/(2 ? ?_vib)) ? 10??? - 10??? m */
    double dalpha_sq = dalpha_dQ * dalpha_dQ;

    return prefactor * nu4 * dalpha_sq;
}

/* ============================================================
 * Raman Thermometer
 *
 * From the anti-Stokes / Stokes ratio:
 *
 * I_AS / I_S = (?_AS/?_S)? exp(-??_vib/k_B T)
 *
 * ? T = -??_vib / (k_B ln[ (I_AS/I_S) (?_S/?_AS)? ])
 *
 * This provides a non-contact temperature measurement.
 * Accuracy ~5-10% for well-characterized vibrational modes.
 * ============================================================ */

double raman_temperature_from_ratio(double ratio, double nu_0, double nu_vib)
{
    double nu_S = nu_0 - nu_vib;
    double nu_AS = nu_0 + nu_vib;

    /* Correct the measured ratio for the ?? factor */
    double freq_ratio = nu_S / nu_AS;
    double freq_pow4 = freq_ratio * freq_ratio;
    freq_pow4 *= freq_pow4;

    double corrected_ratio = ratio * freq_pow4;

    /* Guard against logarithm of non-positive values */
    if (corrected_ratio <= 0.0 || corrected_ratio >= 1.0) {
        /* Ratio should be < 1 for Stokes > anti-Stokes (always at T < ?) */
        return -1.0;  /* invalid measurement */
    }

    /* T = ? ?_vib / (k_B * ln(1/corrected_ratio)) */
    double arg = -log(corrected_ratio);

    return SPEC_H_PLANCK * nu_vib / (SPEC_K_B * arg);
}

/* ============================================================
 * Depolarization Ratio
 * ============================================================ */

double depolarization_ratio(double alpha_mean, double gamma_sq)
{
    /* ? = 3?? / (45 ??? + 4??)
     *
     * Totally symmetric mode (?=0): ? ? 0
     * Non-totally symmetric (??=0): ? = 3/4 = 0.75
     *
     * This is a key diagnostic: the depolarization ratio reveals
     * the symmetry of the vibrational mode. */
    double num = 3.0 * gamma_sq;
    double den = 45.0 * alpha_mean * alpha_mean + 4.0 * gamma_sq;

    if (den <= 0.0) return 0.0;
    return num / den;
}

double anisotropy_from_depol(double rho)
{
    /* Inverse of depolarization_ratio:
     * ?? / ??? = 45 ? / (3 - 4?)  (from solving ? = 3??/(45???+4??)) */
    if (rho >= 0.75) return INFINITY;  /* pure anisotropy */
    if (rho <= 0.0) return 0.0;        /* pure isotropic */
    double den = 3.0 - 4.0 * rho;
    return 45.0 * rho / den;
}

/* ============================================================
 * Resonance Raman Enhancement
 * ============================================================ */

double resonance_enhancement_factor(double nu_0, double nu_res, double Gamma)
{
    /* Simple Lorentzian model for resonance enhancement:
     * Enhancement ? |1 / (?_res - ?_0 - i?/2)|?
     *            = 1 / ((?_res - ?_0)? + (?/2)?)
     *
     * Normalized so that far off-resonance ? 1.
     * At exact resonance: enhancement ? (2/?)? / (baseline)?
     *
     * Example: typical electronic transition ? ? 10?? Hz (300 cm??)
     *          at 10? off-resonance, enhancement ? (0.01?/?)? ? 0.0001
     *          at resonance: enhancement ? 1/(??/4) relative to baseline
     */
    double detuning = nu_0 - nu_res;
    double half_gamma = 0.5 * Gamma;
    double denom = detuning * detuning + half_gamma * half_gamma;

    /* Baseline: far off-resonance value */
    double baseline = 1.0 / (Gamma * Gamma);  /* ~(1/?)? for large detuning */

    if (baseline <= 0.0) return 1.0;
    return (1.0 / denom) / baseline;
}

double resonance_raman_cross_section(double nu_0, double nu_vib,
                                      double dalpha_dQ, int is_stokes,
                                      double nu_res, double Gamma)
{
    double base = raman_cross_section(nu_0, nu_vib, dalpha_dQ, is_stokes);
    double enhancement = resonance_enhancement_factor(nu_0, nu_res, Gamma);
    return base * enhancement;
}
