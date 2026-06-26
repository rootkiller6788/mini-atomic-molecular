/**
 * @file ultrafast_pulse.c
 * @brief Laser Pulse Generation, Characterization, and Electric Field Computation
 *
 * Implements femtosecond and attosecond laser pulse modeling. Covers
 * Gaussian, sech^2, and cos^2 pulse envelopes, chirped pulses,
 * pulse duration-bandwidth products, carrier-envelope phase effects,
 * and ponderomotive energy calculations.
 *
 * Knowledge Points:
 *   L1 - Pulse envelope definitions (Gaussian, sech^2, cos^2)
 *   L2 - Transform-limited pulse concept
 *   L2 - Chirp and pulse stretching/compression
 *   L3 - Fourier transform relationship between time and frequency domains
 *   L4 - Ponderomotive energy from Maxwell equations
 *   L5 - Numerical electric field evaluation
 *   L6 - Few-cycle pulse effects (carrier-envelope phase dependence)
 *   L8 - Strong-field pulse characterization (Keldysh parameter)
 *
 * References:
 *   - Diels & Rudolph, "Ultrashort Laser Pulse Phenomena" (2006)
 *   - Brabec & Krausz, Rev. Mod. Phys. 72, 545 (2000)
 *   - Corkum, Phys. Rev. Lett. 71, 1994 (1993)
 */

#include "ultrafast.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L1+L5: Gaussian Pulse Envelope
 * ============================================================================ */

/**
 * Evaluate the Gaussian pulse envelope at time t.
 *
 * f_Gaussian(t) = exp(-2*ln(2) * ((t - t0) / tau)^2)
 *
 * The FWHM duration tau satisfies: f(t0 ? tau/2) = 0.5 * f(t0).
 * The factor 2*ln(2) ensures this FWHM normalization.
 *
 * This is the most common pulse shape in ultrafast optics because
 * Gaussian beams are the fundamental mode of stable laser resonators.
 */
static double pulse_envelope_gaussian(double t, double t0, double tau)
{
    double arg = (t - t0) / tau;
    return exp(-2.0 * M_LN2 * arg * arg);
}

/**
 * Evaluate the sech^2 (hyperbolic secant squared) pulse envelope.
 *
 * f_sech2(t) = sech^2((t - t0) / tau_sech)
 *
 * The sech^2 shape arises naturally from soliton solutions of the
 * nonlinear Schrodinger equation in optical fibers.
 *
 * FWHM relation: tau = tau_sech * 2*ln(1+sqrt(2)) ~ tau_sech * 1.7627
 */
static double pulse_envelope_sech2(double t, double t0, double tau_sech)
{
    double arg = (t - t0) / tau_sech;
    double ch = cosh(arg);
    return 1.0 / (ch * ch);
}

/**
 * Evaluate the cos^2 pulse envelope.
 *
 * f_cos2(t) = cos^2(pi*(t-t0)/(2*tau_c)) for |t-t0| < tau_c, 0 otherwise
 *
 * The cos^2 shape has compact support (exactly zero outside the window),
 * which is useful for numerical simulations to avoid boundary artifacts.
 * Used in experiments with acousto-optic pulse shapers.
 */
static double pulse_envelope_cos2(double t, double t0, double tau_c)
{
    double arg = (t - t0) / tau_c;
    if (fabs(arg) >= 1.0) return 0.0;
    double phi = 0.5 * M_PI * arg;
    return cos(phi) * cos(phi);
}

/* ============================================================================
 * L5: Generic Envelope Evaluation
 * ============================================================================ */

/**
 * Evaluate the pulse envelope based on the configured envelope type.
 *
 * Handles all three envelope types uniformly.
 * If envelope_type is invalid, defaults to Gaussian.
 */
double ud_pulse_envelope(const ud_laser_pulse *pulse, double t)
{
    if (!pulse) return 0.0;

    switch (pulse->envelope_type) {
        case UD_ENV_GAUSSIAN:
            return pulse_envelope_gaussian(t, pulse->t0, pulse->tau);
        case UD_ENV_SECH2: {
            /* Convert FWHM tau to sech2 parameter */
            double tau_sech = pulse->tau / 1.762747174;
            return pulse_envelope_sech2(t, pulse->t0, tau_sech);
        }
        case UD_ENV_COS2: {
            /* Convert FWHM to cos2 half-width: FWHM = tau_c */
            return pulse_envelope_cos2(t, pulse->t0, pulse->tau);
        }
        default:
            return pulse_envelope_gaussian(t, pulse->t0, pulse->tau);
    }
}

/* ============================================================================
 * L2+L4: Electric Field of the Laser Pulse
 * ============================================================================ */

/**
 * Evaluate the full electric field E(t) of the laser pulse.
 *
 * E(t) = E0 * env(t) * cos(omega*(t - t0) + phi_cep + chirp*(t-t0)^2)
 *
 * This is the fundamental quantity coupling light to matter in the
 * dipole approximation: H_int = -mu * E(t), where mu is the dipole operator.
 *
 * Key physics:
 * - omega (carrier frequency) determines the photon energy (hbar*omega)
 * - phi_cep (carrier-envelope phase) matters for few-cycle pulses
 * - chirp introduces a time-dependent instantaneous frequency:
 *     omega_inst(t) = omega + 2*chirp*(t-t0)
 *
 * @param pulse  Pulse parameters
 * @param t      Time in atomic units
 * @return E(t) in atomic units
 */
double ud_pulse_e_field(const ud_laser_pulse *pulse, double t)
{
    if (!pulse) return 0.0;

    double env = ud_pulse_envelope(pulse, t);
    if (env < 1e-300) return 0.0;

    double dt = t - pulse->t0;
    double phase = pulse->omega * dt + pulse->phi_cep + pulse->chirp * dt * dt;

    return pulse->e0 * env * cos(phase);
}

/* ============================================================================
 * L2: Vector Potential A(t) = -integral_{-inf}^{t} E(t') dt'
 * ============================================================================ */

/**
 * Evaluate the vector potential A(t) via numerical integration.
 *
 * A(t) = -integral_{-inf}^{t} E(t') dt'
 *
 * The vector potential is essential for:
 * 1. Velocity gauge calculations (H = (p + A)^2/(2m) + V)
 * 2. Strong-field physics (tunneling depends on instantaneous A)
 * 3. Attosecond streaking (electron momentum shift = -e*A(t))
 *
 * Uses composite trapezoidal integration from a sufficiently early
 * time (5*tau before pulse center) where the field is negligible.
 */
double ud_pulse_vector_potential(const ud_laser_pulse *pulse, double t)
{
    if (!pulse) return 0.0;

    /* Start integration 5*tau before the pulse center */
    double t_start = pulse->t0 - 5.0 * pulse->tau;
    if (t < t_start) return 0.0;

    int n_int = 1000;
    double dt_int = (t - t_start) / (n_int - 1);
    double sum = 0.0;

    for (int i = 0; i < n_int; i++) {
        double ti = t_start + i * dt_int;
        double weight = (i == 0 || i == n_int - 1) ? 0.5 : 1.0;
        sum += weight * ud_pulse_e_field(pulse, ti);
    }

    /* A(t) = -integral E(t') dt' uses negative sign convention */
    return -dt_int * sum;
}

/* ============================================================================
 * L1+L2: Initialize Laser Pulse from Physical Parameters
 * ============================================================================ */

/**
 * Initialize a laser pulse structure from physical parameters.
 *
 * Computes derived quantities from user-specified parameters:
 * - e0 from intensity: I = (1/2)*epsilon0*c*E0^2
 * - fluence: F = integral I(t) dt
 * - n_cycle: number of optical cycles within FWHM
 *
 * In atomic units:
 * - I_au = E0_au^2 / (8*pi*alpha)  (alpha = fine structure constant)
 * - Approximate: I_au ~ E0_au^2 / (2*c_au) (c_au ~ 137)
 *
 * @param pulse         Output pulse structure
 * @param wavelength_nm Carrier wavelength in nm
 * @param intensity_wcm2 Peak intensity in W/cm^2
 * @param tau_fs        FWHM pulse duration in femtoseconds
 * @param phi_cep       Carrier-envelope phase in radians
 * @param chirp_fs2     Chirp rate in fs^{-2}
 * @param envelope_type Envelope shape (UD_ENV_GAUSSIAN, etc.)
 */
void ud_pulse_init(ud_laser_pulse *pulse,
                   double wavelength_nm,
                   double intensity_wcm2,
                   double tau_fs,
                   double phi_cep,
                   double chirp_fs2,
                   int envelope_type)
{
    if (!pulse) return;

    memset(pulse, 0, sizeof(ud_laser_pulse));

    pulse->wavelength_nm = wavelength_nm;

    /* Angular frequency: omega = 2*pi*c / lambda */
    double lambda_m = wavelength_nm * 1e-9;
    pulse->omega = 2.0 * M_PI * UD_C / lambda_m;
    /* Convert to atomic units: omega_au = omega_SI * t_atomic */
    double omega_au = pulse->omega * UD_T_ATOMIC;

    /* Pulse duration in atomic units */
    double tau_au = ud_fs_to_au(tau_fs);
    pulse->tau = tau_au;

    /* Intensity: atomic units */
    double i_au = ud_wcm2_to_au(intensity_wcm2);
    pulse->intensity = i_au;

    /* E0 from I = E0^2 / (8*pi*alpha) ~ c*epsilon0*E0^2/2
       In atomic units approximately: I_au = c_au * E0_au^2 / (8*pi) */
    double c_au = UD_C * UD_T_ATOMIC / UD_A0;  /* c in au ~ 137 */
    pulse->e0 = sqrt(8.0 * M_PI * i_au / c_au);

    /* Store omega in atomic units for internal consistency */
    pulse->omega = omega_au;
    pulse->t0 = 5.0 * tau_au;  /* Center pulse */
    pulse->phi_cep = phi_cep;

    /* Chirp: convert fs^{-2} to atomic units */
    /* chirp_au = chirp_SI * t_atomic^2 = chirp_fs2 * (1e-15)^2 / t_atomic^2 */
    double chirp_au = chirp_fs2 * 1e-30 / (UD_T_ATOMIC * UD_T_ATOMIC);
    pulse->chirp = chirp_au;

    pulse->envelope_type = envelope_type;

    /* Number of optical cycles in FWHM */
    double period_au = 2.0 * M_PI / omega_au;
    pulse->n_cycle = (int)(tau_au / period_au + 0.5);

    /* Fluence: integral of intensity envelope over time */
    /* For Gaussian: F = E0^2 * tau * sqrt(pi/(4*ln2)) / (8*pi*alpha) */
    if (envelope_type == UD_ENV_GAUSSIAN) {
        pulse->fluence = pulse->e0 * pulse->e0 * pulse->tau
                       * sqrt(M_PI / (4.0 * M_LN2)) / (8.0 * M_PI / c_au);
    } else {
        /* Numerical integration for generic envelope */
        double t_start = pulse->t0 - 5.0 * pulse->tau;
        double t_end = pulse->t0 + 5.0 * pulse->tau;
        int n_steps = 2000;
        double dt = (t_end - t_start) / n_steps;
        double f_sum = 0.0;
        for (int i = 0; i < n_steps; i++) {
            double ti = t_start + i * dt;
            double env = ud_pulse_envelope(pulse, ti);
            f_sum += env * env;
        }
        pulse->fluence = pulse->e0 * pulse->e0 * f_sum * dt / (8.0 * M_PI / c_au);
    }
}

/* ============================================================================
 * L2: Transform-Limited Pulse Duration-Bandwidth Product
 * ============================================================================ */

/**
 * Compute the time-bandwidth product for a transform-limited pulse.
 *
 * For Gaussian pulses:  tau_p * Delta_nu >= 0.441
 * For sech^2 pulses:    tau_p * Delta_nu >= 0.315
 * For cos^2 pulses:     tau_p * Delta_nu >= 0.364 (approx)
 *
 * This is a direct consequence of the Fourier uncertainty principle:
 *   Delta_t * Delta_omega >= 1/2
 * where the exact constant depends on the pulse shape definition.
 *
 * @param envelope_type Pulse shape type
 * @return Minimum time-bandwidth product
 */
double ud_time_bandwidth_product(int envelope_type)
{
    switch (envelope_type) {
        case UD_ENV_GAUSSIAN:  return 0.441;
        case UD_ENV_SECH2:     return 0.315;
        case UD_ENV_COS2:      return 0.364;
        default:               return 0.441;
    }
}

/**
 * Compute the minimum pulse duration for a given bandwidth.
 *
 * tau_min = TBP / Delta_nu
 *
 * This is the fundamental limit of ultrafast optics: to achieve
 * shorter pulses, one needs broader bandwidth. This drove the
 * development of Ti:Sapphire lasers (broad gain bandwidth).
 *
 * @param bandwidth_hz  Spectral bandwidth in Hz
 * @param envelope_type Pulse shape
 * @return Minimum FWHM duration in femtoseconds
 */
double ud_minimum_pulse_duration(double bandwidth_hz, int envelope_type)
{
    if (bandwidth_hz <= 0.0) return INFINITY;
    double tbp = ud_time_bandwidth_product(envelope_type);
    return tbp / bandwidth_hz * 1e15;  /* Convert to fs */
}

/**
 * Compute bandwidth from duration (transform-limited).
 */
double ud_transform_limited_bandwidth(double duration_fs, int envelope_type)
{
    if (duration_fs <= 0.0) return INFINITY;
    double tbp = ud_time_bandwidth_product(envelope_type);
    return tbp / (duration_fs * 1e-15);  /* Hz */
}

/* ============================================================================
 * L4: Ponderomotive Energy
 * ============================================================================ */

/**
 * Compute the ponderomotive energy U_p of an electron in a laser field.
 *
 * U_p = e^2 * E0^2 / (4 * m_e * omega^2)
 *
 * In SI units:
 *   U_p [J] = e^2 * I / (2 * m_e * epsilon0 * c * omega^2)
 *            = 9.33e-14 * I[W/cm^2] * lambda^2[um]  [eV]
 *
 * In atomic units: U_p = E0^2 / (4 * omega^2)
 *
 * The ponderomotive energy is the cycle-averaged quiver energy of a
 * free electron in an oscillating electromagnetic field. It is the
 * central parameter in strong-field physics (tunneling ionization,
 * HHG, ATI).
 *
 * References:
 *   - Corkum, Phys. Rev. Lett. 71, 1994 (1993)
 *   - Keldysh, Sov. Phys. JETP 20, 1307 (1965)
 *
 * @param intensity_wcm2 Laser intensity in W/cm^2
 * @param wavelength_nm  Laser wavelength in nm
 * @return Ponderomotive energy in eV
 */
double ud_ponderomotive_energy_ev(double intensity_wcm2, double wavelength_nm)
{
    /* U_p[eV] = 9.33e-14 * I[W/cm^2] * lambda^2[um] */
    double lambda_um = wavelength_nm * 1e-3;
    return 9.33e-14 * intensity_wcm2 * lambda_um * lambda_um;
}

/**
 * Compute ponderomotive energy in atomic units.
 */
double ud_ponderomotive_energy_au(double intensity_wcm2, double wavelength_nm)
{
    return ud_ponderomotive_energy_ev(intensity_wcm2, wavelength_nm)
           / 27.211386245988;  /* eV to Hartree */
}

/* ============================================================================
 * L8: Keldysh Parameter
 * ============================================================================ */

/**
 * Compute the Keldysh adiabaticity parameter.
 *
 * gamma = sqrt(I_p / (2 * U_p))
 *
 * Regimes:
 *   gamma >> 1: Multi-photon ionization (perturbative regime)
 *   gamma << 1: Tunneling ionization (strong-field regime)
 *   gamma ~ 1:  Transition regime (non-adiabatic tunneling)
 *
 * This single parameter distinguishes different ionization mechanisms.
 *
 * @param ionization_potential_ev Ionization potential in eV
 * @param intensity_wcm2          Laser intensity in W/cm^2
 * @param wavelength_nm           Laser wavelength in nm
 * @return Keldysh parameter (dimensionless)
 */
double ud_keldysh_parameter(double ionization_potential_ev,
                             double intensity_wcm2,
                             double wavelength_nm)
{
    double up = ud_ponderomotive_energy_ev(intensity_wcm2, wavelength_nm);
    if (up <= 0.0) return INFINITY;
    return sqrt(ionization_potential_ev / (2.0 * up));
}

/* ============================================================================
 * L6: HHG Cutoff Energy (Corkum's Law)
 * ============================================================================ */

/**
 * Compute the high harmonic generation cutoff energy.
 *
 * E_cutoff = I_p + 3.17 * U_p
 *
 * This is the celebrated "three-step model" result (Corkum 1993, Kulander 1993):
 * 1. Tunneling ionization near field maximum
 * 2. Electron acceleration in the laser field
 * 3. Recollision with the parent ion, emitting a high-energy photon
 *
 * The maximum kinetic energy at recollision is 3.17*U_p, plus the
 * ionization potential I_p gives the cutoff photon energy.
 *
 * @param ionization_potential_ev I_p in eV
 * @param intensity_wcm2          Intensity in W/cm^2
 * @param wavelength_nm           Wavelength in nm
 * @return Cutoff photon energy in eV
 */
double ud_hhg_cutoff_energy_ev(double ionization_potential_ev,
                                double intensity_wcm2,
                                double wavelength_nm)
{
    double up = ud_ponderomotive_energy_ev(intensity_wcm2, wavelength_nm);
    return ionization_potential_ev + 3.17 * up;
}

/**
 * Compute the HHG cutoff harmonic order.
 *
 * N_cutoff = E_cutoff / (hbar * omega)
 *
 * Typically only odd harmonics appear due to inversion symmetry.
 */
double ud_hhg_cutoff_order(double ionization_potential_ev,
                            double intensity_wcm2,
                            double wavelength_nm)
{
    double e_cutoff = ud_hhg_cutoff_energy_ev(ionization_potential_ev,
                                               intensity_wcm2, wavelength_nm);
    /* Photon energy: h * c / lambda */
    double photon_ev = 1240.0 / wavelength_nm;  /* eV (E[eV] = 1240/lambda[nm]) */
    return e_cutoff / photon_ev;
}

/* ============================================================================
 * L8: ADK Tunneling Ionization Rate
 * ============================================================================ */

/**
 * Compute the ADK (Ammosov-Delone-Krainov) tunneling ionization rate.
 *
 * w_ADK = |C_{n*l*}|^2 * f(l,m) * I_p *
 *         (2*(2*I_p)^{3/2}/E)^(2*n*-m-1) * exp(-2*(2*I_p)^{3/2}/(3*E))
 *
 * where n* = Z/sqrt(2*I_p) is the effective principal quantum number,
 * l* = n* - 1 is the effective orbital quantum number, and
 * |C_{n*l*}|^2 = 2^{2*n*} / (n* * Gamma(n*+l*+1) * Gamma(n*-l*))
 *
 * In practice, the simplified form for the hydrogen-like ground state:
 * w_ADK ~ 4 * omega_a * (I_p/E_h)^{5/2} * (E_a/E) * exp(-2*(I_p/E_h)^{3/2}*(E_a/E)/3)
 *
 * where omega_a = 4.13e16 s^{-1}, E_a = 5.14e11 V/m (atomic units).
 *
 * @param ip_ev       Ionization potential in eV
 * @param e_field_au  Peak electric field in atomic units
 * @param omega_au    Laser frequency in atomic units (for cycle averaging)
 * @return Ionization rate in atomic units (probability per unit time)
 */
double ud_adk_ionization_rate(double ip_ev, double e_field_au, double omega_au)
{
    if (e_field_au <= 0.0 || ip_ev <= 0.0) return 0.0;

    double ip_au = ud_ev_to_au(ip_ev);

    /* Effective principal quantum number for H-like atom */
    double n_star = 1.0 / sqrt(2.0 * ip_au);  /* Z=1 assumption */

    /* ADK prefactor (simplified for ground state) */
    double factor = 4.0 * sqrt(2.0) * ip_au * sqrt(ip_au) / e_field_au;

    /* Exponential suppression (Keldysh tunneling exponent) */
    double exponent = -2.0 * pow(2.0 * ip_au, 1.5) / (3.0 * e_field_au);

    /* Prevent overflow */
    if (exponent < -700.0) return 0.0;

    /* ADK rate includes cycle-averaged field factor */
    double rate = factor * exp(exponent);

    /* Cycle average: sqrt(3*E/(pi*(2*I_p)^{3/2})) for linear polarization */
    double cycle_factor = sqrt(3.0 * e_field_au / (M_PI * pow(2.0 * ip_au, 1.5)));

    return rate * cycle_factor;
}

/* ============================================================================
 * L7: Attosecond Streaking Spectrogram
 * ============================================================================ */

/**
 * Compute the attosecond streaking momentum shift.
 *
 * In attosecond streaking, an XUV attosecond pulse ionizes an atom in
 * the presence of a phase-locked IR streaking field. The photoelectron
 * momentum is shifted by the vector potential at the instant of ionization:
 *
 *   Delta_p(tau) = -e * A_IR(tau)
 *
 * where tau is the XUV-IR delay and A_IR is the IR vector potential.
 *
 * By scanning tau, one maps out the IR field, enabling attosecond
 * temporal resolution (Goulielmakis et al., Science 305, 1267, 2004).
 *
 * @param pulse    Streaking laser pulse
 * @param delay_au Time delay between XUV and IR in atomic units
 * @return Momentum shift in atomic units
 */
double ud_attosecond_streaking_shift(const ud_laser_pulse *pulse, double delay_au)
{
    if (!pulse) return 0.0;
    return ud_pulse_vector_potential(pulse, pulse->t0 + delay_au);
}

/**
 * Compute the full streaking spectrogram at multiple delays.
 *
 * Returns an array of momentum shifts vs. delay, for generating
 * streaking traces. The delays array must be pre-allocated with
 * expected shifts.
 *
 * @param pulse         IR streaking pulse
 * @param delays_au     Array of delay values in atomic units
 * @param shifts_au     Output array of momentum shifts
 * @param n_delays      Number of delay points
 */
void ud_streaking_spectrogram(const ud_laser_pulse *pulse,
                               const double *delays_au,
                               double *shifts_au,
                               int n_delays)
{
    if (!pulse || !delays_au || !shifts_au || n_delays <= 0) return;

    for (int i = 0; i < n_delays; i++) {
        /* Momentum shift: Delta_p = -A(t_delay), in atomic units e=1 */
        shifts_au[i] = -ud_pulse_vector_potential(pulse, pulse->t0 + delays_au[i]);
    }
}

/* ============================================================================
 * L7: Pump-Probe Signal (Delta OD)
 * ============================================================================ */

/**
 * Compute the differential optical density in a pump-probe experiment.
 *
 * Delta_OD = log10(I_probe_only / I_pump_on)
 *          = log10(I_probe_only) - log10(I_pump_on)
 *
 * This is the standard observable in transient absorption spectroscopy.
 * Positive Delta_OD indicates pump-induced absorption (excited-state
 * absorption), negative indicates bleaching or stimulated emission.
 *
 * The signal as a function of pump-probe delay reveals:
 * - Vibrational wavepacket dynamics (oscillatory signals)
 * - Electronic population decay (exponential decays)
 * - Solvent response (coherent artifacts near t=0)
 *
 * @param i_probe_only  Probe intensity without pump
 * @param i_pump_on     Probe intensity with pump present
 * @return Delta optical density
 */
double ud_differential_od(double i_probe_only, double i_pump_on)
{
    if (i_probe_only <= 0.0 || i_pump_on <= 0.0) return 0.0;
    return log10(i_probe_only / i_pump_on);
}

/**
 * Compute pump-probe signal for a simple two-level kinetic model.
 *
 * Simplified model: excited state population decays exponentially.
 * The probe absorption is proportional to ground state population.
 *
 * Signal(tau) = A * exp(-tau / T1) + constant
 *
 * where T1 is the excited state lifetime.
 *
 * @param delay_fs   Pump-probe delay in femtoseconds
 * @param amplitude  Signal amplitude
 * @param lifetime_fs Excited state lifetime in fs
 * @param baseline   Long-time baseline signal
 * @return Pump-probe signal at given delay
 */
double ud_pump_probe_signal_exponential(double delay_fs, double amplitude,
                                         double lifetime_fs, double baseline)
{
    if (lifetime_fs <= 0.0) return baseline;
    return amplitude * exp(-delay_fs / lifetime_fs) + baseline;
}
