/**
 * @file ultrafast_rabi.c
 * @brief Two-Level Systems, Rabi Oscillations, and Optical Bloch Equations
 *
 * Implements the fundamental models of light-matter interaction:
 *
 *   1. Rabi oscillations in a two-level atom
 *   2. Optical Bloch equations (with T1, T2 relaxation)
 *   3. Adiabatic rapid passage
 *   4. Photon echo (Hahn echo) sequence
 *   5. AC Stark shift (light shift)
 *
 * Knowledge Points:
 *   L1 - Two-level system, Rabi frequency, detuning
 *   L2 - Coherent control, dressed states
 *   L3 - Pauli matrices, SU(2) algebra, Bloch sphere
 *   L4 - Optical Bloch equations (master equation with dissipation)
 *   L4 - Rabi formula: P_e(t) = (Omega_R^2 / Omega_eff^2) * sin^2(Omega_eff * t / 2)
 *   L5 - Numerical Bloch equation integration
 *   L6 - Canonical Rabi problem (resonant and detuned)
 *   L7 - Photon echo (Hahn 1950) ? coherent spectroscopy
 *   L8 - Adiabatic passage (chirped pulses), STIRAP
 *
 * References:
 *   - Rabi, Phys. Rev. 51, 652 (1937)
 *   - Allen & Eberly, "Optical Resonance and Two-Level Atoms" (1975)
 *   - Bloch, Phys. Rev. 70, 460 (1946)
 *   - Hahn, Phys. Rev. 80, 580 (1950)
 */

#include "ultrafast.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L1+L4: Rabi Frequency
 * ============================================================================ */

/**
 * Compute the Rabi frequency for a two-level system.
 *
 * Omega_Rabi = mu_{12} * E0 / hbar
 *
 * where mu_{12} = <1|mu|2> is the transition dipole moment and
 * E0 is the electric field amplitude.
 *
 * In atomic units (hbar = 1, e = 1): Omega_Rabi = mu_au * E0_au
 *
 * Physical interpretation:
 * - The Rabi frequency is the rate at which population oscillates
 *   between ground and excited states.
 * - On resonance, the population undergoes full Rabi flopping
 *   with period T_Rabi = 2*pi / Omega_Rabi
 * - A "pi pulse" (Omega_Rabi * t = pi) completely inverts the
 *   population from ground to excited state.
 *
 * @param transition_dipole Transition dipole moment (atomic units)
 * @param e_field           Electric field amplitude (atomic units)
 * @return Rabi frequency (atomic units)
 */
double ud_rabi_frequency(double transition_dipole, double e_field)
{
    return transition_dipole * e_field;  /* hbar = 1 in au */
}

/* ============================================================================
 * L4: Generalized Rabi Frequency (with Detuning)
 * ============================================================================ */

/**
 * Compute the generalized (effective) Rabi frequency with detuning.
 *
 * Omega_eff = sqrt(Omega_Rabi^2 + delta^2)
 *
 * where delta = omega_laser - omega_transition is the detuning.
 *
 * This is the actual oscillation frequency of the population.
 * Off resonance (delta != 0), the oscillations are faster but
 * incomplete ? the maximum excited state population is
 * Omega_Rabi^2 / Omega_eff^2 < 1.
 *
 * @param rabi_freq On-resonance Rabi frequency
 * @param detuning   Frequency detuning (same units as rabi_freq)
 * @return Effective Rabi frequency
 */
double ud_rabi_effective_frequency(double rabi_freq, double detuning)
{
    return sqrt(rabi_freq * rabi_freq + detuning * detuning);
}

/* ============================================================================
 * L4: Rabi Oscillation ? Excited State Population
 * ============================================================================ */

/**
 * Compute the excited state probability for a two-level system
 * driven by a monochromatic field, starting from the ground state.
 *
 * P_e(t) = (Omega^2 / Omega_eff^2) * sin^2(Omega_eff * t / 2)
 *
 * Special cases:
 * - Resonance (delta=0): P_e(t) = sin^2(Omega*t/2), full inversion possible
 * - Weak excitation (Omega << delta): P_e(t) ~ (Omega^2/delta^2)*sin^2(delta*t/2)
 * - pi-pulse condition: Omega_eff * t = pi => maximum P_e = Omega^2/Omega_eff^2
 *
 * This formula is exact for a monochromatic field in the rotating wave
 * approximation (RWA). It neglects counter-rotating terms that cause
 * the Bloch-Siegert shift.
 *
 * @param t          Time (atomic units)
 * @param rabi_freq  Rabi frequency Omega_R
 * @param detuning   Frequency detuning delta
 * @return Excited state population (0 to 1)
 */
double ud_rabi_population_excited(double t, double rabi_freq, double detuning)
{
    if (rabi_freq <= 0.0) return 0.0;
    if (t <= 0.0) return 0.0;

    double omega_eff = ud_rabi_effective_frequency(rabi_freq, detuning);
    double ratio = rabi_freq / omega_eff;
    double arg = 0.5 * omega_eff * t;

    return ratio * ratio * sin(arg) * sin(arg);
}

/**
 * Compute the ground state population.
 *
 * P_g(t) = 1 - P_e(t) (probability conservation in closed two-level system)
 */
double ud_rabi_population_ground(double t, double rabi_freq, double detuning)
{
    return 1.0 - ud_rabi_population_excited(t, rabi_freq, detuning);
}

/* ============================================================================
 * L4: Bloch Vector Evolution (RWA)
 * ============================================================================ */

/* ud_bloch_vector is defined in ultrafast.h */

/**
 * Compute Bloch vector components from excited state population
 * and dipole phase, for a pure state.
 *
 * For a state: |psi> = c_g|g> + c_e|e>
 *   w = |c_e|^2 - |c_g|^2 = 2*P_e - 1
 *   u + i*v = 2*c_g* * c_e
 *
 * @param p_excited Excited state population
 * @param phase     Relative phase between |g> and |e> (radians)
 * @param bv        Output Bloch vector
 */
void ud_bloch_from_population_phase(double p_excited, double phase,
                                     ud_bloch_vector *bv)
{
    if (!bv) return;

    if (p_excited < 0.0) p_excited = 0.0;
    if (p_excited > 1.0) p_excited = 1.0;

    double p_ground = 1.0 - p_excited;
    bv->w = p_excited - p_ground;  /* = 2*p_excited - 1 */

    /* Coherence magnitude: |rho_ge| = sqrt(p_g * p_e) for pure state */
    double coh_mag = 2.0 * sqrt(p_ground * p_excited);
    bv->u = coh_mag * cos(phase);
    bv->v = coh_mag * sin(phase);
}

/**
 * Compute the purity of the Bloch vector.
 *
 * Purity = u^2 + v^2 + w^2
 *   = 1 for pure states
 *   < 1 for mixed states (with T1/T2 relaxation)
 *
 * @param bv Bloch vector
 * @return Purity (0 to 1)
 */
double ud_bloch_purity(const ud_bloch_vector *bv)
{
    if (!bv) return 0.0;
    return bv->u * bv->u + bv->v * bv->v + bv->w * bv->w;
}

/* ============================================================================
 * L4: Optical Bloch Equations (with Relaxation)
 * ============================================================================ */

/**
 * One step of the optical Bloch equations (OBE) with relaxation.
 *
 * du/dt = -delta*v - u/T2
 * dv/dt = +delta*u + Omega*w - v/T2
 * dw/dt = -Omega*v - (w - w_eq)/T1
 *
 * where:
 *   Omega = Rabi frequency
 *   delta = detuning
 *   T1 = population relaxation time (spontaneous emission)
 *   T2 = coherence dephasing time (T2 <= 2*T1)
 *   w_eq = equilibrium population inversion (-1 for T=0)
 *
 * The OBE are the fundamental equations of quantum optics.
 * T1 and T2 model coupling to a thermal reservoir (Lindblad form).
 *
 * @param bv     Bloch vector (in/out, updated by dt)
 * @param omega  Rabi frequency
 * @param delta  Detuning
 * @param t1     Population lifetime T1
 * @param t2     Coherence lifetime T2
 * @param w_eq   Equilibrium inversion
 * @param dt     Time step
 */
void ud_bloch_step(ud_bloch_vector *bv, double omega, double delta,
                    double t1, double t2, double w_eq, double dt)
{
    if (!bv) return;

    /* If t1 or t2 are zero, treat as no relaxation */
    double gamma1 = (t1 > 0.0) ? (1.0 / t1) : 0.0;
    double gamma2 = (t2 > 0.0) ? (1.0 / t2) : 0.0;

    /* Semi-implicit Euler step (stable for moderate dt) */
    double du = (-delta * bv->v - gamma2 * bv->u) * dt;
    double dv = ( delta * bv->u + omega * bv->w - gamma2 * bv->v) * dt;
    double dw = (-omega * bv->v - gamma1 * (bv->w - w_eq)) * dt;

    bv->u += du;
    bv->v += dv;
    bv->w += dw;
}

/* ============================================================================
 * L2+L5: Adiabatic Rapid Passage (Chirped Pulse)
 * ============================================================================ */

/**
 * Simulate adiabatic rapid passage (ARP) through resonance.
 *
 * In ARP, the laser frequency is chirped through the atomic resonance.
 * If the chirp is slow enough (adiabatic condition satisfied), the
 * population follows the dressed state and complete population inversion
 * occurs regardless of the exact pulse area.
 *
 * Adiabatic condition: |d(delta)/dt| << Omega_eff^2
 *
 * This technique enables robust population transfer that is insensitive
 * to laser intensity fluctuations, unlike resonant pi-pulses.
 *
 * @param t_total       Total sweep time
 * @param delta_initial Initial detuning (far from resonance)
 * @param delta_final   Final detuning (far past resonance)
 * @param rabi_freq     Rabi frequency (assumed constant during sweep)
 * @param n_steps       Number of time steps for simulation
 * @return Final excited state population
 */
double ud_adiabatic_rapid_passage(double t_total,
                                   double delta_initial, double delta_final,
                                   double rabi_freq, int n_steps)
{
    if (t_total <= 0.0 || n_steps < 2) return 0.0;

    double dt = t_total / n_steps;
    ud_bloch_vector bv = {0.0, 0.0, -1.0};  /* Start in ground state */
    double chirp_rate = (delta_final - delta_initial) / t_total;

    double w_eq = -1.0;  /* T=0 equilibrium */
    double t1 = 1e10;    /* Very long T1 = no relaxation during sweep */
    double t2 = 1e10;

    for (int i = 0; i < n_steps; i++) {
        double t = i * dt;
        double delta_t = delta_initial + chirp_rate * t;

        ud_bloch_step(&bv, rabi_freq, delta_t, t1, t2, w_eq, dt);
    }

    /* Final population inversion -> excited state population */
    double p_e = 0.5 * (bv.w + 1.0);
    return (p_e < 0.0) ? 0.0 : ((p_e > 1.0) ? 1.0 : p_e);
}

/* ============================================================================
 * L4: AC Stark Shift (Light Shift / Autler-Townes Effect)
 * ============================================================================ */

/**
 * Compute the AC Stark shift of a two-level system.
 *
 * The light shift of the ground state:
 *   Delta_E_g = (hbar/2) * (sqrt(delta^2 + Omega^2) - |delta|)
 *
 * The light shift of the excited state:
 *   Delta_E_e = -(hbar/2) * (sqrt(delta^2 + Omega^2) - |delta|)
 *
 * These shifts arise from the dressed-state picture. For large detuning
 * (|delta| >> Omega), the shift simplifies to:
 *   Delta_E_g ~ hbar * Omega^2 / (4 * delta)      (blue-shift for delta > 0)
 *
 * The AC Stark shift is the basis for optical dipole traps and
 * optical lattices used in ultracold atom experiments (Chu, Cohen-
 * Tannoudji, Phillips ? Nobel Prize 1997).
 *
 * @param rabi_freq Rabi frequency
 * @param detuning   Detuning (positive = blue-detuned)
 * @return Ground state AC Stark shift (same units as detuning)
 */
double ud_ac_stark_shift_ground(double rabi_freq, double detuning)
{
    double omega_eff = ud_rabi_effective_frequency(rabi_freq, detuning);
    return 0.5 * (omega_eff - fabs(detuning));
}

double ud_ac_stark_shift_excited(double rabi_freq, double detuning)
{
    return -ud_ac_stark_shift_ground(rabi_freq, detuning);
}

/* ============================================================================
 * L7: Photon Echo Sequence (Hahn Echo)
 * ============================================================================ */

/**
 * Simulate the Hahn photon echo sequence.
 *
 * Sequence: pi/2 ? tau ? pi ? tau ? echo
 *
 * 1. Initial pi/2 pulse: creates coherent superposition (transverse
 *    magnetization in Bloch sphere picture)
 * 2. Free evolution for time tau: dephasing due to inhomogeneous
 *    broadening (different atoms precess at different rates)
 * 3. pi pulse: reverses the precession direction (time reversal)
 * 4. Free evolution for time tau: atoms rephase, producing an echo
 *
 * The photon echo (Hahn, 1950) is the founding experiment of coherent
 * optical spectroscopy and the basis for:
 * - 2D electronic spectroscopy
 * - Optical coherent transient techniques
 * - Spin echo (MRI is based on the same principle)
 *
 * @param tau         Inter-pulse delay
 * @param rabi_freq   Rabi frequency
 * @param detuning    Detuning
 * @param t2          Dephasing time (inhomogeneous and homogeneous)
 * @param pi2_area    pi/2 pulse area
 * @param pi_area     pi pulse area
 * @return Echo intensity (normalized, 0 to 1)
 */
double ud_photon_echo_signal(double tau, double rabi_freq, double detuning,
                              double t2, double pi2_area, double pi_area)
{
    /* Dead time constants check */
    if (tau <= 0.0) return 0.0;

    /* Bloch vector evolution through the sequence */
    ud_bloch_vector bv = {0.0, 0.0, -1.0};
    double t1 = 1e10, w_eq = -1.0;

    /* Step 1: pi/2 pulse */
    double t_pi2 = (rabi_freq > 1e-300) ? (pi2_area / rabi_freq) : 0.0;
    double dt1 = t_pi2 / 100.0;
    for (int i = 0; i < 100 && t_pi2 > 0.0; i++) {
        ud_bloch_step(&bv, rabi_freq, detuning, t1, t2, w_eq, dt1);
    }

    /* Step 2: Free evolution for tau */
    double dt_free = tau / 200.0;
    for (int i = 0; i < 200; i++) {
        ud_bloch_step(&bv, 0.0, detuning, t1, t2, w_eq, dt_free);
    }

    /* Step 3: pi pulse */
    double t_pi = (rabi_freq > 1e-300) ? (pi_area / rabi_freq) : 0.0;
    double dt2 = t_pi / 100.0;
    for (int i = 0; i < 100 && t_pi > 0.0; i++) {
        ud_bloch_step(&bv, rabi_freq, detuning, t1, t2, w_eq, dt2);
    }

    /* Step 4: Free evolution for tau (rephasing) */
    for (int i = 0; i < 200; i++) {
        ud_bloch_step(&bv, 0.0, detuning, t1, t2, w_eq, dt_free);
    }

    /* Echo signal ~ |u + iv|^2 (transverse coherence squared) */
    double transverse2 = bv.u * bv.u + bv.v * bv.v;
    return transverse2;  /* 0 to 1 */
}

/* ============================================================================
 * L7: Rabi Oscillation Fitting (Extract Parameters)
 * ============================================================================ */

/**
 * Fit Rabi oscillation data to extract frequency and decay time.
 *
 * Model: f(t) = A * sin^2(Omega*t/2) * exp(-t/tau) + B
 *
 * Simple 3-point method for frequency estimation:
 * Find peaks of the oscillatory signal to estimate the Rabi period.
 *
 * @param time      Array of time values
 * @param signal    Array of signal values (e.g., excited state population)
 * @param n         Number of data points
 * @param rabi_freq Output: fitted Rabi frequency
 * @param decay_tau Output: fitted decay time
 * @return RMS fitting error
 */
double ud_rabi_fit(const double *time, const double *signal, int n,
                    double *rabi_freq, double *decay_tau)
{
    if (!time || !signal || n < 10 || !rabi_freq || !decay_tau) return INFINITY;

    /* Simple peak finding for frequency estimation */
    int n_peaks = 0;
    double first_peak = 0.0, last_peak = 0.0;

    for (int i = 1; i < n - 1; i++) {
        if (signal[i] > signal[i-1] && signal[i] >= signal[i+1]) {
            if (n_peaks == 0) first_peak = time[i];
            last_peak = time[i];
            n_peaks++;
        }
    }

    if (n_peaks >= 2) {
        double period = (last_peak - first_peak) / (n_peaks - 1);
        *rabi_freq = 2.0 * M_PI / period;
    } else {
        *rabi_freq = 0.0;
    }

    /* Crude decay estimate from amplitude decay of peaks */
    if (n_peaks >= 3) {
        /* Exponential decay of peak amplitudes */
        double peak1 = 0.0, peak2 = 0.0;
        int pcount = 0;
        for (int i = 1; i < n - 1; i++) {
            if (signal[i] > signal[i-1] && signal[i] >= signal[i+1]) {
                if (pcount == 0) peak1 = signal[i];
                if (pcount == n_peaks - 1) peak2 = signal[i];
                pcount++;
            }
        }
        if (pcount >= 2 && peak1 > 0.0 && peak2 > 0.0) {
            double t_diff = last_peak - first_peak;
            *decay_tau = -t_diff / log(peak2 / peak1);
        } else {
            *decay_tau = INFINITY;
        }
    } else {
        *decay_tau = INFINITY;
    }

    /* RMS error */
    double rms = 0.0;
    double a = signal[0] > 0.5 ? 1.0 : signal[0] * 2.0;
    double b = 0.0;
    if (*decay_tau < INFINITY) {
        for (int i = 0; i < n; i++) {
            double model = a * sin(0.5 * (*rabi_freq) * time[i]);
            model = model * model * exp(-time[i] / (*decay_tau)) + b;
            double err = signal[i] - model;
            rms += err * err;
        }
        rms = sqrt(rms / n);
    } else {
        for (int i = 0; i < n; i++) {
            double model = a * sin(0.5 * (*rabi_freq) * time[i]);
            model = model * model + b;
            double err = signal[i] - model;
            rms += err * err;
        }
        rms = sqrt(rms / n);
    }

    return rms;
}

/* ============================================================================
 * L8: Dressed-State Energies
 * ============================================================================ */

/**
 * Compute the dressed-state energies for a two-level atom in a
 * classical field (Jaynes-Cummings ladder without quantum field).
 *
 * E_? = (hbar/2) * [delta ? sqrt(delta^2 + Omega^2)]
 *
 * These are the eigenvalues of the RWA Hamiltonian:
 * H_RWA = (hbar/2) * [delta*sigma_z + Omega*sigma_x]
 *
 * The dressed states are also called the Autler-Townes doublet.
 * The energy splitting at resonance (delta=0) is hbar*Omega
 * (the Rabi splitting), directly observable in fluorescence or
 * absorption spectroscopy.
 *
 * @param rabi_freq Rabi frequency
 * @param detuning  Detuning
 * @param e_plus    Output: upper dressed-state energy
 * @param e_minus   Output: lower dressed-state energy
 */
void ud_dressed_state_energies(double rabi_freq, double detuning,
                                double *e_plus, double *e_minus)
{
    if (!e_plus || !e_minus) return;

    double omega_eff = ud_rabi_effective_frequency(rabi_freq, detuning);
    *e_plus  =  0.5 * omega_eff;   /* Relative to the mean energy */
    *e_minus = -0.5 * omega_eff;
}

/**
 * Compute the Franck-Condon-like overlap integral between
 * vibrational wavefunctions on different electronic states.
 *
 * In ultrafast spectroscopy, this determines the relative intensity
 * of different vibronic transitions. The Condon approximation assumes
 * the transition dipole is independent of nuclear coordinates;
 * corrections beyond Condon give rise to Herzberg-Teller coupling.
 *
 * For displaced harmonic oscillators:
 * FCF_{0,v} = S^v * exp(-S) / v!
 * where S = (omega * mass / (2*hbar)) * (Delta_R)^2 is the
 * Huang-Rhys factor (electron-phonon coupling strength).
 */
double ud_huang_rhys_factor(double omega, double mass, double displacement)
{
    return 0.5 * mass * omega * displacement * displacement;  /* hbar = 1 in au */
}

/**
 * Franck-Condon factor for 0->v transition (displaced harmonic oscillator).
 *
 * FCF(0, v) = (S^v / v!) * exp(-S)
 *
 * @param v Final vibrational quantum number
 * @param S Huang-Rhys factor
 * @return Franck-Condon factor for |0> -> |v>
 */
double ud_franck_condon_displaced_ho(int v, double S)
{
    if (v < 0 || S < 0.0) return 0.0;

    /* Compute S^v / v! */
    double term = 1.0;
    for (int i = 1; i <= v; i++) {
        term *= S / i;
    }

    return term * exp(-S);
}

/* ============================================================================
 * L7: Kinetic Isotope Effect (KIE)
 * ============================================================================ */

/**
 * Compute the kinetic isotope effect as the ratio of rate constants.
 *
 * KIE = k_H / k_D
 *
 * In the harmonic approximation for a bond-breaking reaction:
 * KIE ~ exp[(hbar/(2*kB*T)) * (omega_H - omega_D)]
 *
 * where omega_H/D = sqrt(k/m_H/D) is the vibrational frequency.
 * Heavier isotopes have lower zero-point energy, resulting in a
 * higher activation barrier and slower reaction rate (k_H > k_D).
 *
 * Primary KIE: k_H/k_D ~ 6-10 at room temperature for C-H vs C-D cleavage.
 *
 * @param k_light Rate constant for light isotope (e.g., H)
 * @param k_heavy Rate constant for heavy isotope (e.g., D)
 * @return KIE (dimensionless, typically > 1)
 */
double ud_kinetic_isotope_effect(double k_light, double k_heavy)
{
    if (k_heavy <= 0.0) return INFINITY;
    return k_light / k_heavy;
}

/**
 * Estimate KIE from vibrational frequencies (harmonic approximation).
 *
 * KIE ~ exp[(hbar/(2*kB*T)) * (omega_light - omega_heavy)]
 *
 * @param omega_light Vibrational frequency for light isotope (rad/s)
 * @param omega_heavy Vibrational frequency for heavy isotope (rad/s)
 * @param temperature  Temperature in Kelvin
 * @return Estimated KIE
 */
double ud_kie_from_frequencies(double omega_light, double omega_heavy,
                                double temperature)
{
    if (temperature <= 0.0) return INFINITY;
    double delta_zpe = 0.5 * UD_HBAR * (omega_light - omega_heavy);
    return exp(delta_zpe / (UD_KB * temperature));
}
