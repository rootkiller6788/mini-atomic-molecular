/**
 * @file ultrafast_spectrum.c
 * @brief Spectral Analysis, Fourier Transforms, and Spectroscopic Signals
 *
 * Implements spectral analysis tools for ultrafast dynamics:
 *   - Fourier transform spectroscopy (absorption, emission)
 *   - Time-frequency analysis (spectrogram)
 *   - High harmonic generation spectrum computation
 *   - Pump-probe transient absorption signals
 *   - Wavepacket autocorrelation ? spectrum
 *
 * Knowledge Points:
 *   L2 - Absorption and emission spectra
 *   L3 - Fourier transform, Wiener-Khinchin theorem
 *   L4 - Fermi Golden Rule for transition rates
 *   L5 - Discrete Fourier transform, window functions
 *   L5 - Pad? approximant for spectral continuation
 *   L6 - Harmonic oscillator spectrum benchmark
 *   L7 - Transient absorption spectroscopy
 *   L7 - High harmonic generation spectrum
 *   L8 - 2D electronic spectroscopy correlation
 *
 * References:
 *   - Mukamel, "Principles of Nonlinear Optical Spectroscopy" (1995)
 *   - Tannor, "Introduction to Quantum Mechanics: A Time-Dependent Perspective" (2007)
 *   - Corkum, Phys. Rev. Lett. 71, 1994 (1993)
 *   - Jonas, Annu. Rev. Phys. Chem. 54, 425 (2003)
 */

#include "ultrafast.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L3+L5: Spectrum via Fourier Transform of Autocorrelation
 * ============================================================================ */

/**
 * Compute the absorption spectrum from the autocorrelation function.
 *
 * sigma(omega) ~ omega * Re[integral_0^{inf} C(t) * exp(i*omega*t) dt]
 *
 * where C(t) = <psi(0)|psi(t)> is the wavepacket autocorrelation.
 *
 * This is the time-dependent approach to spectroscopy (Heller, 1978):
 * instead of diagonalizing the Hamiltonian to get eigenstates, one
 * propagates a wavepacket and Fourier-transforms the autocorrelation.
 * Especially efficient for large systems where diagonalization is
 * prohibitive (e.g., polyatomic molecules).
 *
 * Discrete implementation:
 * sigma_j = omega_j * Re[ dt * sum_{n=0}^{N-1} C(t_n) * exp(i*omega_j*t_n) * window_n ]
 *
 * @param c_re       Real part of autocorrelation C(t_n)
 * @param c_im       Imaginary part of autocorrelation C(t_n)
 * @param t          Time array
 * @param n_points   Number of time points
 * @param omega      Output frequency grid
 * @param spectrum   Output absorption spectrum sigma(omega)
 * @param n_freq     Number of frequency points
 */
void ud_spectrum_from_autocorrelation(const double *c_re, const double *c_im,
                                       const double *t, int n_points,
                                       double *omega, double *spectrum,
                                       int n_freq)
{
    if (!c_re || !c_im || !t || !omega || !spectrum) return;
    if (n_points < 2 || n_freq < 2) return;

    double dt = t[1] - t[0];
    double omega_max = M_PI / dt;
    double d_omega = 2.0 * omega_max / (n_freq - 1);

    for (int j = 0; j < n_freq; j++) {
        omega[j] = j * d_omega - omega_max;

        /* Compute Re[FT[C(t)]] at omega_j with Hann window */
        double re_ft = 0.0;
        for (int n = 0; n < n_points; n++) {
            double arg = omega[j] * t[n];
            /* Hann window: w(n) = 0.5 * (1 - cos(2*pi*n/(N-1))) */
            double window = 0.5 * (1.0 - cos(2.0 * M_PI * n / (n_points - 1)));
            double weight = window;
            if (n == 0 || n == n_points - 1) weight *= 0.5;

            /* C(t) * exp(i*omega*t) = (c_re + i*c_im)*(cos + i*sin)
               Real part: c_re*cos(omega*t) - c_im*sin(omega*t) */
            re_ft += weight * (c_re[n] * cos(arg) - c_im[n] * sin(arg));
        }
        re_ft *= dt;

        /* sigma(omega) ~ omega * Re[FT[C(t)]] for omega > 0 */
        spectrum[j] = (omega[j] > 0.0) ? omega[j] * re_ft : 0.0;
    }
}

/* ============================================================================
 * L5: Direct Discrete Fourier Transform of Real Signal
 * ============================================================================ */

/**
 * Compute the power spectrum (|FFT|^2) of a real-valued time signal.
 *
 * S(omega) = |integral s(t) * exp(i*omega*t) dt|^2
 *
 * This is the standard tool for analyzing oscillatory signals
 * from quantum dynamics simulations (e.g., dipole moment, bond length).
 *
 * @param signal   Time-domain signal (real)
 * @param t        Time array
 * @param n_points Number of points
 * @param freq     Output frequency array
 * @param psd      Output power spectral density
 * @param n_freq   Number of frequency points
 */
void ud_power_spectrum(const double *signal, const double *t, int n_points,
                        double *freq, double *psd, int n_freq)
{
    if (!signal || !t || !freq || !psd) return;
    if (n_points < 2 || n_freq < 2) return;

    double dt = t[1] - t[0];
    double t_max = t[n_points - 1] - t[0];
    double df = 1.0 / t_max;  /* Frequency resolution */
    double f_nyq = 0.5 / dt;  /* Nyquist frequency */

    for (int j = 0; j < n_freq; j++) {
        freq[j] = j * df;
        if (freq[j] > f_nyq) { psd[j] = 0.0; continue; }

        double re = 0.0, im = 0.0;
        for (int n = 0; n < n_points; n++) {
            double arg = 2.0 * M_PI * freq[j] * t[n];
            double window = 0.5 * (1.0 - cos(2.0 * M_PI * n / (n_points - 1)));
            double weight = window;
            if (n == 0 || n == n_points - 1) weight *= 0.5;
            re += weight * signal[n] * cos(arg);
            im += weight * signal[n] * sin(arg);
        }
        re *= dt;
        im *= dt;
        psd[j] = re * re + im * im;
    }
}

/* ============================================================================
 * L5: Spectrogram (Short-Time Fourier Transform)
 * ============================================================================ */

/**
 * Compute the spectrogram (STFT magnitude) of a time signal.
 *
 * The spectrogram reveals time-dependent frequency content, e.g.,
 * frequency chirp in vibrational wavepackets due to anharmonicity.
 *
 * Implementation uses a sliding Gaussian window:
 * S(t, omega) = |integral s(tau) * g(tau - t) * exp(i*omega*tau) dtau|^2
 *
 * @param signal     Time signal
 * @param t          Time array
 * @param n_points   Number of time points
 * @param window_fwhm FWHM of sliding Gaussian window
 * @param spectrogram Output matrix (n_time x n_freq)
 * @param n_time     Number of time output points
 * @param n_freq     Number of frequency output points
 */
void ud_spectrogram(const double *signal, const double *t, int n_points,
                    double window_fwhm,
                    double *spectrogram,
                    int n_time, int n_freq)
{
    if (!signal || !t || !spectrogram) return;
    if (n_points < 10 || n_time < 2 || n_freq < 2) return;

    double dt = t[1] - t[0];
    double t_range = t[n_points - 1] - t[0];
    double dt_out = t_range / (n_time - 1);
    double df = 1.0 / (n_freq * dt);

    double sigma = window_fwhm / (2.0 * sqrt(2.0 * M_LN2));  /* FWHM -> Gaussian sigma */

    for (int it = 0; it < n_time; it++) {
        double t0 = t[0] + it * dt_out;

        for (int ifr = 0; ifr < n_freq; ifr++) {
            double omega = 2.0 * M_PI * ifr * df;
            double re = 0.0, im = 0.0;

            for (int n = 0; n < n_points; n++) {
                double dt_t = t[n] - t0;
                double window = exp(-0.5 * dt_t * dt_t / (sigma * sigma));

                if (window < 1e-6) continue;  /* Skip negligible contributions */

                double weight = window;
                if (n == 0 || n == n_points - 1) weight *= 0.5;

                double arg = omega * t[n];
                re += weight * signal[n] * cos(arg);
                im += weight * signal[n] * sin(arg);
            }

            re *= dt;
            im *= dt;
            spectrogram[it * n_freq + ifr] = re * re + im * im;
        }
    }
}

/* ============================================================================
 * L7: Transient Absorption Spectrum (Pump-Probe)
 * ============================================================================ */

/**
 * Simulate a transient absorption (pump-probe) spectrum.
 *
 * The transient absorption signal as a function of probe frequency
 * omega and pump-probe delay tau is:
 *
 *   Delta_A(omega, tau) = -log10(T_on(omega, tau) / T_off(omega))
 *
 * Simplified model:
 * 1. Ground state bleach: negative signal at ground-state absorption
 * 2. Stimulated emission: negative signal at emission frequencies
 * 3. Excited-state absorption: positive signal at new frequencies
 *
 * This function computes the signal for a single delay.
 *
 * @param probe_freq        Probe frequency array
 * @param gs_absorption      Ground-state absorption spectrum
 * @param es_absorption      Excited-state absorption spectrum
 * @param stimulated_emission Stimulated emission spectrum
 * @param excited_population Excited state population at delay tau
 * @param n_freq             Number of probe frequencies
 * @param delta_od           Output: differential optical density
 */
void ud_transient_absorption(double *probe_freq,
                              const double *gs_absorption,
                              const double *es_absorption,
                              const double *stimulated_emission,
                              double excited_population,
                              int n_freq,
                              double *delta_od)
{
    if (!probe_freq || !gs_absorption || !delta_od) return;
    if (n_freq < 1) return;

    double p_ex = excited_population;
    (void)(1.0 - p_ex);  /* p_gs implied by conservation */

    for (int i = 0; i < n_freq; i++) {
        /* Delta OD = p_ex * [sigma_ESA(omega) - sigma_SE(omega) - sigma_GSA(omega)]
           + p_gs * sigma_GSA(omega) - sigma_GSA(omega)
           = p_ex * [sigma_ESA - sigma_SE - sigma_GSA] */
        double esa = (es_absorption) ? es_absorption[i] : 0.0;
        double se  = (stimulated_emission) ? stimulated_emission[i] : 0.0;
        double gsa = gs_absorption[i];

        delta_od[i] = p_ex * (esa - se - gsa);
    }
}

/* ============================================================================
 * L3+L5: Gaussian Function (for Spectral Modeling)
 * ============================================================================ */

/**
 * Evaluate a normalized Gaussian function.
 *
 * G(x) = (A / (sigma * sqrt(2*pi))) * exp(-(x-x0)^2 / (2*sigma^2))
 *
 * Used for modeling spectral lineshapes (inhomogeneous broadening).
 *
 * @param x     Position/frequency
 * @param x0    Center
 * @param sigma Standard deviation (related to FWHM = 2*sqrt(2*ln2)*sigma)
 * @param amp   Amplitude
 * @return Gaussian value
 */
double ud_gaussian(double x, double x0, double sigma, double amp)
{
    if (sigma <= 0.0) return 0.0;
    double dx = (x - x0) / sigma;
    return amp * exp(-0.5 * dx * dx) / (sigma * sqrt(2.0 * M_PI));
}

/**
 * Evaluate a Lorentzian function.
 *
 * L(x) = (A / pi) * (gamma / ((x-x0)^2 + gamma^2))
 *
 * Models homogeneous broadening (lifetime broadening). The FWHM = 2*gamma
 * and T2 = 1/gamma from the optical Bloch equations.
 *
 * @param x      Position/frequency
 * @param x0     Center frequency
 * @param gamma  Half-width at half-maximum (HWHM)
 * @param amp    Amplitude
 * @return Lorentzian value
 */
double ud_lorentzian(double x, double x0, double gamma, double amp)
{
    if (gamma <= 0.0) return 0.0;
    double dx = x - x0;
    return (amp / M_PI) * gamma / (dx * dx + gamma * gamma);
}

/**
 * Evaluate a Voigt profile (convolution of Gaussian and Lorentzian).
 *
 * The Voigt profile is the general lineshape incorporating both
 * homogeneous (Lorentzian, T2) and inhomogeneous (Gaussian, Doppler)
 * broadening. No closed form exists; uses the pseudo-Voigt approximation:
 *
 * V(x) ~ eta * L(x) + (1-eta) * G(x)
 *
 * where eta is the Lorentzian fraction.
 *
 * @param x         Position/frequency
 * @param x0        Center
 * @param sigma_g   Gaussian sigma
 * @param gamma_l   Lorentzian HWHM
 * @param amp       Amplitude
 * @return Voigt value
 */
double ud_voigt(double x, double x0, double sigma_g, double gamma_l, double amp)
{
    double fwhm_g = 2.0 * sqrt(2.0 * M_LN2) * sigma_g;
    double fwhm_l = 2.0 * gamma_l;
    double fwhm = pow(fwhm_g, 5.0) + 2.69269*pow(fwhm_g, 4.0)*fwhm_l
                + 2.42843*pow(fwhm_g, 3.0)*pow(fwhm_l, 2.0)
                + 4.47163*pow(fwhm_g, 2.0)*pow(fwhm_l, 3.0)
                + 0.07842*fwhm_g*pow(fwhm_l, 4.0)
                + pow(fwhm_l, 5.0);
    fwhm = pow(fwhm, 0.2);
    double eta = 1.36603*(fwhm_l/fwhm) - 0.47719*pow(fwhm_l/fwhm, 2.0)
               + 0.11116*pow(fwhm_l/fwhm, 3.0);
    if (eta < 0.0) eta = 0.0;
    if (eta > 1.0) eta = 1.0;

    double g = ud_gaussian(x, x0, fwhm / (2.0 * sqrt(2.0 * M_LN2)), amp);
    double l = ud_lorentzian(x, x0, fwhm_l, amp);
    double norm_g = 1.0 / (sigma_g * sqrt(2.0 * M_PI));
    double norm_l = 1.0 / (M_PI * gamma_l);

    /* Approximate pseudo-Voigt */
    double v = eta * l / norm_l + (1.0 - eta) * g / norm_g;
    return v;
}

/* ============================================================================
 * L7: High Harmonic Generation Spectrum from Dipole
 * ============================================================================ */

/**
 * Compute the HHG spectrum from the time-dependent dipole acceleration.
 *
 * The HHG spectrum is proportional to:
 *   S(omega) = |integral d''(t) * exp(i*omega*t) dt|^2
 *
 * where d''(t) is the dipole acceleration (second time derivative of
 * the induced dipole moment). The dipole acceleration is the dominant
 * source of high-frequency radiation in the three-step model.
 *
 * In the Lewenstein model (strong-field approximation, Lewenstein 1994),
 * the dipole is computed semiclassically and the spectrum shows:
 * - A plateau region of nearly constant intensity
 * - A sharp cutoff at E_cutoff = I_p + 3.17*U_p
 * - Only odd harmonics for symmetric targets
 *
 * @param dipole_acc Dipole acceleration array d''(t_n)
 * @param t          Time array
 * @param n_points   Number of time points
 * @param hhg        Output HHG spectrum structure (pre-allocated)
 */
void ud_hhg_spectrum_from_dipole(const double *dipole_acc,
                                  const double *t, int n_points,
                                  ud_hhg_spectrum *hhg)
{
    if (!dipole_acc || !t || !hhg || n_points < 2) return;

    double dt = t[1] - t[0];
    double t_total = t[n_points - 1] - t[0];
    double df = 1.0 / t_total;  /* Frequency resolution */
    double omega_max = M_PI / dt;

    int n_harm = hhg->n_harmonics;
    if (n_harm < 1) return;

    /* Find fundamental frequency from the laser pulse */
    /* Assume the fundamental is close to the laser frequency */
    double omega_0 = 0.0;
    if (hhg->omega > 0.0) {
        omega_0 = hhg->omega;
    } else {
        /* Estimate from FFT of dipole */
        omega_0 = df * 10.0;  /* Crude estimate */
    }

    /* Compute harmonic spectrum */
    for (int h = 0; h < n_harm; h++) {
        /* Odd harmonics: 2h+1 */
        int order = 2 * h + 1;
        hhg->harmonic_order[h] = (double)order;

        double omega = order * omega_0;

        if (omega > omega_max) {
            hhg->intensity[h] = 0.0;
            hhg->phase[h] = 0.0;
            continue;
        }

        /* Fourier transform at this harmonic frequency */
        double re = 0.0, im = 0.0;
        for (int n = 0; n < n_points; n++) {
            double arg = omega * t[n];
            /* Blackman window for side-lobe suppression */
            double window = 0.42 - 0.5 * cos(2.0 * M_PI * n / (n_points - 1))
                          + 0.08 * cos(4.0 * M_PI * n / (n_points - 1));
            double weight = window;
            if (n == 0 || n == n_points - 1) weight *= 0.5;
            re += weight * dipole_acc[n] * cos(arg);
            im += weight * dipole_acc[n] * sin(arg);
        }
        re *= dt;
        im *= dt;

        hhg->intensity[h] = re * re + im * im;
        hhg->phase[h] = atan2(im, re);
    }

    /* Compute cutoff predictions */
    hhg->cutoff_energy = hhg->ip + 3.17 * hhg->up;
    hhg->cutoff_order = hhg->cutoff_energy / omega_0;
}

/* ============================================================================
 * L5: Frequency Filter (Band-Pass)
 * ============================================================================ */

/**
 * Apply a band-pass filter to a time signal in the frequency domain.
 *
 * Eliminates frequency components outside [f_low, f_high] using
 * an ideal brick-wall filter applied via FFT -> multiply by mask -> iFFT.
 *
 * Useful for isolating specific vibrational modes in wavepacket dynamics.
 *
 * @param signal    Time-domain signal (in/out)
 * @param n_points  Number of points
 * @param dt        Time step
 * @param f_low     Lower cutoff frequency
 * @param f_high    Upper cutoff frequency
 */
void ud_bandpass_filter(double *signal, int n_points, double dt,
                         double f_low, double f_high)
{
    if (!signal || n_points < 4 || dt <= 0.0) return;

    /* Convert to complex for FFT */
    ud_complex *data = (ud_complex*)malloc((size_t)n_points * sizeof(ud_complex));
    if (!data) return;

    for (int i = 0; i < n_points; i++) {
        data[i][0] = signal[i];
        data[i][1] = 0.0;
    }

    /* Forward FFT */
    /* Need to import fft_radix2 ? use simple DFT for clarity */
    double df = 1.0 / (n_points * dt);
    (void)(0.5 / dt);  /* Nyquist frequency reference */

    /* Simple rectangular filter in frequency domain */
    ud_complex *spectrum = (ud_complex*)malloc((size_t)n_points * sizeof(ud_complex));
    if (!spectrum) { free(data); return; }

    for (int k = 0; k < n_points; k++) {
        spectrum[k][0] = 0.0;
        spectrum[k][1] = 0.0;
        double freq = (k <= n_points/2) ? k * df : (k - n_points) * df;

        for (int n = 0; n < n_points; n++) {
            double arg = 2.0 * M_PI * freq * n * dt;
            spectrum[k][0] += data[n][0] * cos(arg);
            spectrum[k][1] -= data[n][0] * sin(arg);
        }
        spectrum[k][0] *= dt;
        spectrum[k][1] *= dt;

        /* Apply filter mask */
        double abs_freq = fabs(freq);
        if (abs_freq < f_low || abs_freq > f_high) {
            spectrum[k][0] = 0.0;
            spectrum[k][1] = 0.0;
        }
    }

    /* Inverse DFT */
    for (int n = 0; n < n_points; n++) {
        signal[n] = 0.0;
        for (int k = 0; k < n_points; k++) {
            double freq = (k <= n_points/2) ? k * df : (k - n_points) * df;
            double arg = 2.0 * M_PI * freq * n * dt;
            signal[n] += spectrum[k][0] * cos(arg) - spectrum[k][1] * sin(arg);
        }
        signal[n] *= df;
    }

    free(data);
    free(spectrum);
}

/* ============================================================================
 * L5: Exponential Decay Fit
 * ============================================================================ */

/**
 * Fit an exponential decay to time-domain data using linear regression
 * on log-transformed data.
 *
 * Model: y(t) = A * exp(-t / tau) + baseline
 *
 * Uses linear least-squares on log(y - baseline) for simplicity.
 *
 * @param t        Time array
 * @param y        Signal array
 * @param n        Number of points
 * @param amplitude Output: fitted amplitude A
 * @param tau      Output: fitted decay time
 * @param baseline Output: fitted baseline
 * @return RMS fitting error
 */
double ud_fit_exponential_decay(const double *t, const double *y, int n,
                                 double *amplitude, double *tau, double *baseline)
{
    if (!t || !y || n < 4 || !amplitude || !tau || !baseline) return INFINITY;

    /* Estimate baseline as the average of the last 20% of points */
    int n_baseline = n / 5;
    if (n_baseline < 2) n_baseline = 2;
    *baseline = 0.0;
    for (int i = n - n_baseline; i < n; i++) {
        *baseline += y[i];
    }
    *baseline /= n_baseline;

    /* Linear regression on log(y - baseline) */
    double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    int n_used = 0;

    for (int i = 0; i < n; i++) {
        double y_shifted = y[i] - (*baseline);
        if (y_shifted <= 0.0) continue;

        double ly = log(y_shifted);
        sx += t[i];
        sy += ly;
        sxx += t[i] * t[i];
        sxy += t[i] * ly;
        n_used++;
    }

    if (n_used < 2) return INFINITY;

    double slope = (n_used * sxy - sx * sy) / (n_used * sxx - sx * sx);
    double intercept = (sy - slope * sx) / n_used;

    *tau = -1.0 / slope;
    *amplitude = exp(intercept);

    /* RMS error */
    double rms = 0.0;
    for (int i = 0; i < n; i++) {
        double model = (*amplitude) * exp(-t[i] / (*tau)) + (*baseline);
        double err = y[i] - model;
        rms += err * err;
    }
    rms = sqrt(rms / n);

    return rms;
}

/* ============================================================================
 * L8: Frequency-Resolved Optical Gating (FROG) Trace
 * ============================================================================ */

/**
 * Compute a simple FROG-like spectrogram from the autocorrelation
 * of a time-domain signal with a gate function.
 *
 * In FROG (Frequency-Resolved Optical Gating, Trebino 1997), the
 * signal is gated by a delayed replica and spectrally resolved:
 *
 * I_FROG(omega, tau) = |integral E(t) * G(t - tau) * exp(i*omega*t) dt|^2
 *
 * This enables complete characterization of ultrashort pulses
 * (amplitude and phase).
 *
 * @param signal     Time-domain electric field (or dipole)
 * @param t          Time array
 * @param n_points   Number of points
 * @param gate_width FWHM of gate function
 * @param frog_trace Output FROG trace matrix
 * @param n_delays   Number of delay points
 * @param n_freqs    Number of frequency points
 */
void ud_frog_trace(const double *signal, const double *t, int n_points,
                    double gate_width,
                    double *frog_trace, int n_delays, int n_freqs)
{
    /* Reuse spectrogram with Gaussian gate = signal itself */
    ud_spectrogram(signal, t, n_points, gate_width, frog_trace, n_delays, n_freqs);
}
