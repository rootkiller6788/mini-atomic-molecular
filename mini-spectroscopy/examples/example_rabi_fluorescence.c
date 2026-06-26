#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
/**
 * example_rabi_fluorescence.c ? Rabi Oscillations and Fluorescence Decay
 *
 * Demonstrates L2 Rabi oscillations for quantum control,
 * L7 fluorescence lifetime measurement.
 *
 * Scenario: ?-pulse optimization for quantum state preparation,
 * time-correlated single photon counting (TCSPC).
 */

#include <stdio.h>
#include <math.h>
#include "../include/spectroscopy_core.h"
#include "../include/spectroscopy_light_matter.h"
#include "../include/spectroscopy_fluorescence.h"

int main(void)
{
    printf("=== Rabi Oscillations & Fluorescence Dynamics ===\n\n");

    /* ---- Rabi Oscillations ---- */
    printf("--- Quantum Control with Rabi Oscillations ---\n");
    double Omega_R = 2.0 * M_PI * 10e6;  /* 10 MHz Rabi frequency */
    double t_pi = rabi_pi_pulse_time(Omega_R);
    double t_pi2 = rabi_pi_half_pulse_time(Omega_R);

    printf("Rabi frequency: %.1f MHz\n", Omega_R / (2*M_PI*1e6));
    printf("Pi-pulse time:  %.2f ns\n", t_pi * 1e9);
    printf("Pi/2-pulse:     %.2f ns\n", t_pi2 * 1e9);

    /* Time evolution */
    printf("\nTime evolution (on resonance, ?=0):\n");
    printf("%-12s %-12s\n", "t [ns]", "P_e(t)");
    printf("------------------------\n");
    for (int i = 0; i <= 10; i++) {
        double t = i * t_pi / 10.0;
        double P_e = rabi_excited_population(Omega_R, t, 0.0);
        printf("%-12.2f %-12.4f\n", t * 1e9, P_e);
    }

    /* Detuned case */
    printf("\nDetuned case (? = ?_R):\n");
    for (int i = 0; i <= 10; i++) {
        double t = i * t_pi / 10.0;
        double P_e = rabi_excited_population(Omega_R, t, Omega_R);
        printf("  t=%.1fns: P_e=%.4f\n", t * 1e9, P_e);
    }

    /* ---- Fluorescence Lifetime ---- */
    printf("\n--- Fluorescence Lifetime Measurement ---\n");
    double k_r = 1.0 / 4e-9;    /* radiative rate: ?_r = 4 ns */
    double k_nr = 1.0 / 10e-9;  /* non-radiative: ?_nr = 10 ns */
    double tau_f = fluorescence_lifetime(k_r, k_nr);
    double Phi_f = fluorescence_quantum_yield(k_r, k_nr);

    printf("Radiative rate k_r:    %.2e s??\n", k_r);
    printf("Non-radiative k_nr:   %.2e s??\n", k_nr);
    printf("Fluorescence lifetime: %.3f ns\n", tau_f * 1e9);
    printf("Quantum yield:         %.3f\n", Phi_f);

    /* Decay curve */
    printf("\nFluorescence decay I(t)/I?:\n");
    printf("%-12s %-12s\n", "t [ns]", "I/I0");
    printf("------------------------\n");
    for (int i = 0; i <= 10; i++) {
        double t = i * tau_f;
        double I = fluorescence_intensity_decay(1.0, t, tau_f);
        printf("%-12.3f %-12.4f\n", t * 1e9, I);
    }

    /* ---- FRET ruler ---- */
    printf("\n--- FRET Spectroscopic Ruler ---\n");
    double R0 = 5.0e-9;  /* 5 nm F?rster radius (typical for CFP-YFP) */
    printf("F?rster radius R? = %.1f nm\n", R0 * 1e9);
    printf("\nDistance [nm]  Efficiency\n");
    printf("------------------------\n");
    for (int i = 0; i <= 15; i++) {
        double r = i * 1e-9;  /* 0-15 nm */
        double E = fret_efficiency(r, R0);
        printf("%-14.1f %-10.4f\n", r * 1e9, E);
    }

    printf("\nApplication: Protein conformational dynamics via smFRET\n");
    printf("Application: Quantum state preparation via Rabi pulses\n");

    return 0;
}
