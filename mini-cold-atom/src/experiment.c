/**
 * experiment.c — Cold Atom Experimental Sequence Simulation
 *
 * Implements experimental sequence models declared in experiment.h
 */

#include "cold_atom.h"
#include "experiment.h"
#include <stdio.h>

/* ================================================================
 * L7: Default Rb-87 BEC Experiment
 * ================================================================ */

void experiment_config_default_Rb87(ExperimentConfig *cfg) {
    /* MOT */
    cfg->mot_beam_power    = 0.050;     /* 50 mW per beam */
    cfg->mot_beam_diameter = 0.025;     /* 2.5 cm */
    cfg->mot_detuning      = -2.5;      /* -2.5 Γ (red) */
    cfg->mot_gradient      = 0.001;     /* 10 G/cm */
    cfg->mot_loading_time  = 10.0;      /* 10 s */
    cfg->background_pressure = 1e-10;   /* 10⁻¹⁰ Torr */

    /* Magnetic trap */
    cfg->mag_gradient  = 0.015;         /* 150 G/cm */
    cfg->mag_bias      = 0.0001;        /* 1 G */
    cfg->mag_trap_type = 'i';           /* Ioffe-Pritchard */

    /* Evaporation */
    cfg->rf_start_freq     = 30e6;      /* 30 MHz */
    cfg->rf_end_freq       = 0.7e6;     /* 700 kHz */
    cfg->evaporation_time  = 20.0;      /* 20 s */

    /* ODT */
    cfg->odt_power      = 1.0;          /* 1 W */
    cfg->odt_waist      = 50e-6;        /* 50 μm */
    cfg->odt_wavelength = 1064e-9;      /* 1064 nm */
}

/* ================================================================
 * L7: Experimental Sequence Simulation
 * ================================================================ */

void experiment_simulate_sequence(const ExperimentConfig *cfg,
                                  ExperimentSnapshot *snapshots,
                                  int *n_stages) {
    *n_stages = 0;

    /* Stage 1: MOT Loading */
    snapshots[*n_stages].stage    = STAGE_MOT_LOADING;
    snapshots[*n_stages].duration = cfg->mot_loading_time;
    snapshots[*n_stages].atom_number = mot_loading_atom_number(
        cfg->mot_loading_time, cfg->background_pressure,
        cfg->mot_beam_diameter, cfg->mot_gradient);
    snapshots[*n_stages].temperature = 146e-6;  /* ~T_D for Rb-87 */
    snapshots[*n_stages].PSD = 1e-8;  /* far from degeneracy */
    snapshots[*n_stages].trap_freq = 10.0 * 2.0 * CA_PI;  /* ~10 Hz */
    (*n_stages)++;

    /* Stage 2: Compressed MOT */
    snapshots[*n_stages].stage = STAGE_MOT_COMPRESSION;
    snapshots[*n_stages].duration = 0.050;
    snapshots[*n_stages].atom_number =
        snapshots[(*n_stages)-1].atom_number * 0.70;
    snapshots[*n_stages].temperature = 300e-6;
    snapshots[*n_stages].PSD = 5e-8;
    snapshots[*n_stages].trap_freq = 50.0 * 2.0 * CA_PI;
    (*n_stages)++;

    /* Stage 3: Optical Molasses */
    snapshots[*n_stages].stage = STAGE_OPTICAL_MOLASSES;
    snapshots[*n_stages].duration = 0.010;
    snapshots[*n_stages].atom_number =
        snapshots[(*n_stages)-1].atom_number * 0.80;
    snapshots[*n_stages].temperature = molasses_final_temperature(
        cfg->mot_detuning, 4.0, 6.0666e6 * 2.0 * CA_PI);
    snapshots[*n_stages].PSD = 1e-7;
    snapshots[*n_stages].trap_freq = 0.0;  /* free space */
    (*n_stages)++;

    /* Stage 4: Magnetic Transfer */
    snapshots[*n_stages].stage = STAGE_MAGNETIC_TRANSFER;
    snapshots[*n_stages].duration = 0.5;
    double transfer_eff = magnetic_transfer_efficiency(
        cfg->mot_gradient, cfg->mag_gradient);
    snapshots[*n_stages].atom_number =
        snapshots[(*n_stages)-1].atom_number * transfer_eff;
    snapshots[*n_stages].temperature =
        snapshots[(*n_stages)-1].temperature * 1.5;
    snapshots[*n_stages].PSD = 1e-6;
    snapshots[*n_stages].trap_freq = 100.0 * 2.0 * CA_PI;
    (*n_stages)++;

    /* Stage 5: Evaporative Cooling */
    snapshots[*n_stages].stage = STAGE_EVAPORATIVE_COOLING;
    snapshots[*n_stages].duration = cfg->evaporation_time;
    double N_init = snapshots[(*n_stages)-1].atom_number;
    double T_init = snapshots[(*n_stages)-1].temperature;
    double N_final = N_init * 0.001;  /* 3 orders magnitude loss */
    snapshots[*n_stages].atom_number = N_final;
    snapshots[*n_stages].temperature = evaporation_final_temperature(
        T_init, N_init, N_final, 10.0, 8.0);
    snapshots[*n_stages].PSD = phase_space_density(
        1e19, snapshots[*n_stages].temperature, 87.0 * CA_AMU);
    snapshots[*n_stages].trap_freq = 100.0 * 2.0 * CA_PI;
    (*n_stages)++;

    /* Stage 6: BEC Production */
    snapshots[*n_stages].stage = STAGE_BEC_PRODUCTION;
    snapshots[*n_stages].duration = 0.5;
    snapshots[*n_stages].atom_number = N_final;
    snapshots[*n_stages].temperature = 50e-9;  /* below T_c */
    snapshots[*n_stages].PSD = 10.0;  /* degenerate */
    snapshots[*n_stages].trap_freq = 100.0 * 2.0 * CA_PI;
    (*n_stages)++;

    /* Stage 7: TOF */
    snapshots[*n_stages].stage = STAGE_TOF_EXPANSION;
    snapshots[*n_stages].duration = 0.020;  /* 20 ms TOF */
    snapshots[*n_stages].atom_number = N_final;
    snapshots[*n_stages].temperature = 50e-9;
    snapshots[*n_stages].PSD = 10.0;
    snapshots[*n_stages].trap_freq = 0.0;
    (*n_stages)++;

    /* Stage 8: Imaging */
    snapshots[*n_stages].stage = STAGE_IMAGING;
    snapshots[*n_stages].duration = 0.0001;  /* 100 μs pulse */
    snapshots[*n_stages].atom_number = N_final;
    snapshots[*n_stages].temperature = 50e-9;
    snapshots[*n_stages].PSD = 10.0;
    snapshots[*n_stages].trap_freq = 0.0;
    (*n_stages)++;
}

/* ================================================================
 * L7: MOT Loading Model
 * ================================================================ */

double mot_loading_atom_number(double loading_time, double pressure,
                               double beam_diameter, double gradient) {
    /* Simple model: N = R_load · τ (1 - e^{-t/τ}) */
    /* R_load ∝ pressure · beam_area^(3/2) */
    /* τ = lifetime from background gas collisions */
    double V_capture = beam_diameter * beam_diameter * beam_diameter;
    double R_load = 1e8 * pressure * V_capture * gradient * 1e4;
    double tau = 100.0 / (pressure * 1e10);  /* lifetime [s] */
    return R_load * tau * (1.0 - exp(-loading_time / tau));
}

double molasses_final_temperature(double detuning, double intensity,
                                  double Gamma) {
    double s = intensity;
    double Delta = detuning * Gamma;
    return molasses_equilibrium_temperature(Gamma, s, Delta);
}

double magnetic_transfer_efficiency(double mot_gradient,
                                    double mag_gradient) {
    /* Mode-matching efficiency depends on trap frequency ratio */
    double ratio = mag_gradient / mot_gradient;
    return 1.0 / (1.0 + 1.0/ratio);  /* simplistic model */
}

/* ================================================================
 * L7: Evaporation Model
 * ================================================================ */

double evaporation_final_temperature(double T_initial, double N_initial,
                                     double N_final, double eta_start,
                                     double eta_end) {
    /* Simple scaling: T_final / T_initial = (N_final / N_initial)^(α) */
    double eta_avg = 0.5 * (eta_start + eta_end);
    double alpha = (eta_avg - 3.0) / 3.0;
    return T_initial * pow(N_final / N_initial, alpha);
}

int check_bec_transition(double N, double T, double omega_bar) {
    double Tc = bec_critical_temperature_harmonic(omega_bar, N);
    return (T < Tc) ? 1 : 0;
}

double atom_number_shot_noise(double N, double detection_efficiency) {
    return sqrt(N / detection_efficiency);
}

/* ================================================================
 * L7: Feshbach Sweep
 * ================================================================ */

double landau_zener_conversion_efficiency(double Omega, double dB_dt,
                                          double delta_mu) {
    /* P_LZ = exp(-2π Ω² / (ℏ |dΔE/dt|)) */
    double dE_dt = delta_mu * CA_MU_B * dB_dt * 1e-4;  /* μ_B · dB/dt [J/s] */
    double arg = 2.0 * CA_PI * Omega * Omega / (CA_HBAR * fabs(dE_dt));
    return 1.0 - exp(-arg);
}

void feshbach_sweep_simulate(FeshbachSweep *sweep, double N_initial) {
    double dB_dt = sweep->sweep_rate;
    double delta_mu = 2.0 * CA_MU_B;  /* ~2μ_B typical */
    double Omega = CA_HBAR * sqrt(1e6);  /* Rabi coupling estimate */

    sweep->conversion_efficiency = landau_zener_conversion_efficiency(
        Omega, dB_dt, delta_mu);
    sweep->molecule_number = N_initial * sweep->conversion_efficiency;
}

/* ================================================================
 * L7: Bragg Spectroscopy
 * ================================================================ */

double bragg_resonance_frequency_free(double k, double m) {
    return CA_HBAR * k * k / (2.0 * m);
}

double bragg_resonance_frequency_bogoliubov(double k, double n,
                                            double g, double m) {
    return bogoliubov_spectrum(k, n, g, m) / CA_HBAR;
}

double static_structure_factor_phonon(double k, double n, double g,
                                      double m) {
    /* S(k) = ℏ k² / (2m ω_k) in the phonon regime (kξ ≪ 1) */
    double e_kin = CA_HBAR * CA_HBAR * k * k / (2.0 * m);
    double omega_k = bogoliubov_spectrum(k, n, g, m) / CA_HBAR;
    if (omega_k < 1e-20) return 0.0;
    return e_kin / (CA_HBAR * omega_k);
}
