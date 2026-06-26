/**
 * experiment.h — Cold Atom Experiment Simulation
 *
 * Structures for simulating complete cold atom experimental
 * sequences: laser cooling, trapping, evaporative cooling,
 * and detection.
 *
 * Reference: Ketterle, Durfee, Stamper-Kurn, "Making, probing
 *            and understanding Bose-Einstein condensates" (1999)
 */

#ifndef EXPERIMENT_H
#define EXPERIMENT_H

#include "cold_atom.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L7: Experimental Sequence
 * ================================================================ */

/** Stages of a cold atom experiment */
typedef enum {
    STAGE_MOT_LOADING = 0,    /** MOT loading from background vapor       */
    STAGE_MOT_COMPRESSION,    /** Compressed MOT phase                     */
    STAGE_OPTICAL_MOLASSES,   /** Sub-Doppler cooling in optical molasses  */
    STAGE_MAGNETIC_TRANSFER,  /** Transfer from MOT to magnetic trap       */
    STAGE_EVAPORATIVE_COOLING,/** RF-induced evaporative cooling            */
    STAGE_BEC_PRODUCTION,     /** BEC formation and hold                   */
    STAGE_TOF_EXPANSION,      /** Time-of-flight expansion for imaging     */
    STAGE_IMAGING,            /** Absorption/fluorescence imaging          */
    NUM_STAGES
} ExperimentStage;

typedef struct {
    ExperimentStage stage;
    double duration;          /** Stage duration [s]                       */
    double atom_number;       /** Atom number after stage                  */
    double temperature;       /** Temperature after stage [K]              */
    double PSD;               /** Phase-space density after stage          */
    double trap_freq;         /** Mean trap frequency [rad/s]              */
    double efficiency;        /** Transfer/evaporation efficiency          */
} ExperimentSnapshot;

/** Experiment parameters */
typedef struct {
    /* MOT parameters */
    double mot_beam_power;        /** Per beam [W]                         */
    double mot_beam_diameter;     /** Beam 1/e² diameter [m]               */
    double mot_detuning;          /** Detuning [Γ]                         */
    double mot_gradient;          /** Magnetic field gradient [T/m]        */
    double mot_loading_time;      /** Loading duration [s]                 */
    double background_pressure;   /** Vacuum chamber pressure [Torr]       */

    /* Magnetic trap */
    double mag_gradient;          /** Quadrupole gradient [T/m]            */
    double mag_bias;              /** Bias field for IP trap [T]           */
    char   mag_trap_type;         /** 'q' = quadrupole, 'i' = Ioffe-Pritchard */

    /* Evaporation */
    double rf_start_freq;         /** RF knife start frequency [Hz]        */
    double rf_end_freq;           /** RF knife end frequency [Hz]          */
    double evaporation_time;      /** Evaporation ramp duration [s]        */

    /* Optical dipole trap */
    double odt_power;             /** ODT laser power [W]                  */
    double odt_waist;             /** ODT beam waist [m]                   */
    double odt_wavelength;        /** ODT laser wavelength [m]             */
} ExperimentConfig;

/** Initialize a typical Rb-87 BEC experiment configuration */
void experiment_config_default_Rb87(ExperimentConfig *cfg);

/** Simulate the full experimental sequence */
void experiment_simulate_sequence(const ExperimentConfig *cfg,
                                  ExperimentSnapshot *snapshots,
                                  int *n_stages);

/** Estimate final atom number after MOT loading */
double mot_loading_atom_number(double loading_time, double pressure,
                               double beam_diameter, double gradient);

/** Estimate temperature after optical molasses */
double molasses_final_temperature(double detuning, double intensity,
                                  double Gamma);

/** Estimate atom number after magnetic transfer */
double magnetic_transfer_efficiency(double mot_gradient,
                                    double mag_gradient);

/** Estimate final temperature after RF evaporation */
double evaporation_final_temperature(double T_initial, double N_initial,
                                     double N_final, double eta_start,
                                     double eta_end);

/** Estimate BEC transition point during evaporation */
int check_bec_transition(double N, double T, double omega_bar);

/** Shot-noise limited atom number measurement precision */
double atom_number_shot_noise(double N, double detection_efficiency);

/* ================================================================
 * L7: Feshbach Field Sweep (for molecule production)
 * ================================================================ */

typedef struct {
    double B_start;           /** Initial magnetic field [G]              */
    double B_end;             /** Final magnetic field [G]                */
    double sweep_rate;        /** dB/dt [G/s]                             */
    double B0;                /** Feshbach resonance position [G]         */
    double Delta;             /** Resonance width [G]                     */
    double conversion_efficiency;/** Atom → molecule conversion fraction   */
    double molecule_number;   /** Final molecule number                   */
} FeshbachSweep;

/** Estimate molecule conversion efficiency from Landau-Zener:
 *  η = 1 - exp(-2π Ω² / (ℏ |dB/dt| δμ))
 */
double landau_zener_conversion_efficiency(double Omega, double dB_dt,
                                          double delta_mu);

/** Simulate a Feshbach sweep */
void feshbach_sweep_simulate(FeshbachSweep *sweep, double N_initial);

/* ================================================================
 * L7: Bragg Spectroscopy
 * ================================================================ */

typedef struct {
    double k_bragg;           /** Bragg wavevector [rad/m]                */
    double omega;             /** Frequency difference between beams [rad/s] */
    double pulse_duration;    /** Bragg pulse duration [s]                 */
    double momentum_transfer; /** Imparted momentum [kg·m/s]               */
    double excitation_fraction;/** Fraction of atoms excited               */
} BraggSpectroscopy;

/** Bragg resonance condition:
 *  ω_res = ℏ k² / (2m)  (free particle)
 *  ω_res = √((ℏk²/2m)(ℏk²/2m + 2gn)) (Bogoliubov, phonon regime)
 */
double bragg_resonance_frequency_free(double k, double m);
double bragg_resonance_frequency_bogoliubov(double k, double n,
                                            double g, double m);

/** Static structure factor from Bragg spectroscopy:
 *  S(k) = ⟨ρ_k ρ_{-k}⟩ / N
 *  Measured via energy deposited by Bragg pulse.
 */
double static_structure_factor_phonon(double k, double n, double g,
                                      double m);

#ifdef __cplusplus
}
#endif

#endif /* EXPERIMENT_H */
