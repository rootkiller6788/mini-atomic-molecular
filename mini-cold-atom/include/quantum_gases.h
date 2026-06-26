/**
 * quantum_gases.h — Quantum Gas Structures and Types
 *
 * Provides additional data types for BEC, Fermi gases,
 * and quantum mixture simulations.
 *
 * Reference: Pethick & Smith (2008), Ch. 12-16
 */

#ifndef QUANTUM_GASES_H
#define QUANTUM_GASES_H

#include "cold_atom.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================
 * L1: BEC State Descriptor
 * ================================================================ */

typedef struct {
    double M;                 /** Total mass [kg]                         */
    double mu;                /** Chemical potential [J]                  */
    double n_peak;            /** Peak density [m⁻³]                      */
    double Rx, Ry, Rz;        /** Thomas-Fermi radii [m]                  */
    double omega_x;           /** Trap frequency x [rad/s]                */
    double omega_y;           /** Trap frequency y [rad/s]                */
    double omega_z;           /** Trap frequency z [rad/s]                */
    double omega_bar;         /** Geometric mean trap frequency [rad/s]   */
    double a_ho;              /** Harmonic oscillator length [m]          */
    double a_scat;            /** s-wave scattering length [m]            */
    double g;                 /** Interaction parameter g = 4πℏ²a/m [J·m³] */
    double T;                 /** Temperature [K]                         */
    double Tc;                /** Critical temperature [K]                */
    double N_total;           /** Total atom number                      */
    double N_condensate;      /** Condensate atom number                 */
    double condensate_fraction; /** N₀/N                                  */
    double PSD;               /** Phase-space density                    */
} BECState;

/** Initialize BEC state from trap and atom parameters */
void bec_state_init(BECState *bec, double N, double a_scat, double m,
                    double omega_x, double omega_y, double omega_z,
                    double T);

/** Print BEC state summary */
void bec_state_print(const BECState *bec);

/* ================================================================
 * L1: Fermi Gas Descriptor
 * ================================================================ */

typedef struct {
    double N;                 /** Atom number per spin state             */
    double m;                 /** Atomic mass [kg]                        */
    double omega_x, omega_y, omega_z;  /** Trap frequencies [rad/s]       */
    double omega_bar;         /** Geometric mean frequency [rad/s]        */
    double E_F;               /** Fermi energy [J]                        */
    double T_F;               /** Fermi temperature [K]                   */
    double k_F;               /** Fermi wavevector [m⁻¹]                  */
    double T;                 /** Temperature [K]                         */
    double T_over_TF;         /** Reduced temperature T/T_F              */
    double a_scat;            /** s-wave scattering length [m]            */
    int    spin;              /** 1/2 for fermions                         */
} FermiGasState;

/** Initialize a degenerate Fermi gas in a harmonic trap */
void fermi_gas_init(FermiGasState *fg, double N, double m,
                    double omega_x, double omega_y, double omega_z,
                    double T);

/** Fermi energy for N non-interacting fermions in harmonic trap:
 *  E_F = ℏ ω̄ (6N)^(1/3)  (for spin-1/2, each state doubly occupied)
 */
double fermi_energy_harmonic(double N, double omega_bar);

/** Fermi temperature: T_F = E_F / k_B */
double fermi_temperature_harmonic(double N, double omega_bar);

/** Density of states at Fermi surface in harmonic trap:
 *  g(E_F) = E_F² / (2 ℏ³ ω̄³)
 */
double dos_fermi_surface(double E_F, double omega_bar);

/* ================================================================
 * L1: BEC-BCS Crossover Parameter
 * ================================================================ */

typedef struct {
    double a_scat;            /** Scattering length [m]                   */
    double k_F;               /** Fermi wavevector [m⁻¹]                  */
    double one_over_kFa;      /** Interaction parameter 1/(k_F a)        */
    double Tc_over_TF;        /** Critical temperature T_c/T_F           */
    double gap;               /** Pairing gap Δ/E_F                       */
    double mu;                /** Chemical potential μ/E_F                */
    char   regime;            /** 'B': BEC, 'U': Unitary, 'S': BCS       */
} BECBCSCrossover;

/** Determine crossover regime from 1/(k_F a):
 *  1/(k_F a) >  1: BEC regime (tightly bound molecules)
 *  |1/(k_F a)| < 1: Unitary regime
 *  1/(k_F a) < -1: BCS regime (weakly paired fermions)
 */
void crossover_regime(BECBCSCrossover *cs);

/** Estimate T_c in the BEC-BCS crossover using Nozières-Schmitt-Rink:
 *  interpolates between BEC T_c (Bose condensation of molecules)
 *  and BCS T_c (pair condensation).
 */
double crossover_critical_temperature(double kF, double a_scat);

/* ================================================================
 * L2: Quantum Mixtures (Bose-Bose, Bose-Fermi, Fermi-Fermi)
 * ================================================================ */

typedef struct {
    BECState    bec1;
    BECState    bec2;
    double      a_12;          /** Inter-species scattering length [m]    */
    double      g_12;          /** Inter-species coupling [J·m³]         */
    double      miscibility;   /** Δ = g₁₁g₂₂ - g₁₂² (Δ > 0 → miscible) */
} BoseBoseMixture;

/** Miscibility condition for binary BEC:
 *
 *  Δ = g₁₁ g₂₂ - g₁₂² > 0 → miscible (overlapping) ✓
 *  Δ < 0 → immiscible (phase-separated) ✗
 *
 *  Reference: Ho & Shenoy, PRL 77, 3276 (1996)
 */
int bose_bose_miscibility(const BECState *bec1, const BECState *bec2,
                          double a_12);

/** Interface tension between immiscible BECs:
 *  σ = 2 √(ħ²/2m) n³/² √(|Δ|/g²) (approximate)
 */
double bose_bose_interface_tension(const BECState *bec1,
                                   const BECState *bec2, double a_12);

/* ================================================================
 * L7: Atom Interferometry Structures
 * ================================================================ */

typedef struct {
    double k_eff;             /** Effective wavevector 2k [rad/m]         */
    double T_pulse;           /** π/2 pulse duration [s]                  */
    double T_evolution;       /** Free evolution time [s]                 */
    double phase_shift;       /** Measured phase shift [rad]              */
    double sensitivity;       /** Phase sensitivity [rad/√Hz]             */
    double acceleration;      /** Measured acceleration [m/s²]            */
    double rotation_rate;     /** Measured rotation rate [rad/s]          */
} AtomInterferometer;

/** Ramsey-Bordé interferometer phase shift from acceleration:
 *  Δφ = k_eff · a · T²
 */
double ramsey_borde_phase(double k_eff, double a, double T);

/** Sagnac phase from rotation:
 *  Δφ = (4π m A / h) Ω  where A is the enclosed area
 */
double sagnac_phase(double m, double A, double Omega);

/** Shot-noise limited sensitivity of atom interferometer:
 *  δa = 1 / (k_eff · T² · √N · √(1/T_cycle))
 */
double interferometer_acceleration_sensitivity(double k_eff, double T,
                                                double N_atoms,
                                                double T_cycle);

/* ================================================================
 * L8: Spinor BEC
 * ================================================================ */

/** Spin-1 BEC order parameter:
 *
 *  ψ = √n ζ,  where ζ = (ζ_+, ζ₀, ζ_-)^T  is a normalized spinor.
 *
 *  Energy functional:
 *    E = ∫ [ℏ²/2m |∇ψ_m|² + V n + (c₀/2)n² + (c₂/2)n²|⟨F⟩|²] d³r
 *
 *  FM (ferromagnetic): c₂ < 0 → ⟨F⟩ = 1
 *  AF (anti-ferromagnetic / polar): c₂ > 0 → ⟨F⟩ = 0
 */

typedef struct {
    double complex zeta_p;    /** ζ_+  (m_F = +1)                         */
    double complex zeta_0;    /** ζ₀   (m_F =  0)                         */
    double complex zeta_m;    /** ζ_⁻  (m_F = -1)                         */
} SpinorZeta;

/** Normalize spinor: |ζ_+|² + |ζ₀|² + |ζ_⁻|² = 1 */
void spinor_normalize(SpinorZeta *zeta);

/** Magnetization vector from spinor:
 *  F_x = √2 Re(ζ_+* ζ_0 + ζ_0* ζ_-)
 *  F_y = √2 Im(ζ_+* ζ_0 + ζ_0* ζ_-)
 *  F_z = |ζ_+|² - |ζ_-|²
 */
void spinor_magnetization(const SpinorZeta *zeta,
                          double *Fx, double *Fy, double *Fz);

/** Ferromagnetic ground state: ζ = (1, 0, 0) → ⟨F⟩ = +1 */
void spinor_ferromagnetic_state(SpinorZeta *zeta, double theta, double phi);

/** Polar (anti-ferromagnetic) ground state: ζ = (0, 1, 0) → ⟨F⟩ = 0 */
void spinor_polar_state(SpinorZeta *zeta);

#ifdef __cplusplus
}
#endif

#endif /* QUANTUM_GASES_H */
