/**
 * spectroscopy_core.h ? Core definitions and fundamental laws of spectroscopy
 *
 * Covers: L1 (Definitions), L2 (Core Concepts), L4 (Fundamental Laws)
 *
 * Reference: Bernath "Spectra of Atoms and Molecules" (4th ed, 2020)
 *            Hollas "Modern Spectroscopy" (5th ed)
 *            MIT 8.421 "Atomic and Optical Physics I"
 *
 * Physical constants: CODATA 2018 values
 */

#ifndef SPECTROSCOPY_CORE_H
#define SPECTROSCOPY_CORE_H

#include <stddef.h>
/* NOTE: Do NOT include <complex.h> here — it #defines I = _Complex_I,
   conflicting with variable name I for intensity. Use _Complex double
   for types; .c files include <complex.h> for creal()/cimag()/I. */

/* ============================================================
 * Physical Constants (CODATA 2018)
 * ============================================================ */
#define SPEC_C_LIGHT       299792458.0
#define SPEC_H_PLANCK      6.62607015e-34
#define SPEC_HBAR           1.054571817e-34
#define SPEC_K_B           1.380649e-23
#define SPEC_EPSILON_0     8.8541878128e-12
#define SPEC_MU_B           9.2740100783e-24
#define SPEC_MU_N           5.0507837461e-27
#define SPEC_E_CHARGE       1.602176634e-19
#define SPEC_M_E            9.1093837015e-31
#define SPEC_M_P            1.67262192369e-27
#define SPEC_A0             5.29177210903e-11
#define SPEC_ALPHA          7.2973525693e-3

/* ============================================================
 * L1: Core Data Structures
 * ============================================================ */

/** SpectralLine ? single transition line with Einstein coefficients */
typedef struct {
    double lambda0;
    double nu0;
    double sigma0;
    double A_coeff;
    double B12, B21;
    double f_osc;
    double S_line;
    int    g_lower, g_upper;
    double Gamma;
    double tau;
} SpectralLine;

/** SpectralProfile ? broadened line shape parameters */
typedef struct {
    double nu_center;
    double Gamma_nat;
    double Gamma_coll;
    double sigma_dopp;
    double voigt_a;
    double amplitude;
} SpectralProfile;

/** AbsorptionSample ? Beer-Lambert absorption parameters */
typedef struct {
    double I0;
    double epsilon;
    double c_molar;
    double l_path;
    double OD;
    double T;
} AbsorptionSample;

/** TwoLevelAtom ? two-level system for Rabi / optical Bloch */
typedef struct {
    double E_g, E_e;
    double omega_0;
    double Omega_R;
    double Gamma;
    double gamma_deph;
    double rho_gg, rho_ee;
    _Complex double rho_ge;
} TwoLevelAtom;

/** MolecularVibMode ? vibrational normal mode */
typedef struct {
    double omega_e;
    double nu_e_cm1;
    double omega_xe;
    double D_e, D0;
    double reduced_mass;
    double k_force;
    double Re;
} MolecularVibMode;

/** RotorConstants ? rigid / non-rigid rotor */
typedef struct {
    double B_e;
    double B_e_cm1;
    double D_cent;
    double I_moment;
    int    symmetry;
    double bond_length;
} RotorConstants;

/** FluorescenceDecay ? fluorescence / phosphorescence kinetics */
typedef struct {
    double tau_f;
    double k_r, k_nr;
    double Phi_f;
    double tau_p;
    double k_isc;
    double I_0;
} FluorescenceDecay;

/* ============================================================
 * L4: Fundamental Laws ? Core Spectroscopic Formulas
 * ============================================================ */

/* Beer-Lambert Law (Bouguer 1729, Lambert 1760, Beer 1852) */
double beer_lambert_intensity(double I0, double epsilon, double c, double l);
double beer_lambert_intensity_natural(double I0, double sigma, double N, double l);
double absorbance(double epsilon, double c, double l);
double absorbance_from_intensity(double I0, double I_meas);
double transmittance(double A);
double optical_depth(double sigma, double N, double l);

/* Einstein Relations (1917) */
double einstein_A_from_B(double B21, double nu);
double einstein_B21_from_B12(double B12, int g1, int g2);
double einstein_B_from_A(double A21, double nu);

/* Oscillator Strength (Ladenburg 1921, TRK sum rule) */
double oscillator_strength_from_B12(double B12, double nu, int g1);
double oscillator_strength_from_A21(double A21, double nu, int g1);
double oscillator_strength_from_line_strength(double S_line, double nu, int g1);

/* Line Strength and Transition Dipole */
double line_strength_from_dipole(double mu_fi);
double transition_rate_dipole(double S_line, double omega, double rho_rad);

/* Einstein Rate Equations */
double einstein_steady_state_ratio(double rho_nu, double B12, double B21, double A21);
double saturation_intensity(double nu, double A21, double B12);

/* Blackbody Spectral Energy Density (Planck 1900) */
double blackbody_spectral_radiance(double nu, double T);
double blackbody_spectral_radiance_wavelength(double lambda, double T);

#endif /* SPECTROSCOPY_CORE_H */
