/**
 * @file atomic_fine_hyperfine.c
 * @brief Fine Structure and Hyperfine Structure of Atomic Energy Levels
 *
 * Implements the three relativistic corrections composing the fine structure
 * (spin-orbit coupling, relativistic mass-velocity, Darwin contact term),
 * the Lamb shift from QED, and the magnetic dipole + electric quadrupole
 * hyperfine interaction with the nucleus.
 *
 * Knowledge Points Implemented:
 *   L1 - Fine-structure constant α and its significance
 *   L2 - Spin-orbit coupling mechanism (Thomas precession)
 *   L2 - Hyperfine interaction (Fermi contact + quadrupole)
 *   L4 - Dirac equation → Pauli approximation → fine-structure formula
 *   L4 - Fermi contact term for hyperfine A coefficient
 *   L6 - Alkali doublet splitting (e.g., Na D lines)
 *   L6 - Hydrogen 21 cm line from hyperfine transition
 *   L8 - Lamb shift (QED vacuum polarization + electron self-energy)
 *
 * References:
 *   - Bethe & Salpeter, "Quantum Mechanics of One- and Two-Electron Atoms", §14-22
 *   - C. J. Foot, "Atomic Physics", Ch. 2 (Fine structure), Ch. 5 (Hyperfine)
 *   - H. A. Bethe, "The Electromagnetic Shift of Energy Levels", Phys. Rev. 72, 339 (1947)
 *   - W. E. Lamb & R. C. Retherford, Phys. Rev. 72, 241 (1947)
 */

#include "atomic_structure.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * L4: Spin-Orbit Coupling
 * ============================================================================ */

/**
 * Spin-orbit coupling constant ζ_{nl} for hydrogenic ions.
 *
 * From the Pauli equation (non-relativistic limit of Dirac equation):
 *
 * H_SO = (ħ²/(2m²c²))·(1/r)·dV/dr ·(L·S)
 *      = ζ(r)·(L·S)/ħ²
 *
 * For Coulomb potential V = -Ze²/(4πε₀r): dV/dr = Ze²/(4πε₀r²)
 *
 * Expectation value ⟨1/r³⟩ = Z³/[a₀³·n³·l(l+1/2)(l+1)]
 *
 * Thus: ζ_{nl} = (α²·Z⁴)/(2·n³)·[1/(l·(l+1/2)·(l+1))]·E_h   (l > 0)
 *
 * For l = 0: spin-orbit vanishes identically because L=0.
 */
double as_spin_orbit_constant(int Z, int n, int l)
{
    if (Z < 1 || n < 1 || l < 1) return 0.0;
    if (l >= n) return 0.0;

    double alpha2 = AS_ALPHA_FS * AS_ALPHA_FS;
    double n3 = (double)(n * n) * n;
    double l_term = l * (l + 0.5) * (l + 1.0);

    return alpha2 * pow((double)Z, 4.0) / (2.0 * n3 * l_term) * AS_RY_EV * 2.0;
    /* Factor 2: E_h = 2·R_y (Hartree = 2*Rydberg) converted to eV */
}

/**
 * Spin-orbit energy shift for given j.
 *
 * L·S = [j(j+1) - l(l+1) - s(s+1)]/2   (with s = 1/2)
 *
 * So: ΔE_SO = (ζ_{nl}/2)·[j(j+1) - l(l+1) - 3/4]
 *
 * For l > 0:
 *   j = l + 1/2:  ΔE = ζ_{nl}·l/2
 *   j = l - 1/2:  ΔE = -ζ_{nl}·(l+1)/2
 *
 * The energy difference (doublet splitting):
 *   ΔE(j=l+1/2) - ΔE(j=l-1/2) = ζ_{nl}·(l + 1/2)
 *
 * Note: j is passed as double (0.5, 1.5, 2.5, ...). Use two_j for exactness.
 */
double as_spin_orbit_shift(double zeta, int l, double two_j)
{
    if (l < 0 || fabs(zeta) < 1e-30) return 0.0;

    double j = two_j / 2.0;
    double ll1 = l * (l + 1.0);
    double ss1 = 0.75;  /* s(s+1) for s = 1/2 */
    double jj1 = j * (j + 1.0);

    return (zeta / 2.0) * (jj1 - ll1 - ss1);
}

/* ============================================================================
 * L4: Relativistic Mass-Velocity Correction
 * ============================================================================ */

/**
 * Relativistic kinetic energy correction from expansion of √(p²c² + m²c⁴).
 *
 * H_rel = -p⁴/(8m³c²)
 *
 * For hydrogenic states (using virial theorem ⟨p²⟩ = 2·|E_n|):
 *
 * ΔE_rel = -(Zα)²·E_n / n² · [4n/(l+1/2) - 3]
 *        = -(Z⁴α²)/(2n⁴)·[n/(l+1/2) - 3/4]·E_h  (in Hartree)
 *
 * Converting to eV: multiply by 27.2114.
 *
 * This correction is always negative and increases in magnitude
 * for small n and small l.
 */
double as_relativistic_correction(int Z, int n, int l)
{
    if (Z < 1 || n < 1 || l < 0 || l >= n) return 0.0;

    double alpha2 = AS_ALPHA_FS * AS_ALPHA_FS;
    double Z4 = pow((double)Z, 4.0);
    double n3 = (double)n * n * n;
    double l_half = l + 0.5;

    /* Formula: ΔE_rel = -(Z⁴α²·E_h)/(2n³)·[1/(l+1/2) - 3/(4n)] */
    double bracket = 1.0 / l_half - 0.75 / n;
    return -AS_RY_EV * 2.0 * Z4 * alpha2 / (2.0 * n3) * bracket;
}

/* ============================================================================
 * L4: Darwin Term (s-state Contact Interaction)
 * ============================================================================ */

/**
 * Darwin term from the Zitterbewegung of the electron.
 *
 * H_Darwin = (ħ²/(8m²c²))·∇²V = (ħ²/(8m²c²))·(Ze²/ε₀)·δ(r)
 *
 * For hydrogenic Coulomb potential, the expectation value is:
 *
 * ΔE_Darwin = (ħ²/(8m²c²))·4πZe²/(4πε₀)·|ψ_{n0}(0)|²
 *           = δ_{l,0}·Z⁴α²·E_h/(2n³)
 *
 * This only affects s-states (l=0) where the electron probability density
 * at the nucleus is non-zero: |ψ_{n0}(0)|² = Z³/(πa₀³n³)
 */
double as_darwin_correction(int Z, int n, int l)
{
    if (Z < 1 || n < 1 || l != 0) return 0.0;
    if (l >= n) return 0.0;

    double alpha2 = AS_ALPHA_FS * AS_ALPHA_FS;
    double Z4 = pow((double)Z, 4.0);
    double n3 = (double)n * n * n;

    /* ΔE_Darwin = Z⁴α²·E_h / (2n³) = Z⁴α²·2Ry / (2n³) in eV */
    return Z4 * alpha2 * AS_RY_EV / n3;
}

/* ============================================================================
 * L4+L6: Complete Fine-Structure Calculation
 * ============================================================================ */

/**
 * Compute all fine-structure contributions for a hydrogenic state.
 *
 * The fine-structure formula (Dirac energy expanded to order α²):
 *
 * E_{nj} = E_n·{1 + (Zα)²/n·[1/(j+1/2) - 3/(4n)]}
 *
 * where E_n = -Z²·R_y/n² is the non-relativistic energy.
 *
 * The three terms (spin-orbit, relativistic mass correction, Darwin)
 * sum to exactly this expression — a non-trivial cancellation.
 *
 * For a given n, all states with same j are degenerate in the Dirac
 * solution (e.g., 2s_{1/2} and 2p_{1/2} have the same Dirac energy).
 * The Lamb shift breaks this degeneracy.
 */
as_fine_structure *as_fine_structure_compute(int Z, int n, int l, double two_j)
{
    as_fine_structure *fs = (as_fine_structure *)malloc(sizeof(as_fine_structure));
    if (!fs) return NULL;

    memset(fs, 0, sizeof(as_fine_structure));

    double zeta = as_spin_orbit_constant(Z, n, l);
    fs->spin_orbit    = as_spin_orbit_shift(zeta, l, two_j);
    fs->relativistic  = as_relativistic_correction(Z, n, l);
    fs->darwin        = as_darwin_correction(Z, n, l);
    fs->total_fs      = fs->spin_orbit + fs->relativistic + fs->darwin;
    fs->lamb_shift    = as_lamb_shift_estimate(n, l, two_j);

    return fs;
}

void as_fine_structure_free(as_fine_structure *fs)
{
    free(fs);
}

/* ============================================================================
 * L8: Lamb Shift Estimate
 * ============================================================================ */

/**
 * Lamb shift — the energy difference between 2s_{1/2} and 2p_{1/2} in hydrogen.
 *
 * Experimental value: L(2s_{1/2} - 2p_{1/2}) ≈ 1057.845 MHz ≈ 4.37489×10⁻⁶ eV
 *
 * Theoretical origin (Bethe 1947):
 * 1. Electron self-energy (dominant)
 * 2. Vacuum polarization (Uehling potential)
 * 3. Finite nuclear size effect
 *
 * The shift scales approximately as:
 *   ΔE_Lamb(n, l=0) ∝ Z⁴/n³ · [ln(1/Zα) + ...]
 *
 * For n=2 hydrogen: ~1058 MHz (≈ 4.37 μeV or 0.0353 cm⁻¹)
 */
double as_lamb_shift_estimate(int n, int l, double two_j)
{
    (void)two_j;  /* Lamb shift is l-dependent, weakly j-dependent */

    if (n < 1) return 0.0;
    if (l > 0) return 0.0;  /* Non-s-states: Lamb shift is much smaller */

    /* Scale from measured n=2 value: ∝ 1/n³ for s-states */
    double n2_lamb = 4.37489e-6;  /* eV for hydrogen n=2, l=0 */
    return n2_lamb * 8.0 / ((double)n * n * n);
}

/* ============================================================================
 * L4: Hyperfine Structure — Fermi Contact Interaction
 * ============================================================================ */

/**
 * Hyperfine A coefficient from the Fermi contact term.
 *
 * For an s-electron in a hydrogenic atom:
 *
 * A = (8π/3)·(μ₀/(4π))·g_I·μ_N·g_S·μ_B·|ψ(0)|²/(I·J)
 *
 * where |ψ_{ns}(0)|² = Z³/(π·a₀³·n³)
 *
 * Simplifying (for hydrogen-like ions, J = 1/2):
 *
 * A = (8/3)·g_I·(m_e/m_p)·α²·R_y·Z³/n³ / (I·J)
 *
 * For hydrogen-1 ground state (Z=1, n=1, I=1/2, J=1/2):
 *   A_hfs = (8/3)·g_p·(m_e/m_p)·α²·R_y ≈ 1420.405751766 MHz
 *
 * This is the famous 21 cm line used in radio astronomy.
 */
double as_hyperfine_A_fermi_contact(int Z, int n, double g_I, double I, double J)
{
    if (Z < 1 || n < 1 || I < 0.5 || J < 0.5) return 0.0;

    double Z3 = (double)(Z * Z) * Z;
    double n3 = (double)(n * n) * n;

    /* A ∝ g_I·(m_e/m_p)·α²·R_y·Z³/n³ */
    /* Convert to MHz: R_y = 3.28984×10¹⁵ Hz → 3.28984×10⁹ MHz */
    double R_y_MHz = 3.2898419602508e9;  /* Rydberg frequency in MHz */
    double alpha2 = AS_ALPHA_FS * AS_ALPHA_FS;
    double me_mp = AS_M_E / AS_M_P;

    /* Full formula: A = (8/3)·g_I·(m_e/m_p)·α²·R_y·Z³/(n³·I·J) */
    /* The factor (8/3) ≈ 2.66667 */
    return (8.0 / 3.0) * g_I * me_mp * alpha2 * R_y_MHz * Z3
           / (n3 * I * J);
}

/* ============================================================================
 * L4: Hyperfine Energy Shift
 * ============================================================================ */

/**
 * Hyperfine energy shift (magnetic dipole + electric quadrupole).
 *
 * For total angular momentum F = I + J:
 *
 * ΔE_F = (A/2)·K + B·[3K(K+1)/4 - I(I+1)J(J+1)]
 *        / [2I(2I-1)J(2J-1)]
 *
 * where K = F(F+1) - I(I+1) - J(J+1)
 *
 * The A term gives the hyperfine splitting pattern;
 * the B term is non-zero only for I ≥ 1, J ≥ 1 (electric quadrupole).
 *
 * Interval rule (B=0): ΔE_F - ΔE_{F-1} = A·F
 */
double as_hyperfine_energy_shift(double A_hfs, double B_hfs,
                                  double I, double J, double F)
{
    /* Check bounds: |I-J| ≤ F ≤ I+J */
    if (F < fabs(I - J) - 0.01 || F > I + J + 0.01) return 0.0;

    double K = F * (F + 1.0) - I * (I + 1.0) - J * (J + 1.0);
    double E_A = (A_hfs / 2.0) * K;

    double E_B = 0.0;
    if (fabs(B_hfs) > 1e-20 && I > 0.5 && J > 0.5) {
        double num = 0.75 * K * (K + 1.0) - I * (I + 1.0) * J * (J + 1.0);
        double den = 2.0 * I * (2.0 * I - 1.0) * J * (2.0 * J - 1.0);
        if (fabs(den) > 1e-20) E_B = B_hfs * num / den;
    }

    return E_A + E_B;
}

/**
 * Hyperfine interval rule: for pure magnetic dipole (B=0).
 *
 * ΔE(F) - ΔE(F-1) = A·F
 *
 * This simple linear progression allows unambiguous identification
 * of hyperfine quantum numbers from measured splittings.
 */
double as_hyperfine_interval_A(double A_hfs, double F)
{
    return A_hfs * F;
}

/* ============================================================================
 * L6: Alkali Doublet Splitting
 * ============================================================================ */

/**
 * Alkali doublet splitting (fine-structure splitting of ^2P term).
 *
 * For alkali atoms in the ground configuration ns²np¹:
 *   ^2P_{3/2} - ^2P_{1/2} = ζ_{np}·3/2
 *
 * where ζ_{np} is the spin-orbit constant for the valence p-electron.
 *
 * Examples (measured, cm⁻¹):
 *   Na 3p: 17.1963 cm⁻¹ (D1: 589.592 nm, D2: 588.995 nm)
 *   K  4p: 57.72 cm⁻¹
 *   Rb 5p: 237.60 cm⁻¹
 *   Cs 6p: 554.04 cm⁻¹
 *
 * Increasing doublet splitting with Z reflects Z⁴ scaling of ζ.
 */
double as_alkali_doublet_splitting_zeta(int n, double zeta_eff)
{
    return zeta_eff * 1.5;  /* ζ·(l+1/2) with l=1 */
}

/* ============================================================================
 * L7: Hydrogen 21 cm Line and Cs-133 Clock Transition
 * ============================================================================ */

/**
 * Hydrogen 21 cm hyperfine line frequency.
 *
 * Ground-state (1s) hydrogen: F=1 → F=0 hyperfine transition.
 * Standard value: 1420.405751766 MHz.
 *
 * In velocity units: 21.106114054 cm wavelength.
 *
 * This line is of fundamental importance in radio astronomy
 * for mapping neutral hydrogen in galaxies (HI region).
 * The spin-flip transition has an extremely long lifetime:
 *   A_{F=1→F=0} ≈ 2.87×10⁻¹⁵ s⁻¹  (τ ≈ 10⁷ years)
 * but is observable due to the vast amounts of interstellar hydrogen.
 */
double as_hydrogen_21cm_frequency(void)
{
    return 1420.405751766;  /* MHz */
}

/**
 * Cs-133 ground-state hyperfine clock frequency.
 *
 * The SI second is defined as exactly 9,192,631,770 periods
 * of the radiation corresponding to the transition between
 * the two hyperfine levels of the ground state of ¹³³Cs.
 *
 * F=4, m_F=0 → F=3, m_F=0 at 0 K, zero magnetic field.
 *
 * This is the most precisely measured quantity in physics
 * (fractional uncertainty < 10⁻¹⁶ before optical clock era).
 */
double as_cs133_clock_frequency(void)
{
    return 9192631770.0;  /* Hz */
}
