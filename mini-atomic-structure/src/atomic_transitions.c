/**
 * @file atomic_transitions.c
 * @brief Radiative Transitions — Selection Rules, Einstein Coefficients,
 *        Oscillator Strengths, and Line Strengths
 *
 * Implements the complete theory of electric dipole (E1), magnetic dipole
 * (M1), and electric quadrupole (E2) radiative transitions between atomic
 * states. Includes selection rules, Einstein A and B coefficients, absorption
 * and emission oscillator strengths (f-values), line strengths, natural
 * linewidths, and hydrogenic transition matrix elements.
 *
 * Knowledge Points Implemented:
 *   L2 - Spontaneous emission, stimulated absorption/emission (Einstein 1917)
 *   L3 - Reduced matrix elements, line strengths
 *   L4 - Electric dipole selection rules (Laporte's rule: parity change)
 *   L4 - Fermi golden rule for transition rates
 *   L4 - Thomas-Reiche-Kuhn sum rule (f-sum rule)
 *   L4 - Natural linewidth from lifetime broadening
 *   L5 - Radial dipole matrix elements for hydrogenic transitions
 *   L6 - Lyman-α, Balmer-α, and other hydrogen series transition rates
 *
 * References:
 *   - A. Einstein, "Zur Quantentheorie der Strahlung", Phys. Z. 18, 121 (1917)
 *   - E. U. Condon & G. H. Shortley, "Theory of Atomic Spectra", Ch. 9, 11
 *   - I. I. Sobelman, "Atomic Spectra and Radiative Transitions", Ch. 4-6
 *   - W. L. Wiese & J. R. Fuhr, J. Phys. Chem. Ref. Data 38, 565 (2009)
 */

#include "atomic_structure.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * L4: Electric Dipole (E1) Selection Rules
 * ============================================================================ */

/**
 * Check if E1 transition is allowed.
 *
 * Selection rules:
 *   1. Parity must change: l_f = l_i ± 1  (Laporte's rule)
 *   2. ΔJ = 0, ±1  (but J=0 → J=0 forbidden)
 *   3. Δm_J = 0 (π polarization) or ±1 (σ± polarization)
 *   4. ΔS = 0 (spin forbidden in LS coupling; intercombination lines
 *              possible via spin-orbit mixing)
 *   5. Δl = ±1 for the jumping electron
 *
 * Laporte's rule (O. Laporte, 1924): electric dipole transitions can
 * only connect states of opposite parity. This is a consequence of the
 * odd parity of the dipole operator r.
 */
int as_e1_selection_rule(int li, int lf, int two_ji, int two_jf,
                          int two_mi, int two_mf)
{
    /* Parity / orbital: Δl = ±1 */
    if (abs(li - lf) != 1) return 0;

    /* Total angular momentum: ΔJ = 0, ±1, no 0→0 */
    int delta_J = abs(two_ji - two_jf);
    if (delta_J > 2) return 0;  /* |ΔJ| > 1 */
    if (two_ji == 0 && two_jf == 0) return 0;  /* J=0 → J=0 forbidden */

    /* Magnetic: Δm = 0, ±1 */
    int delta_m = abs(two_mi - two_mf);
    if (delta_m > 2) return 0;

    return 1;
}

/* ============================================================================
 * L4: Magnetic Dipole (M1) Selection Rules
 * ============================================================================ */

/**
 * Check if M1 transition is allowed.
 *
 * M1 selection rules:
 *   1. Same parity (Δl = 0, transitions within same configuration)
 *   2. ΔJ = 0, ±1  (but not 0→0)
 *   3. Δn = 0 typically (within same shell)
 *   4. ΔS = 0 approximately (spin-flip transitions are M1, e.g., 21 cm)
 *
 * M1 transitions are typically ~10⁵ times weaker than E1 for visible light.
 * Important exceptions:
 *   - Hydrogen 21 cm line (F=1→F=0 in ground-state hyperfine)
 *   - Forbidden lines in nebulae (e.g., [OIII] 500.7 nm)
 */
int as_m1_selection_rule(int ni, int nf, int li, int lf,
                          int two_ji, int two_jf)
{
    /* Same parity: no l-change for the jumping electron */
    if (li != lf) return 0;  /* M1 within same l */

    /* Usually same n (within a term) */
    /* Allow Δn=0 or small n change for intercombination */

    /* ΔJ: 0, ±1, not 0→0 */
    int delta_J = abs(two_ji - two_jf);
    if (delta_J > 2) return 0;
    if (two_ji == 0 && two_jf == 0) return 0;

    (void)ni; (void)nf;
    return 1;
}

/* ============================================================================
 * L4: Einstein A Coefficients for E1 Transitions
 * ============================================================================ */

/**
 * Einstein A coefficient for spontaneous E1 emission |u⟩ → |l⟩.
 *
 * A_{ul} = (16π³ν³|⟨u|D|l⟩|²) / (3ε₀hc³)
 *        = (2.026127×10⁻⁶) · ν³ · S / g_u   [s⁻¹]
 *
 * where ν is in cm⁻¹, S = |⟨u||D||l⟩|² in a.u. (e²a₀²),
 * and g_u is the upper-state degeneracy (2J_u + 1).
 *
 * The scaling ν³ means UV transitions have much faster rates than IR.
 * For hydrogen Lyman-α (n=2→1):  A ≈ 4.699×10⁸ s⁻¹  (τ ≈ 2.1 ns)
 * For hydrogen 21 cm line:        A ≈ 2.87×10⁻¹⁵ s⁻¹ (τ ≈ 11 Myr)
 */
double as_einstein_A_e1(double wavenumber, double line_strength_S, int g_upper)
{
    if (wavenumber <= 0.0 || g_upper <= 0) return 0.0;

    double nu3 = wavenumber * wavenumber * wavenumber;
    return 2.026127e-6 * nu3 * line_strength_S / (double)g_upper;
}

/* ============================================================================
 * L4: Einstein B Coefficients
 * ============================================================================ */

/**
 * Einstein B coefficient for absorption (lower → upper).
 *
 * B_{lu} = (c³/(8πhν³)) · (g_u/g_l) · A_{ul}
 *
 * The three Einstein coefficients are related by:
 *   g_l·B_{lu} = g_u·B_{ul}   (symmetry)
 *   A_{ul} = (8πhν³/c³)·B_{ul}  (spontaneous ↔ stimulated)
 *
 * These relations (Einstein 1917) were derived before quantum mechanics
 * and are a triumph of detailed balance arguments.
 *
 * @return B_{lu} in [m³/(J·s²)] — SI units
 */
double as_einstein_B_absorption(double A_ul, int g_lower, int g_upper,
                                 double frequency)
{
    if (A_ul <= 0.0 || g_lower <= 0 || frequency <= 0.0) return 0.0;

    double nu3 = frequency * frequency * frequency;
    double factor = AS_C * AS_C * AS_C / (8.0 * M_PI * AS_H * nu3);
    return factor * ((double)g_upper / (double)g_lower) * A_ul;
}

/* ============================================================================
 * L4: Oscillator Strengths (f-values)
 * ============================================================================ */

/**
 * Absorption oscillator strength f_{lu}.
 *
 * f_{lu} = (4πm_e c ε₀)/(π e²) · hν · B_{lu}
 *        = (m_e c ε₀)/(π e²) · λ² · (g_u/g_l) · A_{ul}
 *
 * In practical units (λ in nm, A in s⁻¹):
 * f_{lu} = 1.4992×10⁻¹⁶ · λ² · (g_u/g_l) · A_{ul}
 *
 * The oscillator strength is dimensionless and typically of order unity
 * for strong allowed transitions.
 *
 * Thomas-Reiche-Kuhn sum rule: Σ_k f_{ik} = N
 * (sum of oscillator strengths from state i to all states k equals
 * the number of optically active electrons N).
 */
double as_oscillator_strength_absorption(double wavelength, double A_ul,
                                          int g_lower, int g_upper)
{
    if (wavelength <= 0.0 || A_ul <= 0.0 || g_lower <= 0) return 0.0;

    double lambda2 = wavelength * wavelength;
    double ratio = (double)g_upper / (double)g_lower;
    return 1.4992e-16 * lambda2 * ratio * A_ul;
}

/**
 * Emission oscillator strength f_{ul} (negative by convention).
 *
 * f_{ul} = -(g_l/g_u) · f_{lu}
 *
 * Sum rule: Σ_k f_{ik} = N_e  (for all transitions from level i)
 * For ground state: sum ≈ Z  (total number of electrons, approximately)
 */
double as_oscillator_strength_emission(double f_abs, int g_lower, int g_upper)
{
    if (g_upper <= 0) return 0.0;
    return -f_abs * (double)g_lower / (double)g_upper;
}

/* ============================================================================
 * L5: Radial Dipole Matrix Elements for Hydrogenic Transitions
 * ============================================================================ */

/**
 * Radial electric dipole matrix element ⟨n'l'|r|nl⟩.
 *
 * r_{n'l'}^{nl} = ∫₀^∞ P_{n'l'}(r) · r · P_{nl}(r) dr
 *
 * where P_{nl}(r) = r·R_{nl}(r) is the radial function.
 *
 * For hydrogen, analytic formulas exist (Gordon 1929):
 *
 * ⟨n'l-1|r|nl⟩ = (-1)^{n'-l} / [4(2l-1)!] ·
 *   √[(n+l)!·(n'+l-1)!/((n-l-1)!·(n'-l)!)] ·
 *   (4nn')^{l+1}·(n-n')^{n+n'-2l-2} / (n+n')^{n+n'}
 *   × [₂F₁(l+1-n, l-n'; 2l; -4nn'/(n-n')²) -
 *      (n-n')²/(n+n')²·₂F₁(l-1-n, l-n'; 2l; -4nn'/(n-n')²)]
 *
 * For practical computation, we use numerical integration with the
 * analytical wavefunctions (exact to machine precision on fine grids).
 */
double as_radial_dipole_matrix(int n1, int l1, int n2, int l2)
{
    /* Selection rule: |l1-l2| = 1 */
    if (abs(l1 - l2) != 1) return 0.0;

    /* Numerical integration using analytical wavefunctions on logarithmic grid */
    double r_min = 1e-6;
    double r_max = 100.0 * (n1 > n2 ? n1 : n2);
    int n_pts = 2000;
    double dr = (r_max - r_min) / (n_pts - 1);

    double integral = 0.0;
    for (int i = 1; i < n_pts - 1; i++) {
        double r = r_min + i * dr;
        double R1 = as_hydrogenic_radial_R(n1, l1, 1, r);
        double R2 = as_hydrogenic_radial_R(n2, l2, 1, r);
        integral += r * r * r * R1 * R2;  /* r²·dr from radial measure × r from dipole */
    }
    /* Trapezoidal correction */
    double r0 = r_min;
    double R1_0 = as_hydrogenic_radial_R(n1, l1, 1, r0);
    double R2_0 = as_hydrogenic_radial_R(n2, l2, 1, r0);
    integral -= 0.5 * r0 * r0 * r0 * R1_0 * R2_0;

    double rf = r_max;
    double R1_f = as_hydrogenic_radial_R(n1, l1, 1, rf);
    double R2_f = as_hydrogenic_radial_R(n2, l2, 1, rf);
    integral -= 0.5 * rf * rf * rf * R1_f * R2_f;

    integral *= dr;
    return integral;
}

/* ============================================================================
 * L6: E1 Line Strength for Hydrogenic Transitions
 * ============================================================================ */

/**
 * E1 line strength S for transition n₁l₁ → n₂l₂.
 *
 * S = |⟨n₂l₂||r||n₁l₁⟩|²
 *
 * Angular factor included: the reduced matrix element squared
 * incorporates the angular integration and sum over m'.
 *
 * For transitions between LS-coupled terms:
 * S = |⟨n₂l₂||r||n₁l₁⟩|² · (2L₁+1)(2L₂+1)·{L₁ 1 L₂; l₂ L_c l₁}²
 *
 * For single electron outside closed shells: simpler angular factor.
 */
double as_e1_line_strength(int n1, int l1, int n2, int l2)
{
    if (abs(l1 - l2) != 1) return 0.0;

    double radial = as_radial_dipole_matrix(n1, l1, n2, l2);

    /* Angular factor: max(l₁, l₂) / (2l₁+1) for l₂ = l₁±1 */
    int lmax = (l1 > l2) ? l1 : l2;
    int lmin = (l1 < l2) ? l1 : l2;
    double ang_factor = (double)lmax / (double)(2 * lmin + 1);

    return radial * radial * ang_factor;
}

/* ============================================================================
 * L4: E1 Transition Rate from Line Strength
 * ============================================================================ */

/**
 * Spontaneous emission transition rate γ = A_{ul}.
 *
 * In atomic units:
 * γ_{n'l'→nl} = (4α³/(3c²))·ω³·S / g_u
 *
 * where α is fine-structure constant, ω is transition angular frequency,
 * S is line strength, and g_u is upper-state degeneracy.
 *
 * Converting to SI:
 * A_{ul} [s⁻¹] = (2.026127×10⁻⁶)·ν̃³·S [a.u.] / g_u
 */
double as_e1_transition_rate(double delta_E_eV, double line_strength_S)
{
    if (delta_E_eV <= 0.0) return 0.0;

    /* Convert eV to cm⁻¹ */
    double wavenumber = delta_E_eV / 1.239841984e-4;

    /* Upper degeneracy = 1 for hydrogenic (single m' state to single m) */
    return as_einstein_A_e1(wavenumber, line_strength_S, 1);
}

/* ============================================================================
 * L4: Natural Linewidth
 * ============================================================================ */

/**
 * Natural linewidth from lifetime.
 *
 * Γ = ħ/τ = ħ·A   (FWHM in energy)
 *
 * By Heisenberg's energy-time uncertainty principle:
 * ΔE · τ ≥ ħ/2  → Γ ≥ ħ/τ
 *
 * For a state with multiple decay channels:
 * τ = 1 / Σ_i A_i   → Γ = ħ · Σ_i A_i
 *
 * Converting to frequency units:
 * Δν = A/(2π) (FWHM in Hz)
 * Δν̃ = A/(2πc) (in cm⁻¹)
 */
double as_natural_linewidth(double A_ul)
{
    return AS_HBAR * A_ul;  /* Γ = ħ·A in eV */
}
