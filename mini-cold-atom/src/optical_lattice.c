/**
 * optical_lattice.c — Optical Lattices and Band Structure
 *
 * Implements: 1D/2D/3D optical lattice potentials, Bloch band structure,
 * Wannier functions, Bose-Hubbard model, tight-binding dispersion,
 * superfluid-Mott insulator transition, and related concepts.
 *
 * Course Mapping:
 *   MIT 8.422 — Optical Lattices, Ch. 7
 *   ETH 402-0841 — Quantum Simulation with Cold Atoms
 *   Cambridge Part III — Mott Insulators in Optical Lattices
 *
 * L1: Optical lattice potential, recoil energy, lattice constant
 * L2: Bloch theorem, band structure, Brillouin zone
 * L3: Wannier functions, tight-binding model
 * L4: Bose-Hubbard model, superfluid-Mott insulator transition
 * L5: Plane-wave expansion, Mathieu equation, numerical diagonalization
 * L6: 1D lattice band structure, harmonic confinement + lattice
 * L7: Quantum simulation of Hubbard models
 * L8: Topological bands, Haldane model in optical lattices
 */

#include "cold_atom.h"
#include <stdio.h>

/* ================================================================
 * L1: Optical Lattice Potentials
 * ================================================================ */

/** 1D optical lattice potential formed by two counter-propagating
 *  laser beams with wavelength λ_L:
 *
 *  V(x) = V₀ cos²(k_L x) = (V₀/2)(1 + cos(2k_L x))
 *
 *  where k_L = 2π/λ_L is the laser wavevector.
 *
 *  Lattice constant: d = λ_L/2 = π/k_L
 *
 *  V₀ > 0: atoms trapped at intensity maxima (red detuning)
 *  V₀ < 0: atoms trapped at intensity minima (blue detuning)
 *
 *  Reference: Bloch, Nat. Phys. 1, 23 (2005)
 */
double optical_lattice_potential_1d(double x, double V0, double kL) {
    double phase = kL * x;
    return V0 * cos(phase) * cos(phase);
}

/** 2D optical lattice potential (two orthogonal standing waves):
 *
 *  V(x,y) = V₀[cos²(k_L x) + cos²(k_L y)]
 *
 *  Creates a square lattice with spacing d = λ_L/2.
 */
double optical_lattice_potential_2d(double x, double y, double V0,
                                    double kL) {
    double cosx = cos(kL * x);
    double cosy = cos(kL * y);
    return V0 * (cosx * cosx + cosy * cosy);
}

/** 3D optical lattice potential (three orthogonal standing waves):
 *
 *  V(x,y,z) = V₀[cos²(k_L x) + cos²(k_L y) + cos²(k_L z)]
 *
 *  Creates a simple cubic lattice.
 *  For a true 3D lattice with independent control, λ may differ
 *  in each direction.
 */
double optical_lattice_potential_3d(double x, double y, double z,
                                    double V0, double kL) {
    double cosx = cos(kL * x);
    double cosy = cos(kL * y);
    double cosz = cos(kL * z);
    return V0 * (cosx*cosx + cosy*cosy + cosz*cosz);
}

/** Recoil energy:
 *
 *  E_R = ℏ² k_L² / (2m)
 *
 *  Natural energy scale for optical lattices.
 *  For Rb-87 at λ_L = 1064 nm: E_R ≈ h × 2.0 kHz
 *  For Rb-87 at λ_L = 532 nm:  E_R ≈ h × 8.0 kHz
 */
double recoil_energy(double kL, double m) {
    return CA_HBAR * CA_HBAR * kL * kL / (2.0 * m);
}

/** Lattice constant: d = λ_L / 2 = π / k_L */
double lattice_constant(double kL) {
    return CA_PI / kL;
}

/* ================================================================
 * L1: Bloch Theorem and Band Structure
 *
 * For a particle in a periodic potential V(x+d) = V(x),
 * the eigenstates are Bloch waves:
 *
 *   ψ_{n,k}(x) = e^{ikx} u_{n,k}(x)
 *
 * where u_{n,k}(x+d) = u_{n,k}(x) is periodic, n is the band index,
 * and k ∈ [-π/d, π/d] is the quasimomentum (first Brillouin zone).
 *
 * The band structure E_n(k) is obtained by solving:
 *
 *   [-(ℏ²/2m) (∂/∂x + ik)² + V(x)] u_{n,k}(x) = E_n(k) u_{n,k}(x)
 *
 * with periodic boundary conditions on u.
 * ================================================================ */

/** Plane-wave expansion for 1D band structure:
 *
 *  u_{n,k}(x) = Σ_{m=-M}^{M} c_m^{(n)} e^{i 2m k_L x}
 *
 *  The Hamiltonian in the plane-wave basis:
 *    H_{m,m'} = (ℏ²/2m)(k + 2mk_L)² δ_{m,m'} + V_{m-m'}
 *
 *  where V_m = (V₀/4)(2δ_{m,0} - δ_{|m|,1}) for V(x)=V₀ cos²(k_L x).
 *
 *  We diagonalize H to obtain E_n(k) and the eigenvectors.
 *
 *  Complexity: O(M³) for the diagonalization of M×M matrix
 *
 *  Reference: Ashcroft & Mermin, "Solid State Physics" (1976), Ch. 8
 */
void band_structure_1d(double q, double V0_over_ER, int n_bands,
                       double *energies) {
    /* q = k/k_L ∈ [0, 1], V₀/E_R */
    int M = n_bands + 10;  /* number of plane waves — enough for convergence */
    if (M < 5) M = 5;
    if (M > 50) M = 50;    /* limit matrix size */

    /* Allocate Hamiltonian matrix */
    int N = 2 * M + 1;
    double *H = (double *)malloc(N * N * sizeof(double));

    /* Construct Hamiltonian */
    for (int i = 0; i < N; i++) {
        int mi = i - M;  /* plane wave index */
        for (int j = 0; j < N; j++) {
            int mj = j - M;
            if (i == j) {
                /* Kinetic energy: (q + 2m)² E_R */
                double ke = (q + 2.0 * mi) * (q + 2.0 * mi);
                /* Potential: V₀/2 diagonal from cos² average */
                H[i*N + j] = ke + 0.5 * V0_over_ER;
            } else if (abs(mi - mj) == 1) {
                /* Off-diagonal coupling from cos(2k_L x): V₀/4 */
                H[i*N + j] = 0.25 * V0_over_ER;
            } else {
                H[i*N + j] = 0.0;
            }
        }
    }

    /* Jacobi diagonalization for real symmetric matrix */
    /* Simple Jacobi method — O(N³) */
    double *eigvec = (double *)malloc(N * N * sizeof(double));
    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            eigvec[i*N + j] = (i == j) ? 1.0 : 0.0;
        }
    }

    double *d = (double *)malloc(N * sizeof(double));
    for (int i = 0; i < N; i++) d[i] = H[i*N + i];

    /* Jacobi rotations */
    for (int sweep = 0; sweep < 50; sweep++) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                double val = fabs(H[i*N + j]);
                if (val > max_off) {
                    max_off = val;
                    p = i; q = j;
                }
            }
        }
        if (max_off < 1e-12) break;

        /* Compute rotation */
        double theta = 0.5 * atan2(2.0 * H[p*N + q],
                                   d[p] - d[q]);
        double c = cos(theta);
        double s = sin(theta);

        /* Rotate */
        double hpp = c*c*d[p] + s*s*d[q] - 2.0*c*s*H[p*N + q];
        double hqq = s*s*d[p] + c*c*d[q] + 2.0*c*s*H[p*N + q];
        H[p*N + q] = 0.0;
        H[q*N + p] = 0.0;

        for (int i = 0; i < N; i++) {
            if (i != p && i != q) {
                double hip = H[i*N + p];
                double hiq = H[i*N + q];
                H[i*N + p] = c*hip - s*hiq;
                H[p*N + i] = H[i*N + p];
                H[i*N + q] = s*hip + c*hiq;
                H[q*N + i] = H[i*N + q];
            }
        }

        /* Update eigenvectors */
        for (int i = 0; i < N; i++) {
            double eip = eigvec[i*N + p];
            double eiq = eigvec[i*N + q];
            eigvec[i*N + p] = c*eip - s*eiq;
            eigvec[i*N + q] = s*eip + c*eiq;
        }

        d[p] = hpp;
        d[q] = hqq;
    }

    /* Sort eigenvalues */
    for (int i = 0; i < N - 1; i++) {
        for (int j = i + 1; j < N; j++) {
            if (d[j] < d[i]) {
                double tmp = d[i]; d[i] = d[j]; d[j] = tmp;
            }
        }
    }

    /* Output n_bands lowest eigenvalues (× E_R) */
    int nb = (n_bands < N) ? n_bands : N;
    for (int i = 0; i < nb; i++) {
        energies[i] = d[i];  /* in units of E_R */
    }

    free(H);
    free(eigvec);
    free(d);
}

/** Band gap between band n and n+1 at the Brillouin zone edge (q=1):
 *
 *  For 1D lattice with V(x) = V₀ cos²(k_L x):
 *    gap(n=0) ≈ V₀/2  for shallow lattices
 *    gap(n=0) ≈ 2√(V₀ E_R) - 2E_R for deep lattices
 *
 *  More precisely, the Mathieu characteristic values give:
 *    gap_n = E_{n, Brillouin zone boundary}
 *
 *  Compute numerically by evaluating bands at q=1.
 */
double band_gap_1d(double V0_over_ER, int n) {
    int n_bands = n + 5;
    double *E = (double *)malloc(n_bands * sizeof(double));
    band_structure_1d(1.0, V0_over_ER, n_bands, E);
    double gap = E[n+1] - E[n];
    free(E);
    return gap;
}

/** Bloch wavefunction at position x for band n, quasimomentum q:
 *
 *  ψ_{n,q}(x) = e^{i k x} Σ_m c_m^{(n)}(q) e^{i 2m k_L x}
 *
 *  The coefficients c_m are obtained from the plane-wave
 *  diagonalization (above).
 */
double complex bloch_wavefunction_1d(double x, int band, double q,
                                     double kL, const double *coeffs,
                                     int n_plane_waves) {
    double complex psi = 0.0;
    int M = (n_plane_waves - 1) / 2;
    for (int m = -M; m <= M; m++) {
        psi += coeffs[m + M] * cexp(I * (q + 2.0*m) * kL * x);
    }
    return psi;
}

/* ================================================================
 * L3: Wannier Functions
 * ================================================================ */

/** Maximally localized Wannier function for the lowest band:
 *
 *  w₀(x) = (1/√N_sites) Σ_k e^{-ikR} ψ_{0,k}(x)
 *
 *  For a deep lattice (V₀ ≫ E_R), the Wannier function
 *  is approximately a Gaussian:
 *    w₀(x) ≈ (1/(π^(1/4) √σ)) exp(-x²/(2σ²))
 *
 *  with σ = d (E_R/V₀)^(1/4) / π.
 *
 *  Reference: Marzari & Vanderbilt, PRB 56, 12847 (1997)
 */
double wannier_gaussian_width(double V0_over_ER, double d) {
    return d * pow(V0_over_ER, -0.25) / CA_PI;
}

/** Wannier function overlap (for computing hopping J):
 *
 *  J = -∫ w*(x - R_i) [-ℏ²∇²/2m + V(x)] w(x - R_j) d³x
 *
 *  In the tight-binding limit:
 *    J/E_R ≈ (4/√π) (V₀/E_R)^(3/4) exp(-2√(V₀/E_R))
 *
 *  This formula is accurate for V₀/E_R ≳ 5.
 *
 *  Reference: Jaksch et al., PRL 81, 3108 (1998)
 */
double bose_hubbard_hopping(double V0_over_ER) {
    double vr = pow(V0_over_ER, 0.75);
    double arg = 2.0 * sqrt(V0_over_ER);
    return (4.0 / sqrt(CA_PI)) * vr * exp(-arg);
}

/** On-site interaction U for the Bose-Hubbard model:
 *
 *  U = g ∫ |w(r)|⁴ d³r
 *    = (4πℏ²a/m) · ∫ |w|⁴
 *
 *  For deep 3D lattice:
 *    U/E_R ≈ √(8/π) (k_L a) (V₀/E_R)^(3/4)
 *
 *  where a is the s-wave scattering length.
 *
 *  Reference: Jaksch et al., PRL 81, 3108 (1998)
 */
double bose_hubbard_interaction_3d(double V0_over_ER, double kL_a) {
    return sqrt(8.0 / CA_PI) * kL_a * pow(V0_over_ER, 0.75);
}

/** Bose-Hubbard parameters in a harmonic trap:
 *
 *  Local chemical potential: μ_i = μ - ½ m ω² r_i²
 *
 *  The system forms a "wedding cake" structure of
 *  Mott insulator shells with different fillings.
 *
 *  Reference: Jaksch et al., PRL 81, 3108 (1998)
 *            Greiner et al., Nature 415, 39 (2002)
 */
void bose_hubbard_parameters(double V0_over_ER, double kL_a,
                             double *J_over_ER, double *U_over_ER) {
    *J_over_ER = bose_hubbard_hopping(V0_over_ER);
    *U_over_ER = bose_hubbard_interaction_3d(V0_over_ER, kL_a);
}

/* ================================================================
 * L6: Tight-Binding Model
 * ================================================================ */

/** Tight-binding dispersion in 1D:
 *
 *  E(k) = -2J cos(k d)
 *
 *  Bandwidth: W = 4J
 *  Effective mass at band bottom: m* = ℏ²/(2J d²)
 */
double tight_binding_dispersion(double J, double k, double d) {
    return -2.0 * J * cos(k * d);
}

/** Tight-binding effective mass:
 *
 *  m* = ℏ² / (∂²E/∂k²) = ℏ² / (2J d² cos(kd))
 *
 *  At band bottom (k=0): m* = ℏ²/(2J d²) > 0
 *  At band top (k=π/d): m* = -ℏ²/(2J d²) < 0 (negative effective mass!)
 */
double tight_binding_effective_mass(double J, double d, double k) {
    double coskd = cos(k * d);
    return CA_HBAR * CA_HBAR / (2.0 * J * d * d * coskd);
}

/** Tight-binding density of states in 1D:
 *
 *  g(E) = (1/π) · 1/√(4J² - E²)  for |E| < 2J
 *
 *  Van Hove singularities at band edges E = ±2J.
 */
double tight_binding_dos_1d(double E, double J) {
    if (fabs(E) >= 2.0 * fabs(J)) return 0.0;
    return 1.0 / (CA_PI * sqrt(4.0 * J * J - E * E));
}

/** Nearest-neighbor interaction in extended Bose-Hubbard model:
 *
 *  V_nn = (4πℏ² a_nn/m) ∫ |w(r-R_i)|² |w(r-R_j)|² d³r
 *
 *  For deep lattice: V_nn ≪ U typically.
 */
double nearest_neighbor_interaction(double V0_over_ER, double kL_a) {
    /* Approximate: V_nn / E_R = (4/√π) kL_a (V0/E_R)^(3/4) exp(-2√(V0/E_R)) */
    double factor = (4.0 / sqrt(CA_PI)) * kL_a
                   * pow(V0_over_ER, 0.75)
                   * exp(-2.0 * sqrt(V0_over_ER));
    return factor;
}

/* ================================================================
 * L6: Superfluid–Mott Insulator Transition
 * ================================================================ */

/** Critical (U/J) for superfluid-Mott insulator transition:
 *
 *  For the Bose-Hubbard model at unit filling (n₀=1) in 3D:
 *    (U/J)_c^(3D) ≈ 29.34  (mean-field: 34.97 for z=6)
 *
 *  Mean-field prediction for general filling n₀ with coordination z:
 *    (U/zJ)_c = 2n₀ + 1 + 2√(n₀(n₀+1))
 *
 *  This function returns (U/J)_c for the default 3D cubic lattice (z=6).
 *  Quantum Monte Carlo: (U/J)_c^(3D, n₀=1) ≈ 29.34(2)
 *
 *  Reference: Fisher et al., PRB 40, 546 (1989)
 *            Greiner et al., Nature 415, 39 (2002)
 */
double mott_insulator_critical_uj(int n0_filling) {
    double n = (double)n0_filling;
    double z = 6.0;  /* 3D cubic lattice coordination number */
    return z * (2.0 * n + 1.0 + 2.0 * sqrt(n * (n + 1.0)));
}

/** Mean-field phase boundary for superfluid-Mott insulator:
 *
 *  μ/U = ½(2n₀ - 1) - Jz/U ± ½√((Jz/U)² - 2(2n₀+1)Jz/U + 1)
 *
 *  where z = 2d is the coordination number.
 *
 *  The tips of the Mott lobes occur at Jz/U = n₀ + ½ - √(n₀(n₀+1)).
 */
void mott_lobe_boundary(int n0, double z, double *J_over_U_tip,
                        double *mu_minus_over_U, double *mu_plus_over_U) {
    double n = (double)n0;
    double JzU_crit = 1.0 / (2.0 * n + 1.0
                    + 2.0 * sqrt(n * (n + 1.0)));
    *J_over_U_tip = JzU_crit;

    /* Chemical potential at the tip */
    double mu_tip = n - JzU_crit * z
                    + 0.5 * (sqrt(JzU_crit*JzU_crit * z*z
                            - 2.0*(2.0*n+1.0)*JzU_crit*z + 1.0)
                            - sqrt(1.0 + JzU_crit*JzU_crit * z*z));
    *mu_minus_over_U = mu_tip - 0.5;
    *mu_plus_over_U  = mu_tip + 0.5;
}

/** Occupancy in the Mott insulating phase:
 *
 *  ⟨n_i⟩ = n₀ (integer) at T=0 for J/U < (J/U)_c
 *
 *  Finite-temperature Mott transition:
 *  quasi-particle gap: Δ_qp = U - 2z J (at n₀=1)
 */
double mott_gap(double U, double J, double z) {
    return U - 2.0 * z * J;
}

/** Superfluid fraction in the Bose-Hubbard model (mean-field):
 *
 *  f_s = max(0, 1 - (U/J) / (U/J)_c)
 *
 *  Valid near the transition from the superfluid side.
 */
double superfluid_fraction_mf(double U_over_J, double U_over_J_crit) {
    if (U_over_J >= U_over_J_crit) return 0.0;
    return 1.0 - U_over_J / U_over_J_crit;
}

/* ================================================================
 * L8: Topological Bands in Optical Lattices
 * ================================================================ */

/** Haldane model on a honeycomb optical lattice:
 *
 *  H = t Σ_{⟨ij⟩} c_i^† c_j + t₂ Σ_{⟨⟨ij⟩⟩} e^{iφ} c_i^† c_j
 *      + M Σ_i ε_i c_i^† c_i
 *
 *  Chern number for the lower band:
 *    C = (1/2)[sign(M + 3√3t₂ sin φ) - sign(M - 3√3t₂ sin φ)]
 *
 *  Topological phase: |M| < |3√3 t₂ sin φ|
 *
 *  Reference: Jotzu et al., Nature 515, 237 (2014)
 */
double haldane_chern_number(double M, double t2, double phi) {
    double threshold = 3.0 * sqrt(3.0) * t2 * fabs(sin(phi));
    if (fabs(M) < threshold) {
        return (sin(phi) > 0) ? 1.0 : -1.0;
    }
    return 0.0;
}

/** Haldane model band gap at K/K' points:
 *
 *  Δ_K  = |M + 3√3 t₂ sin φ|
 *  Δ_K' = |M - 3√3 t₂ sin φ|
 */
void haldane_dirac_masses(double M, double t2, double phi,
                          double *Delta_K, double *Delta_Kp) {
    double dM = 3.0 * sqrt(3.0) * t2 * sin(phi);
    *Delta_K  = fabs(M + dM);
    *Delta_Kp = fabs(M - dM);
}

/** Harper-Hofstadter model: atoms in a 2D lattice with synthetic
 *  magnetic flux α = Φ/Φ₀ per plaquette.
 *
 *  Energy spectrum: Hofstadter butterfly!
 *  For rational α = p/q, there are q subbands.
 *
 *  The flux is created by Raman-assisted tunneling.
 *
 *  Reference: Aidelsburger et al., PRL 111, 185301 (2013)
 *            Miyake et al., PRL 111, 185302 (2013)
 */
double harper_hofstadter_flux_per_plaquette(double B, double d) {
    /* Synthetic magnetic flux: α = B d² / (h/e) */
    double flux_quantum = 2.0 * CA_PI * CA_HBAR / CA_E;  /* h/e */
    return B * d * d / flux_quantum;
}

/* ================================================================
 * L8: Disordered Lattices and Anderson Localization
 * ================================================================ */

/** Anderson localization in 1D with on-site disorder:
 *
 *  H = -J Σ (|i⟩⟨i+1| + h.c.) + Σ W_i |i⟩⟨i|
 *
 *  where W_i ∈ [-W/2, W/2] uniform random.
 *
 *  Localization length (1D, weak disorder):
 *    ξ_loc ≈ 96 (J/W)²  in lattice units
 *
 *  Reference: Thouless, "Ill-Condensed Matter" (1979)
 *            Billy et al., Nature 453, 891 (2008)
 */
double anderson_localization_length_1d(double J, double W) {
    if (W < 1e-15) return 1e100;  /* no disorder → no localization */
    return 96.0 * (J * J) / (W * W);
}

/** Ioffe-Regel criterion for Anderson localization:
 *
 *  k_F ℓ ≈ 1  (transition between extended and localized states)
 *
 *  where ℓ is the mean free path and k_F is the Fermi wavevector.
 *
 *  For k_F ℓ < 1: Anderson localized (Ioffe-Regel criterion)
 *  For k_F ℓ > 1: extended states, possibly with weak localization corrections
 */
double ioffe_regel_parameter(double k_F, double mean_free_path) {
    return k_F * mean_free_path;
}

/** Mean free path from disorder strength (Born approximation):
 *
 *  ℓ ≈ (ℏ⁴ k_F²) / (2π m² ⟨V²⟩)
 *
 *  For on-site disorder in 1D: ℓ ≈ (2J/W)² d
 */
double mean_free_path_disorder_1d(double J, double W, double d) {
    if (W < 1e-15) return 1e100;
    return 4.0 * J * J * d / (W * W);
}
