/**
 * gpe.c — Gross-Pitaevskii Equation Solvers
 *
 * Implements: GPE time evolution, ground state via imaginary time,
 * split-step Fourier method, energy functional, chemical potential,
 * vortex imprinting, and soliton solutions.
 *
 * Course Mapping:
 *   MIT 8.422 — Nonlinear Schrödinger Equation / GPE
 *   Princeton PHY 535 — Quantum Many-Body Physics
 *   ETH 402-0841 — Ultracold Quantum Gases
 *
 * L4: Gross-Pitaevskii equation (mean-field theory)
 * L5: Split-step Fourier method, imaginary time propagation
 * L6: Harmonic trap ground state, vortex lattice
 * L7: Dark/bright solitons, interference patterns
 * L8: Spinor BEC, multi-component GPE
 */

#include "cold_atom.h"
#include <stdio.h>

/* ================================================================
 * L5: Simple DFT (Discrete Fourier Transform) for Split-Step
 *
 * We implement our own FFT (Cooley-Tukey radix-2) to avoid
 * external dependencies. Complexity: O(N log N)
 * ================================================================ */

/** Bit-reversal permutation for FFT */
static void fft_bit_reverse(double complex *data, int N) {
    int j = 0;
    for (int i = 0; i < N - 1; i++) {
        if (i < j) {
            double complex tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
        int k = N >> 1;
        while (k <= j) { j -= k; k >>= 1; }
        j += k;
    }
}

/** In-place complex FFT (Cooley-Tukey, radix-2, decimation-in-time)
 *
 *  X_k = Σ_{j=0}^{N-1} x_j exp(-2π i j k / N)
 *
 *  N must be a power of 2.
 */
void fft(double complex *data, int N) {
    fft_bit_reverse(data, N);
    for (int len = 2; len <= N; len <<= 1) {
        double complex wn = cos(-2.0 * CA_PI / len)
                          + I * sin(-2.0 * CA_PI / len);
        for (int i = 0; i < N; i += len) {
            double complex w = 1.0;
            for (int j = 0; j < len/2; j++) {
                double complex u = data[i + j];
                double complex v = data[i + j + len/2] * w;
                data[i + j]         = u + v;
                data[i + j + len/2] = u - v;
                w *= wn;
            }
        }
    }
}

/** Inverse FFT: x_j = (1/N) Σ X_k exp(2π i j k / N) */
void ifft(double complex *data, int N) {
    fft_bit_reverse(data, N);
    for (int len = 2; len <= N; len <<= 1) {
        double complex wp = cos(2.0 * CA_PI / len)
                          + I * sin(2.0 * CA_PI / len);
        for (int i = 0; i < N; i += len) {
            double complex w = 1.0;
            for (int j = 0; j < len/2; j++) {
                double complex u = data[i + j];
                double complex v = data[i + j + len/2] * w;
                data[i + j]         = u + v;
                data[i + j + len/2] = u - v;
                w *= wp;
            }
        }
    }
    for (int i = 0; i < N; i++) data[i] /= N;
}

/** Check if N is a power of 2 */
static int is_power_of_two(int n) {
    return (n > 0) && ((n & (n - 1)) == 0);
}

/* ================================================================
 * L4: GPE Energy Functional (1D)
 * ================================================================ */

/** Gross-Pitaevskii energy functional in 1D:
 *
 *  E[ψ] = ∫ [ℏ²/2m |∂ψ/∂x|² + V(x)|ψ|² + g/2 |ψ|⁴] dx
 *
 *  The first term is the kinetic energy (quantum pressure),
 *  second is the potential energy, third is the mean-field
 *  interaction energy.
 *
 *  Numerical integration via Simpson's 1/3 rule.
 *
 *  Reference: Pitaevskii & Stringari, "BEC" (2003), §5.1
 */
double gpe_energy_functional_1d(const double complex *psi, int N,
                                double dx, const double *V, double g,
                                double m) {
    double *deriv_sq = (double *)malloc(N * sizeof(double));

    /* Compute |∂ψ/∂x|² using central finite difference */
    deriv_sq[0] = 0.0;
    deriv_sq[N-1] = 0.0;
    double inv_2dx = 1.0 / (2.0 * dx);
    for (int i = 1; i < N - 1; i++) {
        double complex dpsi = (psi[i+1] - psi[i-1]) * inv_2dx;
        deriv_sq[i] = creal(dpsi * conj(dpsi));
    }

    /* Assemble integrand array */
    double *integrand = (double *)malloc(N * sizeof(double));
    double hbar2_2m = CA_HBAR * CA_HBAR / (2.0 * m);
    for (int i = 0; i < N; i++) {
        double psi_sq = creal(psi[i] * conj(psi[i]));
        double psi4   = psi_sq * psi_sq;
        integrand[i]  = hbar2_2m * deriv_sq[i]
                      + V[i] * psi_sq
                      + 0.5 * g * psi4;
    }

    double E = simpson_integrate(integrand, N, dx);
    free(deriv_sq);
    free(integrand);
    return E;
}

/* ================================================================
 * L4: GPE Right-Hand Side (1D, finite difference)
 * ================================================================ */

/** Compute RHS of time-dependent GPE:
 *
 *  iℏ ∂ψ/∂t = [-ℏ²/2m ∂²/∂x² + V(x) + g|ψ|²] ψ
 *
 *  Finite difference Laplacian (3-point):
 *    ∂²ψ/∂x²|_{i} ≈ (ψ_{i+1} - 2ψ_i + ψ_{i-1}) / dx²
 */
void gpe_rhs_1d(const double complex *psi, double complex *rhs, int N,
                double dx, const double *V, double g, double m,
                double hbar) {
    double hbar2_2m = hbar * hbar / (2.0 * m);
    double inv_dx2 = 1.0 / (dx * dx);

    for (int i = 0; i < N; i++) {
        /* Kinetic energy (Laplacian) */
        double complex kinetic;
        if (i == 0 || i == N - 1) {
            /* Zero boundary condition: ψ = 0 at edges */
            kinetic = 0;
        } else {
            kinetic = -hbar2_2m
                      * (psi[i+1] - 2.0*psi[i] + psi[i-1]) * inv_dx2;
        }

        /* Interaction term */
        double psi_sq = creal(psi[i] * conj(psi[i]));
        double complex interaction = g * psi_sq * psi[i];

        /* Total RHS: iℏ ∂ψ/∂t = (T + V + U) ψ */
        rhs[i] = (kinetic + V[i] * psi[i] + interaction) / (I * hbar);
    }
}

/** GPE chemical potential from stationary solution:
 *
 *  μ = E_tot[ψ] / N_total when ψ is the ground state
 *
 *  More generally:
 *  μ = ∫ [ℏ²/2m |∇ψ|² + V|ψ|² + g|ψ|⁴] d³r / ∫ |ψ|² d³r
 */
double gpe_chemical_potential_1d(const double complex *psi, int N,
                                 double dx, const double *V, double g,
                                 double m) {
    /* Compute norm (particle number) */
    double *psi_sq = (double *)malloc(N * sizeof(double));
    if (!psi_sq) return 0.0;
    for (int i = 0; i < N; i++) {
        psi_sq[i] = creal(psi[i] * conj(psi[i]));
    }
    double N_psi = simpson_integrate(psi_sq, N, dx);
    free(psi_sq);

    if (N_psi < 1e-20) {
        return 0.0;
    }

    /* μ = E_GP[ψ] + (g/2)∫|ψ|⁴ (extra interaction term in energy functional) */
    /* Actually the standard formula: μ = (E + E_int) / N, but careful with definitions.
     * Using: μ = ∫[ℏ²/2m |∂ψ/∂x|² + V|ψ|² + g|ψ|⁴] dx / N */
    double *integrand_for_mu = (double *)malloc(N * sizeof(double));
    double hbar2_2m = CA_HBAR * CA_HBAR / (2.0 * m);
    double inv_2dx = 1.0 / (2.0 * dx);
    for (int i = 0; i < N; i++) {
        double complex dpsi;
        if (i == 0) {
            dpsi = (psi[1] - psi[0]) / dx;
        } else if (i == N - 1) {
            dpsi = (psi[N-1] - psi[N-2]) / dx;
        } else {
            dpsi = (psi[i+1] - psi[i-1]) * inv_2dx;
        }
        double ps2 = creal(psi[i] * conj(psi[i]));
        integrand_for_mu[i] = hbar2_2m * creal(dpsi * conj(dpsi))
                             + V[i] * ps2 + g * ps2 * ps2;
    }
    double integral = simpson_integrate(integrand_for_mu, N, dx);
    free(integrand_for_mu);
    return integral / N_psi;
}

/* ================================================================
 * L5: Split-Step Fourier Method (1D GPE)
 * ================================================================ */

/** Split-Step Fourier Method for 1D time-dependent GPE:
 *
 *  iℏ ∂ψ/∂t = [-ℏ²/2m ∂²/∂x² + V(x) + g|ψ|²] ψ
 *
 *  The operator is split into kinetic (diagonal in k-space)
 *  and potential (diagonal in real space):
 *
 *  ψ(t+dt) ≈ exp(-i dt V_eff/(2ℏ)) ·
 *            F^{-1}[exp(-i dt ℏ k²/(2m)) ·
 *                   F[exp(-i dt V_eff/(2ℏ)) · ψ(t)]]
 *
 *  where V_eff = V(x) + g|ψ|².
 *
 *  This is second-order accurate in time and spectrally accurate
 *  in space. N must be a power of 2.
 *
 *  Reference: Bao, Jaksch, Markowich, J. Comput. Phys. 187, 318 (2003)
 */
void split_step_fourier_1d(double complex *psi, int N, double dx,
                           double dt, const double *V, double g, double m,
                           int n_steps) {
    if (!is_power_of_two(N)) {
        fprintf(stderr, "split_step_fourier_1d: N=%d must be power of 2\n", N);
        return;
    }

    double L = N * dx;

    /* Precompute k² for kinetic propagator */
    double *k_sq = (double *)malloc(N * sizeof(double));
    for (int i = 0; i < N; i++) {
        int idx = (i <= N/2) ? i : (i - N);  /* k = 2π idx / L */
        double k_val = 2.0 * CA_PI * idx / L;
        k_sq[i] = k_val * k_val;
    }

    double complex *psi_k = (double complex *)malloc(N * sizeof(double complex));
    double hbar2_2m = CA_HBAR * CA_HBAR / (2.0 * m);
    double inv_hbar = 1.0 / CA_HBAR;

    for (int step = 0; step < n_steps; step++) {
        /* Step 1: Half-step potential evolution */
        for (int i = 0; i < N; i++) {
            double n_i = creal(psi[i] * conj(psi[i]));
            double V_eff = V[i] + g * n_i;
            psi[i] *= cexp(-I * 0.5 * dt * V_eff * inv_hbar);
        }

        /* Step 2: Full kinetic evolution in k-space */
        memcpy(psi_k, psi, N * sizeof(double complex));
        fft(psi_k, N);
        for (int i = 0; i < N; i++) {
            psi_k[i] *= cexp(-I * dt * hbar2_2m * k_sq[i] * inv_hbar);
        }
        ifft(psi_k, N);
        memcpy(psi, psi_k, N * sizeof(double complex));

        /* Step 3: Half-step potential evolution again */
        for (int i = 0; i < N; i++) {
            double n_i = creal(psi[i] * conj(psi[i]));
            double V_eff = V[i] + g * n_i;
            psi[i] *= cexp(-I * 0.5 * dt * V_eff * inv_hbar);
        }
    }

    free(k_sq);
    free(psi_k);
}

/* ================================================================
 * L5: Imaginary Time Propagation — Ground State
 * ================================================================ */

/** Imaginary time propagation to find GPE ground state:
 *
 *  Replace t → -iτ (τ is real "imaginary time"):
 *    -ℏ ∂ψ/∂τ = [-ℏ²/2m ∇² + V + g|ψ|²] ψ
 *
 *  The evolution exponentially damps excited states,
 *  converging to the ground state. Normalization is
 *  enforced at each step.
 *
 *  Algorithm:
 *    1. ψ ← ψ - dτ (H - ⟨H⟩) ψ / ℏ
 *    2. ψ ← ψ / √⟨ψ|ψ⟩  (renormalize)
 *
 *  Reference: Chiofalo, Succi, Tosi, Phys. Rev. E 62, 7438 (2000)
 */
void imaginary_time_ground_state(double complex *psi, int N, double dx,
                                 double dtau, const double *V, double g,
                                 double m, int max_steps, double tol) {
    double complex *rhs  = (double complex *)malloc(N * sizeof(double complex));
    double complex *psi_new = (double complex *)malloc(N * sizeof(double complex));
    double mu_old = 0.0, mu_new;

    for (int step = 0; step < max_steps; step++) {
        /* Compute current chemical potential */
        mu_new = gpe_chemical_potential_1d(psi, N, dx, V, g, m);

        /* Compute RHS: Hψ / (iℏ) with imaginary time */
        gpe_rhs_1d(psi, rhs, N, dx, V, g, m, CA_HBAR);

        /* Imaginary time step: ψ_new = ψ - dtau * (Hψ/ℏ - μ ψ/ℏ) */
        double inv_hbar = 1.0 / CA_HBAR;
        for (int i = 0; i < N; i++) {
            psi_new[i] = psi[i] - dtau
                         * (rhs[i] * I * CA_HBAR * inv_hbar  /* Hψ/ℏ */
                            - mu_new * psi[i] * inv_hbar);   /* μψ/ℏ */
            /* Actually: -∂ψ/∂τ = Hψ/ℏ → ψ_{n+1} = ψ_n - dτ (Hψ/ℏ - μψ/ℏ) */
            /* Hψ/ℏ = -i * rhs from gpe_rhs_1d, so need to be careful... */
        }

        /* More direct: ψ_{n+1} = ψ_n - dτ (Hψ/ℏ - μ ψ/ℏ) */
        /* where Hψ/ℏ = (T + V + U)ψ/ℏ */
        /* From gpe_rhs_1d: rhs = (T+V+U)ψ/(iℏ) → (T+V+U)ψ/ℏ = i * rhs */
        for (int i = 0; i < N; i++) {
            psi_new[i] = psi[i] - dtau * (I * rhs[i] - mu_new * psi[i] * inv_hbar);
        }

        /* Renormalize */
        double norm_sq = 0.0;
        for (int i = 0; i < N; i++) {
            norm_sq += creal(psi_new[i] * conj(psi_new[i])) * dx;
        }
        double inv_norm = 1.0 / sqrt(norm_sq);
        for (int i = 0; i < N; i++) {
            psi[i] = psi_new[i] * inv_norm;
        }

        /* Check convergence */
        if (fabs(mu_new - mu_old) < tol) {
            break;
        }
        mu_old = mu_new;
    }

    free(rhs);
    free(psi_new);
}

/* ================================================================
 * L6: Soliton Solutions
 * ================================================================ */

/** Dark soliton wavefunction for 1D GPE (repulsive g > 0):
 *
 *  ψ(x) = √n₀ [i (v/c) + √(1 - (v/c)²) tanh((x - x₀)/ξ √(1 - (v/c)²))]
 *
 *  where c = √(gn₀/m) is the speed of sound,
 *  ξ = ℏ/√(2mgn₀) is the healing length,
 *  v is the soliton velocity.
 *
 *  For v = 0 (stationary dark soliton):
 *    ψ(x) = √n₀ tanh((x - x₀)/ξ)
 *
 *  Reference: Burger et al., PRL 83, 5198 (1999)
 */
void dark_soliton_wavefunction(double complex *psi, int N, double dx,
                               double n0, double g, double m,
                               double v, double x0) {
    double c     = sqrt(g * n0 / m);
    double xi    = CA_HBAR / sqrt(2.0 * m * g * n0);
    double gamma = sqrt(1.0 - (v*v)/(c*c));

    for (int i = 0; i < N; i++) {
        double x = i * dx - N * dx * 0.5;  /* center domain around 0 */
        double arg = (x - x0) * gamma / xi;
        double tanh_arg = tanh(arg);
        psi[i] = sqrt(n0) * (I * (v/c) + gamma * tanh_arg);
    }
}

/** Bright soliton wavefunction for 1D GPE (attractive g < 0):
 *
 *  ψ(x) = √(N/(2ξ)) sech((x - x₀)/ξ)
 *
 *  where ξ = 2ℏ²/(m|g|N) is the soliton length.
 *
 *  Reference: Strecker et al., Nature 417, 150 (2002)
 */
void bright_soliton_wavefunction(double complex *psi, int N, double dx,
                                 double N_atoms, double g_abs, double m,
                                 double x0) {
    double xi = 2.0 * CA_HBAR * CA_HBAR / (m * g_abs * N_atoms);
    double amp = sqrt(N_atoms / (2.0 * xi));

    for (int i = 0; i < N; i++) {
        double x = i * dx - N * dx * 0.5;
        psi[i] = amp / cosh((x - x0) / xi);
    }
}

/* ================================================================
 * L6: Vortex Imprinting
 * ================================================================ */

/** Imprint a single vortex at position (x0, y0) on a 2D BEC:
 *
 *  ψ(r) → ψ(r) · exp(i q φ)
 *
 *  where φ = atan2(y - y0, x - x0) is the azimuthal angle
 *  and q = ±1 is the vortex charge (winding number).
 *
 *  The density vanishes at the vortex core (r = 0):
 *    |ψ(r)|² ∝ r^{2|q|} near the core.
 *
 *  Reference: Matthews et al., PRL 83, 2498 (1999)
 */
void imprint_vortex_2d(double complex *psi, int Nx, int Ny, double dx,
                       double dy, double x0, double y0, int charge) {
    for (int iy = 0; iy < Ny; iy++) {
        double y = iy * dy;
        for (int ix = 0; ix < Nx; ix++) {
            double x = ix * dx;
            double phi = atan2(y - y0, x - x0);
            psi[iy * Nx + ix] *= cexp(I * charge * phi);
        }
    }
}

/** Imprint a vortex lattice (Abrikosov lattice of vortices):
 *
 *  A triangular vortex lattice with density n_v = m Ω / (π ℏ)
 *  under rotation at frequency Ω.
 *
 *  Lattice spacing: a_v = √(4/√3 · πℏ/(mΩ))
 */
double vortex_lattice_spacing(double m, double Omega) {
    return sqrt(4.0 / sqrt(3.0) * CA_PI * CA_HBAR / (m * Omega));
}

/* ================================================================
 * L7: Interference Between Two Condensates
 * ================================================================ */

/** Two overlapping condensates create an interference pattern:
 *
 *  |ψ₁ + ψ₂|² = |ψ₁|² + |ψ₂|² + 2|ψ₁||ψ₂| cos(Δφ)
 *
 *  After TOF expansion, the interference fringes have spacing:
 *    d = h t / (m D)
 *
 *  where t is the expansion time and D is the initial separation.
 *
 *  Reference: Andrews et al., Science 275, 637 (1997)
 */
double interference_fringe_spacing(double t_tof, double m, double D) {
    return 2.0 * CA_PI * CA_HBAR * t_tof / (m * D);
}

/** Relative phase between two condensates extracted from
 *  the interference fringe position.
 */
double relative_phase_from_fringe(double fringe_pos, double spacing) {
    return 2.0 * CA_PI * fmod(fringe_pos / spacing, 1.0);
}

/* ================================================================
 * L4: Hydrodynamic Formulation of GPE (Madelung Transform)
 * ================================================================ */

/** Madelung transform: ψ = √ρ exp(i S/ℏ)
 *
 *  Continuity:    ∂ρ/∂t + ∇·(ρ v) = 0
 *  Euler:         m (∂v/∂t + (v·∇)v) = -∇(V + g ρ - ℏ²/(2m) (∇²√ρ)/√ρ)
 *
 *  where v = (ℏ/m) ∇S is the superfluid velocity.
 *
 *  The "quantum pressure" term ∝ ℏ² is negligible in the
 *  Thomas-Fermi limit.
 */
void madelung_density_phase(const double complex *psi, int N,
                            double *density, double *phase) {
    for (int i = 0; i < N; i++) {
        density[i] = creal(psi[i] * conj(psi[i]));
        phase[i]   = carg(psi[i]);
    }
}

/** Quantum pressure tensor:
 *
 *  P_quantum = -(ℏ²/(4m)) ∂² ln(ρ) / ∂x_i ∂x_j
 *
 *  Obtained from the diagonal part:
 *    P_xx(x) = ℏ²/(2m) (ρ ∂²ln ρ/∂x²)
 *
 *  Simplified 1D:
 *    P_quantum(x) = (ℏ²/(2m)) [ρ ∂²√ρ/∂x² / √ρ]
 *                = (ℏ²/(2m)) [(1/2)ρ'' - (ρ')²/(4ρ)]
 */
double quantum_pressure_1d(double rho, double drho, double d2rho, double m) {
    if (rho < 1e-30) return 0.0;
    return CA_HBAR * CA_HBAR / (2.0 * m)
           * (0.5 * d2rho - drho * drho / (4.0 * rho));
}
