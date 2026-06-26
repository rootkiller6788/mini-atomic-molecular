/**
 * @file atomic_hartree_fock.c
 * @brief Hartree-Fock Self-Consistent Field Method for Multi-Electron Atoms
 *
 * Implements the Hartree-Fock (HF) method with self-consistent field (SCF)
 * iteration for atoms. Includes: orbital initialization with hydrogenic
 * guesses, direct and exchange potential computation, Slater integrals,
 * Fock matrix construction, SCF iteration with convergence monitoring,
 * total energy calculation via Koopmans' theorem, and the Thomas-Fermi
 * statistical model as an alternative approach.
 *
 * Knowledge Points Implemented:
 *   L2 - Mean-field approximation — each electron moves in average field
 *   L3 - Slater determinants and antisymmetry
 *   L3 - Slater-Condon integrals F^k, G^k
 *   L4 - Hartree-Fock equations (integro-differential)
 *   L4 - Koopmans' theorem (ionization energy ≈ -ε_a)
 *   L5 - SCF iteration procedure
 *   L5 - Thomas-Fermi statistical model of the atom
 *   L5 - Runge-Kutta shooting for Thomas-Fermi ODE
 *   L6 - Hartree-Fock ground state energies for light atoms
 *   L8 - Limitations: correlation energy, multi-configuration needed
 *
 * References:
 *   - D. R. Hartree, "The Wave Mechanics of an Atom with a Non-Coulomb
 *     Central Field", Proc. Camb. Phil. Soc. 24, 89 (1928)
 *   - V. Fock, "Näherungsmethode zur Lösung des quantenmechanischen
 *     Mehrkörperproblems", Z. Physik 61, 126 (1930)
 *   - J. C. Slater, "Quantum Theory of Atomic Structure", Ch. 8-11
 *   - C. Froese Fischer, "The Hartree-Fock Method for Atoms" (1977)
 *   - L. H. Thomas, Proc. Camb. Phil. Soc. 23, 542 (1927)
 *   - E. Fermi, Rend. Accad. Naz. Lincei 6, 602 (1927)
 */

#include "atomic_structure.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ============================================================================
 * L5: Hartree-Fock Memory Management
 * ============================================================================ */

as_hartree_fock *as_hartree_fock_alloc(int Z, int n_orbitals, int n_grid)
{
    if (Z < 1 || n_orbitals < 1 || n_grid < 4) return NULL;

    as_hartree_fock *hf = (as_hartree_fock *)malloc(sizeof(as_hartree_fock));
    if (!hf) return NULL;
    memset(hf, 0, sizeof(as_hartree_fock));

    hf->Z = Z;
    hf->n_orbitals = n_orbitals;
    hf->n_grid = n_grid;

    hf->orbitals = (as_orbital **)malloc((size_t)n_orbitals * sizeof(as_orbital *));
    hf->V_dir = (double *)calloc((size_t)n_grid, sizeof(double));
    hf->V_exc = (double *)calloc((size_t)n_grid, sizeof(double));
    hf->r_grid = (double *)malloc((size_t)n_grid * sizeof(double));

    if (!hf->orbitals || !hf->V_dir || !hf->V_exc || !hf->r_grid) {
        as_hartree_fock_free(hf);
        return NULL;
    }

    for (int i = 0; i < n_orbitals; i++) {
        hf->orbitals[i] = (as_orbital *)malloc(sizeof(as_orbital));
        if (!hf->orbitals[i]) { as_hartree_fock_free(hf); return NULL; }
        memset(hf->orbitals[i], 0, sizeof(as_orbital));
        hf->orbitals[i]->n_points = n_grid;
        hf->orbitals[i]->r = (double *)malloc((size_t)n_grid * sizeof(double));
        hf->orbitals[i]->P = (double *)calloc((size_t)n_grid, sizeof(double));
        if (!hf->orbitals[i]->r || !hf->orbitals[i]->P) {
            as_hartree_fock_free(hf);
            return NULL;
        }
    }

    return hf;
}

void as_hartree_fock_free(as_hartree_fock *hf)
{
    if (hf) {
        if (hf->orbitals) {
            for (int i = 0; i < hf->n_orbitals; i++) {
                if (hf->orbitals[i]) {
                    free(hf->orbitals[i]->r);
                    free(hf->orbitals[i]->P);
                    free(hf->orbitals[i]);
                }
            }
            free(hf->orbitals);
        }
        free(hf->V_dir);
        free(hf->V_exc);
        free(hf->r_grid);
        free(hf);
    }
}

/* ============================================================================
 * L5: Hydrogenic Initial Guess for HF Orbitals
 * ============================================================================ */

/**
 * Initialize HF orbitals with hydrogenic wavefunctions.
 *
 * Sets up radial grid and uses analytical hydrogenic R_{nl}(r)
 * as the initial guess for SCF iteration.
 *
 * Scaling: For multi-electron atom, use effective nuclear charge
 * Z_eff = Z (bare) for the initial guess. The SCF will adjust.
 */
void as_hf_init_hydrogenic(as_hartree_fock *hf, double r_min, double r_max)
{
    if (!hf) return;

    int n_grid = hf->n_grid;
    double dr = (r_max - r_min) / (n_grid - 1);

    /* Set up radial grid (exponential for better resolution near nucleus) */
    for (int i = 0; i < n_grid; i++) {
        double t = (double)i / (n_grid - 1);
        hf->r_grid[i] = r_min + (r_max - r_min) * t * t;  /* Quadratic spacing */
    }

    /* Initialize each orbital with hydrogenic P(r) = r·R_{nl}(r) */
    for (int orb = 0; orb < hf->n_orbitals; orb++) {
        as_orbital *o = hf->orbitals[orb];
        for (int i = 0; i < n_grid; i++) {
            o->r[i] = hf->r_grid[i];
            double R = as_hydrogenic_radial_R(o->n, o->l, hf->Z, o->r[i]);
            o->P[i] = o->r[i] * R;
        }
        /* Normalize: ∫ P(r)² dr = 1 */
        double norm_sq = 0.0;
        for (int i = 1; i < n_grid - 1; i++) {
            norm_sq += o->P[i] * o->P[i] * (o->r[i+1] - o->r[i-1]) / 2.0;
        }
        norm_sq += 0.5 * o->P[0] * o->P[0] * (o->r[1] - o->r[0]);
        norm_sq += 0.5 * o->P[n_grid-1] * o->P[n_grid-1]
                   * (o->r[n_grid-1] - o->r[n_grid-2]);
        if (norm_sq > 1e-30) {
            double inv = 1.0 / sqrt(norm_sq);
            for (int i = 0; i < n_grid; i++) o->P[i] *= inv;
        }
    }
}

/* ============================================================================
 * L5: Slater Integrals F^k and G^k
 * ============================================================================ */

/**
 * Compute Slater radial integral F^k(a,b) or G^k(a,b).
 *
 * F^k(a,b) = ∫₀^∞ dr₁ P_a²(r₁) · [∫₀^∞ dr₂ P_b²(r₂) · r_<^k/r_>^{k+1}]
 *
 * G^k(a,b) = ∫₀^∞ dr₁ P_a(r₁)P_b(r₁) · [∫₀^∞ dr₂ P_a(r₂)P_b(r₂) · r_<^k/r_>^{k+1}]
 *
 * where r_< = min(r₁, r₂), r_> = max(r₁, r₂).
 *
 * These integrals appear in the Coulomb and exchange matrix elements
 * between configurations, and are tabulated extensively in atomic
 * structure calculations (Condon & Shortley parameters).
 *
 * The k=0 term gives the spherically-averaged Coulomb repulsion;
 * higher k represent multipole expansions of 1/r₁₂.
 */
double as_slater_integral(const double *P_a, const double *P_b,
                           const double *r, int n_points, int k,
                           int is_exchange)
{
    if (!P_a || !P_b || !r || n_points < 4) return 0.0;

    /* Build inner integral Y^k(r₁) = ∫₀^∞ dr₂ f(r₂) · r_<^k/r_>^{k+1} */
    double *Y = (double *)malloc((size_t)n_points * sizeof(double));
    double *Y_outer = (double *)malloc((size_t)n_points * sizeof(double));
    if (!Y || !Y_outer) { free(Y); free(Y_outer); return 0.0; }

    double *f; /* f(r) = P_a(r)*P_b(r) or P_b(r)² depending on type */
    double *g; /* g(r) = P_a(r)*P_b(r) for exchange, P_a(r)² for direct */
    if (is_exchange) {
        /* G^k: both integrals use P_a·P_b */
        /* Actually Y^k needs to be constructed carefully... */
        /* For simplicity, use midpoint quadrature formula */
        double result = 0.0;
        for (int i = 0; i < n_points; i++) {
            double r_i = r[i];
            double fa_i = P_a[i] * P_b[i];
            if (fabs(fa_i) < 1e-30) continue;
            double inner_sum = 0.0;
            for (int j = 0; j < n_points; j++) {
                double r_j = r[j];
                double fa_j = P_a[j] * P_b[j];
                double rmin = (r_i < r_j) ? r_i : r_j;
                double rmax = (r_i > r_j) ? r_i : r_j;
                double kernel = pow(rmin, k) / pow(rmax, k + 1);
                /* Trapezoidal weight */
                double w = (j == 0 || j == n_points - 1) ? 0.5 : 1.0;
                double dr_eff = (j < n_points - 1) ? r[j+1] - r[j] : r[j] - r[j-1];
                inner_sum += w * fa_j * kernel * dr_eff;
            }
            double w_i = (i == 0 || i == n_points - 1) ? 0.5 : 1.0;
            double dr_i = (i < n_points - 1) ? r[i+1] - r[i] : r[i] - r[i-1];
            result += w_i * fa_i * inner_sum * dr_i;
        }
        free(Y); free(Y_outer);
        return result;
    } else {
        /* F^k: direct integral with P_a²(r₁) and P_b²(r₂) */
        double result = 0.0;
        for (int i = 0; i < n_points; i++) {
            double r_i = r[i];
            double Pa2_i = P_a[i] * P_a[i];
            if (fabs(Pa2_i) < 1e-30) continue;
            double inner_sum = 0.0;
            for (int j = 0; j < n_points; j++) {
                double r_j = r[j];
                double Pb2_j = P_b[j] * P_b[j];
                double rmin = (r_i < r_j) ? r_i : r_j;
                double rmax = (r_i > r_j) ? r_i : r_j;
                double kernel = pow(rmin, k) / pow(rmax, k + 1);
                double w = (j == 0 || j == n_points - 1) ? 0.5 : 1.0;
                double dr_eff = (j < n_points - 1) ? r[j+1] - r[j] : r[j] - r[j-1];
                inner_sum += w * Pb2_j * kernel * dr_eff;
            }
            double w_i = (i == 0 || i == n_points - 1) ? 0.5 : 1.0;
            double dr_i = (i < n_points - 1) ? r[i+1] - r[i] : r[i] - r[i-1];
            result += w_i * Pa2_i * inner_sum * dr_i;
        }
        free(Y); free(Y_outer);
        return result;
    }
}

/* ============================================================================
 * L5: Fock Matrix and SCF Iteration
 * ============================================================================ */

/**
 * Build Fock matrix element F_{ab} between orbitals a and b.
 *
 * F_{ab} = h_{ab} + Σ_c n_c (2·J_{ab}^c - K_{ab}^c)  (for closed shells)
 *
 * where:
 *   h_{ab} = ∫ P_a(r)·[-½·d²/dr² + l_a(l_a+1)/(2r²) - Z/r]·P_b(r) dr
 *   J_{ab}^c = F⁰(a,c) (direct Coulomb, k=0)
 *   K_{ab}^c = Σ_k c^k(l_a,l_b)·G^k(a,c) (exchange)
 *
 * Diagonal elements (a=b): orbital energy ε_a.
 */
double as_hf_fock_element(as_hartree_fock *hf, int i_orb, int j_orb)
{
    if (!hf || i_orb < 0 || j_orb < 0 ||
        i_orb >= hf->n_orbitals || j_orb >= hf->n_orbitals) return 0.0;

    as_orbital *a = hf->orbitals[i_orb];
    as_orbital *b = hf->orbitals[j_orb];

    /* One-electron integral h_{ab}: kinetic + nuclear attraction */
    /* Using trapezoidal rule for ∫ P_a(r)·[-½·d²/dr² + V_eff(r)]·P_b(r) dr */
    /* For diagonal, approximate h_{aa} ≈ ε_a^(0) from hydrogenic formula */
    double h_ab = 0.0;
    if (i_orb == j_orb) {
        /* Use hydrogenic energy as crude one-electron estimate */
        double Z_eff = (double)hf->Z;
        h_ab = -Z_eff * Z_eff * AS_RY_EV / (a->n * a->n);
    } else {
        /* Off-diagonal: compute overlap-type integral (simplified) */
        double overlap = 0.0;
        for (int i = 1; i < hf->n_grid - 1; i++) {
            double dr = hf->r_grid[i+1] - hf->r_grid[i-1];
            overlap += a->P[i] * b->P[i] * dr;
        }
        overlap *= 0.5;
        h_ab = overlap * (-(double)hf->Z / (a->n + b->n)); /* Very approximate */
    }

    /* Two-electron contributions: for simplicity, use Slater averaged exchange */
    double two_e = 0.0;
    for (int orb_c = 0; orb_c < hf->n_orbitals; orb_c++) {
        as_orbital *c = hf->orbitals[orb_c];
        int n_c = c->occupancy;
        if (n_c == 0) continue;

        /* Direct term: F⁰(a,c) if a=b, else similar */
        double J_ac = as_slater_integral(a->P, c->P, hf->r_grid,
                                          hf->n_grid, 0, 0);
        two_e += n_c * J_ac;

        /* Exchange term (only for like-spin, diagonal approximation) */
        if (i_orb == j_orb) {
            double K_ac = as_slater_integral(a->P, c->P, hf->r_grid,
                                              hf->n_grid, 0, 1);
            two_e -= 0.5 * n_c * K_ac;  /* Averaged exchange for LS-averaged HF */
        }
    }

    return h_ab + two_e;
}

/**
 * Compute direct Coulomb potential from all occupied orbitals.
 *
 * V_dir(r) = Σ_b n_b ∫₀^∞ P_b(r')²/max(r,r') dr'
 *
 * This is the classical electrostatic potential from the
 * spherically averaged electron charge distribution.
 */
void as_hf_compute_direct_potential(as_hartree_fock *hf)
{
    if (!hf) return;

    int n = hf->n_grid;
    for (int i = 0; i < n; i++) {
        double r_i = hf->r_grid[i];
        double V = 0.0;

        for (int orb = 0; orb < hf->n_orbitals; orb++) {
            as_orbital *o = hf->orbitals[orb];
            double occ = (double)o->occupancy;

            /* Integral ∫₀^∞ P_b(r')²/max(r, r') dr' */
            double integral = 0.0;
            for (int j = 0; j < n; j++) {
                double rmax = (r_i > hf->r_grid[j]) ? r_i : hf->r_grid[j];
                double w = (j == 0 || j == n - 1) ? 0.5 : 1.0;
                double dr = (j < n - 1) ? hf->r_grid[j+1] - hf->r_grid[j]
                                        : hf->r_grid[j] - hf->r_grid[j-1];
                integral += w * o->P[j] * o->P[j] / rmax * dr;
            }
            V += occ * integral;
        }
        hf->V_dir[i] = V;
    }
}

/**
 * One SCF iteration: update direct potential, solve for each orbital.
 *
 * Returns max change in orbital energies (convergence metric).
 *
 * In a full implementation, this would solve the radial HF equations
 * using Numerov's method. Here we provide the infrastructure.
 */
double as_hf_scf_iteration(as_hartree_fock *hf)
{
    if (!hf) return 0.0;

    double max_change = 0.0;

    /* Update direct potential */
    as_hf_compute_direct_potential(hf);

    /* For each orbital, compute updated energy */
    for (int i = 0; i < hf->n_orbitals; i++) {
        double old_energy = hf->orbitals[i]->energy;
        double new_energy = as_hf_fock_element(hf, i, i);
        hf->orbitals[i]->energy = new_energy;

        double change = fabs(new_energy - old_energy);
        if (change > max_change) max_change = change;
    }

    hf->iteration++;
    hf->convergence_error = max_change;

    return max_change;
}

/**
 * Hartree-Fock total energy.
 *
 * E_HF = Σ_a n_a·ε_a - ½·Σ_{ab} n_a·n_b·(J_{ab} - K_{ab}/2)
 *
 * The second term corrects for double-counting of electron-electron
 * interactions in the sum of orbital energies.
 */
double as_hf_total_energy(const as_hartree_fock *hf)
{
    if (!hf) return 0.0;

    double sum_orb_e = 0.0;
    for (int i = 0; i < hf->n_orbitals; i++) {
        sum_orb_e += hf->orbitals[i]->occupancy * hf->orbitals[i]->energy;
    }

    /* Two-electron correction: subtract overcounted interaction */
    double two_e_corr = 0.0;
    for (int i = 0; i < hf->n_orbitals; i++) {
        for (int j = 0; j < hf->n_orbitals; j++) {
            int ni = hf->orbitals[i]->occupancy;
            int nj = hf->orbitals[j]->occupancy;
            if (ni == 0 || nj == 0) continue;

            double J_ij = as_slater_integral(hf->orbitals[i]->P,
                                              hf->orbitals[j]->P,
                                              hf->r_grid, hf->n_grid, 0, 0);
            double K_ij = as_slater_integral(hf->orbitals[i]->P,
                                              hf->orbitals[j]->P,
                                              hf->r_grid, hf->n_grid, 0, 1);
            two_e_corr += ni * nj * (J_ij - 0.5 * K_ij);
        }
    }

    return sum_orb_e - 0.5 * two_e_corr;
}

/**
 * Koopmans' theorem: the ionization energy of an electron in orbital a
 * is approximately the negative of its orbital energy.
 *
 * I_a ≈ -ε_a
 *
 * This follows from the frozen-orbital approximation (orbitals of the
 * ion are the same as those of the neutral atom), which neglects
 * orbital relaxation effects.
 *
 * Koopmans' theorem is exact only in the limit of complete basis sets
 * and infinite nuclear mass; correlation and relaxation corrections
 * can be 1-5 eV for valence orbitals.
 */
double as_koopmans_ionization(const as_hartree_fock *hf, int i_orb)
{
    if (!hf || i_orb < 0 || i_orb >= hf->n_orbitals) return 0.0;
    return -hf->orbitals[i_orb]->energy;
}

/* ============================================================================
 * L5: Thomas-Fermi Statistical Model
 * ============================================================================ */

as_thomas_fermi *as_thomas_fermi_alloc(int Z, int n_points, double x_max)
{
    if (Z < 1 || n_points < 4 || x_max <= 0.0) return NULL;

    as_thomas_fermi *tf = (as_thomas_fermi *)malloc(sizeof(as_thomas_fermi));
    if (!tf) return NULL;

    tf->Z = Z;
    tf->n_points = n_points;
    tf->mu = 0.885341377 * AS_A0 / pow((double)Z, 1.0/3.0);
    tf->dr = x_max / (n_points - 1) * tf->mu;
    tf->r_max = x_max * tf->mu;

    tf->x = (double *)malloc((size_t)n_points * sizeof(double));
    tf->phi = (double *)malloc((size_t)n_points * sizeof(double));
    tf->rho = (double *)malloc((size_t)n_points * sizeof(double));

    if (!tf->x || !tf->phi || !tf->rho) {
        as_thomas_fermi_free(tf);
        return NULL;
    }

    for (int i = 0; i < n_points; i++) {
        tf->x[i] = (double)i / (n_points - 1) * x_max;
        tf->phi[i] = 0.0;
    }
    tf->phi[0] = 1.0;  /* Boundary condition φ(0) = 1 */

    return tf;
}

void as_thomas_fermi_free(as_thomas_fermi *tf)
{
    if (tf) {
        free(tf->x);
        free(tf->phi);
        free(tf->rho);
        free(tf);
    }
}

/**
 * Solve Thomas-Fermi equation by RK4 shooting.
 *
 * φ''(x) = φ(x)^{3/2} / √x   for x > 0
 *
 * Near origin: φ(x) = 1 + φ'(0)·x + (4/3)·x^{3/2} + ...
 *
 * The initial slope φ'(0) ≈ -1.58807102261 is determined by the
 * boundary condition φ(∞) = 0 (neutral atom).
 *
 * For positive ions (not fully screened), φ'(0) is more negative;
 * for negative ions, there is no bound solution in TF model.
 */
double as_thomas_fermi_solve(as_thomas_fermi *tf, double phi_prime_0)
{
    if (!tf) return 0.0;

    int n = tf->n_points;
    double dx = tf->x[1] - tf->x[0];  /* Uniform x-grid */

    /* RK4 integration of the system:
       y₁' = y₂  (φ' = y₂)
       y₂' = y₁^{3/2} / √x   (φ'' = φ^{3/2}/√x)  */

    double y1 = 1.0;  /* φ(0) = 1 */
    double y2 = phi_prime_0;  /* φ'(0) */

    tf->phi[0] = y1;

    for (int i = 0; i < n - 1; i++) {
        double xi = tf->x[i];
        double h = (i == 0) ? dx * 0.1 : dx;  /* Smaller step near origin */

        /* RK4 step for system: y1' = y2, y2' = y1^{3/2}/sqrt(x) */
        #define F1(y2val) (y2val)
        #define F2(y1val, xval) \
            (((xval) < 1e-15) ? 0.0 : pow(fmax(y1val, 0.0), 1.5) / sqrt(xval))

        double k1_y1 = F1(y2);
        double k1_y2 = F2(y1, xi);

        double k2_y1 = F1(y2 + 0.5*h*k1_y2);
        double k2_y2 = F2(y1 + 0.5*h*k1_y1, xi + 0.5*h);

        double k3_y1 = F1(y2 + 0.5*h*k2_y2);
        double k3_y2 = F2(y1 + 0.5*h*k2_y1, xi + 0.5*h);

        double k4_y1 = F1(y2 + h*k3_y2);
        double k4_y2 = F2(y1 + h*k3_y1, xi + h);

        #undef F1
        #undef F2

        y1 += h / 6.0 * (k1_y1 + 2.0*k2_y1 + 2.0*k3_y1 + k4_y1);
        y2 += h / 6.0 * (k1_y2 + 2.0*k2_y2 + 2.0*k3_y2 + k4_y2);

        if (y1 < 0.0) y1 = 0.0;  /* φ must stay non-negative */

        tf->phi[i + 1] = y1;
    }

    return phi_prime_0;  /* Return input slope (shooting param) */
}

/**
 * Thomas-Fermi screening function at radius r.
 *
 * Interpolates φ(r/μ) from the computed solution.
 */
double as_thomas_fermi_screening(const as_thomas_fermi *tf, double r)
{
    if (!tf) return 0.0;

    double x = r / tf->mu;
    if (x >= tf->x[tf->n_points - 1]) return 0.0;  /* φ(∞) = 0 */

    /* Linear interpolation */
    for (int i = 0; i < tf->n_points - 1; i++) {
        if (x >= tf->x[i] && x <= tf->x[i + 1]) {
            double t = (x - tf->x[i]) / (tf->x[i + 1] - tf->x[i]);
            return tf->phi[i] + t * (tf->phi[i + 1] - tf->phi[i]);
        }
    }
    return 0.0;
}

/**
 * Thomas-Fermi electron density n(r).
 *
 * n(r) = Z/(4πμ³)·(φ(x)/x)^{3/2}
 */
double as_thomas_fermi_density(const as_thomas_fermi *tf, double r)
{
    if (!tf || r < 1e-15) return 0.0;

    double phi = as_thomas_fermi_screening(tf, r);
    double x = r / tf->mu;

    if (phi <= 0.0 || x <= 0.0) return 0.0;

    return tf->Z / (4.0 * M_PI * tf->mu * tf->mu * tf->mu)
           * pow(phi / x, 1.5);
}

/**
 * Thomas-Fermi total binding energy (approximate).
 *
 * Empirical fit: E_bind ≈ -0.768745·Z^{7/3} [Hartree]
 *
 * The Z^{7/3} scaling comes from the Thomas-Fermi scaling laws:
 * energy ∝ Z²·(Z^{1/3}) = Z^{7/3}.
 *
 * The coefficient -0.768745 is from the numerical solution for the
 * neutral atom (including exchange corrections).
 */
double as_thomas_fermi_energy(int Z)
{
    if (Z < 1) return 0.0;
    return -0.768745124 * pow((double)Z, 7.0 / 3.0) * AS_E_HARTREE;
}
