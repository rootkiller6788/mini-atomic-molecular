/**
 * @file ultrafast_core.c
 * @brief Core Memory Management and Basic Wavefunction Operations
 *
 * Implements memory allocation/deallocation for all data structures,
 * plus fundamental wavefunction operations: normalization, expectation
 * values, overlap integrals, and spatial grid management.
 *
 * Knowledge Points Implemented:
 *   L1 - Grid discretization of continuous space
 *   L1 - Complex wavefunction representation in position basis
 *   L2 - Wavefunction normalization (Born rule)
 *   L3 - Hilbert space inner product via quadrature
 *   L4 - Expectation value calculation (quantum postulates)
 *   L5 - Trapezoidal integration on uniform grid
 */

#include "ultrafast.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * L1+L5: Grid Operations
 * ============================================================================ */

/**
 * Allocate and initialize a 1D spatial grid.
 *
 * The grid discretizes position space [x_min, x_max] into n_points
 * uniformly spaced points. Also precomputes the momentum-space grid
 * for Fourier split-operator methods.
 *
 * Momentum grid: k_j = 2*pi*j / (n_points * dx) for j in [0, n_points/2-1]
 *                k_j = 2*pi*(j - n_points) / (n_points * dx) for j in [n_points/2, n_points-1]
 *
 * This satisfies the Nyquist criterion: k_max = pi/dx.
 */
ud_grid_1d* ud_grid_1d_alloc(int n_points, double x_min, double x_max)
{
    if (n_points < 4) return NULL;
    if (x_min >= x_max) return NULL;

    ud_grid_1d *grid = (ud_grid_1d*)malloc(sizeof(ud_grid_1d));
    if (!grid) return NULL;

    grid->n_points = n_points;
    grid->x_min = x_min;
    grid->x_max = x_max;
    grid->dx = (x_max - x_min) / (n_points - 1);

    grid->x = (double*)malloc((size_t)n_points * sizeof(double));
    grid->k = (double*)malloc((size_t)n_points * sizeof(double));
    if (!grid->x || !grid->k) {
        ud_grid_1d_free(grid);
        return NULL;
    }

    /* Position grid points */
    for (int i = 0; i < n_points; i++) {
        grid->x[i] = x_min + i * grid->dx;
    }

    /* Momentum grid (FFT ordering convention) */
    grid->dk = 2.0 * M_PI / (n_points * grid->dx);
    int n_half = n_points / 2;
    for (int i = 0; i < n_half; i++) {
        grid->k[i] = i * grid->dk;
    }
    for (int i = n_half; i < n_points; i++) {
        grid->k[i] = (i - n_points) * grid->dk;
    }

    return grid;
}

void ud_grid_1d_free(ud_grid_1d *grid)
{
    if (grid) {
        free(grid->x);
        free(grid->k);
        free(grid);
    }
}

/* ============================================================================
 * L1: Wavefunction Allocation
 * ============================================================================ */

/**
 * Allocate a wavefunction on an existing grid.
 *
 * The wavefunction stores complex amplitudes at each grid point.
 * For multi-state systems (n_states > 1), the psi array is interleaved:
 * psi[0..n-1] = state 0, psi[n..2n-1] = state 1, etc.
 */
ud_wavefunction_1d* ud_wavefunction_1d_alloc(ud_grid_1d *grid, int n_states)
{
    if (!grid || n_states < 1) return NULL;

    ud_wavefunction_1d *wf = (ud_wavefunction_1d*)malloc(sizeof(ud_wavefunction_1d));
    if (!wf) return NULL;

    wf->grid = grid;
    wf->n_states = n_states;
    wf->norm = 0.0;

    size_t total = (size_t)grid->n_points * (size_t)n_states;
    wf->psi = (ud_complex*)malloc(total * sizeof(ud_complex));
    if (!wf->psi) {
        free(wf);
        return NULL;
    }

    /* Initialize to zero */
    for (size_t i = 0; i < total; i++) {
        wf->psi[i][0] = 0.0;
        wf->psi[i][1] = 0.0;
    }

    return wf;
}

void ud_wavefunction_1d_free(ud_wavefunction_1d *wf)
{
    if (wf) {
        free(wf->psi);
        free(wf);
    }
}

/* ============================================================================
 * L1: Potential Allocation
 * ============================================================================ */

ud_potential_1d* ud_potential_1d_alloc(ud_grid_1d *grid)
{
    if (!grid) return NULL;

    ud_potential_1d *pot = (ud_potential_1d*)malloc(sizeof(ud_potential_1d));
    if (!pot) return NULL;

    pot->n_points = grid->n_points;
    pot->values = (double*)calloc((size_t)grid->n_points, sizeof(double));
    pot->derivs = (double*)calloc((size_t)grid->n_points, sizeof(double));
    pot->v_min = 0.0;
    pot->r_eq = 0.0;
    pot->dissoc_energy = 0.0;
    pot->name[0] = '\0';

    if (!pot->values || !pot->derivs) {
        ud_potential_1d_free(pot);
        return NULL;
    }

    return pot;
}

void ud_potential_1d_free(ud_potential_1d *pot)
{
    if (pot) {
        free(pot->values);
        free(pot->derivs);
        free(pot);
    }
}

/* ============================================================================
 * L1: Observable Allocation
 * ============================================================================ */

ud_observable* ud_observable_alloc(int n_steps)
{
    if (n_steps < 1) return NULL;

    ud_observable *obs = (ud_observable*)malloc(sizeof(ud_observable));
    if (!obs) return NULL;

    obs->n_steps = n_steps;
    obs->dt = 0.0;

    obs->time = (double*)calloc((size_t)n_steps, sizeof(double));
    obs->value = (double*)calloc((size_t)n_steps, sizeof(double));
    obs->real_part = (double*)calloc((size_t)n_steps, sizeof(double));
    obs->imag_part = (double*)calloc((size_t)n_steps, sizeof(double));

    if (!obs->time || !obs->value || !obs->real_part || !obs->imag_part) {
        ud_observable_free(obs);
        return NULL;
    }

    return obs;
}

void ud_observable_free(ud_observable *obs)
{
    if (obs) {
        free(obs->time);
        free(obs->value);
        free(obs->real_part);
        free(obs->imag_part);
        free(obs);
    }
}

/* ============================================================================
 * L1: Density Matrix Allocation
 * ============================================================================ */

ud_density_matrix* ud_density_matrix_alloc(int n_levels)
{
    if (n_levels < 2) return NULL;

    ud_density_matrix *dm = (ud_density_matrix*)malloc(sizeof(ud_density_matrix));
    if (!dm) return NULL;

    dm->n_levels = n_levels;
    size_t size = (size_t)n_levels * (size_t)n_levels;

    dm->matrix = (ud_complex*)calloc(size, sizeof(ud_complex));
    dm->hamiltonian = (ud_complex*)calloc(size, sizeof(ud_complex));
    dm->populations = (double*)calloc((size_t)n_levels, sizeof(double));
    dm->coherences = (double*)calloc((size_t)n_levels, sizeof(double));
    dm->purity = 0.0;
    dm->entropy_vn = 0.0;

    if (!dm->matrix || !dm->hamiltonian || !dm->populations || !dm->coherences) {
        ud_density_matrix_free(dm);
        return NULL;
    }

    return dm;
}

void ud_density_matrix_free(ud_density_matrix *dm)
{
    if (dm) {
        free(dm->matrix);
        free(dm->hamiltonian);
        free(dm->populations);
        free(dm->coherences);
        free(dm);
    }
}

/* ============================================================================
 * L2+L5: Wavefunction Norm (Trapezoidal Integration)
 * ============================================================================ */

/**
 * Compute the L2 norm of a 1D wavefunction using composite trapezoidal rule.
 *
 * ||psi||^2 = integral_{x_min}^{x_max} |psi(x)|^2 dx
 *           ~ dx * (0.5*|psi_0|^2 + sum_{i=1}^{n-2} |psi_i|^2 + 0.5*|psi_{n-1}|^2)
 *
 * The Born interpretation of quantum mechanics requires:
 *   integral |psi(x)|^2 dx = 1
 * for a valid quantum state (probability conservation).
 */
double ud_wavefunction_norm(const ud_wavefunction_1d *wf)
{
    if (!wf || !wf->grid || !wf->psi) return 0.0;

    int n = wf->grid->n_points;
    double dx = wf->grid->dx;
    double sum = 0.0;

    /* Interior points */
    for (int i = 1; i < n - 1; i++) {
        sum += ud_complex_norm2(wf->psi[i]);
    }

    /* Boundary points with half-weight */
    sum += 0.5 * ud_complex_norm2(wf->psi[0]);
    sum += 0.5 * ud_complex_norm2(wf->psi[n - 1]);

    return sqrt(dx * sum);
}

/* ============================================================================
 * L2: Wavefunction Normalization (Born Rule)
 * ============================================================================ */

/**
 * Normalize the wavefunction to unit L2 norm.
 *
 * psi_normalized(x) = psi(x) / ||psi||
 *
 * This enforces the Born probability interpretation:
 * P(x in [a,b]) = integral_a^b |psi(x)|^2 dx is a valid probability.
 *
 * If the norm is zero (degenerate case), the function returns without
 * modifying the wavefunction to avoid division by zero.
 */
void ud_wavefunction_normalize(ud_wavefunction_1d *wf)
{
    if (!wf || !wf->grid || !wf->psi) return;

    double norm = ud_wavefunction_norm(wf);
    if (norm < 1e-300) return;  /* Avoid division by zero for null state */

    int n = wf->grid->n_points;
    double inv_norm = 1.0 / norm;

    for (int i = 0; i < n; i++) {
        wf->psi[i][0] *= inv_norm;
        wf->psi[i][1] *= inv_norm;
    }

    wf->norm = 1.0;
}

/* ============================================================================
 * L4: Expectation Value of a Local Operator
 * ============================================================================ */

/**
 * Compute <A> = <psi|A|psi> for a diagonal (local) operator A(x).
 *
 * For position-space representation:
 *   <A> = integral psi*(x) * A(x) * psi(x) dx
 *       = integral |psi(x)|^2 * A(x) dx
 *
 * Uses composite trapezoidal integration for O(N) computation.
 * This is the fundamental link between quantum formalism and measurement:
 * the expectation value predicts the average result of many measurements.
 *
 * @param wf              Normalized wavefunction
 * @param operator_values Array of A(x) on the grid
 * @return Expectation value <A>
 */
double ud_expectation_value(const ud_wavefunction_1d *wf,
                            const double *operator_values)
{
    if (!wf || !wf->grid || !wf->psi || !operator_values) return 0.0;

    int n = wf->grid->n_points;
    double dx = wf->grid->dx;
    double sum = 0.0;

    for (int i = 1; i < n - 1; i++) {
        sum += ud_complex_norm2(wf->psi[i]) * operator_values[i];
    }
    sum += 0.5 * ud_complex_norm2(wf->psi[0]) * operator_values[0];
    sum += 0.5 * ud_complex_norm2(wf->psi[n - 1]) * operator_values[n - 1];

    return dx * sum;
}

/* ============================================================================
 * L4: Position Expectation <x>
 * ============================================================================ */

double ud_expectation_x(const ud_wavefunction_1d *wf)
{
    if (!wf || !wf->grid) return 0.0;
    return ud_expectation_value(wf, wf->grid->x);
}

/* ============================================================================
 * L4: Momentum Expectation <p> = -i*hbar * <psi|d/dx|psi>
 * ============================================================================ */

/**
 * Compute <p> using the 3-point central finite difference gradient.
 *
 * d(psi)/dx at i ~ (psi_{i+1} - psi_{i-1}) / (2*dx)
 *
 * Then <p> = -i * hbar * sum_i psi*_i * (d(psi)/dx)_i * dx
 *
 * At boundaries (i=0, i=n-1), use forward/backward 2-point differences.
 * The momentum operator is the generator of spatial translations in
 * quantum mechanics, fundamental to the Heisenberg uncertainty principle.
 */
double ud_expectation_p(const ud_wavefunction_1d *wf)
{
    if (!wf || !wf->grid || !wf->psi) return 0.0;

    int n = wf->grid->n_points;
    double dx = wf->grid->dx;
    double two_dx = 2.0 * dx;
    double sum = 0.0;

    /* Interior points: central difference */
    for (int i = 1; i < n - 1; i++) {
        /* Gradient: (psi[i+1] - psi[i-1]) / (2*dx) */
        double grad_re = (wf->psi[i+1][0] - wf->psi[i-1][0]) / two_dx;
        double grad_im = (wf->psi[i+1][1] - wf->psi[i-1][1]) / two_dx;

        /* psi*_i * grad_i = (re - i*im) * (grad_re + i*grad_im) */
        /* Imaginary part of this:  re*grad_im - im*grad_re */
        sum += wf->psi[i][0] * grad_im - wf->psi[i][1] * grad_re;
    }

    /* Forward difference at left boundary */
    {
        double grad_re = (wf->psi[1][0] - wf->psi[0][0]) / dx;
        double grad_im = (wf->psi[1][1] - wf->psi[0][1]) / dx;
        sum += 0.5 * (wf->psi[0][0] * grad_im - wf->psi[0][1] * grad_re);
    }

    /* Backward difference at right boundary */
    {
        double grad_re = (wf->psi[n-1][0] - wf->psi[n-2][0]) / dx;
        double grad_im = (wf->psi[n-1][1] - wf->psi[n-2][1]) / dx;
        sum += 0.5 * (wf->psi[n-1][0] * grad_im - wf->psi[n-1][1] * grad_re);
    }

    /* <p> = hbar * Im(<psi|d/dx|psi>) actually: <p> = hbar * Im(integral psi* d(psi)/dx dx)
       The factor: integral psi* * d(psi)/dx dx is computed above as sum*dx,
       then <p> = -i*hbar * that = hbar * Im(...) */
    return UD_HBAR * dx * sum;
}

/* ============================================================================
 * L4: Kinetic Energy Expectation <T> = <p^2>/(2m)
 * ============================================================================ */

/**
 * Compute kinetic energy using the 3-point Laplacian finite difference.
 *
 * d^2(psi)/dx^2 at i ~ (psi_{i+1} - 2*psi_i + psi_{i-1}) / dx^2
 *
 * Then <T> = -(hbar^2/(2m)) * integral psi* * d^2(psi)/dx^2 dx
 *
 * This is the kinetic energy operator from the Schrodinger equation:
 *   T = -(hbar^2/(2m)) * d^2/dx^2
 */
double ud_expectation_kinetic(const ud_wavefunction_1d *wf, double mass)
{
    if (!wf || !wf->grid || !wf->psi || mass <= 0.0) return 0.0;

    int n = wf->grid->n_points;
    double dx = wf->grid->dx;
    double dx2 = dx * dx;
    double prefactor = -0.5 / mass;  /* in atomic units, hbar = 1; in SI: -hbar^2/(2m) */
    double sum = 0.0;

    /* Interior points: central 3-point Laplacian */
    for (int i = 1; i < n - 1; i++) {
        /* Laplacian: psi_{i+1} - 2*psi_i + psi_{i-1} */
        double lap_re = wf->psi[i+1][0] - 2.0*wf->psi[i][0] + wf->psi[i-1][0];
        double lap_im = wf->psi[i+1][1] - 2.0*wf->psi[i][1] + wf->psi[i-1][1];

        /* Re(psi*_i * lap_i) = re_i*lap_re + im_i*lap_im */
        sum += wf->psi[i][0] * lap_re + wf->psi[i][1] * lap_im;
    }

    /* Left boundary */
    {
        double lap_re = wf->psi[2][0] - 2.0*wf->psi[1][0] + wf->psi[0][0];
        double lap_im = wf->psi[2][1] - 2.0*wf->psi[1][1] + wf->psi[0][1];
        sum += 0.5 * (wf->psi[0][0] * lap_re + wf->psi[0][1] * lap_im);
    }

    /* Right boundary */
    {
        double lap_re = wf->psi[n-1][0] - 2.0*wf->psi[n-2][0] + wf->psi[n-3][0];
        double lap_im = wf->psi[n-1][1] - 2.0*wf->psi[n-2][1] + wf->psi[n-3][1];
        sum += 0.5 * (wf->psi[n-1][0] * lap_re + wf->psi[n-1][1] * lap_im);
    }

    return prefactor * sum / dx2 * dx;
}

/* ============================================================================
 * L4: Position Uncertainty sigma_x = sqrt(<x^2> - <x>^2)
 * ============================================================================ */

double ud_uncertainty_x(const ud_wavefunction_1d *wf)
{
    if (!wf || !wf->grid || !wf->psi) return 0.0;

    int n = wf->grid->n_points;
    double dx = wf->grid->dx;

    double ex = ud_expectation_x(wf);

    /* Compute <x^2> */
    double ex2 = 0.0;
    for (int i = 1; i < n - 1; i++) {
        double x2 = wf->grid->x[i] * wf->grid->x[i];
        ex2 += ud_complex_norm2(wf->psi[i]) * x2;
    }
    ex2 += 0.5 * ud_complex_norm2(wf->psi[0]) * wf->grid->x[0] * wf->grid->x[0];
    ex2 += 0.5 * ud_complex_norm2(wf->psi[n-1]) * wf->grid->x[n-1] * wf->grid->x[n-1];
    ex2 *= dx;

    double var_x = ex2 - ex * ex;
    return (var_x > 0.0) ? sqrt(var_x) : 0.0;
}

/* ============================================================================
 * L4: Momentum Uncertainty sigma_p = sqrt(<p^2> - <p>^2)
 * ============================================================================ */

double ud_uncertainty_p(const ud_wavefunction_1d *wf)
{
    if (!wf || !wf->grid || !wf->psi) return 0.0;

    int n = wf->grid->n_points;
    double dx = wf->grid->dx;
    double dx2 = dx * dx;

    /* <p^2> via Laplacian: <p^2> = -hbar^2 * integral psi* d^2(psi)/dx^2 dx */
    double sum_lap = 0.0;
    for (int i = 1; i < n - 1; i++) {
        double lap_re = wf->psi[i+1][0] - 2.0*wf->psi[i][0] + wf->psi[i-1][0];
        double lap_im = wf->psi[i+1][1] - 2.0*wf->psi[i][1] + wf->psi[i-1][1];
        sum_lap += wf->psi[i][0] * lap_re + wf->psi[i][1] * lap_im;
    }
    /* Boundary contributions */
    {
        double lap_re = wf->psi[2][0] - 2.0*wf->psi[1][0] + wf->psi[0][0];
        double lap_im = wf->psi[2][1] - 2.0*wf->psi[1][1] + wf->psi[0][1];
        sum_lap += 0.5 * (wf->psi[0][0] * lap_re + wf->psi[0][1] * lap_im);
    }
    {
        double lap_re = wf->psi[n-1][0] - 2.0*wf->psi[n-2][0] + wf->psi[n-3][0];
        double lap_im = wf->psi[n-1][1] - 2.0*wf->psi[n-2][1] + wf->psi[n-3][1];
        sum_lap += 0.5 * (wf->psi[n-1][0] * lap_re + wf->psi[n-1][1] * lap_im);
    }

    double p2 = -UD_HBAR * UD_HBAR * sum_lap / dx2 * dx;
    double p = ud_expectation_p(wf);
    double var_p = p2 - p * p;
    return (var_p > 0.0) ? sqrt(var_p) : 0.0;
}

/* ============================================================================
 * L4: Autocorrelation Function C(t) = <psi(0)|psi(t)>
 * ============================================================================ */

/**
 * Compute the time autocorrelation of the wavefunction.
 *
 * C(t) = <psi(0)|psi(t)> = integral psi*(x,0) * psi(x,t) dx
 *
 * This is the central quantity for extracting spectra:
 * The absorption spectrum sigma(omega) is proportional to the
 * Fourier transform of the autocorrelation function.
 *
 * sigma(omega) ~ omega * integral_{-inf}^{inf} C(t) * exp(i*omega*t) dt
 *
 * (Wiener-Khinchin theorem applied to quantum dynamics, Tannor 2007)
 */
void ud_autocorrelation(const ud_wavefunction_1d *psi0,
                        const ud_wavefunction_1d *psit,
                        ud_complex result)
{
    if (!psi0 || !psit || !psi0->grid || !psit->grid || !result) {
        if (result) { result[0] = 0.0; result[1] = 0.0; }
        return;
    }

    int n = psi0->grid->n_points;
    double dx = psi0->grid->dx;
    double re = 0.0, im = 0.0;

    for (int i = 1; i < n - 1; i++) {
        /* psi0*_i * psit_i = (a - ib)*(c + id) = (ac+bd) + i(ad-bc) */
        double a = psi0->psi[i][0], b = psi0->psi[i][1];
        double c = psit->psi[i][0], d = psit->psi[i][1];
        re += a*c + b*d;
        im += a*d - b*c;
    }
    /* Boundary half-weights */
    {
        double a = psi0->psi[0][0], b = psi0->psi[0][1];
        double c = psit->psi[0][0], d = psit->psi[0][1];
        re += 0.5*(a*c + b*d);
        im += 0.5*(a*d - b*c);
    }
    {
        double a = psi0->psi[n-1][0], b = psi0->psi[n-1][1];
        double c = psit->psi[n-1][0], d = psit->psi[n-1][1];
        re += 0.5*(a*c + b*d);
        im += 0.5*(a*d - b*c);
    }

    result[0] = re * dx;
    result[1] = im * dx;
}
