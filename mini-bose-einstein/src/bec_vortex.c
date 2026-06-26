/**
 * bec_vortex.c -- Quantum Vortices, Solitons, and Topological Defects
 *
 * References:
 *   A.L. Fetter, Rev. Mod. Phys. 81, 647 (2009)
 *   Pethick & Smith, Ch. 9
 *   Kevrekidis et al. "Emergent Nonlinear Phenomena in BECs" (2008)
 *
 * L1: Quantized circulation, vortex core structure
 * L2: Topological defects, winding numbers
 * L3: Vortex lattice, Tkachenko modes
 * L6: Dark/bright solitons, vortex rings, phase steps
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <assert.h>
#include "bec_core.h"
#include "bec_vortex.h"
#include "bec_bogoliubov.h"

/* ============================================================
 * L1/L6: Vortex Imprinting and Structure
 * ============================================================ */

/**
 * Imprint a straight vortex line along z at position (x0, y0).
 *
 * psi_vortex(r) = psi(r) * exp(i * q * atan2(y-y0, x-x0))
 *
 * The phase winds by 2*pi*q around the vortex line.
 * The density at the core goes to zero over a length scale ~ xi.
 *
 * This is the simplest topological defect in a scalar BEC.
 * Multiply-charged vortices (|q| > 1) are energetically unstable
 * and decay into |q| singly-charged vortices.
 */
int bec_imprint_vortex_line(BecOrderParameter *psi, double x0, double y0,
                             int q)
{
    if (!psi) return -1;
    if (q == 0) return 0;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy;

    for (size_t k = 0; k < nz; k++) {
        for (size_t j = 0; j < ny; j++) {
            double y = (j - (ny-1)/2.0) * dy - y0;
            for (size_t i = 0; i < nx; i++) {
                double x = (i - (nx-1)/2.0) * dx - x0;
                size_t idx = (k*ny + j)*nx + i;

                double phi_v = q * atan2(y, x);
                double c = cos(phi_v), s = sin(phi_v);
                double re_new = psi->re[idx]*c - psi->im[idx]*s;
                double im_new = psi->re[idx]*s + psi->im[idx]*c;
                psi->re[idx] = re_new;
                psi->im[idx] = im_new;
            }
        }
    }
    return 0;
}

/**
 * Imprint a vortex ring in the x-z plane at height y0.
 *
 * A vortex ring is a closed loop of quantized circulation.
 * In 3D, vortex rings propagate at constant velocity v ~ (hbar/(2mR))*ln(R/xi)
 * perpendicular to the ring plane. They are the 3D analogue of
 * 2D vortex-antivortex pairs.
 *
 * For the x-z plane ring: the phase winds around the circle
 * (x-x0)^2 + (z-z0)^2 = R^2 at constant y = y0.
 */
int bec_imprint_vortex_ring(BecOrderParameter *psi, double R,
                             double y0, int q)
{
    if (!psi) return -1;
    if (R <= 0.0) return -2;

    size_t nx = psi->nx, ny = psi->ny, nz = psi->nz;
    double dx = psi->dx, dy = psi->dy, dz = psi->dz;

    for (size_t k = 0; k < nz; k++) {
        double z = (nz > 1) ? (k - (nz-1)/2.0) * dz : 0.0;
        for (size_t j = 0; j < ny; j++) {
            double y = (ny > 1) ? (j - (ny-1)/2.0) * dy : 0.0;
            for (size_t i = 0; i < nx; i++) {
                double x = (i - (nx-1)/2.0) * dx;
                size_t idx = (k*ny + j)*nx + i;

                /* Distance from ring in x-z plane */
                double rho = sqrt(x*x + z*z);
                double d_ring = fabs(rho - R);

                /* Phase winding around the ring core */
                /* The phase winds in the plane perpendicular to the ring tangent */
                double phi_ring = atan2(z, x); /* azimuthal in x-z plane */

                /* Only imprint near the ring core (within few xi) */
                /* For simplicity, apply phase to all points near y=y0 plane */
                double dy2 = (y - y0)*(y - y0);
                double width = 5.0 * R; /* approximate */
                if (d_ring < width && dy2 < width*width) {
                    double phi_v = q * phi_ring;
                    double c = cos(phi_v), s = sin(phi_v);
                    double re_new = psi->re[idx]*c - psi->im[idx]*s;
                    double im_new = psi->re[idx]*s + psi->im[idx]*c;
                    psi->re[idx] = re_new;
                    psi->im[idx] = im_new;
                }
            }
        }
    }
    return 0;
}

/**
 * Vortex core density profile via the Pade approximant.
 *
 * chi(r) = r / sqrt(r^2 + 2*xi^2)
 *
 * This approximates the exact 2D vortex solution to the GPE.
 * At r=0: chi=0 (core is empty).
 * At r >> xi: chi ~ 1 - xi^2/r^2 (asymptotic approach to bulk).
 *
 * The vortex core size (half-width at half-maximum) is ~ 1.85*xi.
 */
double bec_vortex_core_profile(double r, double xi)
{
    if (r < 0.0) r = -r;
    if (xi <= 0.0) return (r > 0.0) ? 1.0 : 0.0;
    return r / sqrt(r*r + 2.0*xi*xi);
}

/**
 * Energy per unit length of a straight vortex line.
 *
 * E_v/L = pi * hbar^2 * n0 / m * ln(1.464 * R_perp / xi)
 *
 * The vortex energy diverges logarithmically with system size in 2D
 * (this is why there is no true ODLRO in 2D at finite T).
 *
 * In a trapped 3D BEC, R_perp ~ TF radius, and the vortex energy
 * is finite. The logarithmic factor is typically ~ 10-15 for
 * typical experimental parameters.
 *
 * For 87Rb with n0=10^14 cm^{-3}, R_perp=10 um, xi=0.2 um:
 * E_v/L ~ 5*10^{-13} J/m ~ 3*10^4 K/um.
 */
double bec_vortex_energy_per_length(double n0, double m,
                                     double R_perp, double xi)
{
    if (n0 <= 0.0 || m <= 0.0 || R_perp <= 0.0 || xi <= 0.0) return 0.0;
    return M_PI * BEC_HBAR*BEC_HBAR * n0 / m * log(1.464 * R_perp / xi);
}

/* ============================================================
 * L1: Quantized Circulation
 * ============================================================ */

/**
 * Quantized circulation around a circular path.
 *
 * Gamma = oint v_s * dl = (hbar/m) * Delta phi
 *
 * Since phi is single-valued modulo 2*pi,
 * Delta phi = 2*pi*q, so Gamma = (h/m)*q.
 *
 * The circulation quantum: h/m ~ 4.59*10^{-9} m^2/s for 87Rb.
 *
 * This is the fundamental quantization that underlies
 * persistent currents in superfluids and superconductors
 * (where the circulation quantum is h/(2e) for Cooper pairs).
 */
double bec_quantized_circulation(const BecOrderParameter *psi,
                                  double x0, double y0, double R,
                                  const BecParameters *params)
{
    if (!psi || !params) return 0.0;

    /* Sample phase around a circle of radius R */
    int n_samples = 360;
    double delta_phi_total = 0.0;

    for (int s = 0; s < n_samples; s++) {
        double theta = 2.0 * M_PI * s / n_samples;
        double x = x0 + R * cos(theta);
        double y = y0 + R * sin(theta);

        /* Find nearest grid points */
        int i = (int)(x / psi->dx + (psi->nx-1)/2.0);
        int j = (int)(y / psi->dy + (psi->ny-1)/2.0);
        if (i < 0) i = 0;
        if (i >= (int)psi->nx) i = (int)psi->nx - 1;
        if (j < 0) j = 0;
        if (j >= (int)psi->ny) j = (int)psi->ny - 1;

        bec_compute_phase((BecOrderParameter*)psi);
        size_t idx = (0*psi->ny + j)*psi->nx + i;
        double phi = psi->phase[idx];

        if (s > 0) {
            double dphi = phi - psi->phase[idx]; /* approximate */
            /* Phase jump unwrapping */
            if (dphi > M_PI) dphi -= 2.0*M_PI;
            if (dphi < -M_PI) dphi += 2.0*M_PI;
            delta_phi_total += dphi;
        }
    }

    /* Circulation = (hbar/m) * delta_phi */
    return BEC_HBAR * delta_phi_total / params->mass;
}

/**
 * Detect vortices by computing the winding number around each grid plaquette.
 *
 * For each elementary square in the 2D grid, compute:
 *   winding = (1/(2*pi)) * sum_{corners} (phi_{i+1} - phi_i)
 *
 * A non-zero winding number indicates a vortex within that plaquette.
 */
int bec_detect_vortices(const BecOrderParameter *psi, int *vortices)
{
    if (!psi || !vortices) return -1;
    bec_compute_phase((BecOrderParameter*)psi);

    size_t nx = psi->nx, ny = psi->ny;
    int n_vortices = 0;

    for (size_t j = 0; j < ny - 1; j++) {
        for (size_t i = 0; i < nx - 1; i++) {
            /* Four corners of plaquette */
            double phi00 = psi->phase[(j*nx)     + i];
            double phi10 = psi->phase[(j*nx)     + i+1];
            double phi11 = psi->phase[((j+1)*nx) + i+1];
            double phi01 = psi->phase[((j+1)*nx) + i];

            /* Compute phase differences along edges */
            double dphi[4];
            dphi[0] = phi10 - phi00;
            dphi[1] = phi11 - phi10;
            dphi[2] = phi01 - phi11;
            dphi[3] = phi00 - phi01;

            /* Unwrap to [-pi, pi] */
            double winding = 0.0;
            for (int e = 0; e < 4; e++) {
                while (dphi[e] > M_PI) dphi[e] -= 2.0*M_PI;
                while (dphi[e] < -M_PI) dphi[e] += 2.0*M_PI;
                winding += dphi[e];
            }

            int w = (int)round(winding / (2.0*M_PI));
            vortices[j*(nx-1) + i] = w;
            if (w != 0) n_vortices++;
        }
    }
    return n_vortices;
}

/* ============================================================
 * L6: Vortex Lattice
 * ============================================================ */

/**
 * Generate a triangular (Abrikosov) vortex lattice.
 *
 * In a frame rotating at angular frequency Omega about the z-axis,
 * the Hamiltonian in the rotating frame is:
 *   H_rot = H - Omega * L_z
 *
 * Vortices enter when Omega exceeds a critical frequency:
 *   Omega_c1 ~ (5/2) * (hbar/(m*R^2)) * ln(0.888*R/xi)
 *
 * Above Omega_c1, the number of vortices grows linearly with Omega.
 * The triangular lattice minimizes the energy at given angular momentum.
 */
int bec_vortex_lattice(BecOrderParameter *psi,
                        const BecParameters *params,
                        int n_vortices, double omega_rot)
{
    if (!psi || !params) return -1;

    /* Lattice constant for triangular lattice */
    /* a_v ~ sqrt(2*hbar/(sqrt(3)*m*Omega)) */
    double a_v = sqrt(2.0 * BEC_HBAR / (sqrt(3.0) * params->mass * omega_rot));

    /* Compute maximum extent R_\perp from TF or Gaussian */
    double R_perp = bec_rms_radius(psi) * 2.5; /* ~5*sigma */

    /* Place vortices on triangular grid within circle of radius R_perp */
    int n_placed = 0;
    int n_rings = (int)(R_perp / a_v) + 1;

    for (int ring = 0; ring < n_rings && n_placed < n_vortices; ring++) {
        double r_ring = ring * a_v;
        int n_sites = (ring == 0) ? 1 : 6 * ring;

        for (int s = 0; s < n_sites && n_placed < n_vortices; s++) {
            double theta = 2.0 * M_PI * s / n_sites;
            /* Stagger: alternate rings */
            if (ring > 0 && ring % 2 == 1) theta += M_PI / (6*ring);

            double x_v = r_ring * cos(theta);
            double y_v = r_ring * sin(theta);

            if (sqrt(x_v*x_v + y_v*y_v) < R_perp) {
                bec_imprint_vortex_line(psi, x_v, y_v, 1);
                n_placed++;
            }
        }
    }
    return n_placed;
}

/**
 * Tkachenko mode frequency for triangular vortex lattice.
 *
 * omega_T(k) = sqrt(Omega * hbar * k^2 / (2*m))
 *
 * The Tkachenko mode is a transverse elastic shear wave of the
 * vortex lattice. It has been observed in BEC experiments
 * (Coddington et al., 2003) by imaging vortex lattice distortions.
 */
double bec_tkachenko_frequency(double k, double omega_rot,
                                const BecParameters *params)
{
    if (k < 0.0 || omega_rot < 0.0 || !params) return 0.0;
    return sqrt(omega_rot * BEC_HBAR * k*k / (2.0 * params->mass));
}

/* ============================================================
 * L6: Solitons
 * ============================================================ */

/**
 * Imprint a dark soliton at position x0.
 *
 * psi_s(x) = sqrt(n0) * [i*(v/c_s) + sqrt(1-v^2/c_s^2)*tanh((x-x0)/(sqrt(2)*xi))]
 *
 * For a black (stationary) soliton (v=0):
 *   psi_s(x) = sqrt(n0) * tanh((x-x0)/(sqrt(2)*xi))
 *   Phase jump = pi across the soliton.
 *   Density at center = 0 (complete depletion).
 *
 * For a gray (moving) soliton (0 < v < c_s):
 *   Minimum density: n_min = n0 * (v/c_s)^2
 *   Phase jump: Delta phi = pi - 2*atan(v/sqrt(c_s^2-v^2))
 *
 * Dark solitons are the 1D analogue of vortices — they are
 * topological defects in 1D. They are dynamically stable in
 * repulsive BECs (g > 0).
 */
int bec_imprint_dark_soliton(BecOrderParameter *psi, double x0, double v,
                              const BecParameters *params)
{
    if (!psi || !params) return -1;

    /* Compute density and sound velocity from peak of |psi|^2 */
    bec_compute_density(psi);
    size_t N = psi->nx * psi->ny * psi->nz;
    double n0 = 0.0;
    for (size_t i = 0; i < N; i++) {
        if (psi->density[i] > n0) n0 = psi->density[i];
    }
    if (n0 < 1e-30) return -2;

    double c_s = sqrt(params->coupling_const * n0 / params->mass);
    double xi = bec_healing_length(n0, params->mass, params->coupling_const);

    /* Clamp velocity */
    if (v >= c_s) v = 0.99 * c_s;
    if (v <= -c_s) v = -0.99 * c_s;

    double beta = v / c_s;
    double gamma = sqrt(1.0 - beta*beta);

    size_t nx = psi->nx;
    double dx = psi->dx;

    for (size_t j = 0; j < psi->ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            double x = (i - (nx-1)/2.0) * dx;
            double arg = (x - x0) / (sqrt(2.0) * xi);
            double tanh_val = tanh(arg);

            /* psi_s = sqrt(n0)*(i*beta + gamma*tanh(arg)) */
            size_t idx = j*nx + i;
            double re_val = sqrt(n0) * gamma * tanh_val;
            double im_val = sqrt(n0) * beta;
            psi->re[idx] = re_val;
            psi->im[idx] = im_val;
        }
    }
    return 0;
}

/**
 * Imprint a bright soliton (attractive BEC, a_s < 0, g < 0).
 *
 * psi_s(x) = sqrt(N_s/(2*xi_s)) * sech((x-x0)/xi_s)
 *
 * where xi_s = hbar^2/(m*|g|*N_s) is the soliton size.
 *
 * Bright solitons are self-bound matter-wave packets that
 * propagate without dispersion. They exist only for attractive
 * interactions (g < 0) where the nonlinearity balances dispersion.
 *
 * First observed: Khaykovich et al., Science 296, 1290 (2002)
 * using 7Li (a_s < 0 near Feshbach resonance).
 */
int bec_imprint_bright_soliton(BecOrderParameter *psi, double x0,
                                double N_s, const BecParameters *params)
{
    if (!psi || !params) return -1;
    if (N_s <= 0.0) return -2;
    if (params->coupling_const >= 0.0) return -3; /* repulsive, no bright soliton */

    double g_abs = -params->coupling_const;
    double xi_s = BEC_HBAR*BEC_HBAR / (params->mass * g_abs * N_s);
    double amp = sqrt(N_s / (2.0 * xi_s));

    size_t nx = psi->nx;
    double dx = psi->dx;

    for (size_t j = 0; j < psi->ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            double x = (i - (nx-1)/2.0) * dx;
            double sech_val = 1.0 / cosh((x - x0) / xi_s);
            size_t idx = j*nx + i;
            psi->re[idx] = amp * sech_val;
            psi->im[idx] = 0.0;
        }
    }
    return 0;
}

/**
 * Dark soliton energy in 1D.
 *
 * E_s = (4/3) * hbar * n0 * c_s * gamma^3
 * where gamma = sqrt(1 - v^2/c_s^2).
 *
 * The soliton energy decreases with velocity — the soliton
 * has negative effective mass in a harmonic trap.
 */
double bec_dark_soliton_energy(double n0, double c_s, double v)
{
    if (n0 <= 0.0 || c_s <= 0.0) return 0.0;
    if (fabs(v) >= c_s) return 0.0;
    double gamma = sqrt(1.0 - v*v/(c_s*c_s));
    return (4.0/3.0) * BEC_HBAR * n0 * c_s * gamma*gamma*gamma;
}

/**
 * Soliton width.
 *
 * w_s = xi / gamma = xi / sqrt(1 - v^2/c_s^2)
 *
 * The soliton Lorentz-contracts as v approaches c_s.
 * For v=0: w_s = xi.
 * For v -> c_s: w_s -> infinity (soliton disappears).
 */
double bec_soliton_width(double xi, double v, double c_s)
{
    if (xi <= 0.0 || c_s <= 0.0) return INFINITY;
    if (fabs(v) >= c_s) return INFINITY;
    return xi / sqrt(1.0 - v*v/(c_s*c_s));
}

/**
 * Imprint a phase step across a barrier at x_barrier.
 *
 * psi(x) -> psi(x) * exp(i*delta_phi * Theta(x - x_barrier))
 *
 * This creates a localized current near the barrier.
 * Used to study Josephson oscillations in double-well potentials
 * and the ac Josephson effect in BECs.
 */
int bec_imprint_phase_step(BecOrderParameter *psi,
                            double x_barrier, double delta_phi)
{
    if (!psi) return -1;

    size_t nx = psi->nx;
    double dx = psi->dx;

    for (size_t k = 0; k < psi->nz; k++) {
        for (size_t j = 0; j < psi->ny; j++) {
            for (size_t i = 0; i < nx; i++) {
                double x = (i - (nx-1)/2.0) * dx;
                if (x > x_barrier) {
                    size_t idx = (k*psi->ny + j)*nx + i;
                    double c = cos(delta_phi), s = sin(delta_phi);
                    double re_new = psi->re[idx]*c - psi->im[idx]*s;
                    double im_new = psi->re[idx]*s + psi->im[idx]*c;
                    psi->re[idx] = re_new;
                    psi->im[idx] = im_new;
                }
            }
        }
    }
    return 0;
}
