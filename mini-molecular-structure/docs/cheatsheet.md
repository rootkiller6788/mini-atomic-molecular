# 分子结构

> MIT 8.421 / Herzberg / Demtroder

```python

HBAR = 1.054571817e-34; E_CHARGE = 1.602176634e-19

def born_oppenheimer_approximation(H_el, H_nuc):
    """Separate electronic and nuclear motion: Psi = psi_el*chi_nuc"""
    return H_el, H_nuc

def morse_potential(r, D_e, r_e, a):
    """V(r) = D_e*(1 - exp(-a*(r-r_e)))^2"""
    return D_e*(1.0 - np.exp(-a*(r-r_e)))**2

def harmonic_oscillator_vibrational(E_v, omega_e, v):
    """E_v = hbar*omega_e*(v + 1/2)"""
    return HBAR*omega_e*(v + 0.5)

def anharmonic_correction(omega_e, omega_e_x_e, v):
    """E_v = omega_e*(v+1/2) - omega_e_x_e*(v+1/2)^2 [cm^-1]"""
    return omega_e*(v+0.5) - omega_e_x_e*(v+0.5)**2

def rigid_rotor_energy(B, J):
    """E_J = B*J*(J+1) [cm^-1], B = hbar/(4*pi*c*I)"""
    return B*J*(J+1)

def centrifugal_distortion(D, J):
    """E = B*J*(J+1) - D*J^2*(J+1)^2"""
    return -D*J**2*(J+1)**2

def franck_condon_factor(psi_v, psi_v_prime):
    """FC = |<psi_v|psi_v_prime>|^2"""
    return abs(np.dot(psi_v, psi_v_prime))**2

def lcao_molecular_orbitals(psi_MO, c_i, chi_i):
    """psi_MO = sum_i(c_i*chi_i) (Linear Combination of Atomic Orbitals)"""
    return sum(c*chi for c, chi in zip(c_i, chi_i))

def huckel_theory_energy(alpha, beta, k, N=6):
    """E_k = alpha + 2*beta*cos(2*pi*k/N) for cyclic polyene"""
    return alpha + 2.0*beta*np.cos(2.0*np.pi*k/N)

```
