# 原子结构

> MIT 8.421 / Bransden & Joachain / Foot

```python

HBAR = 1.054571817e-34; M_E = 9.1093837e-31; E_CHARGE = 1.602176634e-19
EPS0 = 8.8541878128e-12; ALPHA_FS = 1.0/137.035999084

def hydrogen_energy_levels(n, j=0.5):
    """E_nj = -13.6/n^2*[1 + (alpha^2/n)*(1/(j+1/2) - 3/(4n))] [eV]"""
    E_n = -13.6/n**2
    fine_struct = 1.0 + ALPHA_FS**2/n*(1.0/j - 0.75/n) if j > 0 else 1.0
    return E_n*fine_struct

def bohr_radius(eps0=EPS0, hbar=HBAR, m=M_E, e=E_CHARGE):
    """a_0 = 4*pi*eps0*hbar^2/(m*e^2) = 0.529 Angstrom"""
    return 4.0*np.pi*eps0*hbar**2/(m*e**2)

def rydberg_formula(n1, n2, R_inf=10973731.568):
    """1/lambda = R_inf*(1/n1^2 - 1/n2^2)"""
    return R_inf*(1.0/n1**2 - 1.0/n2**2)

def quantum_defect_alkali(n, l, delta_l):
    """n* = n - delta_l (quantum defect for alkali atoms)"""
    return n - delta_l

def spin_orbit_splitting(Z, n, l):
    """Delta_E_SO ~ Z^4*alpha^2/(n^3*l*(l+1))*13.6 eV"""
    return Z**4*ALPHA_FS**2/(n**3*l*(l+1))*13.6

def hyperfine_splitting(A_hfs, I, J, F):
    """Delta_E_HFS = (A/2)*(F(F+1) - I(I+1) - J(J+1))"""
    return 0.5*A_hfs*(F*(F+1) - I*(I+1) - J*(J+1))

def hartree_fock_energy(E_HF, h_ii, V_ee, V_ex):
    """E_HF = sum(h_ii) + sum(V_ee - V_ex)"""
    return h_ii + V_ee - V_ex

def thomas_fermi_screening(r, Z, a0, b=0.885):
    """phi(r) = (Ze/r)*exp(-r/b*a0*Z^(-1/3))"""
    return Z*E_CHARGE/np.maximum(r,1e-10)*np.exp(-r/(b*a0*Z**(-1.0/3.0)))

```
