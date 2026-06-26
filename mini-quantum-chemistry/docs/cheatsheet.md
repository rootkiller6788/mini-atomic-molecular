# 量子化学

> MIT 8.421 / Szabo & Ostlund / Jensen

```python

HBAR = 1.054571817e-34; E_CHARGE = 1.602176634e-19; EPS0 = 8.8541878128e-12

def hartree_fock_roothaan(F, C, S, epsilon):
    """F*C = S*C*epsilon (Roothaan equations)"""
    return None

def basis_set_sto_3G(alpha_i, c_i, r):
    """STO-nG: chi(r) = sum(c_i*exp(-alpha_i*r^2))"""
    return sum(c*np.exp(-a*r**2) for c,a in zip(c_i, alpha_i))

def electron_correlation_energy(E_corr, E_HF, E_exact):
    """E_corr = E_exact - E_HF"""
    return E_exact - E_HF

def mp2_correlation_energy(E_MP2, eps_i, eps_a, ia_jb):
    """E_MP2 = (1/4)*sum(|<ij||ab>|^2/(eps_i+eps_j-eps_a-eps_b))"""
    return None

def coupled_cluster_energy(E_CC, T1, T2):
    """E_CC = <HF|H*exp(T1+T2)|HF>_connected"""
    return None

def density_functional_theory_energy(E_DFT, T_s, V_ne, J, E_xc):
    """E_DFT = T_s + V_ne + J + E_xc"""
    return T_s + V_ne + J + E_xc

def kohn_sham_equation(h_KS, psi_i, eps_i):
    """(-hbar^2/(2m)*nabla^2 + v_eff)*psi_i = eps_i*psi_i"""
    return None

def exchange_correlation_functional_B88_LYP(E_x, E_c):
    """B88 exchange + LYP correlation."""
    return E_x + E_c

```
