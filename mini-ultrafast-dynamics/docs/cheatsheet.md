# 超快动力学

> MIT 8.421 / Zewail / Mukamel

```python

HBAR = 1.054571817e-34

def pump_probe_spectroscopy(delta_OD, I_pump_on, I_pump_off):
    """Delta_OD = log10(I_off/I_on)"""
    return np.log10(I_pump_off/I_pump_on)

def femtosecond_pulse_duration(tau_p, Delta_nu):
    """tau_p*Delta_nu >= 0.441 (Gaussian, transform-limited)"""
    return 0.441/Delta_nu

def wavepacket_dynamics(psi_t, H, psi_0, t, hbar=HBAR):
    """psi(t) = exp(-i*H*t/hbar)*psi(0)"""
    return None

def conical_intersection(topography, g, h):
    """g = <psi1|dH/dQ|psi1> - <psi2|dH/dQ|psi2>, h = <psi1|dH/dQ|psi2>"""
    return g, h

def attosecond_streaking(Delta_p, A_L, t_delay):
    """Delta_p = -e*integral(E_L(t+tau) dt)"""
    return None

def high_harmonic_generation_cutoff(E_cutoff, I_p, U_p):
    """E_cutoff = I_p + 3.17*U_p"""
    return I_p + 3.17*U_p

def ponderomotive_energy(U_p, I, omega_L, e=1.602e-19, m=9.109e-31, eps0=8.854e-12, c=299792458.0):
    """U_p = e^2*E_0^2/(4*m*omega_L^2)"""
    E0 = np.sqrt(2.0*I/(eps0*c))
    return e**2*E0**2/(4.0*m*omega_L**2)

def kinetic_isotope_effect(KIE, k_H, k_D):
    """KIE = k_H/k_D"""
    return k_H/k_D

```
