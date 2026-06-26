# 玻色-爱因斯坦凝聚

> MIT 8.421 / Pethick & Smith / Pitaevskii & Stringari

```python

HBAR = 1.054571817e-34; M_ATOM = 1.44e-25  # Rb-87

def bec_order_parameter(psi, n, phi):
    """psi = sqrt(n)*exp(i*phi) (Gross-Pitaevskii)"""
    return np.sqrt(n)*np.exp(1j*phi)

def gross_pitaevskii_equation(mu, psi, V, g, m, hbar=HBAR):
    """mu*psi = -hbar^2/(2m)*nabla^2(psi) + V*psi + g*|psi|^2*psi"""
    return None

def healing_length(xi, n, g, m, hbar=HBAR):
    """xi = hbar/sqrt(2*m*n*g)"""
    return hbar/np.sqrt(2.0*m*n*g)

def bogoliubov_dispersion(omega_k, k, n, g, m, hbar=HBAR):
    """omega_k = sqrt((hbar^2*k^2/(2m))^2 + 2*n*g*hbar^2*k^2/(2m))"""
    return np.sqrt((hbar**2*k**2/(2.0*m))**2 + 2.0*n*g*hbar**2*k**2/(2.0*m))

def sound_velocity_bec(c_s, n, g, m):
    """c_s = sqrt(n*g/m)"""
    return np.sqrt(n*g/m)

def landau_critical_velocity(v_c, c_s):
    """v_c = c_s (superfluid critical velocity)"""
    return c_s

def interference_of_two_becs(psi1, psi2, r1, r2, k):
    """rho = |psi1+psi2|^2 = n1+n2+2*sqrt(n1*n2)*cos(k*r+phi)"""
    return None

def vortex_quantization(kappa, h=2.0*np.pi*HBAR, m=M_ATOM):
    """kappa = h/m (quantized circulation)"""
    return h/m

def soliton_width(delta, xi):
    """Dark soliton width ~ xi"""
    return xi

```
