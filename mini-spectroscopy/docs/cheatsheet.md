# 光谱学

> MIT 8.421 / Bernath / Hollas

```python

C_LIGHT = 299792458.0; HBAR = 1.054571817e-34

def beer_lambert_law(I0, epsilon, c, l):
    """I = I0 * 10^(-epsilon*c*l)"""
    return I0*10.0**(-epsilon*c*l)

def absorbance(A, I0, I):
    """A = log10(I0/I)"""
    return np.log10(I0/I)

def doppler_broadening_width(nu0, T, m, c=C_LIGHT, k_B=1.380649e-23):
    """Delta_nu_D = nu0*sqrt(8*k_B*T*ln(2)/(m*c^2))"""
    return nu0*np.sqrt(8.0*k_B*T*np.log(2.0)/(m*c**2))

def rabi_oscillation_probability(Omega, t, Delta=0.0):
    """P_excited = (Omega^2/Omega_R^2)*sin^2(Omega_R*t/2)"""
    Omega_R = np.sqrt(Omega**2 + Delta**2)
    return (Omega**2/Omega_R**2)*np.sin(Omega_R*t/2.0)**2

def zeeman_shift(Delta_E, mu_B, g_J, m_J, B):
    """Delta_E = mu_B*g_J*m_J*B"""
    mu_B = 9.274009994e-24
    return mu_B*g_J*m_J*B

def stark_shift(Delta_E, alpha_pol, E_field):
    """Delta_E = -alpha*E^2/2 (quadratic Stark)"""
    return -0.5*alpha_pol*E_field**2

def raman_shift(nu_0, nu_vib):
    """nu_Raman = nu_0 - nu_vib (Stokes), nu_0 + nu_vib (anti-Stokes)"""
    return nu_0 - nu_vib

def fluorescence_lifetime(tau, k_r, k_nr):
    """tau = 1/(k_r + k_nr)"""
    return 1.0/(k_r + k_nr)

def quantum_yield(Phi, k_r, k_nr):
    """Phi = k_r/(k_r + k_nr)"""
    return k_r/(k_r + k_nr)

```
