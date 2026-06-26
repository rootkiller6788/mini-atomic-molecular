# 碰撞动力学

> MIT 8.421 / Bransden / Child

```python

HBAR = 1.054571817e-34; M_E = 9.1093837e-31

def impact_parameter_cross_section(sigma, b, P_b):
    """sigma = integral(2*pi*b*P(b) db)"""
    return 2.0*np.pi*np.trapz(b*P_b, b)

def classical_scattering_angle(theta, b, V, E, r_min):
    """theta = pi - 2*b*integral(dr/(r^2*sqrt(1-b^2/r^2-V(r)/E)))"""
    return None

def quantum_scattering_amplitude(f_theta, k, delta_l, theta):
    """f(theta) = (1/(2*i*k))*sum((2*l+1)*(exp(2*i*delta_l)-1)*P_l(cos(theta)))"""
    return None

def glory_scattering_angle(theta_g, eta, k, R):
    """Classical glory rainbow scattering."""
    return None

def penning_ionization_rate(Gamma, n_A, n_B, sigma, v_rel):
    """R = n_A*n_B*sigma*v_rel"""
    return n_A*n_B*sigma*v_rel

def langevin_capture_rate(k_L, alpha_pol, mu_red):
    """k_L = 2*pi*sqrt(alpha/mu) (ion-molecule)"""
    return 2.0*np.pi*np.sqrt(alpha_pol/mu_red)

def elastic_scattering_total_cross_section(sigma_tot, R):
    """sigma = 4*pi*R^2 for hard sphere"""
    return 4.0*np.pi*R**2

def wkb_phase_shift(delta_l, V, E, r, l):
    """delta_l = integral(sqrt(2*m*(E-V)/hbar^2 - (l+1/2)^2/r^2) - sqrt(2*m*E/hbar^2)) dr"""
    return None

```
