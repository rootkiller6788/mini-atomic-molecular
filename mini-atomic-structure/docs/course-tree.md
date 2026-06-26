# Prerequisite Dependency Tree — mini-atomic-structure

## Dependencies (this module requires)

```
Quantum Mechanics (Schrödinger equation, angular momentum)
    ├── Hydrogen atom solution → R_nl(r), Y_lm(θ,φ)
    ├── Perturbation theory → Fine/hyperfine structure
    ├── Variational principle → Hartree-Fock
    └── Angular momentum algebra → CG, 3j, 6j

Electromagnetism
    ├── Coulomb potential → Atomic energy levels
    ├── Magnetic dipole interaction → Zeeman, hyperfine
    └── Electric dipole interaction → E1 transitions, Stark

Statistical Mechanics
    ├── Boltzmann distribution → Excitation ratios
    └── Saha equation → Ionization equilibrium

Special Relativity
    └── Dirac equation → Fine structure (spin-orbit, Darwin, mass-velocity)

Quantum Electrodynamics (QED)
    └── Lamb shift, Breit interaction

Numerical Methods
    ├── ODE integration → Numerov, RK4
    ├── Matrix diagonalization → Stark manifold
    └── Special functions → Voigt profile
```

## Feeds Into (modules that depend on this)

```
mini-atomic-structure
    ├── mini-quantum-chemistry → Molecular orbital theory
    ├── mini-spectroscopy → Line identification
    ├── mini-cold-atom → Laser cooling, trapping
    ├── mini-bose-einstein → BEC of dilute atomic gases
    ├── mini-collision-dynamics → Atomic scattering
    ├── mini-ultrafast-dynamics → Attosecond physics
    ├── mini-plasma-physics → Plasma spectroscopy
    └── mini-astrophysics → Stellar spectra, ISM
```
