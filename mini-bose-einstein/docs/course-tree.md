# mini-bose-einstein — Prerequisite Knowledge Tree

## Prerequisites (What this module depends on)

### Level 1: Quantum Mechanics
- Wave function, Schrodinger equation
- Identical particles, bosons vs fermions
- Angular momentum, spin

### Level 2: Statistical Mechanics
- Bose-Einstein statistics
- Grand canonical ensemble
- Phase transitions, critical phenomena

### Level 3: Mathematical Methods
- Partial differential equations
- Fourier analysis, spectral methods
- Complex analysis (contour integration, polylogarithms)
- Linear algebra (eigenvalue problems, tridiagonal systems)

### Level 4: Atomic Physics
- Atomic structure, hyperfine states
- Scattering theory (partial waves, Born approximation)
- Laser-atom interactions (optical dipole potential)

### Level 5: Numerical Methods
- FFT (Cooley-Tukey algorithm)
- Finite difference methods
- Iterative eigenvalue solvers
- Numerical integration (trapezoidal, Gaussian quadrature)

## Dependents (What depends on this module)

- **mini-quantum-field-theory**: Path integral formulation, effective action for BEC
- **mini-condensed-matter**: Superfluidity, Bose-Hubbard, quantum phase transitions
- **mini-computational-physics**: Spectral methods for nonlinear PDEs
- **mini-interdisciplinary-physics**: Quantum simulation, ultracold chemistry

## Knowledge Flow
```
QM + StatMech + Numerical Methods
              |
              v
    mini-bose-einstein (this module)
              |
       +------+------+
       |      |       |
       v      v       v
    QFT    CondMat  CompPhys
```
