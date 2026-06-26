# Course Tree — mini-cold-atom

## Prerequisites Dependency Tree

```
mini-cold-atom
├── mini-quantum-mechanics (L3-L4)
│   ├── Hilbert spaces, operators
│   ├── Schrödinger equation
│   ├── Scattering theory (partial waves)
│   └── Time-dependent perturbation theory
├── mini-classical-mechanics (L1-L2)
│   ├── Harmonic oscillator
│   ├── Phase space, Liouville theorem
│   └── Hamiltonian mechanics
├── mini-electromagnetism (L1-L2)
│   ├── Maxwell's equations
│   ├── Magnetic multipole expansion
│   └── Light-atom interaction (dipole approximation)
├── mini-thermodynamics-statphys (L2-L3)
│   ├── Bose-Einstein statistics
│   ├── Phase transitions
│   └── Landau theory of phase transitions
├── mini-condensed-matter (L6-L8)
│   ├── Bloch theorem, band theory
│   ├── Tight-binding model
│   ├── Hubbard model
│   └── Superfluidity, BKT transition
└── mini-computational-physics (L5)
    ├── Numerical integration (ODE)
    ├── FFT, split-step method
    ├── Matrix diagonalization
    └── Monte Carlo methods
```

## Internal Dependency Map

```
cooling.c         (L1-L6) ───── no prerequisites within module
trapping.c        (L1-L6) ───── requires cooling.c (atomic species)
bec.c             (L4-L8) ───── requires fundamental constants
gpe.c             (L4-L6) ───── requires numerics.c (FFT, Simpson)
scattering.c      (L4-L8) ───── no prerequisites
optical_lattice.c (L4-L8) ───── no prerequisites
numerics.c        (L5)    ───── no prerequisites
quantum_gases.c   (L1-L8) ───── requires bec.c, scattering.c
collisions.c      (L1-L8) ───── requires scattering.c
experiment.c      (L7)    ───── requires cooling.c, trapping.c, bec.c
```

## Learning Path

1. Start with `cooling.c` — laser cooling fundamentals (L1-L2, L4, L6)
2. Proceed to `trapping.c` — magnetic and optical traps (L1-L2, L6)
3. Study `bec.c` — Bose-Einstein condensation (L4-L8)
4. Learn `scattering.c` — collisions and Feshbach resonances (L4-L8)
5. Master `optical_lattice.c` — band structure and quantum simulation (L4-L8)
6. Apply `gpe.c` — Gross-Pitaevskii equation solvers (L4-L6)
7. Explore `quantum_gases.c` — mixtures, spinors, interferometry (L7-L8)
8. Simulate `experiment.c` — full experimental sequences (L7)
9. Use `numerics.c` — computational methods (L5)
10. Review `collisions.c` — detailed collision physics (L7-L8)
