# Course Tree — mini-collision-dynamics

## Prerequisite Dependency Graph

```
                    ┌─────────────────────┐
                    │  Classical Mechanics │
                    │  (Goldstein §3.10)   │
                    └──────────┬──────────┘
                               │
                    ┌──────────▼──────────┐
                    │    Quantum Mechanics │
                    │  (Sakurai Ch.2-3)    │
                    └──────────┬──────────┘
                               │
          ┌────────────────────┼────────────────────┐
          │                    │                    │
┌─────────▼─────────┐ ┌───────▼───────┐ ┌─────────▼─────────┐
│ Classical         │ │Partial Wave   │ │Born              │
│ Scattering Theory │ │Expansion      │ │Approximation      │
│ (deflection, Θ(b))│ │(δ_l, S_l)     │ │(f⁽¹⁾(θ))         │
└─────────┬─────────┘ └───────┬───────┘ └─────────┬─────────┘
          │                    │                    │
          │          ┌─────────▼─────────┐          │
          │          │  WKB / Numerov   │          │
          │          │  (phase shifts)  │          │
          │          └─────────┬─────────┘          │
          │                    │                    │
          └────────────────────┼────────────────────┘
                               │
                    ┌──────────▼──────────┐
                    │  Cross Sections &   │
                    │  Optical Theorem    │
                    │  (σ_tot, dσ/dΩ)     │
                    └──────────┬──────────┘
                               │
          ┌────────────────────┼────────────────────┐
          │                    │                    │
┌─────────▼─────────┐ ┌───────▼───────┐ ┌─────────▼─────────┐
│ Resonance Theory  │ │Molecular      │ │Applications       │
│ (Breit-Wigner,    │ │Collisions     │ │(Feshbach, CE,     │
│  Fano, Feshbach)  │ │(Penning,      │ │ interstellar,     │
│                    │ │ Langevin)     │ │ plasma)           │
└─────────┬─────────┘ └───────┬───────┘ └─────────┬─────────┘
          │                    │                    │
          └────────────────────┼────────────────────┘
                               │
                    ┌──────────▼──────────┐
                    │  Advanced Topics    │
                    │  (Overlapping res,  │
                    │   Uniform WKB, SWKB)│
                    └─────────────────────┘
```

## Module Dependencies Within mini-collision-dynamics

```
collision_core.c
    (physical constants, parameters, special functions, quadrature)
        │
        ├── classical_scattering.c
        │       (deflection Θ(b), Rutherford, hard sphere, LJ, rainbow, glory)
        │
        ├── quantum_scattering.c
        │       (partial waves, Numerov, Born, optical theorem, cross sections)
        │
        ├── phase_shifts.c
        │       (WKB primitive, WKB uniform, variable phase, JB hybrid)
        │
        ├── resonance_scattering.c
        │       (Breit-Wigner, Fano, Feshbach, overlapping resonances)
        │
        └── molecular_collisions.c
                (Penning, Langevin, charge exchange, V-T relaxation)
```

## External Prerequisites

| Prerequisite | Module | Status |
|-------------|--------|--------|
| Classical Mechanics | `mini-classical-mechanics` | Lagrangian/Hamiltonian formalism |
| Quantum Mechanics | `mini-quantum-mechanics` | Schrödinger equation, angular momentum |
| Numerical Methods | (stdlib: math.h) | Special functions, ODE integration |
| Linear Algebra | (stdlib) | Matrix operations for coupled channels |

## Downstream Modules That Depend On This

| Module | Usage |
|--------|-------|
| `mini-plasma-physics` | Electron-ion collision cross sections |
| `mini-astrophysics` | Interstellar cloud chemistry rates |
| `mini-computational-physics` | Scattering as benchmark for numerical methods |
| `mini-interdisciplinary-physics` | Cold atom applications, Bose-Einstein condensates |
