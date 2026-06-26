# Course Tree — mini-ultrafast-dynamics

## Prerequisite Dependency Graph

```
Quantum Mechanics (TDSE)
├── Harmonic Oscillator → Morse Oscillator → Dissociation Dynamics
├── Two-Level System → Rabi → Bloch Equations → Photon Echo
│   └── Dressed States → AC Stark Shift → Optical Lattices (L9)
├── Time-Dependent Perturbation → Fermi Golden Rule → Spectrum
├── Landau-Zener → Avoided Crossing → Conical Intersections (L9)
└── TDSE Solvers
    ├── Split-Operator (FFT based)
    ├── Crank-Nicolson (implicit)
    ├── RK4 (explicit)
    ├── Chebyshev (spectral)
    └── Lanczos (Krylov subspace)

Electromagnetism
├── Laser Pulses → Pulse Characterization → Transform Limit
├── Ponderomotive Energy → Keldysh Parameter → Tunneling Regime
├── High Harmonic Generation → Three-Step Model → Attosecond Pulses (L9)
└── Attosecond Streaking → Temporal Characterization (L9)

Statistical Mechanics
└── Kinetic Isotope Effect → Zero-Point Energy → Tunneling

Spectroscopy
├── Linear: Absorption/Emission → Autocorrelation Function → FT
├── Nonlinear: Pump-Probe → Transient Absorption → 2D Spectroscopy (L9)
├── Coherent: Photon Echo → FROG → Pulse Characterization
└── Strong-Field: HHG → ATI → NSDI (L9)
```

## Current Implementation Status

| Dependency | Status | Implementation |
|------------|--------|---------------|
| TDSE fundamentals | Complete | 4 solvers + 3 advanced propagators |
| Two-level systems | Complete | Rabi, Bloch, dressed states |
| Laser pulses | Complete | 3 envelope types, chirp, CEP |
| Molecular potentials | Complete | 5 canonical PES |
| Spectroscopy | Partial+ | Linear, pump-probe, echo, HHG |
| Strong-field | Partial+ | Keldysh, ADK, HHG cutoff |
| Attosecond science | Partial | Streaking framework |
