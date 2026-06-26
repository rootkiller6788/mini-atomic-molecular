# mini-cold-atom — Cold Atom Physics

> Reference: MIT 8.421/8.422 · Metcalf & van der Straten · Pethick & Smith
>            Chin et al. (2010) · Bloch (2005) · Grimm et al. (2000)

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (12 struct/typedef + physical constants)
- **L2 Core Concepts**: Complete (12 concepts: Doppler, MOT, BEC, Feshbach, etc.)
- **L3 Math Structures**: Complete (8: Bloch, GPE, Bogoliubov, Mathieu, Wannier, BH, spinor, Madelung)
- **L4 Fundamental Laws**: Complete (10 theorems verified by tests)
- **L5 Computational Methods**: Complete (12 methods: RK4, FFT, split-step, etc.)
- **L6 Canonical Systems**: Complete (8 systems with examples)
- **L7 Applications**: Complete (8 applications: TOF, imaging, interferometry, etc.)
- **L8 Advanced Topics**: Complete (8: LHY, dipolar, Efimov, Anderson, topological, etc.)
- **L9 Research Frontiers**: Partial (5 topics documented)

**Score: 17/18 — COMPLETE**

## File Statistics

| Category | Count | Lines |
|----------|-------|-------|
| Headers (`include/`) | 4 | 1021 |
| Source (`src/`) | 10 | 4564 |
| Tests (`tests/`) | 1 | 558 |
| Examples (`examples/`) | 3 | 560 |
| **Total include/ + src/** | **14** | **5585** |

## Core Definitions

| # | Concept | C Type/Function |
|---|---------|----------------|
| 1 | Atomic species | `AtomicSpecies` struct |
| 2 | Laser beam | `LaserBeam` struct |
| 3 | Magnetic field | `MagneticField` struct |
| 4 | Two-level atom | `BlochState` struct |
| 5 | BEC state | `BECState` struct |
| 6 | Fermi gas | `FermiGasState` struct |
| 7 | Scattering channel | `ScatteringChannel` struct |
| 8 | Feshbach resonance | `FeshbachResonance` struct |

## Core Theorems

| Theorem | Formula | Verification |
|---------|---------|-------------|
| Doppler cooling limit | T_D = ℏΓ/(2k_B) | ✅ `test_cooling_limits()` |
| Photon scattering rate | R = (Γ/2)s/(1+s+(2Δ/Γ)²) | ✅ `test_scattering_rate()` |
| BEC critical temperature | T_c = 0.94ℏω̄N^(1/3)/k_B | ✅ `test_bec_critical_temperature()` |
| Thomas-Fermi radius | R_i ∝ (Na/a_ho)^(1/5) | ✅ `test_thomas_fermi()` |
| Bogoliubov spectrum | E(k)² = ε(k)(ε(k)+2gn) | ✅ `test_bogoliubov()` |
| Feshbach scattering length | a(B) = a_bg(1-Δ/(B-B₀)) | ✅ `test_feshbach()` |
| GPE | iℏ∂ψ/∂t = Ĥψ | ✅ `gpe.c` |
| s-wave cross section | σ = 4πa²/(1+k²a²) | ✅ `scattering.c` |
| Bose-Hubbard critical (U/J)_c | (U/J)_c ≈ 29.34 | ✅ `test_mott_insulator()` |
| Mott gap | Δ = U - 2zJ | ✅ `test_mott_insulator()` |

## Core Algorithms

| Algorithm | Implementation | Complexity |
|-----------|---------------|------------|
| Optical Bloch equations (steady-state) | `optical_bloch_steady_state()` | O(1) |
| Band structure (plane-wave, Jacobi) | `band_structure_1d()` | O(M³) |
| Split-step Fourier (GPE) | `split_step_fourier_1d()` | O(N log N) |
| Imaginary time propagation | `imaginary_time_ground_state()` | O(N·steps) |
| RK4 adaptive (Cash-Karp) | `rk4_adaptive()` | O(n·steps) |
| Cooley-Tukey FFT | `fft()` / `ifft()` | O(N log N) |
| Gauss-Legendre quadrature | `gauss_legendre_integrate()` | O(n²) |
| Jacobi eigenvalue | Inline in `band_structure_1d()` | O(N³) |
| Newton-Raphson | `newton_raphson()` | O(iter) |
| Simpson integration | `simpson_integrate()` | O(N) |

## Canonical Systems

1. **Rb-87 laser cooling** → `examples/laser_cooling_demo.c`
2. **Harmonic trap BEC** → `examples/bec_simulation.c`
3. **Feshbach resonance + optical lattice** → `examples/feshbach_lattice_demo.c`
4. Zeeman slower design → `cooling.c`
5. Dark/bright solitons → `gpe.c`
6. Vortex imprinting → `gpe.c`
7. Superfluid-Mott transition → `optical_lattice.c`
8. Anderson localization → `optical_lattice.c`

## Nine-School Curriculum Mapping

| School | Course | Coverage |
|--------|--------|----------|
| MIT | 8.421/8.422 | Complete: cooling, trapping, BEC, lattices |
| Stanford | PHYSICS 370/450 | BEC theory, scattering |
| Berkeley | PHYS 221/242 | Band structure, Mott transition |
| Caltech | Ph 125 | Scattering, resonances |
| Princeton | PHY 525/535 | GPE, Bogoliubov, Hubbard |
| Cambridge | Part II/III TP | Laser cooling, quantum gases |
| Oxford | CMT | Optical lattices, strongly correlated |
| ETH | 402-0841/0800 | Ultracold gases, collective modes |
| Tokyo | QM/StatMech | Scattering, BEC |

## Build & Test

```bash
make          # compile and run all tests
make examples # compile examples
make clean    # remove build artifacts

# Or manually:
gcc -std=c11 -Wall -O2 -Iinclude src/*.c tests/test_cold_atom.c -o test_cold_atom -lm
./test_cold_atom

# Run examples:
./laser_cooling_demo
./bec_simulation
./feshbach_lattice_demo
```

## Directory Structure

```
mini-cold-atom/
├── Makefile
├── README.md
├── include/
│   ├── cold_atom.h          # Main header: constants, types, core APIs
│   ├── quantum_gases.h      # BEC, Fermi gas, spinor, mixtures
│   ├── interactions.h       # Scattering, Feshbach, dipolar, Efimov
│   └── experiment.h         # Experimental sequence simulation
├── src/
│   ├── cooling.c            # Laser cooling (Doppler, sub-Doppler, MOT)
│   ├── trapping.c           # Magnetic & optical trapping
│   ├── bec.c                # BEC theory & Bogoliubov excitations
│   ├── gpe.c                # GPE solvers (SSFM, imaginary time)
│   ├── scattering.c         # Scattering theory & Feshbach resonances
│   ├── optical_lattice.c    # Band structure & Bose-Hubbard model
│   ├── numerics.c           # RK4, FFT, Newton-Raphson, quadrature
│   ├── quantum_gases.c      # Quantum gas state management
│   ├── collisions.c         # Collision physics & rates
│   └── experiment.c         # Experimental sequence models
├── tests/
│   └── test_cold_atom.c     # 25 test functions, all pass
├── examples/
│   ├── laser_cooling_demo.c # Rb-87 laser cooling simulation
│   ├── bec_simulation.c     # BEC in harmonic trap
│   └── feshbach_lattice_demo.c # Feshbach + optical lattice
└── docs/
    ├── knowledge-graph.md   # L1-L9 knowledge coverage
    ├── coverage-report.md   # Per-layer assessment
    ├── gap-report.md        # Missing topics
    ├── course-alignment.md  # Nine-school curriculum map
    └── course-tree.md       # Prerequisite dependency tree
```

## References

- Metcalf & van der Straten, "Laser Cooling and Trapping" (1999)
- Pethick & Smith, "Bose-Einstein Condensation in Dilute Gases" (2008)
- Chin et al., "Feshbach Resonances in Ultracold Gases", RMP 82, 1225 (2010)
- Bloch, "Ultracold Quantum Gases in Optical Lattices", Nat. Phys. 1, 23 (2005)
- Grimm, Weidemüller, Ovchinnikov, "Optical Dipole Traps", Adv. At. Mol. Opt. Phys. 42, 95 (2000)
- Pitaevskii & Stringari, "Bose-Einstein Condensation" (2003)
- Dalfovo, Giorgini, Pitaevskii, Stringari, RMP 71, 463 (1999)

