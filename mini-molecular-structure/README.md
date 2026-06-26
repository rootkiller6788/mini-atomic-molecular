# mini-molecular-structure — Molecular Structure & Spectroscopy

> Reference: MIT 8.421 / Herzberg / Demtroder / Hollas

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete — 11 struct definitions (Atom, Bond, Molecule, PESPoint, Hessian, etc.)
- **L2 Core Concepts**: Complete — Born-Oppenheimer, Franck-Condon, LCAO, Morse potential, LJ potential
- **L3 Math Structures**: Complete — Inertia tensor, point groups, Huckel matrix, Hermite polynomials
- **L4 Fundamental Laws**: Complete — Schrodinger for vibrations/rotations, Huckel 4n+2 rule, selection rules
- **L5 Computational Methods**: Complete — Jacobi diagonalization, finite-difference gradients, Newton-Raphson, CG optimization
- **L6 Canonical Systems**: Complete — Diatomics (H2, CO, HCl), benzene, butadiene, water
- **L7 Applications**: Complete — IR/Raman spectroscopy, Franck-Condon progressions, Fukui reactivity indices
- **L8 Advanced Topics**: Partial — Conical intersections (BO validity check), non-rigid rotor effects
- **L9 Research Frontiers**: Partial — Documented in knowledge graph

## Code Metrics

| Metric | Count |
|--------|-------|
| `include/` + `src/` total lines | **3173** |
| Header files | 7 |
| Source files | 7 |
| Test assertions | 27 (all passing) |
| Example programs | 4 |
| Total codebase | 3617 lines |

## Directory Structure

```
mini-molecular-structure/
├── Makefile
├── README.md
├── include/
│   ├── molecular_basis.h          # Atom, Bond, Molecule, PES, InertiaTensor
│   ├── molecular_potential.h      # Morse, LJ, Buckingham, harmonic potentials
│   ├── molecular_quantum.h        # BO approx, harmonic/anharmonic oscillator, rotor
│   ├── molecular_spectroscopy.h   # Rotational, vibrational, ro-vib, Raman
│   ├── molecular_huckel.h         # Huckel MO theory, aromaticity
│   ├── molecular_symmetry.h       # Point groups, character tables, SALCs
│   └── molecular_dynamics.h       # Geometry optimization, normal modes, Hessian
├── src/
│   ├── molecular_basis.c          # Vector ops, geometry, inertia, rotor classification
│   ├── molecular_potential.c      # Morse, LJ, Buckingham, Pauling, RKR, fitting
│   ├── molecular_quantum.c        # Vibrational/rotational QM, FC factors, partition fns
│   ├── molecular_spectroscopy.c   # Spectral simulation, line strengths, broadening
│   ├── molecular_huckel.c         # Jacobi diagonalization, charge/bond order, Fukui
│   ├── molecular_symmetry.c       # Symmetry operations, point group detection
│   └── molecular_dynamics.c       # SD/CG/NR optimization, Hessian, Wilson B-matrix
├── tests/
│   └── test_main.c                # 27 assert-based tests
├── examples/
│   ├── example_diatomic.c         # H2 Morse potential + rotational spectrum
│   ├── example_huckel.c           # Benzene + butadiene HMO theory
│   ├── example_spectroscopy.c     # CO ro-vibrational + FC factors + Raman
│   └── example_geometry.c         # H2O geometry + symmetry analysis
└── docs/
    └── cheatsheet.md              # Formula reference
```

## Core Definitions (L1)

| Struct | Description |
|--------|-------------|
| `Atom` | Element, mass, position, partial charge |
| `Bond` | Connectivity, bond order, force constant |
| `Molecule` | Atoms + bonds + COM + point group |
| `Vec3` | 3D Cartesian vector |
| `InertiaTensor` | 3x3 symmetric inertia tensor |
| `PESPoint` | Single point on potential energy surface |
| `PESScan1D` | 1D PES scan with barrier height |
| `PESGrid2D` | 2D PES grid with minima/saddle detection |
| `Hessian` | Hessian matrix with eigenvalues/eigenvectors |
| `HuckelSystem` | Huckel connectivity + MO coefficients |
| `PointGroup` | Schoenflies symbol + character table |

## Core Theorems & Laws (L4)

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| Born-Oppenheimer separation | Psi(r,R) = psi_el(r;R) * chi_nuc(R) | `born_oppenheimer_energy()` |
| Harmonic oscillator energy | E_v = hbar*omega*(v+1/2) | `harmonic_oscillator_energy()` |
| Anharmonic oscillator | E_v = we*(v+1/2) - wexe*(v+1/2)^2 | `anharmonic_oscillator_energy()` |
| Rigid rotor energy | F(J) = B*J(J+1) | `rigid_rotor_energy()` |
| Centrifugal distortion | F(J) = B*J(J+1) - D*J^2(J+1)^2 | `centrifugal_distortion_energy()` |
| Morse potential | V(r) = D_e[1-exp(-a(r-re))]^2 | `morse_potential()` |
| Franck-Condon principle | FC = |<psi_v''|psi_v'>|^2 | `franck_condon_factor_harmonic()` |
| Huckel 4n+2 rule | Aromatic iff pi electrons = 4n+2 | `huckel_aromaticity_rule()` |
| Birge-Sponer extrapolation | D_e = we^2/(4*wexe) | `birge_sponer_dissociation()` |
| Isotope shift | omega'/omega = sqrt(mu/mu') | `isotope_shift_frequency()` |

## Core Algorithms (L5)

| Algorithm | Complexity | File |
|-----------|-----------|------|
| Jacobi eigenvalue (symmetric) | O(n^3) per sweep | `molecular_huckel.c` |
| Finite-difference gradient | O(n*E) | `molecular_dynamics.c` |
| Finite-difference Hessian | O(n^2*E) | `molecular_dynamics.c` |
| Steepest descent optimization | O(n*E) per step | `molecular_dynamics.c` |
| Conjugate gradient (Polak-Ribiere) | O(n*E) per step | `molecular_dynamics.c` |
| Simpson numerical integration | O(n) | `molecular_quantum.c` |
| Gaussian spectral broadening | O(n_points * n_sticks) | `molecular_spectroscopy.c` |
| Wilson B-matrix construction | O(n_int * n_cart) | `molecular_dynamics.c` |

## Canonical Systems (L6)

- **H2**: Morse potential, v_max, rotational spectrum
- **CO**: Ro-vibrational spectrum, R and P branches, Fortrat parabola
- **HCl**: Pure rotational spectrum (far-IR)
- **Benzene**: HMO theory, aromatic stabilization, charge densities
- **Butadiene**: Linear polyene, HOMO-LUMO gap
- **H2O**: Geometry, inertia tensor, point group determination
- **General polyenes**: Analytical HMO solutions, Frost-Musulin circle

## Nine-School Curriculum Mapping

| School | Course | Topics Covered |
|--------|--------|---------------|
| **MIT** | 8.421 Atomic & Optical Physics II | Molecular structure, Born-Oppenheimer, spectroscopy |
| **Stanford** | PHYSICS 370 CM | Molecular vibrations, normal modes |
| **Berkeley** | PHYS 221 QM | Quantum harmonic oscillator, rigid rotor |
| **Caltech** | Ph 106 CM | Small oscillations, normal mode analysis |
| **Princeton** | PHY 505 CM | Lagrangian mechanics -> molecular vibrations |
| **Cambridge** | Part II Theo Phys | Huckel theory, molecular orbitals |
| **Oxford** | CMT Graduate | Point groups, symmetry, selection rules |
| **ETH** | 402-0800 CM | Harmonic/anharmonic oscillators |
| **Tokyo** | Quantum Mechanics | Franck-Condon principle, spectroscopy |

## Build & Test

```bash
make          # Build libmoleculestructure.a
make test     # Run 27 tests (all passing)
make examples # Build 4 example programs
make clean    # Clean build artifacts
```

## Physical Constants Used

| Constant | Value | Usage |
|----------|-------|-------|
| hbar | 1.054571817e-34 J*s | Quantum energies |
| c | 2.99792458e8 m/s | Wavenumber conversion |
| k_B | 1.380649e-23 J/K | Partition functions |
| amu | 1.66053906660e-27 kg | Mass conversion |
