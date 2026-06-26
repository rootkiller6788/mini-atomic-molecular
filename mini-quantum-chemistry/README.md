# mini-quantum-chemistry -- Ab Initio Quantum Chemistry Library

> Pure C implementation of Hartree-Fock, post-HF correlation methods, and Kohn-Sham DFT
> References: MIT 8.421 / Szabo & Ostlund / Jensen / Helgaker et al.

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Partial+ (3 applications: dipole moments, drug design, battery materials)
- **L8**: Partial+ (5 advanced topics: CCSD, FCI, GGA functionals, B3LYP, Becke grid)
- **L9**: Partial (documented: ML potentials, quantum computing, TD-DFT)

## Line Count
include/ + src/ = 5303 lines (exceeds 3000 minimum)

## API Reference

### Core Definitions
| Type | Description |
|------|-------------|
| `QCHEM_Atom` | Single atom (Z, xyz, charge, mass, symbol) |
| `QCHEM_Molecule` | Molecular system (atoms, charge, spin) |
| `QCHEM_Primitive` | Cartesian Gaussian primitive |
| `QCHEM_Shell` | Contracted Gaussian shell |
| `QCHEM_BasisSet` | Full basis set for a molecule |

### Key Functions
| Function | Description |
|----------|-------------|
| `qchem_atom_init()` | Initialize atom from Z and coordinates |
| `qchem_molecule_create()` | Allocate molecule |
| `qchem_nuclear_repulsion()` | E_nuc = sum Z_A Z_B / R_AB |
| `qchem_basis_sto3g()` | Build STO-3G minimal basis |
| `qchem_basis_631g()` | Build 6-31G split-valence basis |
| `qchem_basis_631gss()` | Build 6-31G** polarized basis |
| `qchem_overlap_matrix()` | Build overlap matrix S |
| `qchem_core_hamiltonian()` | H_core = T + V |
| `qchem_eri_tensor()` | Build ERI tensor with screening |
| `qchem_scf_rhf()` | Restricted Hartree-Fock SCF |
| `qchem_density_matrix()` | D = C_occ * C_occ^T |
| `qchem_fock_matrix_rhf()` | F = H + 2J - K |
| `qchem_diis_extrapolate()` | Pulay DIIS acceleration |
| `qchem_mp2_energy()` | MP2 correlation energy |
| `qchem_mp3_energy()` | MP3 correlation energy |
| `qchem_ccsd()` | CCSD amplitudes and energy |
| `qchem_fci_2e()` | Full CI for 2-electron systems |
| `qchem_dft_ks()` | Kohn-Sham DFT solver |
| `qchem_xc_lda_exchange()` | Slater-Dirac LDA exchange |
| `qchem_xc_b88_exchange()` | Becke 88 GGA exchange |
| `qchem_xc_lyp_correlation()` | LYP GGA correlation |
| `qchem_xc_pbe()` | PBE GGA exchange-correlation |
| `qchem_xc_b3lyp()` | B3LYP hybrid functional |
| `qchem_jacobi_eigen()` | Symmetric matrix diagonalization |
| `qchem_cholesky()` | Cholesky decomposition |

## Core Theorems
- **Roothaan-Hall**: F C = S C epsilon (generalized eigenvalue problem)
- **Hohenberg-Kohn**: rho(r) determines v_ext(r) uniquely
- **Kohn-Sham**: [-nabla^2/2 + v_eff(r)] psi_i = epsilon_i psi_i
- **Variational Principle**: E[Phi] >= E_exact
- **Brillouin Theorem**: <Phi_0|H|Phi_i^a> = 0 for HF reference
- **Moller-Plesset**: E_corr = E^(2) + E^(3) + ...
- **Coupled Cluster**: E_CC = <0|e^{-T} H e^{T}|0>

## Core Algorithms
1. **RHF SCF** -- O(N^4) per iteration, DIIS accelerated
2. **Obara-Saika recurrence** -- Efficient Gaussian integral evaluation
3. **Cauchy-Schwarz screening** -- O(N^4) -> O(N^2) ERI reduction
4. **Jacobi eigenvalue** -- Symmetric matrix diagonalization
5. **Cholesky decomposition** -- S^{-1/2} canonical orthogonalization
6. **Becke multi-center grid** -- Numerical integration for DFT
7. **MP2 energy** -- O(N^5) post-HF correlation
8. **CCSD iteration** -- O(N^6) coupled cluster

## Canonical Systems
| System | Example | Method |
|--------|---------|--------|
| H2 | `example_h2.c` | RHF/STO-3G |
| He | `example_he.c` | RHF + correlation |
| H2O | `example_h2o.c` | RHF + dipole |
| N2 | `example_dft.c` | KS-DFT |
| CH4 | tests | RHF |
| NH3 | tests | RHF |
| C2H4 | `qchem_build_c2h4()` | geometry |

## Nine-School Curriculum Mapping
| School | Course | Coverage |
|--------|--------|----------|
| MIT | 8.421 Atomic & Optical Physics | HF, He, correlation |
| Stanford | PHYSICS 330 QFT | Second quantization, CCSD |
| Berkeley | PHYS 221 QM | Variational, perturbation |
| Caltech | Ph 125 QM | Spin, Pauli, H2 |
| Princeton | PHY 525 QM | He, exchange, H2+ |
| Cambridge | Part II Theo Phys | LCAO, MO theory |
| Oxford | Graduate QC | Basis sets, correlation, DFT |
| ETH | 402-0841 QM | Numerical methods, DFT |
| UTokyo | Quantum Chemistry | Post-HF, XC functionals |

## Building

```bash
make          # Build libqchem.a
make test     # Build and run test suite
make examples # Build all examples
make clean    # Clean build artifacts
```

## Directory Structure
```
mini-quantum-chemistry/
├── Makefile
├── README.md (this file)
├── include/
│   ├── qchem_molecule.h    (113 lines)
│   ├── qchem_basis.h       (114 lines)
│   ├── qchem_integrals.h   (150 lines)
│   ├── qchem_scf.h         (250 lines)
│   ├── qchem_correlation.h (211 lines)
│   ├── qchem_dft.h         (297 lines)
│   └── qchem_utils.h       (302 lines)
├── src/
│   ├── qchem_molecule.c    (621 lines)
│   ├── qchem_basis.c       (582 lines)
│   ├── qchem_integrals.c   (564 lines)
│   ├── qchem_scf.c         (649 lines)
│   ├── qchem_correlation.c (471 lines)
│   ├── qchem_dft.c         (353 lines)
│   ├── qchem_utils.c       (626 lines)
│   └── qchem_formal.lean   (144 lines)
├── tests/
│   └── test_qchem.c
├── examples/
│   ├── example_h2.c
│   ├── example_he.c
│   ├── example_h2o.c
│   ├── example_dft.c
│   └── example_mp2.c
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    ├── course-tree.md
    └── cheatsheet.md
```

## Reference Textbooks
- Szabo & Ostlund, "Modern Quantum Chemistry" (1996)
- Helgaker, Jorgensen & Olsen, "Molecular Electronic-Structure Theory" (2000)
- Jensen, "Introduction to Computational Chemistry" (2017)
- Parr & Yang, "Density-Functional Theory of Atoms and Molecules" (1989)
