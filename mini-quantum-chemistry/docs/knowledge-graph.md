# Knowledge Graph — mini-quantum-chemistry

## L1: Definitions (Complete)
| Concept | C Implementation | Lean Formalization |
|---------|-----------------|-------------------|
| Physical constants | `qchem_molecule.h`: HBAR, ME, E_CHARGE, EPS0, BOHR, HARTREE | `ħ`, `m_e`, `e_charge`, `ε_0` |
| Periodic table data | `qchem_atomic_mass()`, `qchem_element_symbol()`, `qchem_valence_electrons()` | `AtomicNumber` |
| Atom | `QCHEM_Atom` struct (Z, x, y, z, charge, mass, symbol) | — |
| Molecule | `QCHEM_Molecule` struct (atoms, charge, spin_mult, enuc) | `Molecule` |
| Gaussian primitive | `QCHEM_Primitive` (alpha, i,j,k, norm) | `GaussianPrimitive` |
| Contracted shell | `QCHEM_Shell` (type, nprim, prims, coeffs, x,y,z) | — |
| Basis set | `QCHEM_BasisSet` (shells, nbf, mol, name) | — |
| Shell type | `QCHEM_ShellType` enum (S, P, D, F, G, SP) | `ShellType` |
| Density matrix | `qchem_density_matrix()` | `densityMatrix` |
| Fock matrix | `qchem_fock_matrix_rhf()` | `fockMatrix` |
| Orbital energies | `QCHEM_SCFResult.epsilon` | `orbitalEnergy` |
| Correlation energy | `qchem_correlation_energy()` | `correlationEnergy` |
| XC functional types | `QCHEM_XCType` enum (LDA, BLYP, B3LYP, PBE, PBE0) | — |

## L2: Core Concepts (Complete)
| Concept | Implementation |
|---------|---------------|
| Born-Oppenheimer approximation | `qchem_nuclear_repulsion()` separates nuclear from electronic |
| Variational principle | `qchem_scf_rhf()` minimizes energy w.r.t MO coefficients |
| Basis set expansion | `qchem_basis_sto3g()`, `_631g()`, `_631gs()`, `_ccpvdz()` |
| SCF convergence | `qchem_scf_rhf()` iterative density update |
| Electron correlation | `qchem_mp2_energy()`, `qchem_ccsd()` |
| Exchange-correlation hole | `qchem_xc_lda_exchange()`, `qchem_xc_b88_exchange()` |
| Kohn-Sham mapping | `qchem_dft_ks()` |
| Gaussian product theorem | `qchem_overlap_primitive()` |
| Pauli exclusion | Occupied orbitals in density matrix |

## L3: Mathematical Structures (Complete)
| Structure | Implementation |
|-----------|---------------|
| Boys function F_n(x) | `qchem_boys_function()` |
| Jacobi eigenvalue algorithm | `qchem_jacobi_eigen()` |
| Cholesky decomposition | `qchem_cholesky()` |
| S^{-1/2} orthogonalization | `qchem_symmetric_invsqrt()` |
| Matrix-matrix multiply (dgemm) | `qchem_dgemm()` |
| Gaussian normalization constants | `qchem_gaussian_norm()` |
| ERI index packing | `qchem_eri_pack_index()` |
| Combinatorial functions | `qchem_factorial()`, `qchem_binomial()` |

## L4: Fundamental Laws (Complete)
| Law/Equation | Implementation | Verification |
|-------------|---------------|-------------|
| Schrodinger equation (molecular) | `qchem_core_hamiltonian()` | `qchem_scf_rhf()` |
| Roothaan-Hall equations | `qchem_diagonalize_fock()` | SCF convergence test |
| Kohn-Sham equations | `qchem_dft_ks()` | DFT test |
| Nuclear repulsion | `qchem_nuclear_repulsion()` | Test: E_nuc > 0 |
| Overlap positivity | `qchem_overlap_matrix()` | Test: Tr(S) > 0 |
| Variational principle | SCF energy minimization | Test: E_HF < 0 |
| Brillouin theorem | HF orbital optimization | — |
| Hohenberg-Kohn theorem | DFT one-to-one mapping | Documented |

## L5: Computational Methods (Complete)
| Method | Implementation | Complexity |
|--------|---------------|------------|
| RHF SCF | `qchem_scf_rhf()` | O(N^4) per iteration |
| DIIS acceleration | `qchem_diis_extrapolate()` | O(N^2) |
| MP2 correlation | `qchem_mp2_energy()` | O(N^5) |
| MP3 correlation | `qchem_mp3_energy()` | O(N^6) |
| CCSD | `qchem_ccsd()` | O(N^6) iterative |
| KS-DFT | `qchem_dft_ks()` | O(N^4) + grid |
| Becke grid | `qchem_grid_becke()` | O(N_atoms * N_radial * N_angular) |
| ERI screening | `qchem_eri_tensor()` (Cauchy-Schwarz) | O(N^4) → O(N^2) |
| LDA XC | `qchem_xc_lda_exchange()` | O(1) per point |
| B88 GGA exchange | `qchem_xc_b88_exchange()` | O(1) per point |

## L6: Canonical Systems (Complete)
| System | Implementation | Example |
|--------|---------------|---------|
| H2 molecule | `qchem_build_h2()` | `example_h2.c` |
| He atom | `qchem_build_he()` | `example_he.c` |
| H2O molecule | `qchem_build_h2o()` | `example_h2o.c` |
| N2 molecule | `qchem_build_n2()` | `example_dft.c` |
| CH4 molecule | `qchem_build_ch4()` | tests |
| NH3 molecule | `qchem_build_nh3()` | tests |
| C2H4 molecule | `qchem_build_c2h4()` | — |

## L7: Applications (Partial+)
| Application | Files |
|------------|-------|
| Dipole moment prediction | `qchem_dipole_moment()`, `qchem_dipole_matrices()` |
| Drug design (binding energy) | Correlation energy methods |
| Battery materials (redox potentials) | DFT total energies |

## L8: Advanced Topics (Partial+)
| Topic | Implementation |
|-------|---------------|
| Coupled Cluster (CCSD) | `qchem_ccsd()` |
| Full CI for 2e | `qchem_fci_2e()` |
| GGA functionals (B88, LYP, PBE) | `qchem_xc_b88_exchange()`, `qchem_xc_lyp_correlation()` |
| Becke multi-center grid | `qchem_grid_becke()` |
| B3LYP hybrid | `qchem_xc_b3lyp()` |

## L9: Research Frontiers (Partial)
| Topic | Documented |
|-------|-----------|
| Machine learning potentials | Referenced in course-tree |
| Quantum computing for chemistry | Referenced in course-tree |
| Time-dependent DFT | Referenced |
