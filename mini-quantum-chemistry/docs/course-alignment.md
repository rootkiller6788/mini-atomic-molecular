# Course Alignment — mini-quantum-chemistry

## Nine-School Curriculum Mapping

### MIT 8.421 — Atomic and Optical Physics I
| Topic | Implementation |
|-------|---------------|
| Hydrogen atom | Helium atom example |
| Fine structure | `qchem_ground_term_symbol()` |
| Hartree-Fock | `qchem_scf_rhf()` |

### Stanford PHYSICS 330 — Quantum Field Theory
| Topic | Implementation |
|-------|---------------|
| Second quantization | CCSD T1/T2 operators |
| Feynman diagrams | MP2/MP3 energy denominators |
| Wick's theorem | AO→MO integral transform |

### Berkeley PHYS 221 — Quantum Mechanics
| Topic | Implementation |
|-------|---------------|
| Variational method | SCF energy minimization |
| Perturbation theory | MP2/MP3 |
| Many-electron atoms | HF for multi-electron molecules |

### Caltech Ph 125 — Quantum Mechanics
| Topic | Implementation |
|-------|---------------|
| Spin | `spin_mult` in molecule |
| Pauli principle | Occupied orbital counting |
| Molecular bonding | H2, N2 examples |

### Princeton PHY 525 — Quantum Mechanics
| Topic | Implementation |
|-------|---------------|
| Helium atom | `qchem_build_he()` |
| Exchange interaction | Fock exchange term |
| H2+ and H2 | H2 canonical example |

### Cambridge Part II — Theoretical Physics
| Topic | Implementation |
|-------|---------------|
| LCAO method | All basis set builders |
| Huckel theory | (implicit in STO-3G) |
| Molecular orbitals | `QCHEM_SCFResult.C` |

### Oxford — Quantum Chemistry Graduate Course
| Topic | Implementation |
|-------|---------------|
| Basis sets | STO-3G through cc-pVDZ |
| Electron correlation | MP2, MP3, CCSD |
| DFT | LDA, B88, LYP, PBE, B3LYP |

### ETH 402-0841 — Quantum Mechanics
| Topic | Implementation |
|-------|---------------|
| Numerical methods | Jacobi, Cholesky, SCF |
| Molecular integrals | Obara-Saika recurrence |
| DFT implementations | Kohn-Sham solver |

### 东京大学 — Quantum Chemistry
| Topic | Implementation |
|-------|---------------|
| Post-HF methods | MP2, MP3, CCSD, FCI |
| Numerical integration | Becke grid |
| XC functionals | LDA, GGA, hybrid |
