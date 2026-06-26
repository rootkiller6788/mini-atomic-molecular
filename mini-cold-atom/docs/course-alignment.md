# Course Alignment — mini-cold-atom

## Nine-School Curriculum Mapping

### MIT
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 8.421 Atomic & Optical Physics I | Doppler cooling, MOT | `cooling.c`, `trapping.c` |
| 8.422 Atomic & Optical Physics II | BEC, optical lattices, Feshbach | `bec.c`, `optical_lattice.c`, `scattering.c` |
| 8.07 Electromagnetism II | Magnetic traps (multipole expansion) | `trapping.c` |

### Stanford
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| PHYSICS 370 Statistical Mechanics | BEC theory, phase transitions | `bec.c` |
| PHYSICS 450 Advanced QM | Scattering theory, GPE | `scattering.c`, `gpe.c` |
| PHYSICS 470 Condensed Matter | Mott transition, band theory | `optical_lattice.c` |

### Berkeley
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| PHYS 221 QM | Bloch theorem, band structure | `optical_lattice.c` |
| PHYS 242 CM | Superfluid-Mott transition | `optical_lattice.c` |

### Caltech
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| Ph 125 QM | Scattering theory, resonances | `scattering.c` |
| Ph 205 GR | (N/A - cold atom specific) | — |

### Princeton
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| PHY 525 QM | Gross-Pitaevskii, Bogoliubov | `gpe.c`, `bec.c` |
| PHY 535 Many-Body | Bose-Hubbard, Mott transition | `optical_lattice.c` |

### Cambridge
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| Part II Theoretical Physics | Laser cooling | `cooling.c` |
| Part III Quantum Gases | BEC, BCS-BEC crossover | `bec.c`, `quantum_gases.c` |

### Oxford
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| CMT (Condensed Matter Theory) | Optical lattices, strongly correlated | `optical_lattice.c` |
| QFT (Quantum Field Theory) | Bogoliubov theory | `bec.c` |

### ETH
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| 402-0841 QM II | Ultracold quantum gases | All modules |
| 402-0800 CM | Collective modes, vortices | `gpe.c` |

### Tokyo
| Course | Topic | Our Implementation |
|--------|-------|-------------------|
| Quantum Mechanics | Fundamental scattering | `scattering.c` |
| Statistical Mechanics | BEC, phase transitions | `bec.c` |

## Textbook Alignment

| Textbook | Chapters | Our Coverage |
|----------|---------|-------------|
| Metcalf & van der Straten (1999) | Ch. 1-10 | Complete (L1-L6) |
| Pethick & Smith (2008) | Ch. 1-16 | Complete (L1-L8) |
| Chin et al., RMP 82, 1225 (2010) | All | L4-L8 Feshbach physics |
| Bloch, Nat. Phys. 1, 23 (2005) | All | L6-L8 Optical lattices |
| Grimm et al., Adv. At. Mol. Opt. Phys. 42, 95 (2000) | All | L1-L2 Dipole traps |
| Pitaevskii & Stringari (2003) | Ch. 1-12 | L3-L5 GPE, Bogoliubov |
