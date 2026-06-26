# Course Dependency Tree — mini-quantum-chemistry

## Prerequisites
```
mini-quantum-mechanics/
├── Schrodinger equation
├── Angular momentum
├── Spin and Pauli principle
└── Variational method

mini-classical-mechanics/
└── Hamiltonian mechanics

mini-electromagnetism/
└── Coulomb's law (electron repulsion)
```

## Internal Dependencies
```
qchem_molecule.h/c
├── Periodic table data (L1)
├── Atom/Molecule structures (L1)
└── Nuclear repulsion (L4)
    │
    ├── qchem_basis.h/c
    │   ├── Gaussian primitives (L1)
    │   ├── Basis set builders (L2)
    │   └── Overlap matrix (L4)
    │       │
    │       ├── qchem_integrals.h/c
    │       │   ├── Boys function (L3)
    │       │   ├── Kinetic, nuclear attraction (L4)
    │       │   ├── Two-electron integrals (L4)
    │       │   └── Dipole integrals (L7)
    │       │       │
    │       │       ├── qchem_scf.h/c
    │       │       │   ├── Density matrix (L1)
    │       │       │   ├── Fock matrix (L4)
    │       │       │   ├── Diagonalization (L5)
    │       │       │   ├── DIIS (L5)
    │       │       │   └── RHF SCF (L5)
    │       │       │       │
    │       │       │       ├── qchem_correlation.h/c
    │       │       │       │   ├── AO→MO transform (L2)
    │       │       │       │   ├── MP2/MP3 (L5)
    │       │       │       │   ├── CCSD (L8)
    │       │       │       │   └── FCI-2e (L6)
    │       │       │       │
    │       │       │       └── qchem_dft.h/c
    │       │       │           ├── Becke grid (L5)
    │       │       │           ├── XC functionals (L5)
    │       │       │           └── KS solver (L6)
    │       │       │
    │       │       └── qchem_utils.h/c
    │       │           ├── Matrix algebra (L3)
    │       │           ├── Jacobi/Cholesky (L5)
    │       │           └── ERI packing (L3)
```

## Knowledge Dependencies
```
L1 Definitions → L2 Core Concepts → L3 Math Structures
                                         ↓
                                    L4 Fundamental Laws
                                         ↓
                                    L5 Algorithms/Methods
                                         ↓
                                    L6 Canonical Systems
                                         ↓
                              L7 Applications → L8 Advanced → L9 Frontiers
```

## Next Topics (post mini-quantum-chemistry)
- mini-computational-physics/ (Monte Carlo, MD, optimization)
- mini-solid-state-physics/ (band structure, phonons)
- mini-biophysics/ (protein electrostatics, drug binding)
