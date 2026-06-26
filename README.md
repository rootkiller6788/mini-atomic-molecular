# Mini Atomic & Molecular Physics

A collection of **from-scratch, zero-dependency C implementations** of university-level atomic, molecular, and optical (AMO) physics. Each sub-module maps to MIT (and other top-tier university) courses, translating textbook equations from Bransden & Joachain, Pethick & Smith, and Szabo & Ostlund into executable C simulations from first principles.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|-----------|--------|-------------|
| [mini-atomic-structure](mini-atomic-structure/) | Hydrogenic atoms (Bohr, Schrodinger), multi-electron atoms (Hartree-Fock, term symbols), fine/hyperfine structure, radiative transitions, Zeeman/Stark effects, Thomas-Fermi model, quantum defect theory | MIT 8.421/8.422 |
| [mini-bose-einstein](mini-bose-einstein/) | BEC order parameter, critical temperature, Gross-Pitaevskii equation, Bogoliubov theory, vortex dynamics, optical lattices, scattering length, condensate thermodynamics | MIT 8.421/8.422 |
| [mini-cold-atom](mini-cold-atom/) | Laser cooling (Doppler, sub-Doppler, Sisyphus), magneto-optical trapping (MOT), magnetic traps, optical dipole traps, cold collisions, Feshbach resonances, quantum gases | MIT 8.421/8.422 |
| [mini-collision-dynamics](mini-collision-dynamics/) | Classical scattering (Rutherford, hard-sphere), quantum scattering (partial waves, phase shifts, S-matrix), resonance scattering, molecular collisions (reactive, inelastic, transport) | MIT 8.421/8.422 |
| [mini-molecular-structure](mini-molecular-structure/) | Molecular geometry, point group symmetry, Huckel MO theory, potential energy surfaces, geometry optimization, vibrational analysis, rotational-vibrational spectroscopy | MIT 8.421/8.422 |
| [mini-quantum-chemistry](mini-quantum-chemistry/) | Gaussian basis sets, Hartree-Fock (RHF/UHF/ROHF), post-HF correlation (MP2, CI, CC), DFT (LDA, GGA, B3LYP), electron integrals, DIIS convergence acceleration | MIT 8.421, Stanford PHYSICS 230, Caltech Ph 230 |
| [mini-spectroscopy](mini-spectroscopy/) | Atomic/molecular spectra, selection rules, fluorescence spectroscopy, Raman spectroscopy, vibronic coupling, Zeeman/Stark spectroscopy, light-matter interaction | MIT 8.421/8.422 |
| [mini-ultrafast-dynamics](mini-ultrafast-dynamics/) | Femtosecond/attosecond dynamics, TDSE solvers (split-operator, Chebyshev, Lanczos), pump-probe spectroscopy, high harmonic generation, coherent control, non-adiabatic transitions | MIT 8.421/8.422 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained sub-modules** — each has its own `Makefile`, `include/`, `src/`, `tests/`, `examples/`, `docs/`
- **Theory-to-code mapping** — every module includes formula derivations and course-alignment notes in `docs/`
- **AMO physics simulation library** — Schrodinger solvers, SCF convergence, DFT functionals, scattering cross-sections, spectra generators, and more

## Building

Each sub-module is standalone. Navigate to a directory and run:

```bash
cd mini-atomic-structure
make all    # build library and examples
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
16. mini-atomic-molecular/
├── mini-atomic-structure/        # Hydrogen & multi-electron atoms, fine/hyperfine structure
├── mini-bose-einstein/           # Bose-Einstein condensation, GPE, Bogoliubov theory
├── mini-cold-atom/               # Laser cooling, magneto-optical trapping, cold collisions
├── mini-collision-dynamics/      # Classical/quantum scattering, resonance, molecular collisions
├── mini-molecular-structure/     # Molecular geometry, symmetry, Huckel theory, PES
├── mini-quantum-chemistry/       # Hartree-Fock, post-HF correlation methods, DFT
├── mini-spectroscopy/            # Atomic/molecular spectra, Raman, fluorescence, Zeeman/Stark
├── mini-ultrafast-dynamics/      # Femtosecond/attosecond dynamics, pump-probe, HHG

```

## License

MIT
