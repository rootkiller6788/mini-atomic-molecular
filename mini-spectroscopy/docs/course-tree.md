# Course Tree ? mini-spectroscopy

## Prerequisites (Knowledge Dependencies)

```
mini-spectroscopy
??? Required
?   ??? mini-quantum-mechanics
?   ?   ??? Schr?dinger equation (time-dependent perturbation theory)
?   ?   ??? Angular momentum algebra (selection rules)
?   ?   ??? Variational method (Born-Oppenheimer justification)
?   ?   ??? Density matrix formalism
?   ??? mini-electromagnetism
?   ?   ??? Dipole radiation
?   ?   ??? Maxwell equations (light propagation)
?   ?   ??? Lorentz oscillator model
?   ??? mini-classical-mechanics
?       ??? Harmonic oscillator
?       ??? Normal modes
?       ??? Angular momentum
??? Recommended
?   ??? mini-thermodynamics-statphys
?   ?   ??? Boltzmann distribution (line intensities)
?   ?   ??? Blackbody radiation (Einstein relations derivation)
?   ??? mini-optics-photonics
?   ?   ??? Polarization
?   ?   ??? Interferometers (FTIR, Fabry-Perot)
?   ?   ??? Nonlinear optics (Raman, two-photon)
?   ??? mini-atomic-molecular/mini-atomic-structure
?       ??? Fine structure
?       ??? Hyperfine structure
?       ??? Transition selection rules
??? Optional
    ??? mini-quantum-field-theory
    ?   ??? Spontaneous emission (vacuum fluctuations)
    ??? mini-condensed-matter
    ?   ??? Phonon sidebands, excitons
    ??? mini-computational-physics
        ??? Numerical ODE, Fourier transforms
```

## Learning Path

### Phase 1: Foundations (L1-L2)
1. Beer-Lambert law ? absorbance, transmittance, optical density
2. Einstein coefficients ? spontaneous/stimulated emission, blackbody connection
3. Oscillator strength, line strength, transition dipole moment
4. Two-level atom ? Rabi model, rotating wave approximation
5. Line shapes ? Lorentzian, Gaussian, Voigt, Doppler

### Phase 2: Atomic Spectroscopy (L3-L4)
6. Optical Bloch equations ? density matrix, RK4 integration
7. AC Stark shift ? dressed states, optical dipole traps
8. Zeeman effect ? normal, anomalous, Paschen-Back, Land? g-factor
9. Stark effect ? linear (H), quadratic (polarizability)
10. Fermi Golden Rule ? transition rates, selection rules

### Phase 3: Molecular Spectroscopy (L5-L6)
11. Harmonic oscillator ? vibrational energies, force constants
12. Morse oscillator ? anharmonicity, dissociation energy
13. Rigid and non-rigid rotor ? rotational constants, centrifugal distortion
14. Rovibrational transitions ? R/P branches, band structure
15. Franck-Condon principle ? FCF computation, associated Laguerre
16. Raman scattering ? Stokes/anti-Stokes, Placzek theory, depolarization

### Phase 4: Advanced & Applied (L7-L8)
17. Fluorescence ? lifetime, quantum yield, Jablonski diagram
18. FRET ? spectroscopic ruler, F?rster radius, overlap integral
19. Stern-Volmer quenching ? dynamic, static, combined
20. FLIM ? phasor analysis, lifetime imaging
21. Resonance Raman ? enhancement factor, Albrecht theory
22. Two-photon absorption ? GM units, quadratic dependence
23. Phosphorescence ? intersystem crossing, triplet dynamics

### Phase 5: Frontiers (L9 ? documented)
24. Quantum spectroscopy with entangled photons
25. Attosecond spectroscopy (HHG-based)
26. Tip-enhanced Raman (TERS)
27. 2D electronic spectroscopy
28. Frequency comb spectroscopy

## Inter-Module Dependencies

```
                                minu-spectroscopy
                                       ?
        ???????????????????????????????????????????????????????????????
        ?              ?               ?               ?              ?
   atomic-         quantum-       electro-        classical-     thermo-
   structure       mechanics      magnetism       mechanics      dynamics
        ?              ?               ?               ?              ?
        ???????????????????????????????????????????????????????????????
                                       ?
                              quantum-field-theory
                                       ?
                              condensed-matter
```

## Module Self-Containment

The mini-spectroscopy module contains all core spectroscopy code.
Cross-references to sibling modules:
- `mini-atomic-structure`: uses spectroscopic concepts for spectra computation
- `mini-molecular-structure`: shares vibronic/rotational constants
- `mini-quantum-chemistry`: uses Franck-Condon and spectroscopic transitions
- `mini-ultrafast-dynamics`: uses Rabi and Bloch for coherent control
