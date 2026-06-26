# mini-bose-einstein — Bose-Einstein Condensation

> Knowledge-first implementation of BEC theory.
> References: MIT 8.421, Pethick & Smith (2008), Pitaevskii & Stringari (2003)

## Module Status: COMPLETE ✅

- **L1-L6**: Complete
- **L7**: Complete (3 applications: interferometry, BEC-on-chip, rotation sensing)
- **L8**: Complete (5 advanced topics: SF-MI transition, BEC-BCS, LHY, Efimov, spinor)
- **L9**: Partial (documented: dipolar BEC, quantum simulation, microgravity BEC)

**Score: 17/18 — COMPLETE**
**Line count: 5443 (include/*.h + src/*.c) >= 3000**

## Knowledge Coverage

| Level | Name | Status |
|-------|------|--------|
| L1 | Definitions | Complete (11 items) |
| L2 | Core Concepts | Complete (8 items) |
| L3 | Math Structures | Complete (7 items) |
| L4 | Fundamental Laws | Complete (11 theorems) |
| L5 | Algorithms/Methods | Complete (11 algorithms) |
| L6 | Canonical Systems | Complete (10 systems) |
| L7 | Applications | Complete (3 apps) |
| L8 | Advanced Topics | Complete (5 topics) |
| L9 | Research Frontiers | Partial (3 documented) |

## Core Definitions (L1)

| Definition | Symbol | C Implementation |
|-----------|--------|-----------------|
| Order parameter / macroscopic wave function | ψ(r,t) = √n exp(iφ) | `BecOrderParameter` |
| s-wave scattering length | a_s | `BecParameters.scattering_length` |
| Coupling constant | g = 4πħ²a_s/m | `bec_coupling_constant()` |
| Healing length | ξ = ħ/√(2mgn₀) | `bec_healing_length()` |
| Sound velocity | c_s = √(gn₀/m) | `bec_bogoliubov_sound_velocity()` |
| Critical temperature (harmonic) | k_B T_c = ħω(N/ζ(3))^{1/3} | `bec_critical_temperature_harmonic()` |
| Condensate fraction | N₀/N = 1 - (T/T_c)³ | `bec_condensate_fraction_ideal()` |
| Bogoliubov amplitudes | u_k, v_k (u_k² - v_k² = 1) | `bec_bogoliubov_amplitudes()` |
| Landau critical velocity | v_c = min(E_k/ħk) | `bec_landau_critical_velocity()` |
| Quantized circulation | Γ = (h/m)q | `bec_quantized_circulation()` |

## Core Theorems (L4)

### Gross-Pitaevskii Equation
```
iħ ∂ψ/∂t = -ħ²∇²ψ/(2m) + V_ext(r)ψ + g|ψ|²ψ
```

### Bogoliubov Dispersion Relation
```
E_k = √(ε_k (ε_k + 2gn₀)),  ε_k = ħ²k²/(2m)
```

### BEC Critical Temperature (harmonic trap)
```
k_B T_c = ħω̄ (N / ζ(3))^{1/3}
```

### Thomas-Fermi Chemical Potential
```
μ = (15Na_s/a_ho)^{2/5} ħω̄ / 2
```

### Lee-Huang-Yang Correction
```
μ = gn [1 + (32/(3√π)) √(na_s³)]
```

### Feshbach Resonance
```
a_s(B) = a_bg (1 - Δ/(B - B₀))
```

## Core Algorithms (L5)

| Algorithm | Function | Complexity |
|-----------|----------|------------|
| Split-Step Fourier (real-time GPE) | `bec_gpe_step_ssf_real()` | O(N log N) per step |
| Imaginary Time Propagation | `bec_gpe_imaginary_time_ground()` | O(N) per iteration |
| Crank-Nicolson (1D) | `bec_crank_nicolson_step_1d()` | O(N) per step |
| Cooley-Tukey FFT (1D/2D/3D) | `bec_fft_1d/2d/3d()` | O(N log N) |
| Thomas Algorithm | `bec_thomas_solve()` | O(N) |
| Conjugate Gradient | `bec_ground_cg()` | O(N) per iteration |
| Gauss-Kronrod Quadrature | `bec_gauss_kronrod_1d()` | Adaptive O(N) |
| Trapezoidal/Simpson Integration | `bec_trapz_1d/3d(), bec_simpson_1d()` | O(N) |
| Polylogarithm (Bose Function) | `bec_polylog()` | O(max_terms) |
| Power Iteration (BdG) | `bec_bdg_diagonalize()` | O(N²) per iteration |

## Classical Problems (L6)

| Problem | Example |
|---------|---------|
| BEC in harmonic trap | `examples/ex_harmonic_trap.c` |
| Quantum vortex and lattice | `examples/ex_vortex.c` |
| Matter-wave interference | `examples/ex_interference.c` |
| Ground state (imaginary time) | `examples/ex_ground_state.c` |
| Thomas-Fermi density profile | `bec_gpe.c:bec_thomas_fermi_profile()` |
| Free expansion (TOF) | `bec_gpe.c:bec_free_expansion()` |
| Dark/bright solitons | `bec_vortex.c:bec_imprint_dark/bright_soliton()` |
| Feshbach resonance tuning | `bec_scattering.c:bec_feshbach_scattering_length()` |
| Bose-Hubbard model | `bec_optical.c:bec_bose_hubbard_params()` |
| BEC-BCS crossover | `bec_optical.c:bec_bec_bcs_crossover_param()` |

## Nine-University Course Alignment

| University | Key Courses | Module Coverage |
|-----------|-------------|-----------------|
| **MIT** | 8.421 Atomic Physics I, 8.422 II | BEC theory, optical lattices, Feshbach |
| **Stanford** | PHYSICS 370 Ultracold Physics | BEC, optical lattices, interactions |
| **Berkeley** | PHYSICS 221B QM, 242 StatMech | Scattering, BEC thermodynamics |
| **Caltech** | Ph 125c QM, 205c Advanced Topics | Identical particles, ultracold gases |
| **Princeton** | PHY 545 Quantum Fluids | Superfluidity, BEC |
| **Cambridge** | Part III Quantum Condensed Matter | Bogoliubov, Bose-Hubbard |
| **Oxford** | CMT, QFT graduate sequence | BEC path integral, effective action |
| **ETH** | 402-0841 Quantum Optics, 0831 Many-Body | BEC, optical lattices |
| **Tokyo** | Quantum Many-Body Physics | BEC, superfluidity, Feshbach |

## Directory Structure

```
mini-bose-einstein/
├── Makefile
├── README.md
├── include/           # 8 header files
│   ├── bec_core.h           (Core types, order parameter, ODLRO)
│   ├── bec_gpe.h            (GPE solvers, Thomas-Fermi)
│   ├── bec_bogoliubov.h     (Bogoliubov theory, BdG, LHY)
│   ├── bec_vortex.h         (Vortices, solitons, lattice)
│   ├── bec_thermodynamics.h (BEC statistics, phase transition)
│   ├── bec_optical.h        (Optical lattices, BH model, crossover)
│   ├── bec_numerical.h      (FFT, integration, finite diff)
│   └── bec_scattering.h     (Feshbach, Efimov, partial waves)
├── src/               # 9 implementation files
│   ├── bec_core.c
│   ├── bec_gpe.c
│   ├── bec_bogoliubov.c
│   ├── bec_vortex.c
│   ├── bec_thermodynamics.c
│   ├── bec_optical.c
│   ├── bec_numerical.c
│   ├── bec_scattering.c
│   └── bec.lean             (Lean 4 formalization)
├── tests/
│   └── test_bec.c           (30+ assert-based tests)
├── examples/
│   ├── ex_harmonic_trap.c
│   ├── ex_vortex.c
│   ├── ex_interference.c
│   └── ex_ground_state.c
├── docs/
│   ├── knowledge-graph.md
│   ├── coverage-report.md
│   ├── gap-report.md
│   ├── course-alignment.md
│   └── course-tree.md
├── demos/
└── benches/
```

## Build & Test

```bash
make              # Build library, test, and examples
make test         # Run test suite
make check-lines  # Verify line count >= 3000
make clean        # Clean build artifacts
```

## References

- C.J. Pethick & H. Smith, "Bose-Einstein Condensation in Dilute Gases" (Cambridge, 2008)
- L. Pitaevskii & S. Stringari, "Bose-Einstein Condensation" (Oxford, 2003)
- MIT 8.421 "Atomic and Optical Physics I" (Ketterle, Vuletic)
- F. Dalfovo et al., Rev. Mod. Phys. 71, 463 (1999)
- I. Bloch et al., Rev. Mod. Phys. 80, 885 (2008)
- C. Chin et al., Rev. Mod. Phys. 82, 1225 (2010)


