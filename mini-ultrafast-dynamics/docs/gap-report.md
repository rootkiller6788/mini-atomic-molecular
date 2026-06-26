# Gap Report — mini-ultrafast-dynamics

## Current Gaps (for future work)

### L7 Applications (3 items remaining for Complete)
1. **2D electronic spectroscopy** — Correlation maps from pump-probe sequences
   - Infrastructure exists: `ud_spectrogram()`, `ud_frog_trace()`
   - Missing: explicit 2D FFT reconstruction
2. **Velocity map imaging (VMI) simulation** — Photoelectron angular distributions
   - Infrastructure exists: `ud_streaking_spectrogram()`
   - Missing: angular distribution computation
3. **XUV transient absorption** — Attosecond transient absorption spectroscopy
   - Framework: `ud_transient_absorption()` ready
   - Missing: XUV-specific cross sections

### L8 Advanced Topics (3 items remaining for Complete)
1. **Stochastic Schrodinger equation** — Open quantum system with noise
   - Missing: stochastic integrator (needs random number generation)
2. **MCTDH (Multi-Configuration Time-Dependent Hartree)** — Multi-dimensional
   - Missing: tensor decomposition, mode combination
3. **Bayesian spectral analysis** — MCMC for parameter estimation
   - Missing: MCMC sampler, likelihood functions

### L9 Research Frontiers
All items are documented only. No implementation required for COMPLETE.
Topics: attosecond chronoscopy, molecular self-diffraction, quantum
state tomography in ultrafast science.

## Priority
1. **High**: 2D spectroscopy correlation map (L7, est. 200 lines)
2. **Medium**: XUV transient absorption (L7, est. 150 lines)
3. **Low**: Stochastic TDSE (L8, est. 300 lines)
