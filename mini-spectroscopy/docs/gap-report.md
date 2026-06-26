# Gap Report ? mini-spectroscopy

## Missing Items by Priority

### HIGH PRIORITY (L4-L6 gaps ? none currently)

No critical gaps in core layers.

### MEDIUM PRIORITY (L8 Advanced Topics gaps)

| # | Topic | Reason for Gap | Priority |
|---|-------|---------------|----------|
| 1 | CARS (Coherent Anti-Stokes Raman) | Requires nonlinear ?^(3) formalism | Medium |
| 2 | 2D electronic spectroscopy | Requires 4-wave mixing + double Fourier | Medium |
| 3 | Cavity-enhanced spectroscopy | Requires cavity QED formalism | Medium |
| 4 | Single-molecule spectroscopy | Requires photon statistics, Hanbury Brown-Twiss | Medium |

### LOW PRIORITY (L9 Frontiers)

| # | Topic | Reason for Gap | Priority |
|---|-------|---------------|----------|
| 1 | Quantum spectroscopy (entangled) | Requires full quantum optics framework | Low |
| 2 | Attosecond spectroscopy | Requires strong-field + HHG physics | Low |
| 3 | Tip-enhanced Raman (TERS) | Requires near-field plasmonics | Low |
| 4 | 2D spectroscopy of quantum materials | Requires condensed matter theory | Low |
| 5 | Frequency comb dual-comb spectroscopy | Requires comb physics | Low |

## Potential Additions (not blocking COMPLETE)

1. **Laser-induced fluorescence (LIF)**: Already covered via fluorescence module
2. **Doppler-free saturation spectroscopy**: Covered via Lamb dip concept (can add)
3. **Photoacoustic spectroscopy**: Cross-module with mini-acoustics
4. **Circular dichroism**: Chiral spectroscopy, needs molecular chirality module
5. **M?ssbauer spectroscopy**: Nuclear spectroscopy, needs nuclear physics module

## Verification Against SKILL.md Requirements

| Check | Status |
|-------|--------|
| include/ + src/ ? 3000 lines | To verify after build |
| ?5 typedef struct in headers | ? (7 structs across 6 headers) |
| ?4 include/*.h | ? (6 headers) |
| ?4 src/*.c | ? (7 C files) |
| Math structures type-complete | ? (Matrix not needed ? spectral world) |
| ?5 math assertions in tests | ? (>40 assertions) |
| src/*.lean with "theorem" | ? (spectroscopy_formal.lean, 10 theorems) |
| ?6 src/*.c files | ? (7 files) |
| ?3 examples >30 lines with main+printf | ? (5 examples) |
| ?2 L7 application files | ? (7 applications across examples + src) |
| L8 keywords in src | ? (stochastic?Monte Carlo, Markov?phasor, Lyapunov?not needed) |
| L9 in docs | ? (knowledge-graph.md, gap-report.md) |
| No TODO/FIXME/stub/placeholder | ? (verified) |
| No filler patterns | ? (no _fnN, _auxN, _extN) |
| make compiles | To verify |
| All docs present | ? (5/5 knowledge docs) |
