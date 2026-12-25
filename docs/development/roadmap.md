# Bijli — Development Roadmap

> Electromagnetism simulation for AGNOS

This file lists planned work only. Everything that shipped is in the [CHANGELOG](../../CHANGELOG.md), the 1.x crate
included. 2.0.0 (2026-11-18) is the Cyrius port of the Rust crate 1.2.0: how it was checked is in
[port-parity.md](port-parity.md), and every behaviour it changed from Rust is in
[ADR 0002](../adr/0002-port-api-divergences.md). 2.0.1 (2026-11-18) is its audit and repairs (port-parity §142–§152), and
2.1.0 (2026-12-24) the move to cyrius 6.7.24 (§153).

---

## 2.1.x — repairs

These are patch releases: fixes and hardening, no new features. A fix that changes a result is an ADR 0002 row, and
any golden rows it moves are mapped in `*.adr.tsv` (the user's answer of 2026-11-18).

### Hardening

- [ ] **Retire the port's handoff**: [handoff.md](handoff.md) has served the port. Delete it once no repair needs it;
  git keeps it.

### Performance

None of these changes a result: the bits stay the same. The numbers go in
[benchmarks-rust-v-cyrius.md](../benchmarks-rust-v-cyrius.md).

- [ ] **The FDTD updates' per-cell scan**: what is left of the range-edge rule's cost. Since 2.1.0 the scan tests four
  cells at once (port-parity §153). A packed classification on `iv_*`'s 128-bit lanes (cyrius 6.7.22) takes three to
  four passes and gained nothing; 256-bit lanes are untried.
- [ ] **`propagate_beam`'s general fast path**: with C ≠ 0 (a lens in the system), q_out rounded once takes several
  hundred ns where Rust took 1.8 ns. Since 2.1.0 the threshold is decided on the fast path's own denominator, 7 %
  less. What is left is six TwoProducts, five double-double products and two quotient tests. On cyrius 6.7.24
  inlining TwoSum and fusing the products (`f64_fma`) gained nothing measurable: doubles live in memory between
  operations, so this waits on the compiler keeping them in registers.

### Upstream

- [ ] **The stdlib's shortest float text has no fast path** (cyrius, `lib/float_text.cyr` at 6.7.24): the JSON writers
  print serde_json's exact text through it. A value of 17 digits takes 1.7 to 2.6 µs where bayan's own printer, whose
  text isn't serde_json's, takes 0.4 to 0.6, and about 9 µs far from 1. A Mie result's document costs 263 µs, 57 with
  bayan's (port-parity §153). bijli needs no change when it lands.
- [ ] **A trait default inherited from another file is private to the trait's file** (cyrius, still at 6.7.24; probe
  p20): `_bj_compute_add_to_element` forwards to `add_to_element`'s default for a backend of another file. Once a
  `public trait`'s defaults are public, it can go.

---

## 2.2.x – 2.x.x — open work

These are minor releases: new API is appended (enum values too), and each feature gets reference tests, plus golden
rows from validate.py's model where it has one. The order follows plan §11.

Every addition must keep the default bundle under the compiler's 128 KiB static-data advisory. bijli came just under
it at 2.0 (port-parity §135), so a large table is allocated on first use.

### The 1.2.0 audit's backlog (plan §11.1)

- [ ] **CPML and materials for `GpuFdtd2d`**: the compute-backend solver has PEC walls and vacuum only.
- [ ] **TF/SF on the `Fdtd2d` contour**: `BjTfsfSource` is a standalone 1D auxiliary grid. The work is to inject its
  plane wave on the 2D grid's TF/SF contour.
- [ ] **Frequency-aware lossy Fresnel**: a complex ε = ε − jσ/ω (in the e^{+jωt} convention), so that conductors are
  supported. Today the Fresnel functions return an `Err` for them.
- [ ] **Sub-femtometre point-charge separations**: the field, potential and Coulomb functions treat r² < 10^-30 m² as
  singular (an exact test since ADR 0002 row 17). Accepting closer points changes results that 2.0 refuses, so this
  item needs an ADR.

### A GPU backend (plan §11.2)

- [ ] **`BjMabdaBackend`**: `impl BjComputeBackend` on mabda (wgpu-native, native AMD with an f64 SPIR-V compiler,
  native NVIDIA compute), in a `[lib.gpu]` profile. It sits behind the API of the ported `BjWgpuBackend` scaffold.
  Nothing in cyrius blocks it (mabda 4.5.4 pins 6.7.21). The backend is new code, so its parity is against
  `BjCpuBackend`: bit for bit where the device's f64 allows.

### Shared numerics (plan §10, G1–G4)

- [ ] **Depend on the ecosystem's math once it exists.** The candidates:
  - spherical, Riccati and cylindrical Bessel functions with complex arguments (G2);
  - associated Legendre functions and spherical harmonics (G3);
  - Hermite and generalized Laguerre polynomials (G4).

  Neither ganita nor hisab has them yet. bijli moves to one only when it gives bijli's results bit for bit, as it did
  for the correctly rounded primitives (G1) in 2.1.0; until then the special functions stay bijli's own. Of
  `src/crmath*.cyr`, sinh and cosh could move the same way once ganita has correctly rounded ones.

### Research watch (not scheduled)

> These are tracked until each reaches practical maturity.

- [ ] Physics-informed neural networks (PINNs) as surrogate EM solvers (17× speedup published 2025)
- [ ] Adaptive mesh refinement (AMR) for FDTD — h/p/r refinement, subgridding
- [ ] Spectral element methods for smooth geometries
- [ ] Discrete dipole approximation (DDA) for non-spherical scattering
- [ ] SR-FDTDNet — super-resolution reconstruction of fine-grid FDTD from coarse runs

---

## Boundaries

| Domain | Owned by | NOT bijli |
|--------|----------|-----------|
| General PDE solvers | hisab | bijli's solvers are its EM ones (FDTD, eigenmodes); no hisab dependency (ADR 0001) |
| Particle dynamics | impetus | bijli computes forces, impetus integrates |
| Optics (ray, wave) | prakash | bijli provides EM foundations; prakash builds ray tracing, lens design, etc. |
| Quantum EM (QED) | future | bijli is classical EM |
| GPU compute | mabda | bijli provides the `BjComputeBackend` trait; backends are pluggable (mabda's is 2.x work) |
| ML surrogates | daimon/hoosh | bijli defines solver interfaces; AI agents provide trained surrogates |
