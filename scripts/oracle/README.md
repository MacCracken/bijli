# scripts/oracle: the golden corpus and its reference model

There is no Rust here ([ADR 0003](../../docs/adr/0003-retire-the-rust-tree.md)). The corpus's rows up to M6 part 2a
were recorded from the frozen Rust bijli 1.2.0 by a Rust generator that ran it; that generator and the crate were
retired on 2026-11-16, and the rows are frozen data. This directory holds what the port derives in Python:
- **`validate.py`, the reference model.** It recomputes every golden row from a Python transcription of Rust 1.2.0's
  semantics (glibc's libm through `ctypes` where the oracle reached glibc; MPFR for the corrected oracle) and checks
  the frozen generated sources. `--write` writes the corrected-oracle files (`<module>.cr.tsv`), the ADR 0002
  mappings (`<module>.adr.tsv`), the correctly rounded tables and the tests' two data files.
- **New rows** come from Python emitters here (the first with M6 part 2b): an emitter builds a module's inputs, takes
  each expected output from validate.py's transcription, and appends the rows with its `wire()` (format 1, below).
  A row then compares two implementations, the Python transcription and the Cyrius port, which must agree.
- **The correctly rounded tables** (`crtables.py`), **the hard rounding cases** (`rounding_cases.py`: published ones
  and the hardest of a seeded search, with MPFR's answers) and **`cr_verify.py`**, which checks each
  primitive against MPFR and exact values beyond the corpus.

```sh
python3 -I -B scripts/oracle/validate.py .            # check every row and every generated file
python3 -I -B scripts/oracle/validate.py . --write    # rewrite the corrections, mappings and tables
python3 -I -B scripts/oracle/mpfr_ref.py              # the MPFR helper's self-checks
```

The format and the comparison rules are impetus's (`/home/macro/Repos/impetus/scripts/oracle/README.md`), which are
kimiya's and tanmatra's: every port's harness reads the same files. This README records what is specific to bijli.

## Rules

- **The frozen rows are never edited.** A wrong expected value is a model defect: validate.py's transcription is
  corrected against the specification (`git show 1.2.0:src/<module>.rs`), and the row is corrected in
  `<module>.cr.tsv` (a correctly rounded value) or mapped in `<module>.adr.tsv` (an ADR 0002 divergence), never in the
  `.tsv` itself.
- **The output is deterministic.** Emitters use only + − × ÷, `floor`, decimal parsing, bit construction and seeded
  xorshift for their grids; never a transcendental, a timestamp or a hash order. Two runs give byte-identical files.
- **glibc, mostly, as the frozen rows were recorded.** Rust 1.2.0 called the std f64 methods, which on x86_64 Linux
  reach the host glibc for sin, cos, sincos, tan, asin, acos, atan, atan2, exp, pow, hypot and log10, and through the
  re-exported `Complex` for ln, sinh and cosh (port plan §5 P3). Every TSV header records the glibc and the CPU class
  (`glibc 2.44 x86_64 fma`), and validate.py refuses a corpus from another one. **`cbrt` is the exception**: Rust std
  linked compiler-builtins' correctly rounded `cbrt`, so its rows are MPFR's bits; `powi` with a run-time exponent is
  compiler-rt's `__powidf2`. New rows take glibc's values the same way, and the corrected oracle MPFR's.
- **Modules arrive with their milestone.** validate.py gets a check for each module (it reports a listed module with no
  check as a problem), and a module's new rows their Python emitter.

The table's emitters are the retired Rust generator's, kept in git history (`git show 8b460df:scripts/oracle/src/…`).

| Module | Milestone | Golden rows | Golden emitter (retired) | Generated Cyrius |
|---|---|---|---|---|
| `beam` | M3 (part 1c-1; its JSON, part 1c-2, in `json`; 2a-2, 2a-3, 2b, 2c-2: the resonators', determinant's, round-once and q_out edge grids; 2d-3a to 2d-3c: the chains', the HG amplitude's, the LG intensity's and the HG field's range edges) | 44,135 | `src/m_beam.rs` | — |
| `bridge` | M7 (part 1a: bridge.rs's eight functions, class A) | 697 | `emit.py`'s `emit_1a` (all of them; no frozen rows) | `src/bridge_data.cyr` (validate.py renders it from Rust 1.2.0's literals and checks it) |
| `charge` | M1 (parts 3d, 5d-1 to 5d-3) | 12,769 | `src/m_charge.rs` (field.rs's grids) | — |
| `circuit` | M2 (parts 1c, 2c-1, 2c-5, 2d-3a, 2d-3b) | 69,273 (+ 1 corrected) | `src/m_circuit.rs` | — |
| `complex` | M1 (+ 5c-2's edge grid) | 31,677 (+ 8 corrected) | `src/m_complex.rs` | — |
| `constants` | M0 | 12 | `src/m_constants.rs` | `src/constants.cyr` (frozen; validate.py checks every value) |
| `error` | M1 | 1,635 | `src/m_error.rs` | — |
| `fdtd` | M5 (part 1a: the 1D grid `Fdtd1d`, as scripts, class T; 1b: the pulses, class C, the Gaussian-driven grid and the TF/SF scripts; 1c: the media and the subpixel averages, class A; 1d: the non-uniform grid, the fourth-order derivative, the CW scripts and the eigenmodes; 1e: NF2FF's phasor form; 2a-1a and 2a-1b: the media and Mur coefficients at their cancellation; 2a-2: the subpixel means; 2a-3: the grading; 2b: seeded grids, media and sources for the rounded-once coefficients; 2c: the Courant limit and NF2FF's agreement straddled; 2d-1: the pulses' range edges; 2d-2a and 2d-2b: the 1D grid's; 2d-3: the TF/SF grid's; 2d-4a: the CW accumulator's; 2d-4b-1 and 2d-4b-2: the eigenmode search's; 2d-5: the utilities'; 2d-6: NF2FF's') | 107,341 (+ 28 corrected, 18,159 mapped) | `src/m_fdtd.rs` | `src/fdtd_media_data.cyr`, the gold, silver and water presets (frozen; validate.py checks every value) |
| `fdtd_2d3d` | M6 (part 1a: the CPML layer's grading and profiles, `CpmlParams` and `Cpml`, class C; 1b-1: `Fdtd2d` without its CPML, as scripts, class T; 1b-2: the CPML attached; 1c: `nf2ff_2d`, class C; 2a: `Fdtd3d` without its CPML; 2b: the 3D CPML, the first rows from `emit.py`; Part 3: compute.rs's GpuFdtd2d and CPU kernels; 4a: the grids' coefficients rounded once; 4b: the CPML profile's forms and range edges; 4c: the 2D updates' range edges; 4d: the 3D updates'; 4e: the CPML corrections'; 4f: the energies' and run sources'; `fdtd.tsv` neared the 48 MiB cap, so M6's rows start this module) | 2,606 (+ 2 corrected, 1,980 mapped) | `src/m_fdtd_2d3d.rs` (rows 1–1,107), `emit.py`'s `emit_2b`, `emit_3`, `emit_4a` to `emit_4f` (the rest) | — |
| `field` | M1 (parts 3a–3c, 5d-1 to 5d-5) | 26,770 | `src/m_field.rs` | — |
| `fmtf` | M1 (+ Debug, part 3c; + fixed precision, M2 part 1b; + `{:e}`, M4 part 1c-2) | 89,528 | `src/m_fmtf.rs` (impetus's grid) | — |
| `json` | M1 (part 4), M2 (part 1a: `Material`), M3 (parts 1a-2: polarization's four structs; 1b-2: `MieResult`; 1c-2: beam's three structs), M4 (part 1d: rf's `SMatrix`, `TouchstoneFormat`, `TouchstoneData`), M5 (part 1f: the four FDTD materials, `NonUniformGrid`, `EigenmodeResult`), M6 (part 1d: `CpmlParams`, `Mode2d`) | 97,092 (+ 42,976 corrected, 110 mapped) | `src/m_json.rs` (serde_json 1.0.154 on `Complex`, `FieldVector`, `PointCharge`, `Material`, `JonesVector`, `JonesMatrix`, `StokesVector`, `MuellerMatrix`, `MieResult`, `GaussianBeam`, `AbcdMatrix`, `ResonatorStability`) | — |
| `material` | M2 (parts 1a, 2c-1, 2c-2, 2d-2c) | 54,234 | `src/m_material.rs` (field.rs's vectors) | — |
| `math` | M0 (+ sinh, cosh and 125 corrected, M1) | 36,522 | `src/m_math.rs` | — |
| `maxwell` | M1 (part 3d) | 20,349 | `src/m_maxwell.rs` | — |
| `polarization` | M3 (part 1a-1; 2a-1: the waveplates' edge grid; 2d-1a to 2d-1c: the Mueller, Jones and Stokes edge grids) | 26,829 (+ 18 corrected) | `src/m_polarization.rs` | — |
| `relativity` | M2 (parts 1d-1, 1d-2: the solver over six trajectories; 2c-1, 2c-4, 2d-1, 2d-3c–2d-3j) | 30,780 | `src/m_relativity.rs` (field.rs's vectors) | — |
| `rf` | M4 (part 1a: the lines, reflection and the losses, the Smith chart, matching and the array factors; 1b: the S-parameter matrices, their cascade and S → Z; 1c-1, 1c-2: reading and writing Touchstone; 2a-1: the stub match's cancellation edges, ADR 0002 row 39; 2a-2, 2a-3: the cascade's and S → Z's edges, row 17; 2b: round once, row 13; 2c: the exact thresholds' knife edges, row 17; 2d-1 to 2d-3b: the input impedance's, the lossy Z₀'s, γ's, the reflections', the Smith chart's and the stub match's range edges, 2d-4a, 2d-4b: the Touchstone reader's and writer's, 2d-5: the array factors', row 18) | 32,216 (+ 91 corrected, 11,587 mapped) | `src/m_rf.rs` | `src/touchstone_data.cyr` (frozen: the White_Space set and the characters `{:?}` escapes, from rustc 1.100.0's tables) |
| `scattering` | M3 (parts 1b-1; its JSON in `json`; 2b: the round-once edge grid; 2c-1: Mie's \|m\|·x limit; 2d-2: Rayleigh's edge grid; 2d-2b: Mie's tiny m) | 5,132 (+ 6 corrected) | `src/m_scattering.rs` | — |
| `soorat` | M7 (part 1b-1: soorat.rs's constructors, class A; 1b-2: the eight structs' JSON, `json::<Type>::to_string` and `from_str`, class A, f32 read rounded once per ADR 0002 row 45) | 1,344 | `emit.py`'s `emit_1b` and `emit_1b2` (all of them) | — |
| `wave` | M2 (parts 1b, 2c-1, 2c-3, 2d-1, 2d-2a, 2d-2b, 2d-2c) | 79,138 (+ 1 corrected) | `src/m_wave.rs` (field.rs's vectors, material.tsv's materials) | `src/wave_data.cyr`, the dipole constants of ADR 0002 row 22 (`validate.py`'s `render_wave_data`: Cin(2π) by its series, π by Machin's formula checked against MPFR, η₀ from BJ_MU_0 and BJ_EPSILON_0, in rational arithmetic) |
| (correctly rounded tables) | M1 | — | — | `src/crmath_data.cyr` (`crtables.py`, written and checked by `validate.py`) |
| (2/π for the angle past DBL_MAX, bijli's) | M1 (part 5d-3), M3 (part 2d-3c: 176 chunks, for phases to 2^4199) | — | — | `src/crmath_ux_data.cyr` (`crtables.py`'s `render_ux`, from π to 5,100 bits checked against MPFR) |
| (hard rounding cases, for `tests/crmath.tcyr` and `tests/crmath_bijli.tcyr`) | 2.1.0 | — | — | `tests/rounding_data.cyr` (`rounding_cases.py`, written and checked by `validate.py`) |
| (the long Mie series' coefficients, for `tests/scattering.tcyr`) | 2.1.0 | — | — | `tests/mie_data.cyr` (`validate.py`'s `render_mie_data`: 21 of the corpus's 27 series of more than 128 terms, by a digest that sees every sign) |

Beyond the corpus, `cr_verify.py` checks each correctly rounded primitive (ganita's, through src/mathx.cyr, and bijli's
sinh and cosh) against MPFR on seeded argument sets, natively and under qemu-aarch64 (`python3 -I -B
scripts/oracle/cr_verify.py . --n 100000 --aarch64`, after `cyrius distlib`). Its `sin_fx`, `cos_fx`, `tan_fx` and
`atan2_fx` families check the fixed-point references of `tests/fixed.cyr`, which the tests compare ganita's functions
with. Its exact families
(`cr_verify.py . exact`) check src/crmath_kx.cyr's copy of kimiya's correctly rounded monomials, square roots and
unbounded-exponent operations against exact values (Python's Fraction and an integer square root), not MPFR. Its
`r2_below` family (an exact family, M1 part 5d-1) checks src/crmath_cmp.cyr's exact Σ (aᵢ − bᵢ)² < 10^-p against
Fractions, on points crowded around 10^-30 and 10^-60. Its gamma families (exact families, M2 part 2a-2) check
src/crmath_gamma.cyr's correctly rounded γ and γ² (`gamma`, `gamma2`), its exact path alone (`gamma_slow`,
`gamma2_slow`: the rounding test sends a value there only within about 2^-100 of a midpoint) and its validity test
(`gamma_ok`) against Fractions and an integer square root, over c = the speed of light, 1, 2^-30, 2^30 and four random
c between, with c outside that range refused. Its prod5 families (exact families, M2 part 2b-3) check
src/crmath_mono.cyr's product of five full-precision doubles (`prod5`, and `prod5_acc` its exact path alone) against
Fractions, on any binade, products steered to the subnormal boundary, exact ties and signed zeros. Its mono_wide
families (M2 part 2b-4) check src/crmath_mono.cyr's monomial of up to six factors a side (`mono_wide`, and
`mono_wide_acc` its exact path alone), within the 253-bit capacity, the Larmor power's shape among them.
`cr_driver.cyr` reads up to sixteen words a call, and `cr_verify.py` refuses a longer one. Its below_prod, below_quot
and below_sum families (M2 part 2c-1) check src/crmath_cmp.cyr's exact |x·y|, |x/y| and |x + y| < 10^-p against
Fractions, and grids.rs's `knife_edge2` and `knife_band2` put the corpus's rows in the 0.024-ulp band where a rounding
next to the double 1e-30 flips such a test. Its sumsq and sumsq_exact families (M3 part 2c-1) check its exact sign of
(a·b + c)² + (e·f)² − 10^p (the band on the rounded values then the exact test, and the exact test alone) against
Fractions: sums within ulps of 10^p, X cancelling to its product's rounding error, subnormal partners, Pythagorean
ties and their neighbours, Mie- and propagate-shaped operands, and far ones. Its abcd and abcd_slow families (M3 part 2c-2) check
src/crmath_edge.cyr's q_out = (A·q + B)/(C·q + D), each part rounded once, and its exact threshold (every path, and the
exact one alone) against Fractions: composed optical systems, free space and interfaces (C = 0) with ties, C·q₀ + D
cancelling at every depth, the 10^-60 threshold, midpoints of Im q_out, exact zeros, a lens followed by the distance
to its focus, near-singular matrices, the fast path's box edges, scaled systems and any finite values. Its cm and cm_slow families (M2 part 2c-2) check src/crmath_edge.cyr's
Clausius–Mossotti ε_r (`cm`, and `cm_slow` with the rounding test skipped, so the exact midpoint check always runs)
against Fractions: physical pairs, X uniform in (−4, 1), both edges ulp by ulp, any finite pair, the exact ties, the
region and shortcut edges, the exact pole and zero. Its cos_t and cos_t_slow families (M2 part 2c-3) check its
trig-free Fresnel cosine the same way: TIR exactly and cos θ_t = √(n₂² − n₁²(1 − c²))/n₂ rounded once, on the critical
cosine ulp by ulp, n₁ within ulps of n₂ near grazing incidence, any positive indices and the shortcuts' edges. Its
lw_reff, lw_kappa, lw_reff_slow and lw_kappa_slow families (M2 part 2c-4) check its Liénard–Wiechert R_eff = |R| − R⋅β
and κ = R_eff/|R|, rounded once (and κ < 10^-30 exactly, the slow ones always deciding it exactly), against
`exact.py`'s `rn_lw` and `lw_below`: R along β as |β| → 1, a charge seen just off its axis, κ's knife edge bisected to
the lattice points on either side of 10^-30, constructed ties along Pythagorean directions, the far/near edge n̂⋅β =
½, extreme scales and spreads; lw_nb and lw_nb_slow (M2 part 2d-1) each part of n̂ − β on those pairs and on
Pythagorean directions with β at their own n̂'s doubles; lw_reff_ux (M2 part 2d-3e) mode 3's R_eff to 53 bits with an
unbounded exponent, on those pairs and on them scaled toward DBL_MAX. Its lwo and gammao families (M2 part 2d-3i)
check the offset forms of `_bj_cr_lw` and `_bj_cr_lorentz` on exact R and β that doubles cannot hold: parts of R past
DBL_MAX beside odd subnormals, the pairs above scaled past DBL_MAX, β parts on the 53-bit grid down to 2^-1110, and the
widest spreads; lw_nb carries the doubles' spread whose exact path's candidate overflowed. Its par families (M2 part
2c-5) check its
parallel combination 1/Σ 1/xᵢ, rounded once with |Σ| < 10^-30 decided exactly, against Fractions: `par` through the
three tiers, `par_x` from the expansion on, `par_slow` the exact path alone, and `par_rep*` the same over short
patterns repeated up to 20,000 times (`cr_driver.cyr` builds the list): knife edges at 10^-30, sums cancelling to 0 or
to ulps, exact midpoints, ±∞ among the values, any finite values. Its vx families (M2 part 2d-2c) check
src/crmath_vx.cyr's √(x/y) and √(x·y) to 53 bits with an unbounded exponent (`vx_sqrt` its significand, `vx_sqrt_e`
its exponent) and Γ between two lossless materials (`vx_gamma`) against Fractions and an integer square root, on
positive doubles of any binade (subnormal, at both ends of the range): Γ against the unbounded chain alone, so the
calls where `_bj_vx_gamma` takes Rust's quotient check its guard's claim too; η's an ulp or a few apart, and equal.
Its dot4 family (M3 part 2d-1a) checks the Mueller matrices' four-term sum from −0.0 with its guard (`cr_driver.cyr`'s
`_drv_dot4`, the chain `apply` and `compose` inline, then src/crmath_vx.cyr's `_bj_vx_dot4_edge`), against the unbounded
chain alone (each product and partial sum to 53 bits, the last sum rounded once), with b contiguous (`apply`'s) and at a
stride of 4 (`compose`'s column): products anywhere in the range with zeros of both signs, near 2^-1022 beside normal
terms, past DBL_MAX cancelling, cancelling to small sums that subnormal products then meet, and products just below
2^-1022 that round up to it. Its jcdot, jint, jnorm and jover families (M3 part 2d-1b) check src/crmath_vx.cyr's Jones
kernels the same way, against the unbounded chain alone: `_bj_vx_cdot` (A·X ± B·Y, either part, conjugated or not), the
intensity, each part of the normalized vector and the overlap, on parts inside row 14's box, at its edges, subnormal and
huge, products cancelling, intensities near 1e-290 and past DBL_MAX, and nearly orthogonal pairs, boxed ones among them
whose inner product lies below 2^-511. Its sjones, sdop, sellip and sorient families (M3 part 2d-1c) check the Stokes
kernels: each part of `from_jones` against exact.py's chain, and the degree of polarization and both angles against MPFR
at 53 bits with its widest exponent range (`mpfr_ref.wide`), on parts around the box, near DBL_MAX and subnormal, hypot
operands 2^10 to 2^40 apart, and angles below 2^-1022. Its rsig, rq, rphase and rang families (M3 part 2d-2) check the
Rayleigh kernels against exact.py's chain (Smith's division on its branch decided exactly): σ, Q, the phase function and
the angular intensity, on radii, wavelengths and size parameters around the boxes and far past them, indices around
theirs (huge, tiny, near 1), cosines around 2^511, and distances and cross-sections whose σ/d² and its product by P
leave the range.
Its ux families (`cr_verify.py . ux`, M1 part 5c-2) check src/crmath_ux.cyr's e^x (`ux_exp`, and `ux_exp_w` to |x| =
2300, M2 part 2d-3b), cosh, sinh, ln(s·2^E), (s·2^E)^y and sin and cos past DBL_MAX against `mpfr_ref.wide`: MPFR at
53 bits with its widest exponent range, where nothing over- or underflows. Each (s, e) result is read in two calls,
its significand and its exponent.

## Format 1

Five header lines, then one row per call:

```text
fn <TAB> class <TAB> inputs <TAB> outputs <TAB> note
```

- **Header**: the module name; `# oracle: <provenance>; libm: <platform>` (the `--check`
  platform test reads it); the regenerate command; the column legend; `# rows: N`.
- **Tokens** (space-separated; `-` for an empty list):
  - `f:<16 lowercase hex>`: an f64 as its bit pattern;
  - `i:<decimal>`: an integer, a boolean as 0 / 1;
  - `e:<Enum>.<Variant>`: a Rust enum variant by name;
  - `s:<percent-encoded UTF-8>`: a string (bytes outside printable ASCII, and `%`, as `%XX`);
  - `n:`: `None`;
  - `E:<Variant>`: `Err(BijliError::<Variant>)`; the error rows follow it with the variant's fields and its Display
    text (`s:`), which the port reads back from the last-error record (ADR 0002 row 4);
  - `v:<len>`: a sequence, its elements' tokens following.
- **A complex value is two `f:` tokens**, the real part first.
- The **note** column is a human-readable rendering for review; the harness ignores it. It stays short where the
  inputs and outputs already carry the text: a JSON writer's note is a 160-character preview of its document, a
  reader's `unchecked <d> -> Ok` or `-> Err(<serde's message>)` (validate.py reads that message).
- **No file passes 48 MiB** (`MAX_FILE_BYTES` in `validate.py`): GitHub warns on a push above 50 MiB and refuses one
  above 100 MiB. validate.py fails on a larger file, in both modes, and an emitter must split the module first.

## Classes and comparison (port plan §7)

| Class | Rule |
|---|---|
| A | bit-identical (any NaN matches any NaN), or equal integers / strings / names |
| B | ≤ 2 ulp, expected 0 |
| C | 0 ulp against the corrected oracle: the row's value, or its `<module>.cr.tsv` correction where glibc misrounded |
| D | relative ≤ 1e-12 (expected to stay empty) |
| T | an FDTD script's frame (below): compared as A, every digest equal and every probe cell bit-identical; a `run` that injects calls sin, so its rows take `<module>.cr.tsv`'s corrections |

`<module>.adr.tsv` (M1 part 5) holds the ADR 0002 mappings: for a golden row whose port result an ADR 0002 row
changes, the port's outputs as that row gives them, written by `validate.py --write` from exact values
(`exact.py`: Fraction and an integer square root; `mpfr_ref.wide` for the transcendental steps of ADR 0002 row 16),
never from the port. Its columns are fn, inputs (the key, byte for byte), outputs, the ADR 0002 row number, and a note;
the harness loads it beside `<module>.cr.tsv`, compares the port against it under the row's class, and reports each
row number's count. A golden row never has both. The generator only checks that it has a module; it has no platform
header, since exact values are the same everywhere.

`<module>.cr.tsv` (the corrected oracle, kimiya ADR 0006) holds, for a row whose glibc calls
misrounded, the oracle's sequence of operations evaluated with correctly rounded primitives
(`mpfr_ref.py`). `validate.py --write` produces it; the generator only checks it has a module. `json.cr.tsv` holds, for a reader row serde_json misread
(its default float parse is best-effort: ADR 0002 row 11), the document read with every number correctly rounded
(Python's `float`).

## FDTD scripts (class T, M5)

An FDTD row is a script (port plan §6 step 5's trajectory format, `src/m_fdtd.rs`): a constructor's arguments, then
operations, each an opcode and its arguments. The harness replays it on a new grid. Its outputs are the constructor's
error, or each failed operation's error and then the state.

- **`Fdtd1d`**: `i:<num_cells> f:<dx>`, then `i:1 i:<start> i:<end> f:<eps_r>` set_permittivity, `i:2 …`
  set_permeability, `i:3 i:<cell> f:<value>` add_source, `i:4 i:<k>` step_once k times, `i:5 i:<steps> i:<cell>|n:
  f:<frequency> f:<amplitude>` run, `i:6 i:<k> i:<cell> f:<t0> f:<tau>` k steps, each after adding
  gaussian_pulse(time(), t₀, τ) at the cell (M5 part 1b). Its state: the step, dt, time, energy, the Mur coefficients,
  the digest of each of the six arrays, and E and H at the probe cells 0, 1, n/2, n − 2, n − 1.
- **`TfsfSource`** (M5 part 1b): `i:<nx> i:<boundary_x> f:<dx> f:<dt>`, built by the row's constructor (`new` or
  `try_new`), then `i:1 f:<v>` step(v), `i:2 i:<k> i:<s0> f:<dt> f:<t0> f:<tau>` k steps of
  gaussian_pulse((s₀ + j)·dt, t₀, τ), `i:3 i:<b>` and `i:4 i:<c>` the boundary and the source cell written. Its state:
  nx, the boundary, the source cell, both incident fields, the three coefficients, both arrays' digests and the probes.
- **`CwAccumulator`** (M5 part 1d): `i:<n> f:<frequency> f:<dt>`, built by `new` for `CwAccumulator::new` rows and
  `try_new` for the others, then `i:1 i:<step> v:<len> f:…` accumulate, `i:2 …` try_accumulate, `i:3 i:<k> i:<s0>
  f:<a> f:<b>` k accumulations from step s₀ of the field a·((step + c) mod 11) − b. Its state: the samples taken,
  ω and dt (from `Debug`), n, the digests of real, imag, the amplitudes and the phases, then each at 0, n/2, n − 1.
- **`find_eigenmodes`'s signal** (M5 part 1d, a class-C row's input): `v:<len>` and its samples, or `i:<n> v:<g>` and g
  recurrences `f:<x0> f:<x1> f:<a> f:<b>` (x_{k+1} = a·x_k + b·x_{k−1}, summed in order): damped modes from exact
  operations only, so no input depends on a libm.
- **`nf2ff_2d_phasor`'s accumulators** (M5 part 1e, a class-C row's input): each `i:<n> f:<frequency> f:<dt>`, an exact
  generator `i:<p> i:<q> i:<m> f:<a> f:<b> f:<c> f:<d>` (re[i] = a·((i·p + q) mod m) − b, im[i] = c·((i·p + q + 7) mod m)
  − d) and `v:<k>` overrides `i:<index> f:<re> f:<im>`; then nx, ny, dx, the margin and the angle count.

- **`Fdtd2d`** (M6 part 1b, `fdtd_2d3d.tsv`): `i:<nx> i:<ny> f:<dx> i:<mode>` (0 TM, 1 TE), then `i:1|2|3 i:<x0>
  i:<y0> i:<x1> i:<y1> f:<v>` set_permittivity, set_permeability, set_conductivity, `i:4 …corners… f:<eps_r> f:<mu_r>
  f:<sigma>` set_material, `i:5 i:<x> i:<y> f:<v>` add_source, `i:6 i:<k>` k steps, `i:7 i:<steps> i:<x> i:<y>|n:
  f:<frequency> f:<amplitude>` run, `i:8 i:<field> f:<v>` a field (fz, fx, fy: 0–2) filled, `i:9 i:<t>`
  try_enable_cpml, `i:10 i:<t> f:<m> f:<sigma_ratio> f:<kappa_max> f:<alpha_max>` try_enable_cpml_with, `i:11 i:<t>`
  enable_cpml, `i:12` disable_cpml. Its state: step, dt, time, energy, the digests of fz, fx, fy, ε_r, μ_r, C_b and
  C_h, C_a's and σ's lengths and digests, fz, fx and fy at five probes, then an attached CPML's thickness and its four
  Ψ fields' digests. `nf2ff_2d` rows (class C) take `i:<margin> i:<n_angles> f:<frequency>` and such a script.
- **`Fdtd3d`** (M6 parts 2a and 2b): `i:<nx> i:<ny> i:<nz> f:<dx>`, then the 2D opcodes with a region's six corners
  (x0, y0, z0, x1, y1, z1) and a source's three coordinates (add_source_ez), `i:8` filling ex, ey, ez, hx, hy or hz
  (0–5), and no `i:11` (Fdtd3d has no enable_cpml). Its state: step, dt, time, energy, the digests of the six fields,
  ε_r, μ_r, C_b and C_h, C_a's and σ's lengths and digests, the six fields at (nx/2, ny/2, nz/2), (1, 1, 1),
  (nx − 2, ny − 2, nz − 2), (0, ny/2, nz/2), (nx/2, 0, nz/2) and (nx/2, ny/2, 0), then an attached CPML's thickness
  and its twelve Ψ slabs' digests in `Cpml3d`'s order (hx_y, hx_z, hy_x, hy_z, hz_x, hz_y, ex_y, ex_z, ey_x, ey_z,
  ez_x, ez_y), each slab the grid's shape with its axis cut to the 2·thickness layers, x fastest. The rows from 2b on
  are emit.py's.
- **`GpuFdtd2d`** (M6 Part 3, class T, on `CpuBackend`): `i:<nx> i:<ny> f:<dx>`, then the 2D opcodes 5 (add_source), 6
  (step_once) and 7 (run). Its state: step, dt, time, the digests of E_z, H_x, H_y, C_e and C_h, then E_z, H_x and H_y
  at the 2D probes.
- **`CpuBackend::kernel`** (M6 Part 3, class A): `i:<op> i:<nx> i:<ny> i:<axis|index> i:<len0> .. i:<len3> f:<seed>`,
  four arrays j filled as seed·((7i + 3j) mod 11) − 1, then op 1 fdtd_update_h, 2 fdtd_update_e, 3
  apply_zero_boundary, 4 read_buffer, 5 write_buffer, 6 CpuBackend's add_to_element, 7 the trait's default (emit.py's
  `kernel`); its outputs the error, or the four arrays' digests.

A frame of a scenario is a script that extends the previous frame's by one advancing operation, so `validate.py` runs
each scenario once. The digest is the harness's cross-target digest step (`_par_dg_step`: FNV-1a, then y ⊕ (y >> 29)
with an arithmetic shift), every NaN folded to 0x7ff8…; the oracle reads private fields from the object's `Debug`
text, whose shortest digits parse back exactly.

## bijli specifics

- `const` rows hold f64 bit patterns: every public constant is an `f64`.
- `f64::sin_cos` has two outputs, sin then cos (glibc's `sincos`, which equals the separate calls).
- `f64::powi` rows take the exponent as an `i:` input: bijli's exponents are run-time values,
  which reach `__powidf2`.
- **`json` rows** (`m_json.rs`). A writer row (`json::<Type>::to_string`, class A) gives serde_json's text as parsed
  tokens: each number outside strings an `f:` token (its correctly rounded value), each run between numbers an `s:`
  token, so the port's text matches it whatever notation each printer chose (D5). A reader row
  (`json::<Type>::from_str`, class C at 0 ulp) takes the document (`s:`) and `i:<flags>`, what serde_json reads
  without checking (1 a repeated key, 2 a lone surrogate escape, 4 nesting past 128, set only on a document it
  reads: ADR 0002 row 12), and gives the f64 in field order, or `E:Deserialize` with serde_json's message in the
  note. Each (function, inputs) appears once, since a correction keys on it.
