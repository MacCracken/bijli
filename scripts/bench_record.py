"""The benchmark record: every Rust benchmark beside its Cyrius twin.

Port plan §6 step 7 (brought forward from M8; as impetus's scripts/bench_record.py). Usage, from the repo root:
    python3 -I -B scripts/bench_record.py .                 # write docs/benchmarks-rust-v-cyrius.md
    python3 -I -B scripts/bench_record.py . CYRIUS.log      # ... with the Cyrius column from a `cyrius bench` log
    python3 -I -B scripts/bench_record.py . --check         # exit 1 if a twin is missing or the record is stale

The Rust benches (criterion ids `group/bench` from Rust 1.2.0's benches/benchmarks.rs) and the Rust column (its
bench-history.csv run stamped BASELINE; port plan §5 P4: taken under load, so a ratio within that row's own noise is
parity, not a finding) are read from scripts/rust_1_2_0.json, the inventory snapshot when the Rust tree was retired
(ADR 0003). A twin is a
`bench_new("<name>")` in tests/*.bcyr; by default it has the Rust bench's own name. A Rust bench without a twin is
pending while its milestone is open, and an error once the milestone is in DONE unless REASONS explains it. A
Cyrius bench that is no twin must be in EXTRA.
"""
import json
import re
import sys
from pathlib import Path

root = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
args = sys.argv[2:]
check = "--check" in args
logs = [a for a in args if a != "--check"]
out_path = root / "docs/benchmarks-rust-v-cyrius.md"
INV = json.loads((root / "scripts/rust_1_2_0.json").read_text())

BASELINE = "2026-11-12T03:15:21Z"
BASELINE_NOTE = (
    "`c95fd30` (the 1.2.0 tag's source), criterion medians. Taken under load (kimiya's gates ran beside it: "
    "load average about 2.6, median CI width 0.8 %, p90 4.2 %, max 13 %), so a ratio within the Rust row's own "
    "noise is read as parity (port plan §5 P4)."
)

# The Cyrius column's run: rewrite it with the column.
CYRIUS_NOTE = (
    "bijli 2.0.1 on cyrius 6.7.18, 2026-11-18, with nothing else running. 2.1.0 was measured beside 2.0.1 on a loaded "
    "machine, so its rows are ratios to these, in docs/development/port-parity.md §153."
)

# criterion group -> milestone (port plan §4.1); fdtd splits by bench name.
GROUP_MILESTONE = {
    "field": "M1", "maxwell": "M1", "charge": "M1",
    "wave": "M2", "circuit": "M2", "material": "M2", "relativity": "M2",
    "polarization": "M3", "scattering": "M3", "beam": "M3",
    "rf": "M4",
}
# The milestones done (state.md): their every Rust bench must have a twin or a REASONS entry.
DONE = {"M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8"}
# Rust bench -> its Cyrius twin's name, where it isn't the same.
TWINS = {}
# Rust bench -> why it has no twin.
REASONS = {}
# Cyrius benches that twin no Rust bench (the scaffold's harness check among them).
EXTRA = {
    "noop": "the scaffold's harness check (tests/bijli.bcyr)",
    "log_gate_off": "a disabled log site (src/log.cyr): Rust's tracing with no subscriber has no bench",
    "error_record": "making an error into the last-error record (src/error.cyr, ADR 0002 row 4)",
    "error_record_f64": "the same with an f64 field in Rust's Display form (src/fmtf.cyr)",
    "fmt_f64_display": "one f64 in Rust's Display form (src/fmtf.cyr)",
    "complex_mul_div": "a BjComplex multiply and divide, by value (src/complex.cyr)",
    "complex_exp": "BjComplex::exp: e^re and cos, sin of im, each correctly rounded (src/complex.cyr)",
    "sinh_cosh": "one sinh and one cosh over [0, 70), correctly rounded (src/crmath.cyr)",
    "complex_sin": "BjComplex::sin: sin, cos, sinh, cosh, each correctly rounded (src/complex.cyr)",
    "complex_exp_edge": "BjComplex::exp at e^1000, with an unbounded exponent (src/crmath_ux.cyr, ADR 0002 row 16)",
    "complex_powf_edge": "BjComplex::powf with |z|^2.5 past DBL_MAX, on the fixed point (src/crmath_ux.cyr, row 16)",
    "json/field_vector_to_json": "a FieldVector's JSON (src/json.cyr); Rust 1.2.0 benches no serde",
    "json/field_vector_from_json": "a FieldVector read from serde_json's document (src/json.cyr)",
    "json/point_charge_from_json": "a PointCharge read from serde_json's document (src/json.cyr)",
    "json/mueller_matrix_to_json": "a Mueller matrix's JSON, the largest document (src/json.cyr, M3 part 1a-2)",
    "json/mueller_matrix_from_json": "a Mueller matrix read back from its document (src/json.cyr)",
    "json/mie_result_to_json": "a Mie result's JSON, 21 + 21 coefficients (src/json.cyr, M3 part 1b-2)",
    "json/mie_result_from_json": "a Mie result read back from its document, its blocks freed (src/json.cyr)",
    "json/resonator_stability_to_json": "a ResonatorStability's JSON, the first with a bool (src/json.cyr, M3 1c-2)",
    "json/resonator_stability_from_json": "a ResonatorStability read back, its bool a JSON literal (src/json.cyr)",
    "json/s_matrix_to_json": "a 2-port SMatrix's JSON, ports a usize, s rows of Complex objects (M4 part 1d)",
    "json/s_matrix_from_json": "a 2-port SMatrix read back into a new matrix, its shape checked (ADR 0002 row 36)",
    "fdtd/gaussian_pulse": "a Gaussian pulse's value: one correctly rounded exp (src/fdtd_source.cyr, M5 part 1b)",
    "fdtd/tfsf_step_200": "one step of a 200-cell TF/SF auxiliary grid under a Gaussian drive (M5 part 1b)",
    "fdtd/media_coefficients": "the lossy, Drude, Lorentz and Debye coefficient sets and a subpixel average (M5 1c)",
    "fdtd/lossy_coefficients_exact_path": "the lossy C_a and C_b on the rounded-once engine's exact path (M5 2a-1a)",
    "fdtd/nf2ff_phasor_80x80_180": "NF2FF's phasor form on an 80 × 80 grid, margin 5, 180 angles (M5 part 1e)",
    "fdtd/cw_accumulate_1000": "one CW accumulation of a 1000-cell field, a third of it zero (M5 part 2d-4a)",
    "json/drude_material_to_json": "a DrudeMaterial's JSON, gold's (src/json.cyr, M5 part 1f)",
    "json/nonuniform_grid_from_json": "a 10 × 7 × 3 NonUniformGrid read back into a new grid, its block freed (M5 1f)",
    "json/cpml_params_from_json": "a CpmlParams read back, its thickness a usize (src/json.cyr, M6 part 1d)",
    "bridge/em_energy_to_heating_rate": "a bridge rounded once, p/(ρc_p) on kimiya's monomials (M7 part 2a, row 13)",
    "soorat/vector_field_from_components_16x16x16": "a 16³ VectorFieldSample from components, checked (M7 part 1b-1)",
    "json/charge_visualization_from_json": "16 charge points read back, each f32 rounded once (M7 part 1b-2, row 45)",
    "circuit/resistance_parallel_triples_1600": "4,800 values whose reciprocals cancel exactly, decided by the "
        "fixed-point tier (src/crmath_edge.cyr, 2.0.1 H18)",
    "json/charge_visualization_from_json_halfway": "1,000 charges whose numbers all sit on f32 halfway values, " \
        "each compared with its own text (src/json.cyr, 2.0.1 H17)",
    "fdtd/gpu_fdtd2d_step_100x100_cpu": "GpuFdtd2d on BjCpuBackend: fdtd/2d_step_100x100_tm through the trait (M6 3)",
}


def milestone(bench: str) -> str:
    group, _, name = bench.partition("/")
    if group == "fdtd":
        # nf2ff_2d reads an Fdtd2d, so its bench lands with the 2D grid (port-parity.md §94).
        return "M6" if name.startswith(("2d_", "3d_", "nf2ff_2d")) else "M5"
    return GROUP_MILESTONE[group]


def rust_benches() -> list:
    """The Rust benches' criterion ids in source order, from the inventory."""
    return list(INV["benches"])


def rust_ns() -> dict:
    """The BASELINE run's medians (ns), from the inventory."""
    return dict(INV["baseline"])


def cyrius_benches() -> set:
    names = set()
    for path in (root / "tests").glob("*.bcyr"):
        names.update(re.findall(r'bench_new\("([^"]+)"\)', path.read_text()))
    return names


def cyrius_ns(paths) -> dict:
    """`  name: 3ns avg (...)` lines from `cyrius bench` logs, in ns."""
    unit = {"ps": 1e-3, "ns": 1.0, "us": 1e3, "µs": 1e3, "ms": 1e6, "s": 1e9}
    ns = {}
    for p in paths:
        for line in Path(p).read_text().split("\n"):
            m = re.match(r"\s*(\S+): ([\d.]+)(ps|ns|us|µs|ms|s) avg", line)
            if m:
                ns[m.group(1)] = float(m.group(2)) * unit[m.group(3)]
    return ns


def fmt_ns(x: float) -> str:
    if x >= 1e6:
        return f"{x / 1e6:.2f} ms"
    if x >= 1e3:
        return f"{x / 1e3:.2f} µs"
    return f"{x:.2f} ns"


def main() -> int:
    benches = rust_benches()
    rns = rust_ns()
    have = cyrius_benches()
    cns = cyrius_ns(logs)
    problems = []
    if len(benches) != len(set(benches)):
        problems.append("Rust 1.2.0's benches/benchmarks.rs has duplicate bench ids")
    missing_rust = [b for b in benches if b not in rns]
    if missing_rust:
        problems.append(f"{len(missing_rust)} Rust benches have no {BASELINE} row: {missing_rust[:5]}")
    twins_used = set()
    rows, counts = [], {"twinned": 0, "pending": 0, "na": 0}
    for b in benches:
        twin = TWINS.get(b, b)
        ms = milestone(b)
        if twin in have:
            twins_used.add(twin)
            counts["twinned"] += 1
            c = fmt_ns(cns[twin]) if twin in cns else "—"
            ratio = f"{cns[twin] / rns[b]:.1f}×" if twin in cns and b in rns and rns[b] > 0 else "—"
            status = f"`{twin}`"
        elif b in REASONS:
            counts["na"] += 1
            c, ratio, status = "—", "—", f"n/a: {REASONS[b]}"
        elif ms in DONE:
            problems.append(f"{b}: {ms} is done, but the bench has no twin `{twin}` and no REASONS entry")
            c, ratio, status = "—", "—", "MISSING"
        else:
            counts["pending"] += 1
            c, ratio, status = "—", "—", f"pending ({ms})"
        r = fmt_ns(rns[b]) if b in rns else "—"
        rows.append(f"| `{b}` | {r} | {status} | {c} | {ratio} |")
    for name in sorted(have - twins_used):
        if name not in EXTRA:
            problems.append(f"Cyrius bench `{name}` twins no Rust bench and is not in EXTRA")
    for b in REASONS:
        if b not in benches:
            problems.append(f"REASONS names {b}, which is no Rust bench")

    lines = [
        "# Benchmarks: Rust 1.2.0 vs Cyrius",
        "",
        "> **Generated** by `python3 -I -B scripts/bench_record.py .` (pass a `cyrius bench` log for the Cyrius",
        "> column); `--check` gates the twin mapping (port plan §6 step 7). Speed is measured, not gated (port plan",
        "> §0.1): a slow row is a finding to file with its numbers.",
        "",
        f"**Rust column**: Rust 1.2.0's bench-history.csv (scripts/rust_1_2_0.json), run `{BASELINE}` at {BASELINE_NOTE}",
        "",
        f"**Cyrius column**: {CYRIUS_NOTE}",
        "",
        f"**{len(benches)} Rust benches:** {counts['twinned']} twinned, {counts['na']} not applicable, "
        f"{counts['pending']} pending.",
        "",
        "| Rust bench | Rust | Cyrius twin | Cyrius | Cyrius / Rust |",
        "|---|---:|---|---:|---:|",
        *rows,
    ]
    text = "\n".join(lines) + "\n"
    if check:
        old = out_path.read_text() if out_path.exists() else ""
        # The Cyrius column depends on a log; --check compares the mapping only.
        strip = lambda t: re.sub(r"\| [^|]* \| [^|]* \|\n", "|\n", t)  # noqa: E731
        if strip(old) != strip(text):
            problems.append(f"{out_path.relative_to(root)} is stale: run scripts/bench_record.py . to rewrite it")
    else:
        out_path.write_text(text)
        print(f"wrote {out_path.relative_to(root)}")
    for p in problems:
        print("  " + p)
    print(f"bench record: {len(benches)} Rust benches, {counts['twinned']} twinned, {counts['na']} n/a, "
          f"{counts['pending']} pending; {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
