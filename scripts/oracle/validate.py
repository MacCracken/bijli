#!/usr/bin/env python3
"""The reference model of bijli's golden corpus (port plan §6 step 5; ADR 0003).

The corpus's rows up to M6 part 2a were recorded from the frozen Rust bijli 1.2.0 by a Rust generator, retired with
the Rust tree (ADR 0003); they are frozen data. This script recomputes every row from a Python transcription of the
same semantics, so the corpus stays checked without Rust, and it is the model new rows are written from: a row's
expected outputs are this transcription's, compared against the Cyrius port, two implementations that must agree:

- **constants**: each public const's literal is read from scripts/rust_1_2_0.json (Rust 1.2.0's) and evaluated in
  Python with the Rust expression's operation order (`COULOMB_K = 1 / (4·π·ε₀)`);
- **math**: glibc's libm through `ctypes` for the transcendentals (the same glibc the oracle
  links; the header's platform is checked first), except `cbrt`: Rust std links compiler-builtins'
  own `cbrt` (its `libm` crate's port of CORE-MATH, correctly rounded), which MPFR reproduces
  (`mpfr_ref.py`). Python's IEEE doubles for the exact and
  arithmetic functions, with Rust's semantics transcribed (NaN-ignoring `min`/`max`, `clamp`,
  the folded `to_radians` / `to_degrees` constants, compiler-rt's `__powidf2` loop).

It also writes and checks the generated outputs (`--write` writes them; a plain run checks them):
- **the corrected oracle**, `tests/golden/math.cr.tsv` (kimiya ADR 0006, bijli ADR 0001): for every class-C row
  whose glibc result is not correctly rounded, the correctly rounded outputs (MPFR), which the harness compares
  against instead of glibc's;
- **src/crmath_data.cyr**, crtables.py's rendering, with its π and ln 2 and every table's hi checked against MPFR;
  and **src/crmath_ux_data.cyr**, its render_ux (bijli's longer 2/π), from π checked to 5,100 bits;
- **tests/rounding_data.cyr**, rounding_cases.py's hard-to-round arguments with MPFR's results;
- **tests/mie_data.cyr**, the digest of every coefficient of the corpus's long Mie series (check_mie_data).

Run with `python3 -I -B scripts/oracle/validate.py . [--write]` from the repo root. Exit status 0 when every row
agrees and the generated files are current, 1 otherwise. Copied in spirit from impetus's and kimiya's validate.py.
"""

import ctypes
import decimal
import json
import math
import os
import platform
import re
import struct
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpfr_ref  # noqa: E402  (system MPFR through ctypes)
import crtables  # noqa: E402  (src/crmath_data.cyr's generator)
import rounding_cases  # noqa: E402  (tests/rounding_data.cyr's generator)

WRITE = "--write" in sys.argv[2:]


def bits_to_f(h: str) -> float:
    return struct.unpack("<d", struct.pack("<Q", int(h, 16)))[0]


def f_to_bits(x: float) -> int:
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def same(a: float, b: float) -> bool:
    """Bit-identical, with any NaN matching any NaN (format 1's class-A rule)."""
    if math.isnan(a) and math.isnan(b):
        return True
    return f_to_bits(a) == f_to_bits(b)


# ── glibc ─────────────────────────────────────────────────────────────────────────────────────
LIBM = ctypes.CDLL("libm.so.6")
for _name in ("sin", "cos", "tan", "asin", "acos", "atan", "exp", "log", "log10", "cbrt", "sinh", "cosh"):
    getattr(LIBM, _name).restype = ctypes.c_double
    getattr(LIBM, _name).argtypes = [ctypes.c_double]
for _name in ("atan2", "pow", "hypot"):
    getattr(LIBM, _name).restype = ctypes.c_double
    getattr(LIBM, _name).argtypes = [ctypes.c_double, ctypes.c_double]
LIBC = ctypes.CDLL("libc.so.6")
LIBC.gnu_get_libc_version.restype = ctypes.c_char_p


def glibc_version() -> str:
    return LIBC.gnu_get_libc_version().decode()


# ── Rust semantics, transcribed ───────────────────────────────────────────────────────────────
PI = math.pi  # core::f64::consts::PI, the same double


def rust_max(a: float, b: float) -> float:
    """f64::max as rustc 1.99.1 compiles it on x86_64 (maxsd, the oracle's target): NaN is ignored, else the larger,
    the second operand on a tie, so max(0.0, -0.0) is -0.0 and max(-0.0, 0.0) is 0.0, as math.tsv's frozen rows
    record (M7 part 2b; this preferred the first operand until then, and math's validator excused the ±0 rows)."""
    if math.isnan(a):
        return b
    if math.isnan(b):
        return a
    return a if a > b else b


def rust_min(a: float, b: float) -> float:
    """f64::min on x86_64 (minsd): the second operand on a tie, as rust_max."""
    if math.isnan(a):
        return b
    if math.isnan(b):
        return a
    return a if a < b else b


def ieee_max(a: float, b: float) -> float:
    """The port's max (src/mathx.cyr's _bj_max, ADR 0002 row 47, the user's answer of 2026-11-18): NaN ignored,
    −0 < +0, IEEE 754-2019's maximumNumber; max(±0, ∓0) is +0 in either order."""
    if math.isnan(a):
        return b
    if math.isnan(b):
        return a
    if a == b == 0.0:
        return 0.0 if math.copysign(1.0, a) > 0 or math.copysign(1.0, b) > 0 else -0.0
    return a if a > b else b


def ieee_min(a: float, b: float) -> float:
    """The port's min (_bj_min, row 47): −0 < +0, so min(±0, ∓0) is −0 in either order."""
    if math.isnan(a):
        return b
    if math.isnan(b):
        return a
    if a == b == 0.0:
        return -0.0 if math.copysign(1.0, a) < 0 or math.copysign(1.0, b) < 0 else 0.0
    return a if a < b else b


def rust_clamp(x: float, lo: float, hi: float) -> float:
    """f64::clamp: `if x < lo { lo } else if x > hi { hi } else { x }` (NaN passes through)."""
    if x < lo:
        return lo
    if x > hi:
        return hi
    return x


TO_RADIANS = PI / 180.0  # std: `self * (consts::PI / 180.0)`, folded
TO_DEGREES = 180.0 / PI  # std: `self * (180.0f64 / consts::PI)`, folded


def powidf2(a: float, b: int) -> float:
    """compiler-builtins `__powidf2`: square-and-multiply, then a reciprocal for b < 0."""
    recip = b < 0
    p = abs(b)
    mul = 1.0
    while True:
        if p & 1:
            mul *= a
        p >>= 1
        if p == 0:
            break
        a *= a
    return 1.0 / mul if recip else mul


def ieee_div(a: float, b: float) -> float:
    """IEEE division, with Python's ZeroDivisionError replaced by the IEEE results."""
    try:
        return a / b
    except ZeroDivisionError:
        if math.isnan(a) or a == 0.0:
            return math.nan
        return math.copysign(math.inf, a) * math.copysign(1.0, b)


def powidf2_ieee(a: float, b: int) -> float:
    recip = b < 0
    p = abs(b)
    mul = 1.0
    while True:
        if p & 1:
            try:
                mul *= a
            except OverflowError:
                mul = math.copysign(math.inf, mul) * math.copysign(1.0, a)
        p >>= 1
        if p == 0:
            break
        try:
            a *= a
        except OverflowError:
            a = math.inf
    return ieee_div(1.0, mul) if recip else mul


def mul_ieee(x: float, k: float) -> float:
    try:
        return x * k
    except OverflowError:
        return math.copysign(math.inf, x) * math.copysign(1.0, k)


def sqrt_ieee(x: float) -> float:
    if math.isnan(x):
        return x
    if x < 0:
        return math.nan
    if x == 0:
        return x  # keeps -0.0
    if math.isinf(x):
        return x
    return math.sqrt(x)


def ceil_ieee(x: float) -> float:
    if math.isnan(x) or math.isinf(x) or x == 0.0:
        return x
    r = float(math.ceil(x))
    return -0.0 if r == 0.0 and x < 0 else r


MATH = {
    "f64::sqrt": lambda xs: [sqrt_ieee(xs[0])],
    "f64::abs": lambda xs: [abs(xs[0]) if not math.isnan(xs[0]) else bits_to_f("%016x" % (f_to_bits(xs[0]) & 0x7FFFFFFFFFFFFFFF))],
    "f64::ceil": lambda xs: [ceil_ieee(xs[0])],
    "f64::max": lambda xs: [rust_max(xs[0], xs[1])],
    "f64::min": lambda xs: [rust_min(xs[0], xs[1])],
    "f64::clamp": lambda xs: [rust_clamp(xs[0], xs[1], xs[2])],
    "f64::copysign": lambda xs: [bits_to_f("%016x" % ((f_to_bits(xs[0]) & 0x7FFFFFFFFFFFFFFF) | (f_to_bits(xs[1]) & 0x8000000000000000)))],
    "f64::to_radians": lambda xs: [mul_ieee(xs[0], TO_RADIANS)],
    "f64::to_degrees": lambda xs: [mul_ieee(xs[0], TO_DEGREES)],
    "f64::sin_cos": lambda xs: [LIBM.sin(xs[0]), LIBM.cos(xs[0])],
    "f64::sin": lambda xs: [LIBM.sin(xs[0])],
    "f64::cos": lambda xs: [LIBM.cos(xs[0])],
    "f64::tan": lambda xs: [LIBM.tan(xs[0])],
    "f64::sinh": lambda xs: [LIBM.sinh(xs[0])],
    "f64::cosh": lambda xs: [LIBM.cosh(xs[0])],
    "f64::exp": lambda xs: [LIBM.exp(xs[0])],
    "f64::atan2": lambda xs: [LIBM.atan2(xs[0], xs[1])],
    "f64::powf": lambda xs: [LIBM.pow(xs[0], xs[1])],
    "f64::hypot": lambda xs: [LIBM.hypot(xs[0], xs[1])],
    "f64::log10": lambda xs: [LIBM.log10(xs[0])],
    "f64::atan": lambda xs: [LIBM.atan(xs[0])],
    "f64::asin": lambda xs: [LIBM.asin(xs[0])],
    "f64::acos": lambda xs: [LIBM.acos(xs[0])],
    # compiler-builtins' correctly rounded cbrt, not glibc's (P3): MPFR gives its bits.
    "f64::cbrt": lambda xs: [mpfr_ref.cbrt(xs[0])],
}



# ── the corpus ────────────────────────────────────────────────────────────────────────────────
def parse_tok(t: str):
    kind, _, body = t.partition(":")
    if kind == "f":
        return ("f", bits_to_f(body))
    if kind == "i":
        return ("i", int(body))
    return (kind, body)


def read_tsv(path: Path):
    header, rows = [], []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            header.append(line)
            continue
        fn, cls, ins, outs, _note = line.split("\t")
        toks_in = [] if ins == "-" else [parse_tok(t) for t in ins.split(" ")]
        toks_out = [] if outs == "-" else [parse_tok(t) for t in outs.split(" ")]
        rows.append((fn, cls, toks_in, toks_out))
    return header, rows


def check_platform(header) -> list:
    errs = []
    want = f"glibc {glibc_version()} {platform.machine()}"
    line = next((h for h in header if h.startswith("# oracle: ")), "")
    if f"libm: {want}" not in line:
        errs.append(f"recorded on another platform ({line!r}); running {want}")
    return errs


def validate_math(path: Path) -> list:
    header, rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        if fn == "f64::is_finite" or fn == "f64::is_nan":
            x = ins[0][1]
            want = int(math.isfinite(x)) if fn == "f64::is_finite" else int(math.isnan(x))
            if outs != [("i", want)]:
                errs.append(f"math row {n}: {fn}({x!r}) recorded {outs}, transcription {want}")
            continue
        if fn == "f64::powi":
            x, k = ins[0][1], ins[1][1]
            got = [powidf2_ieee(x, k)]
        elif fn in MATH:
            got = MATH[fn]([t[1] for t in ins])
        else:
            errs.append(f"math row {n}: no transcription for {fn}")
            continue
        want = [t[1] for t in outs]
        if len(got) != len(want):
            errs.append(f"math row {n}: {fn} arity {len(want)} vs {len(got)}")
            continue
        for g, w in zip(got, want):
            if same(g, w):
                continue
            errs.append(
                f"math row {n}: {fn}{tuple(t[1] for t in ins)} recorded {w!r} "
                f"({f_to_bits(w):016x}), transcription {g!r} ({f_to_bits(g):016x})"
            )
    return errs


# ── the corrected oracle ──────────────────────────────────────────────────────────────────────
# A class-C math row's reference is the oracle's operation with its primitive correctly rounded. For a primitive
# row that is the MPFR value itself. Where glibc rounded correctly the oracle's row stands and nothing is written.
CR_UNARY = {"f64::sin": "sin", "f64::cos": "cos", "f64::tan": "tan", "f64::asin": "asin", "f64::acos": "acos",
            "f64::atan": "atan", "f64::exp": "exp", "f64::log10": "log10", "f64::cbrt": "cbrt",
            "f64::sinh": "sinh", "f64::cosh": "cosh"}
CR_BINARY = {"f64::atan2": "atan2", "f64::powf": "pow", "f64::hypot": "hypot"}


def corrections(rows) -> list:
    out = []
    for fn, cls, ins, outs in rows:
        if cls != "C":
            continue
        xs = [t[1] for t in ins]
        if fn == "f64::sin_cos":
            calls = [("sin", xs), ("cos", xs)]
        elif fn in CR_UNARY:
            calls = [(CR_UNARY[fn], xs)]
        elif fn in CR_BINARY:
            calls = [(CR_BINARY[fn], xs)]
        else:
            continue
        want, log = [], []
        for (name, args), got in zip(calls, (t[1] for t in outs)):
            w = mpfr_ref.cr(name, args[0]) if len(args) == 1 else mpfr_ref.cr2(name, args[0], args[1])
            want.append(w)
            if not same(w, got):
                arg = ", ".join(f"f:{f_to_bits(a):016x}" for a in args)
                log.append(f"{name}({arg}) glibc f:{f_to_bits(got):016x} correctly rounded f:{f_to_bits(w):016x}")
        if log:
            ins_s = " ".join(f"f:{f_to_bits(a):016x}" for a in xs)
            outs_old = " ".join(f"f:{f_to_bits(t[1]):016x}" for t in outs)
            outs_new = " ".join(f"f:{f_to_bits(w):016x}" for w in want)
            out.append((fn, ins_s, outs_new, f"oracle {outs_old}; " + "; ".join(log)))
    return out


def cr_text(module: str, header: list, rows, fixes_of=None, source=None, columns=None) -> str:
    fixes = (fixes_of or corrections)(rows)
    if not fixes:
        return ""
    oracle = next(h for h in header if h.startswith("# oracle:")).replace(" Generated by scripts/oracle; do not edit.", "")
    source = source or f"MPFR {mpfr_ref.VERSION}"
    head = [
        f"# bijli corrected oracle (ADR 0001), format 1: {module}",
        f"{oracle} Correctly rounded: {source}. Generated by scripts/oracle/validate.py; do not edit.",
        "# regenerate: python3 -I -B scripts/oracle/validate.py . --write",
        "# columns: fn<TAB>inputs<TAB>outputs<TAB>note (fn, inputs: the golden row's, byte for byte; outputs: "
        + (columns or "the oracle's operation with its primitive correctly rounded; note: the oracle's outputs, then each "
           "misrounded call") + ")",
        f"# rows: {len(fixes)}",
    ]
    return "\n".join(head + ["\t".join(f) for f in fixes]) + "\n"


# The largest file this script or an emitter writes: GitHub warns on a push above
# 50 MiB and refuses one above 100 MiB.
MAX_FILE_BYTES = 48 << 20


def too_big(rel: str, text: str) -> list:
    n = len(text.encode())
    if n <= MAX_FILE_BYTES:
        return []
    return [f"{rel}: {n} bytes, over {MAX_FILE_BYTES}: trim its notes or split the module"]


def check_corrections(root: Path, module: str, path_tsv: Path, fixes_of=None, source=None, columns=None) -> list:
    header, rows = read_tsv(path_tsv)
    text = cr_text(module, header, rows, fixes_of, source, columns)
    path = path_tsv.with_name(f"{module}.cr.tsv")
    rel = f"tests/golden/{module}.cr.tsv"
    big = too_big(rel, text)
    if WRITE:
        if text:
            path.write_text(text)
            print(f"wrote {rel} ({text.count(chr(10)) - 5} rows)")
        elif path.exists():
            path.unlink()
            print(f"removed {rel}")
        return big
    if not text:
        return [f"{rel}: no row needs a correction, but the file exists"] if path.exists() else []
    if not path.exists() or path.read_text() != text:
        return [f"{rel}: differs from the corrected oracle (regenerate with --write)"]
    if big:
        return big
    print(f"ok   {module}.cr.tsv: {text.count(chr(10)) - 5} corrected rows")
    return []


def check_tables(root: Path) -> list:
    """src/crmath_data.cyr is crtables.py's rendering, and its π, ln 2 and every table's hi are MPFR's."""
    errs = []
    n = crtables.PREC
    for name, fn in (("pi", crtables.pi_bits), ("log2", crtables.ln2_bits)):
        if fn(n) != mpfr_ref.const_bits(name, n):
            errs.append(f"crtables: {name} to {n} bits differs from MPFR's")
    t = crtables.tables()
    for j, (hi, _lo) in enumerate(t["exp2"]):
        if hi != mpfr_ref.bits(mpfr_ref.cr("exp2", j / 64)):
            errs.append(f"crtables: 2^({j}/64) hi is not MPFR's correctly rounded value")
    path = root / "src/crmath_data.cyr"
    text = crtables.render()
    if WRITE:
        path.write_text(text)
        print(f"wrote src/crmath_data.cyr ({len(text.splitlines())} lines)")
    elif not path.exists() or path.read_text() != text:
        errs.append("src/crmath_data.cyr is not crtables.py's output (regenerate with --write)")
    elif not errs:
        print(f"ok   crmath_data: π and ln 2 to {n} bits, and every table's hi, equal MPFR {mpfr_ref.VERSION}'s")
    upath = root / "src/crmath_ux_data.cyr"
    utext = crtables.render_ux()
    if crtables.pi_bits(crtables.UX_PREC) != mpfr_ref.const_bits("pi", crtables.UX_PREC):
        errs.append(f"crtables: π to {crtables.UX_PREC} bits (crmath_ux_data's 2/π) differs from MPFR's")
    if crtables.ln10_bits(crtables.UX_LN10_PREC) != mpfr_ref.log_bits(10, crtables.UX_LN10_PREC):
        errs.append(f"crtables: ln 10 to {crtables.UX_LN10_PREC} bits (crmath_ux_data's 1/ln 10) differs from MPFR's")
    if WRITE:
        upath.write_text(utext)
        print(f"wrote src/crmath_ux_data.cyr ({len(utext.splitlines())} lines)")
    elif not upath.exists() or upath.read_text() != utext:
        errs.append("src/crmath_ux_data.cyr is not crtables.py's render_ux output (regenerate with --write)")
    else:
        print(f"ok   crmath_ux_data: 2/π from π to {crtables.UX_PREC} bits and 1/ln 10 from ln 10 to "
              f"{crtables.UX_LN10_PREC}, equal to MPFR's")
    rpath = root / "tests/rounding_data.cyr"
    rtext = rounding_cases.render()
    if WRITE:
        rpath.write_text(rtext)
        print(f"wrote tests/rounding_data.cyr ({len(rtext.splitlines())} lines)")
    elif not rpath.exists() or rpath.read_text() != rtext:
        errs.append("tests/rounding_data.cyr is not rounding_cases.py's output (regenerate with --write)")
    else:
        print("ok   rounding_data: the hard-to-round arguments' results are MPFR's")
    return errs


def check_frozen_sources(root: Path) -> list:
    """src/constants.cyr and src/fdtd_media_data.cyr were written once from bijli 1.2.0 by the Rust generator retired
    with the Rust tree (ADR 0003) and are frozen: every literal must parse to the bits tests/golden pins (constants.tsv,
    and fdtd.tsv's gold, silver and water rows), and the constants must be exactly constants.tsv's."""
    errs = []
    lit = dict(re.findall(r"^public const (BJ_\w+) = (-?[0-9.]+);$", (root / "src/constants.cyr").read_text(), re.M))
    _h, rows = read_tsv(root / "tests/golden/constants.tsv")
    want = {"BJ_" + ins[0][1].partition("::")[2]: outs[0][1] for _fn, _cls, ins, outs in rows}
    if set(lit) != set(want):
        errs.append(f"src/constants.cyr: constants {sorted(set(lit) ^ set(want))} differ from constants.tsv's")
    errs += [f"src/constants.cyr: {k} = {lit[k]} is not constants.tsv's value"
             for k in sorted(set(lit) & set(want)) if not same(float(lit[k]), want[k])]
    media = dict(re.findall(r"^var (_BJ_\w+): f64 = (-?[0-9.]+);$", (root / "src/fdtd_media_data.cyr").read_text(),
                            re.M))
    presets = {"DrudeMaterial::gold": ("GOLD", ("EPS_INF", "OMEGA_P", "GAMMA")),
               "DrudeMaterial::silver": ("SILVER", ("EPS_INF", "OMEGA_P", "GAMMA")),
               "DebyeMaterial::water": ("WATER", ("EPS_INF", "EPS_S", "TAU"))}
    seen = set()
    with (root / "tests/golden/fdtd.tsv").open() as fh:
        for line in fh:
            fn = line.split("\t", 1)[0]
            if fn not in presets:
                continue
            seen.add(fn)
            outs = [parse_tok(t) for t in line.split("\t")[3].split(" ")]
            tag, fields = presets[fn]
            for (_k, x), field in zip(outs, fields):
                name = f"_BJ_{tag}_{field}"
                if name not in media or not same(float(media[name]), x):
                    errs.append(f"src/fdtd_media_data.cyr: {name} is not fdtd.tsv's {fn} value")
    if seen != set(presets) or len(media) != 9:
        errs.append("src/fdtd_media_data.cyr: its nine presets and fdtd.tsv's three rows don't match")
    if not errs:
        print("ok   frozen sources: src/constants.cyr's 12 and src/fdtd_media_data.cyr's 9 values are the corpus's")
    return errs


def rust_literal(text: str) -> float:
    return float(text.replace("_", ""))


def validate_constants(root: Path, path: Path) -> list:
    _header, rows = read_tsv(path)
    src = {(mod, name): expr for mod, name, expr in json.loads((root / "scripts/rust_1_2_0.json").read_text())
                                                            ["constants"]}
    env = {}

    def value(mod: str, name: str) -> float:
        expr = src[(mod, name)]
        if re.fullmatch(r"-?[0-9_]+(\.[0-9_]*)?(e-?[0-9]+)?", expr):
            return rust_literal(expr)
        if expr == "1.0 / (4.0 * std::f64::consts::PI * EPSILON_0)":
            return 1.0 / (4.0 * PI * value("field", "EPSILON_0"))
        if expr == "SPEED_OF_LIGHT * SPEED_OF_LIGHT":
            c = value("field", "SPEED_OF_LIGHT")
            return c * c
        if expr == "9.0 / 8.0":
            return 9.0 / 8.0
        if expr == "-1.0 / 24.0":
            return -1.0 / 24.0
        raise ValueError(f"{mod}::{name}: no transcription for {expr!r}")

    errs = []
    for fn, _cls, ins, outs in rows:
        mod, _, name = ins[0][1].partition("::")
        try:
            want = value(mod, name)
        except (KeyError, ValueError) as e:
            errs.append(f"constants: {ins[0][1]}: {e}")
            continue
        env[name] = want
        if fn != "const" or not same(outs[0][1], want):
            errs.append(f"constants: {ins[0][1]} recorded {outs[0][1]!r}, transcription {want!r}")
    if len(rows) != len(src):
        errs.append(f"constants: {len(rows)} rows, Rust 1.2.0 has {len(src)} public f64 consts")
    return errs


# ── fmtf: Rust's Display and serde_json's f64 text ───────────────────────────────────────────
from fractions import Fraction  # noqa: E402
from urllib.parse import unquote  # noqa: E402


def tok_text(body: str) -> str:
    """An `s:` token's text: its %XX escapes decoded as UTF-8."""
    return unquote(body)


def shortest(a: float, rust_ties: bool):
    """(digits, k) with a = 0.d1…dn × 10^k: the shortest digits that read back to the positive finite a, the closest
    to it. Python's repr gives them (Gay's shortest mode, an exact tie between two closest candidates to the even
    one, as serde_json's zmij); Rust's core printer takes the upper one on such a tie (src/fmtf.cyr)."""
    mant, _, ex = repr(a).partition("e")
    ip, _, fp = mant.partition(".")
    alld = (ip + fp).lstrip("0")
    k = len(alld) + (int(ex) if ex else 0) - len(fp)
    ds = alld.rstrip("0")
    if rust_ties:
        n = len(ds)
        q = Fraction(a) * Fraction(10) ** (n - k)
        if (2 * q).denominator == 1 and (2 * q).numerator % 2 == 1:
            lo = q.numerator // q.denominator
            hi = lo + 1

            def back(m):
                return float(Fraction(m) * Fraction(10) ** (k - n)) == a
            if back(lo) and back(hi) and str(lo) == ds:
                h = str(hi)
                k += len(h) - n
                ds = h.rstrip("0")
    return ds, k


def positional(ds: str, k: int, int_suffix: bool) -> str:
    n = len(ds)
    if k <= 0:
        return "0." + "0" * (-k) + ds
    if k >= n:
        return ds + "0" * (k - n) + (".0" if int_suffix else "")
    return ds[:k] + "." + ds[k:]


def rust_fixed(x: float, p: int) -> str:
    """`format!("{x:.p}")` for an f64: the exact value rounded half to even at p decimals, as Python's `f` format
    rounds it; Rust spells NaN and infinity its own way, and keeps the sign of a zero or of a value that rounds to
    one."""
    if math.isnan(x):
        return "NaN"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    return f"{x:.{p}f}"


def rust_display(x: float) -> str:
    """`format!("{x}")` for an f64."""
    if math.isnan(x):
        return "NaN"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    if math.isinf(x):
        return sign + "inf"
    if x == 0:
        return sign + "0"
    ds, k = shortest(abs(x), True)
    return sign + positional(ds, k, False)


def rust_exp(x: float) -> str:
    """`format!("{x:e}")` for an f64 (core's float_to_exponential_common_shortest): Display's digits, d.ddd e k."""
    if math.isnan(x):
        return "NaN"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    if math.isinf(x):
        return sign + "inf"
    if x == 0:
        return sign + "0e0"
    ds, k = shortest(abs(x), True)
    return sign + ds[0] + ("." + ds[1:] if len(ds) > 1 else "") + "e" + str(k - 1)


def rust_debug(x: float) -> str:
    """`format!("{x:?}")` for an f64 (core's float_to_general_debug)."""
    if math.isnan(x):
        return "NaN"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    if math.isinf(x):
        return sign + "inf"
    if x == 0:
        return sign + "0.0"
    a = abs(x)
    ds, k = shortest(a, True)
    if a < 1e-4 or a >= 1e16:
        return sign + ds[0] + ("." + ds[1:] if len(ds) > 1 else "") + "e" + str(k - 1)
    return sign + positional(ds, k, True)


def debug3(p) -> str:
    """`format!("{p:?}")` for a [f64; 3]."""
    return "[" + ", ".join(rust_debug(c) for c in p) + "]"


def serde_json_f64(x: float) -> str:
    """`serde_json::to_string(&x)` (1.0.154, zmij) for an f64."""
    if math.isnan(x) or math.isinf(x):
        return "null"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    if x == 0:
        return sign + "0.0"
    ds, k = shortest(abs(x), False)
    ex = k - 1
    if -5 <= ex <= 15:
        return sign + positional(ds, k, True)
    return sign + ds[0] + ("." + ds[1:] if len(ds) > 1 else "") + "e" + ("+" if ex >= 0 else "-") + str(abs(ex))


def validate_fmtf(path: Path) -> list:
    """Both printers transcribed: every row's text, byte for byte."""
    _header, rows = read_tsv(path)
    errs = []
    ties = 0
    for fn, _cls, ins, outs in rows:
        x = ins[0][1]
        got = tok_text(outs[0][1])
        if fn == "f64::fmt_display":
            want = rust_display(x)
            if math.isfinite(x) and x != 0 and shortest(abs(x), True) != shortest(abs(x), False):
                ties += 1
        elif fn == "serde_json::f64":
            want = serde_json_f64(x)
        elif fn == "f64::fmt_debug":
            want = rust_debug(x)
        elif fn == "f64::fmt_fixed":
            want = rust_fixed(x, ins[1][1])
        elif fn == "f64::fmt_exp":
            want = rust_exp(x)
        else:
            errs.append(f"fmtf: unknown function {fn}")
            continue
        if got != want:
            errs.append(f"fmtf: {fn}({x!r}): Rust {got!r}, transcription {want!r}")
    print(f"     fmtf: {ties} Display rows are exact ties (Rust rounds up, Python to even), each matched")
    return errs


# ── error: BijliError's Display text ──────────────────────────────────────────────────────────
ERROR_TEXT = {
    "BijliError::DimensionMismatch": lambda i: f"invalid field dimensions: expected {i[0]}D, got {i[1]}D",
    "BijliError::ZeroCharge": lambda i: "charge magnitude is zero — cannot compute field direction",
    "BijliError::Singularity": lambda i: "singularity: field evaluation at source point (distance = 0)",
    "BijliError::InsufficientResolution":
        lambda i: f"grid resolution too coarse: {i[0]} cells for domain size {rust_display(i[1])}",
    "BijliError::InvalidPermittivity": lambda i: f"invalid permittivity: {rust_display(i[0])} (must be > 0)",
    "BijliError::InvalidPermeability": lambda i: f"invalid permeability: {rust_display(i[0])} (must be > 0)",
    "BijliError::DivisionByZero": lambda i: f"division by zero in EM calculation: {i[0]}",
    "BijliError::InvalidParameter": lambda i: f"invalid parameter: {i[0]}",
    "BijliError::InvalidParameter/f64": lambda i: f"invalid parameter: {i[0]}{rust_display(i[1])}",
}


def validate_error(path: Path) -> list:
    """thiserror's messages transcribed from 1.2.0:src/error.rs, the f64 fields through rust_display; the
    variant token names the row's variant, and the payload tokens repeat the inputs (the reason, for the /f64
    rows, is the prefix and the value's Display)."""
    _header, rows = read_tsv(path)
    errs = []
    for fn, _cls, ins, outs in rows:
        vals = [tok_text(b) if k == "s" else b for k, b in ins]
        if fn not in ERROR_TEXT:
            errs.append(f"error: unknown function {fn}")
            continue
        variant = fn.split("::")[1].split("/")[0]
        if outs[0] != ("E", variant):
            errs.append(f"error: {fn}: variant token {outs[0]}")
        want_payload = vals
        if fn.endswith("/f64"):
            want_payload = [vals[0] + rust_display(vals[1])]
        got_payload = [tok_text(b) if k == "s" else b for k, b in outs[1:-1]]
        if len(got_payload) != len(want_payload) or any(
                not (same(g, w) if isinstance(w, float) else g == w) for g, w in zip(got_payload, want_payload)):
            errs.append(f"error: {fn}{tuple(vals)}: payload {got_payload!r}, inputs {want_payload!r}")
        text = tok_text(outs[-1][1])
        want = ERROR_TEXT[fn](vals)
        if text != want:
            errs.append(f"error: {fn}{tuple(vals)}: Rust {text!r}, transcription {want!r}")
    return errs


# ── complex: Rust hisab 1.4.0's Complex ───────────────────────────────────────────────────────
# Every operation transcribed from hisab-1.4.0/src/num/complex.rs in its order of operations, with IEEE double
# arithmetic (Python's floats; division and sqrt through the helpers below, since Python raises where IEEE gives
# ±∞ or NaN). Each one runs twice: with glibc's primitives it must reproduce the oracle's row exactly; with MPFR's
# it is the corrected oracle, written to complex.cr.tsv for the class-C rows where the two differ.
def fdiv(a: float, b: float) -> float:
    if b != 0.0 or math.isnan(b):
        return a / b if not math.isnan(b) else math.nan
    if a == 0.0 or math.isnan(a):
        return math.nan
    return math.copysign(math.inf, a) * math.copysign(1.0, b)


def fsqrt(x: float) -> float:
    return math.nan if x < 0.0 or math.isnan(x) else math.sqrt(x)


GLIBC_P = {"sin": LIBM.sin, "cos": LIBM.cos, "exp": LIBM.exp, "log": LIBM.log, "atan2": LIBM.atan2,
           "pow": LIBM.pow, "sinh": LIBM.sinh, "cosh": LIBM.cosh, "asin": LIBM.asin, "atan": LIBM.atan}
MPFR_P = {"sin": mpfr_ref.sin, "cos": mpfr_ref.cos, "exp": mpfr_ref.exp, "log": lambda x: mpfr_ref.cr("log", x),
          "atan2": mpfr_ref.atan2, "pow": mpfr_ref.pow, "sinh": lambda x: mpfr_ref.cr("sinh", x),
          "cosh": lambda x: mpfr_ref.cr("cosh", x), "asin": lambda x: mpfr_ref.cr("asin", x),
          "atan": lambda x: mpfr_ref.cr("atan", x)}
TINY_300 = bits_to_f("01a56e1fc2f8f359")  # 1e-300


def cx_abs(re, im):
    return fsqrt(re * re + im * im)


def cx_polar(P, r, t):
    return [r * P["cos"](t), r * P["sin"](t)]


def cx_div(ar, ai, br, bi):
    d = br * br + bi * bi
    return [fdiv(ar * br + ai * bi, d), fdiv(ai * br - ar * bi, d)]


def cx_powf(P, re, im, n):
    if re * re + im * im < TINY_300:
        return [0.0, 0.0]
    return cx_polar(P, P["pow"](cx_abs(re, im), n), P["atan2"](im, re) * n)


COMPLEX = {
    "Complex::from_real": lambda P, v: [v[0], 0.0],
    "polarization::complex_real": lambda P, v: [v[0], 0.0],
    "Complex::from_polar": lambda P, v: cx_polar(P, v[0], v[1]),
    "polarization::complex_from_polar": lambda P, v: cx_polar(P, v[0], v[1]),
    "Complex::default": lambda P, v: [0.0, 0.0],
    "polarization::complex_zero": lambda P, v: [0.0, 0.0],
    "Complex::new": lambda P, v: [v[0], v[1]],
    "Complex::abs": lambda P, v: [cx_abs(v[0], v[1])],
    "ComplexExt::norm": lambda P, v: [cx_abs(v[0], v[1])],
    "Complex::norm_sq": lambda P, v: [v[0] * v[0] + v[1] * v[1]],
    "Complex::conj": lambda P, v: [v[0], -v[1]],
    "Complex::neg": lambda P, v: [-v[0], -v[1]],
    "Complex::inv": lambda P, v: [fdiv(v[0], v[0] * v[0] + v[1] * v[1]), fdiv(-v[1], v[0] * v[0] + v[1] * v[1])],
    "Complex::arg": lambda P, v: [P["atan2"](v[1], v[0])],
    "Complex::exp": lambda P, v: [P["exp"](v[0]) * P["cos"](v[1]), P["exp"](v[0]) * P["sin"](v[1])],
    "Complex::ln": lambda P, v: [P["log"](cx_abs(v[0], v[1])), P["atan2"](v[1], v[0])],
    "Complex::sqrt": lambda P, v: cx_polar(P, fsqrt(cx_abs(v[0], v[1])), P["atan2"](v[1], v[0]) / 2.0),
    "Complex::powf": lambda P, v: cx_powf(P, v[0], v[1], v[2]),
    "Complex::sin": lambda P, v: [P["sin"](v[0]) * P["cosh"](v[1]), P["cos"](v[0]) * P["sinh"](v[1])],
    "Complex::cos": lambda P, v: [P["cos"](v[0]) * P["cosh"](v[1]), -P["sin"](v[0]) * P["sinh"](v[1])],
    "Complex::add": lambda P, v: [v[0] + v[2], v[1] + v[3]],
    "Complex::sub": lambda P, v: [v[0] - v[2], v[1] - v[3]],
    "Complex::mul": lambda P, v: [v[0] * v[2] - v[1] * v[3], v[0] * v[3] + v[1] * v[2]],
    "Complex::div": lambda P, v: cx_div(v[0], v[1], v[2], v[3]),
    "Complex::mul_f64": lambda P, v: [v[0] * v[2], v[1] * v[2]],
    "f64::mul_complex": lambda P, v: [v[0] * v[1], v[0] * v[2]],
    "Complex::div_f64": lambda P, v: [fdiv(v[0], v[2]), fdiv(v[1], v[2])],
    "Complex::is_zero": lambda P, v: [int(v[0] * v[0] + v[1] * v[1] < v[2] * v[2])],
}


def cx_fmt(re, im):
    return rust_display(re) + ("+" if im >= 0.0 else "") + rust_display(im) + "i"


def validate_complex(path: Path) -> list:
    header, rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [t[1] for t in ins]
        if fn == "Complex::fmt":
            if tok_text(outs[0][1]) != cx_fmt(v[0], v[1]):
                errs.append(f"complex row {n}: {fn}{tuple(v)}: Rust {tok_text(outs[0][1])!r}, "
                            f"transcription {cx_fmt(v[0], v[1])!r}")
            continue
        if fn not in COMPLEX:
            errs.append(f"complex row {n}: no transcription for {fn}")
            continue
        got = COMPLEX[fn](GLIBC_P, v)
        want = [t[1] for t in outs]
        if len(got) != len(want) or not all(
                (g == w if isinstance(w, int) else same(g, w)) for g, w in zip(got, want)):
            errs.append(f"complex row {n}: {fn}{tuple(v)} recorded {want}, transcription {got}")
    return errs


def complex_corrections(rows) -> list:
    out = []
    for fn, cls, ins, outs in rows:
        if cls != "C":
            continue
        v = [t[1] for t in ins]
        if cx_governed(fn, v):
            continue            # ADR 0002 rows 14 to 16 set this row's expectation (complex.adr.tsv)
        want = COMPLEX[fn](MPFR_P, v)
        old = [t[1] for t in outs]
        if all(same(a, b) for a, b in zip(want, old)):
            continue
        ins_s = " ".join(f"f:{f_to_bits(a):016x}" for a in v)
        outs_old = " ".join(f"f:{f_to_bits(a):016x}" for a in old)
        outs_new = " ".join(f"f:{f_to_bits(a):016x}" for a in want)
        out.append((fn, ins_s, outs_new, f"oracle {outs_old}; correctly rounded primitives give {outs_new}"))
    return out


# ── field (M1 part 3a): 1.2.0:src/field.rs ─────────────────────────────────────────────────
# Each function transcribed from field.rs in its order of operations, in IEEE double (Python's floats, with fdiv and
# fsqrt for the cases Python raises on). The constants are constants.tsv's, which validate_constants proves.
def golden_consts(root: Path) -> dict:
    _h, rows = read_tsv(root / "tests/golden/constants.tsv")
    return {ins[0][1]: outs[0][1] for _fn, _cls, ins, outs in rows}


def fv_text(x, y, z):
    return "(" + rust_display(x) + ", " + rust_display(y) + ", " + rust_display(z) + ")"


SINGULAR = [("E", "Singularity"), ("s", "singularity: field evaluation at source point (distance = 0)")]
R2_MIN = 1e-30
MIN_POSITIVE = 2.2250738585072014e-308


def ok3(v):
    return [("f", v[0]), ("f", v[1]), ("f", v[2])]


# ADR 0002 row 17 (M1 part 5d-1): the Singularity tests on the exact squared distance of the inputs, against 10^-30
# (r² < 1e-30) or 10^-60 (R < 1e-30), the user's decision of 2026-11-12. The transcriptions below call cut_r2 and cut_r;
# with EXACT_THR off they are Rust's comparisons (validate_field and validate_charge check the oracle with it off), and
# adr17_rows turns it on to find the rows whose outcome the exact test changes. A non-finite point keeps Rust's test.
EXACT_THR = False
ORIGIN = (0.0, 0.0, 0.0)


def exact_sq(a, b):
    return sum((Fraction(x) - Fraction(y)) ** 2 for x, y in zip(a, b))


def cut_r2(r_sq, a, b) -> bool:
    if EXACT_THR and all(math.isfinite(x) for x in (*a, *b)):
        return exact_sq(a, b) < Fraction(1, 10 ** 30)
    return r_sq < R2_MIN


def cut_r(r, a, b) -> bool:
    if EXACT_THR and all(math.isfinite(x) for x in (*a, *b)):
        return exact_sq(a, b) < Fraction(1, 10 ** 60)
    return r < R2_MIN


def point_e_k(K, q, a, b):
    """field::electric_field_point_charge: SINGULAR, or (its tokens, the vector)."""
    dx, dy, dz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
    r_sq = dx * dx + dy * dy + dz * dz
    if cut_r2(r_sq, a, b):
        return SINGULAR
    inv_r = fdiv(1.0, fsqrt(r_sq))
    fct = K * q * inv_r * inv_r * inv_r
    return ok3((fct * dx, fct * dy, fct * dz)), (fct * dx, fct * dy, fct * dz)


def point_v_k(K, q, a, b):
    """field::electric_potential_point_charge's tokens."""
    dx, dy, dz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
    r_sq = dx * dx + dy * dy + dz * dz
    return SINGULAR if cut_r2(r_sq, a, b) else [("f", fdiv(K * q, fsqrt(r_sq)))]


def moving_b_k(MU0, q, a, vel, b):
    """field::magnetic_field_moving_charge's tokens."""
    d = [b[i] - a[i] for i in range(3)]
    r_sq = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
    if cut_r2(r_sq, a, b):
        return SINGULAR
    inv_r = fdiv(1.0, fsqrt(r_sq))
    r = [d[i] * inv_r for i in range(3)]
    cx = vel[1] * r[2] - vel[2] * r[1]
    cy = vel[2] * r[0] - vel[0] * r[2]
    cz = vel[0] * r[1] - vel[1] * r[0]
    fct = fdiv(MU0, 4.0 * PI) * q * inv_r * inv_r
    return ok3((fct * cx, fct * cy, fct * cz))


def ip_err(reason):
    return [("E", "InvalidParameter"), ("s", "invalid parameter: " + reason)]


def alloc_err(reason):
    return [("E", "Allocation"), ("s", "allocation failed: " + reason)]


def dz_err(context):
    return [("E", "DivisionByZero"), ("s", "division by zero in EM calculation: " + context)]


def radial_check(d):
    """field::check_radial_distance: its error's tokens, or None."""
    if math.isnan(d) or d < 0.0:
        return ip_err("distance must be non-negative, got " + rust_display(d))
    if d < R2_MIN:
        return SINGULAR
    return None


def rows_agree(fn, v, outs, want, label, n, errs):
    got = [(k, tok_text(b) if k == "s" else b) for k, b in outs]
    good = len(got) == len(want) and all(
        gk == wk and (same(gb, wb) if gk == "f" else gb == wb) for (gk, gb), (wk, wb) in zip(got, want))
    if not good:
        errs.append(f"{label} row {n}: {fn}{tuple(v)} recorded {got}, transcription {want}")


def validate_field(root: Path, path: Path, sink=None, P=None) -> list:
    """field.rs transcribed (Rust's thresholds unless EXACT_THR). With a sink list, each row's expected tokens (None
    where nothing transcribes it) go to the sink instead of being checked, the class-C primitives P (glibc's by
    default)."""
    P = P or GLIBC_P
    c = golden_consts(root)
    K, EPS0, MU0 = c["field::COULOMB_K"], c["field::EPSILON_0"], c["field::MU_0"]
    _header, rows = read_tsv(path)

    def point_e(q, a, b):
        return point_e_k(K, q, a, b)

    def rhat(p):
        r_sq = p[0] * p[0] + p[1] * p[1] + p[2] * p[2]
        if cut_r2(r_sq, p, ORIGIN):
            return None
        inv_r = fdiv(1.0, fsqrt(r_sq))
        return inv_r, (p[0] * inv_r, p[1] * inv_r, p[2] * inv_r)

    def dipole(m, p, magnetic):
        h = rhat(p)
        if h is None:
            return SINGULAR
        inv_r, r = h
        inv_r3 = inv_r * inv_r * inv_r
        d = m[0] * r[0] + m[1] * r[1] + m[2] * r[2]
        fct = fdiv(MU0 * inv_r3, 4.0 * PI) if magnetic else fdiv(inv_r3, 4.0 * PI * EPS0)
        k = 3.0 * d * fct
        return ok3(tuple(r[i] * k - m[i] * fct for i in range(3)))

    def normalized(v):
        x, y, z = v
        ms = x * x + y * y + z * z
        if math.isfinite(ms) and ms >= MIN_POSITIVE:
            mag = math.sqrt(ms)
            return ok3((x / mag, y / mag, z / mag))
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            return [("E", "InvalidParameter"), ("s", "invalid parameter: cannot normalize non-finite vector "
                                                     + fv_text(x, y, z))]
        s = rust_max(rust_max(abs(x), abs(y)), abs(z))
        if s == 0.0:
            return [("E", "DivisionByZero"), ("s", "division by zero in EM calculation: zero vector cannot be "
                                                   "normalized")]
        w = (x / s, y / s, z / s)
        mag = math.sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2])
        return ok3((w[0] / mag, w[1] / mag, w[2] / mag))

    ZERO_CHARGE = [("E", "ZeroCharge"), ("s", "charge magnitude is zero — cannot compute field direction")]

    def superpose(cs, at):
        tot = (0.0, 0.0, 0.0)
        for q, c in cs:
            r = point_e(q, c, at)
            if r is SINGULAR:
                return SINGULAR
            tot = tuple(tot[i] + r[1][i] for i in range(3))
        return ok3(tot)

    def field_fn(sid, p, pos):
        """m_field.rs's field_fn scenarios: the field's tokens (ok3) or an error's."""
        if sid == 0:
            return ok3((p[0], p[1], p[2]))
        if sid == 1:
            r = point_e(p[0], p[1:4], pos)
            return r if r is SINGULAR else r[0]
        if sid == 2:
            return dipole(tuple(p[0:3]), pos, False)
        if sid == 3:
            return superpose([(p[0], (0.0, 0.0, p[1])), (p[0], (0.0, 0.0, -p[1])), (-2.0 * p[0], (0.0, 0.0, 0.0))],
                             pos)
        if sid == 4:
            return SINGULAR if pos[0] >= p[0] else ok3((1.0, 0.0, 0.0))
        if sid == 5:
            return ZERO_CHARGE
        if sid == 6:
            return ok3((math.nan, 0.0, 0.0)) if pos[0] >= p[0] else ok3((1.0, 0.0, 0.0))
        if sid == 7:
            return ok3((math.inf, 0.0, 0.0)) if pos[0] >= p[0] else ok3((1.0, 0.0, 0.0))
        return dipole(tuple(p[0:3]), pos, True)

    def trace(v, ins, port=False):
        """field.rs's trace_field_line over a scenario: the points' tokens, or the error's. With port, the port's
        (row 18): (its tokens, whether a field or a step left Rust's chain, the guard proof's problems)."""
        sid, start, step, maxw = v[0], tuple(v[1:4]), v[4], v[5] & 0xFFFFFFFFFFFFFFFF
        params = v[7:7 + int(ins[6][1])]
        if not (step > 0.0 and math.isfinite(step)):
            return [("E", "InvalidParameter"), ("s", "invalid parameter: step size must be positive and finite, got "
                                                     + rust_display(step))]
        if not all(math.isfinite(c) for c in start):
            return [("E", "InvalidParameter"), ("s", "invalid parameter: start position must be finite, got "
                                                     + debug3(start))]
        pos, pts = start, [start]
        gov, perr = False, []
        for _ in range(maxw):
            r = field_fn(sid, params, pos)
            if port:
                r, g = m5_trace_field(sid, params, pos, r)
                gov = gov or g
            if r[0][0] == "E":
                if r is SINGULAR:
                    break
                return r
            fv = tuple(b for _k, b in r)
            if any(math.isnan(c) for c in fv):
                return [("E", "InvalidParameter"), ("s", "invalid parameter: field function returned NaN at "
                                                         + debug3(pos))]
            if any(math.isinf(c) for c in fv):
                break
            nd = normalized(fv)
            if nd[0][0] == "E":
                break
            d = tuple(b for _k, b in nd)
            rp = (pos[0] + step * d[0], pos[1] + step * d[1], pos[2] + step * d[2])
            if port:
                mp = m5_step(pos, fv, step)
                if not m5_step_plain(fv, step):
                    gov, rp = True, mp
                elif not toks_same(ok3(mp), ok3(rp)):
                    perr.append(f"the step from {pos} along {fv}: the unbounded step {mp} differs from Rust's {rp} "
                                f"where the port keeps Rust's chain")
            pos = rp
            pts.append(pos)
        toks = [("v", str(3 * len(pts)))] + [("f", c) for pt in pts for c in pt]
        return (toks, gov, perr) if port else toks

    global TRACE_FN
    TRACE_FN = trace

    errs = []
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [tok_text(b) if k == "s" else b for k, b in ins]
        V = tuple(v[0:3])
        W = tuple(v[3:6])
        w3b = field_3b(fn, v, ins, P, K, EPS0, MU0)
        if fn == "field::trace_field_line":
            want = trace(v, ins)
        elif w3b is not None:
            want = w3b
        elif fn == "FieldVector::zero" or fn == "FieldVector::default":
            want = ok3((0.0, 0.0, 0.0))
        elif fn in ("FieldVector::new", "FieldVector::from_array", "FieldVector::into_array"):
            want = ok3(V)
        elif fn == "FieldVector::magnitude":
            want = [("f", fsqrt(V[0] * V[0] + V[1] * V[1] + V[2] * V[2]))]
        elif fn == "FieldVector::magnitude_sq":
            want = [("f", V[0] * V[0] + V[1] * V[1] + V[2] * V[2])]
        elif fn == "FieldVector::normalized":
            want = normalized(V)
        elif fn == "FieldVector::dot":
            want = [("f", V[0] * W[0] + V[1] * W[1] + V[2] * W[2])]
        elif fn == "FieldVector::cross":
            want = ok3((V[1] * W[2] - V[2] * W[1], V[2] * W[0] - V[0] * W[2], V[0] * W[1] - V[1] * W[0]))
        elif fn == "FieldVector::add":
            want = ok3(tuple(V[i] + W[i] for i in range(3)))
        elif fn == "FieldVector::sub":
            want = ok3(tuple(V[i] - W[i] for i in range(3)))
        elif fn == "FieldVector::neg":
            want = ok3(tuple(-V[i] for i in range(3)))
        elif fn in ("FieldVector::scale", "FieldVector::mul"):
            want = ok3(tuple(V[i] * v[3] for i in range(3)))
        elif fn == "f64::mul_field_vector":
            want = ok3(tuple(v[0] * v[1 + i] for i in range(3)))
        elif fn == "FieldVector::fmt":
            want = [("s", fv_text(*V))]
        elif fn in ("field::electric_field_point_charge", "field::electric_potential_point_charge"):
            q, a, b = v[0], v[1:4], v[4:7]
            if fn.endswith("field_point_charge"):
                r = point_e(q, a, b)
                want = r if r is SINGULAR else r[0]
            else:
                want = point_v_k(K, q, a, b)
        elif fn == "field::magnetic_field_moving_charge":
            want = moving_b_k(MU0, v[0], v[1:4], v[4:7], v[7:10])
        elif fn == "field::electric_dipole_field":
            want = dipole(V, W, False)
        elif fn == "field::magnetic_dipole_field":
            want = dipole(V, W, True)
        elif fn == "field::electric_dipole_potential":
            h = rhat(W)
            if h is None:
                want = SINGULAR
            else:
                inv_r, r = h
                d = V[0] * r[0] + V[1] * r[1] + V[2] * r[2]
                want = [("f", fdiv(d * inv_r * inv_r, 4.0 * PI * EPS0))]
        elif fn == "field::electric_field_superposition":
            cnt = int(ins[0][1]) // 4
            cs = v[1:1 + 4 * cnt]
            at = v[1 + 4 * cnt:4 + 4 * cnt]
            tot = (0.0, 0.0, 0.0)
            want = None
            for j in range(cnt):
                r = point_e(cs[4 * j], cs[4 * j + 1:4 * j + 4], at)
                if r is SINGULAR:
                    want = SINGULAR
                    break
                tot = tuple(tot[i] + r[1][i] for i in range(3))
            if want is None:
                want = ok3(tot)
        elif fn == "field::electric_energy_density":
            want = [("f", 0.5 * EPS0 * v[0] * v[0])]
        elif fn == "field::magnetic_energy_density":
            want = [("f", fdiv(v[0] * v[0], 2.0 * MU0))]
        else:
            if sink is not None:
                sink.append(None)
                continue
            errs.append(f"field row {n}: no transcription for {fn}")
            continue
        if sink is not None:
            sink.append(want)
            continue
        rows_agree(fn, v, outs, want, "field", n, errs)
    lo = Fraction(math.nextafter(R2_MIN, 0.0))
    if not (lo < Fraction(1, 10 ** 30) < Fraction(R2_MIN)):
        errs.append("field: 10^-30 is not between the double 1e-30 and its predecessor, so `distance < 1e-30` is not "
                    "the exact radial test (ADR 0002 row 17)")
    return errs


def field_3b(fn, v, ins, P, K, EPS0, MU0):
    """Part 3b's functions transcribed from field.rs (None for another name), with the primitives P (glibc's or
    MPFR's) for the class-C ones."""
    ip = ip_err
    radial = radial_check

    def okf(x):
        return [("f", x)]

    def coords(p):
        rho_sq = p[0] * p[0] + p[1] * p[1]
        r = fsqrt(rho_sq + p[2] * p[2])
        if r == 0.0:
            return None
        return (r, rust_clamp(fdiv(p[2], r), -1.0, 1.0), rust_clamp(fdiv(fsqrt(rho_sq), r), 0.0, 1.0),
                P["atan2"](p[1], p[0]))

    def rpow(r, ll):
        return powidf2_ieee(r, ll) if ll <= 2147483647 else P["pow"](r, float(ll))

    def legendre(ll, m, x, s):
        if m > ll:
            return 0.0
        pmm, fact = 1.0, 1.0
        for _ in range(m):
            pmm *= -fact * s
            fact += 2.0
        if ll == m:
            return pmm
        mf = float(m)
        pmmp1 = x * (2.0 * mf + 1.0) * pmm
        if ll == m + 1:
            return pmmp1
        pll = 0.0
        for k in range(m + 2, ll + 1):
            kf = float(k)
            pll = fdiv(x * (2.0 * kf - 1.0) * pmmp1 - (kf + mf - 1.0) * pmm, kf - mf)
            pmm, pmmp1 = pmmp1, pll
        return pll

    def nlegendre(ll, m, x, s):
        if m > ll:
            return 0.0
        pmm = 1.0
        for k in range(1, m + 1):
            kf = float(k)
            pmm *= -s * fsqrt((2.0 * kf - 1.0) / (2.0 * kf))
        mf = float(m)
        pmm *= fsqrt((2.0 * mf + 1.0) / (4.0 * PI))
        if ll == m:
            return pmm
        pmmp1 = x * fsqrt(2.0 * mf + 3.0) * pmm
        if ll == m + 1:
            return pmmp1
        m_sq = mf * mf
        a_prev = fsqrt((4.0 * (mf + 1.0) * (mf + 1.0) - 1.0) / ((mf + 1.0) * (mf + 1.0) - m_sq))
        pll = 0.0
        for k in range(m + 2, ll + 1):
            kf = float(k)
            a = fsqrt((4.0 * kf * kf - 1.0) / (kf * kf - m_sq))
            pll = a * (x * pmmp1 - fdiv(pmm, a_prev))
            pmm, pmmp1, a_prev = pmmp1, pll, a
        return pll

    if fn == "field::electric_field_infinite_plane":
        return okf(fdiv(v[0], 2.0 * EPS0))
    if fn in ("field::electric_field_charged_sphere", "field::electric_field_infinite_line",
              "field::electric_field_outside_cylinder"):
        q, d = v[0], v[1]
        e = radial(d)
        if e:
            return e
        if fn.endswith("charged_sphere"):
            return okf(fdiv(K * q, d * d))
        return okf(fdiv(q, 2.0 * PI * EPS0 * d))
    if fn == "field::electric_field_inside_cylinder":
        q, d = v[0], v[1]
        if math.isnan(d) or d < 0.0:
            return ip("distance must be non-negative, got " + rust_display(d))
        return okf(fdiv(q * d, 2.0 * EPS0))
    if fn == "field::electric_field_inside_sphere":
        q, rr, d = v[0], v[1], v[2]
        if not (rr > 0.0 and math.isfinite(rr)):
            return ip("sphere radius must be positive and finite, got " + rust_display(rr))
        if not (d >= 0.0 and d <= rr):
            return ip(f"distance must lie in [0, R] = [0, {rust_display(rr)}] for the interior field, got "
                      + rust_display(d))
        return okf(fdiv(K * q * fdiv(d, rr), rr * rr))
    if fn == "field::electric_field_ring_axis":
        q, rr, z = v[0], v[1], v[2]
        if not (rr >= 0.0 and math.isfinite(rr)):
            return ip("ring radius must be non-negative and finite, got " + rust_display(rr))
        if not math.isfinite(z):
            return ip("axial distance must be finite, got " + rust_display(z))
        if z == 0.0:
            return SINGULAR if rr == 0.0 else okf(0.0)
        d_sq = z * z + rr * rr
        return okf(fdiv(K * q * z, d_sq * fsqrt(d_sq)))
    if fn == "field::electric_field_disk_axis":
        q, rr, z = v[0], v[1], v[2]
        if not (rr > 0.0 and math.isfinite(rr)):
            return ip("disk radius must be positive and finite, got " + rust_display(rr))
        if not math.isfinite(z):
            return ip("axial distance must be finite, got " + rust_display(z))
        r = fsqrt(z * z + rr * rr)
        geo = fdiv(rr, r) * fdiv(rr, r + abs(z))
        return okf(fdiv(math.copysign(1.0, z) * q, 2.0 * EPS0) * geo)
    if fn == "field::electric_quadrupole_potential":
        qt, p = v[0:9], v[9:12]
        r_sq = p[0] * p[0] + p[1] * p[1] + p[2] * p[2]
        if cut_r2(r_sq, p, ORIGIN):
            return SINGULAR
        r = fsqrt(r_sq)
        r5 = r_sq * r_sq * r
        s = 0.0
        for i in range(3):
            for j in range(3):
                s += qt[3 * i + j] * p[i] * p[j]
        return okf(fdiv(s, 8.0 * PI * EPS0 * r5))
    if fn in ("field::multipole_moment", "field::spherical_multipole_moment"):
        ll, m = v[0], v[1]
        cnt = int(ins[2][1]) // 4
        cs = v[3:3 + 4 * cnt]
        ma = abs(m)
        if ma > ll:
            return ip(f"|m| must be ≤ l, got l={ll}, m={m}")
        mf = float(ma)
        if fn == "field::multipole_moment":
            mom = 0.0
            for j in range(cnt):
                q, pos = cs[4 * j], cs[4 * j + 1:4 * j + 4]
                c = coords(pos)
                if c is None:
                    if ll == 0:
                        mom += q
                    continue
                az = P["cos"](mf * c[3]) if m >= 0 else P["sin"](mf * c[3])
                mom += q * rpow(c[0], ll) * legendre(ll, ma, c[1], c[2]) * az
            return okf(mom)
        neg = 1.0 if ma % 2 == 0 else -1.0
        re = im = 0.0
        for j in range(cnt):
            q, pos = cs[4 * j], cs[4 * j + 1:4 * j + 4]
            c = coords(pos)
            if c is None:
                if ll == 0:
                    re += fdiv(q * 0.5, fsqrt(PI))
                continue
            w = q * rpow(c[0], ll) * nlegendre(ll, ma, c[1], c[2])
            sn, cn = P["sin"](mf * c[3]), P["cos"](mf * c[3])
            if m >= 0:
                re += w * cn
                im -= w * sn
            else:
                re += neg * w * cn
                im += neg * w * sn
        return [("f", re), ("f", im)]
    if fn == "field::image_charge_plane":
        q, p, pz = v[0], v[1:4], v[4]
        return [("f", -q), ("f", p[0]), ("f", p[1]), ("f", 2.0 * pz - p[2])]
    if fn == "field::image_charge_sphere":
        q, p, rr = v[0], v[1:4], v[4]
        if not (rr > 0.0 and math.isfinite(rr)):
            return ip("sphere radius must be positive and finite, got " + rust_display(rr))
        d = fsqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2])
        if math.isnan(d) or d <= rr:
            return ip(f"charge must be outside the sphere (|r| = {rust_display(d)} > R = {rust_display(rr)})")
        ratio = fdiv(rr, d)
        sc = ratio * ratio
        return [("f", -q * ratio), ("f", p[0] * sc), ("f", p[1] * sc), ("f", p[2] * sc)]
    if fn == "field::image_charge_dielectric":
        q, p, e1, e2 = v[0], v[1:4], v[4], v[5]
        if not (p[2] > 0.0 and math.isfinite(p[2])):
            return ip("charge must be in medium 1 (z > 0) for dielectric image method, got z = " + rust_display(p[2]))
        for eps in (e1, e2):
            if not (eps > 0.0 and math.isfinite(eps)):
                return [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(eps)} (must be > 0)")]
        return [("f", fdiv(-q * (e2 - e1), e1 + e2)), ("f", p[0]), ("f", p[1]), ("f", -p[2])]
    if fn in ("field::greens_function_scalar", "field::greens_function_static"):
        a, b = v[0:3], v[3:6]
        d = [a[i] - b[i] for i in range(3)]
        r = fsqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2])
        if cut_r(r, a, b):
            return SINGULAR
        fct = fdiv(1.0, 4.0 * PI * r)
        if fn.endswith("static"):
            return okf(fct)
        kr = v[6] * r
        return [("f", fct * P["cos"](kr)), ("f", fct * P["sin"](kr))]
    if fn == "field::maxwell_stress_tensor":
        e, b = v[0:3], v[3:6]
        e_sq = e[0] * e[0] + e[1] * e[1] + e[2] * e[2]
        b_sq = b[0] * b[0] + b[1] * b[1] + b[2] * b[2]
        inv_mu0 = fdiv(1.0, MU0)
        out = []
        for i in range(3):
            for j in range(3):
                dl = 1.0 if i == j else 0.0
                out.append(("f", EPS0 * (e[i] * e[j] - 0.5 * dl * e_sq) + inv_mu0 * (b[i] * b[j] - 0.5 * dl * b_sq)))
        return out
    if fn == "field::stress_tensor_force":
        tt, n = v[0:9], v[9:12]
        out = []
        for i in range(3):
            acc = 0.0
            for j in range(3):
                acc += tt[3 * i + j] * n[j]
            out.append(("f", acc))
        return out
    if fn == "field::poynting_flux_surface":
        cnt = int(ins[0][1]) // 10
        sm = v[1:1 + 10 * cnt]
        inv_mu0 = fdiv(1.0, MU0)
        total = 0.0
        for j in range(cnt):
            e, b, n, da = sm[10 * j:10 * j + 3], sm[10 * j + 3:10 * j + 6], sm[10 * j + 6:10 * j + 9], sm[10 * j + 9]
            c = (e[1] * b[2] - e[2] * b[1], e[2] * b[0] - e[0] * b[2], e[0] * b[1] - e[1] * b[0])
            s = [c[i] * inv_mu0 for i in range(3)]
            total += (s[0] * n[0] + s[1] * n[1] + s[2] * n[2]) * da
        return okf(total)
    return None


# ── material (M2 part 1a): 1.2.0:src/material.rs ───────────────────────────────────────────────────────────────
def material_rust(fn, v, EPS0, MU0):
    """material.rs transcribed in its order of operations (class A: + − × ÷ and sqrt), its checks and error texts;
    None for another name."""
    def perm_e(e):
        return [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(e)} (must be > 0)")]

    def perm_m(m):
        return [("E", "InvalidPermeability"), ("s", f"invalid permeability: {rust_display(m)} (must be > 0)")]

    def lossless(e, m, s):
        if not (math.isfinite(e) and e > 0.0):
            return perm_e(e), None
        if not (math.isfinite(m) and m > 0.0):
            return perm_m(m), None
        if s != 0.0:
            return ip_err(f"Fresnel coefficients from Material are lossless-only; conductivity σ = {rust_display(s)} "
                          "S/m needs a frequency-dependent complex refractive index"), None
        return None, fsqrt(fdiv(m, e))

    if fn == "material::electric_susceptibility" or fn == "material::magnetic_susceptibility":
        return [("f", v[0] - 1.0)]
    if fn == "material::relative_permittivity" or fn == "material::relative_permeability":
        return [("f", 1.0 + v[0])]
    if fn == "material::absolute_permittivity":
        return [("f", v[0] * EPS0)]
    if fn == "material::absolute_permeability":
        return [("f", v[0] * MU0)]
    if fn in ("material::polarization", "material::displacement_field", "material::magnetization",
              "material::b_field_from_h", "material::h_field_from_b"):
        x, w = v[0], v[1:4]
        if fn == "material::polarization":
            k = (x - 1.0) * EPS0
        elif fn == "material::displacement_field":
            k = x * EPS0
        elif fn == "material::magnetization":
            k = x - 1.0
        elif fn == "material::b_field_from_h":
            k = x * MU0
        else:
            if abs(x) < 1e-30:
                return dz_err("relative permeability cannot be zero")
            k = fdiv(1.0, x * MU0)
        return ok3(tuple(w[i] * k for i in range(3)))
    if fn == "material::bound_surface_charge":
        a, b = v[0:3], v[3:6]
        return [("f", a[0] * b[0] + a[1] * b[1] + a[2] * b[2])]
    if fn == "material::bound_surface_current":
        a, b = v[0:3], v[3:6]
        return ok3((a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]))
    if fn == "material::bound_volume_charge":
        return [("f", -(v[0] + v[1] + v[2]))]
    if fn == "material::dielectric_energy_density":
        return [("f", 0.5 * v[0] * EPS0 * v[1] * v[1])]
    if fn == "material::clausius_mossotti":
        a, n = v[0], v[1]
        if not math.isfinite(a) or not math.isfinite(n) or n < 0.0:
            return ip_err("polarizability and number density must be finite with N ≥ 0, got α = "
                          f"{rust_display(a)}, N = {rust_display(n)}")
        chi = fdiv(n * a, 3.0 * EPS0)
        if math.isnan(chi) or chi >= 1.0:
            return ip_err(f"Nα/(3ε₀) = {rust_display(chi)} ≥ 1: Clausius-Mossotti diverges (polarization "
                          "catastrophe), no physical ε_r")
        eps = fdiv(1.0 + 2.0 * chi, 1.0 - chi)
        if math.isnan(eps) or eps <= 0.0:
            return perm_e(eps)
        return [("f", eps)]
    if fn == "material::magnetic_energy_density_material":
        mu = v[0] * MU0
        if abs(mu) < 1e-30:
            return dz_err("permeability cannot be zero for energy density")
        return [("f", fdiv(v[1] * v[1], 2.0 * mu))]
    if fn == "material::curie_law":
        if v[1] <= 0.0:
            return ip_err(f"temperature must be positive, got {rust_display(v[1])} K")
        return [("f", fdiv(v[0], v[1]))]
    if fn == "material::curie_weiss":
        d = v[1] - v[2]
        if d <= 0.0:
            return ip_err(f"temperature ({rust_display(v[1])} K) must be above Curie temperature "
                          f"({rust_display(v[2])} K)")
        return [("f", fdiv(v[0], d))]
    if fn == "material::classify_magnetic":
        x = v[0]
        name = "Diamagnetic" if x < -1e-15 else "Ferromagnetic" if x > 1.0 else "Paramagnetic"
        return [("e", "MagneticType." + name)]
    if fn in ("Material::vacuum", "Material::default"):
        return [("f", 1.0), ("f", 1.0), ("f", 0.0)]
    if fn == "Material::dielectric":
        return [("f", v[0]), ("f", 1.0), ("f", 0.0)]
    if fn == "Material::conductor":
        return [("f", 1.0), ("f", 1.0), ("f", v[0])]
    if fn == "Material::new":
        return [("f", v[0]), ("f", v[1]), ("f", v[2])]
    e, m, s = v[0:3] if len(v) >= 3 else (None, None, None)
    if fn == "Material::refractive_index":
        return [("f", fsqrt(e * m))]
    if fn == "Material::permittivity":
        return [("f", e * EPS0)]
    if fn == "Material::permeability":
        return [("f", m * MU0)]
    if fn == "Material::impedance":
        if not (math.isfinite(e) and e > 0.0):
            return perm_e(e)
        if not (math.isfinite(m) and m > 0.0):
            return perm_m(m)
        return [("f", fsqrt(fdiv(m * MU0, e * EPS0)))]
    if fn == "Material::wave_speed":
        if not (e > 0.0 and m > 0.0):
            return ip_err("ε_r and μ_r must be positive")
        return [("f", fdiv(1.0, fsqrt(e * EPS0 * m * MU0)))]
    if fn == "Material::is_lossy":
        return [("i", 1 if s > 0.0 else 0)]
    if fn == "Material::try_reflectance_at":
        r1, eta1 = lossless(*v[0:3])
        if r1 is not None:
            return r1
        r2, eta2 = lossless(*v[3:6])
        if r2 is not None:
            return r2
        r = fdiv(eta2 - eta1, eta2 + eta1)
        return [("f", r * r)]
    return None


def validate_material(root: Path, path: Path) -> list:
    c = golden_consts(root)
    EPS0, MU0 = c["field::EPSILON_0"], c["field::MU_0"]
    _header, rows = read_tsv(path)
    errs = []
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [b for _k, b in ins]
        want = material_rust(fn, v, EPS0, MU0)
        if want is None:
            errs.append(f"material row {n}: no transcription for {fn}")
            continue
        rows_agree(fn, v, outs, want, "material", n, errs)
    return errs


# ADR 0002 rows 19–21 (M2 part 1a, the user's 2026-11-12 answers): the port's material.rs, where it differs from
# Rust's (and row 18 through FieldVector's dot and cross). Row 19: the Curie laws refuse a NaN temperature (`!(T > 0)`, `!(T − T_c > 0)`) with their own texts. Row 20:
# Material::wave_speed validates as Material::impedance does (ε_r, then μ_r, positive and finite; InvalidPermittivity /
# InvalidPermeability with the value). Row 21: classify_magnetic returns a Result, InvalidParameter for NaN.
# Row 13 (M2 part 2b-1, the user's "round once" decision of 2026-11-12): material.rs's products, quotients and roots of
# inputs and constants, correctly rounded where the operands are finite (exact values: Fraction, an integer square
# root); a non-finite operand keeps Rust's chain, and so does every error. D, B and H part by part.
def mat_cr_part(x, c, w, k, mode):
    """x·c·w (mode 0) or w/(x·c) (mode 1) rounded once for a finite w; Rust's w·k otherwise."""
    if not math.isfinite(w):
        return w * k
    return rn_mono([x, c, w], []) if mode == 0 else rn_mono([w], [x, c])


def mat_lossless_port(e, m, s):
    """The port's lossless optical constants: (error tokens, None) or (None, (n, η)), n and η correctly rounded."""
    err, _l = wave_lossless(e, m, s)
    if err:
        return err, None
    F = Fraction
    return None, (rn_sqrt(F(e) * F(m)), rn_sqrt(F(m) / F(e)))


def mat_reflectance(v, lossless, ux=False):
    """Material::try_reflectance_at on a lossless-constants function; ux: Γ as wave_gamma_port (row 18's rule, M2 part
    2d-2c)."""
    r1, l1 = lossless(*v[0:3])
    if r1:
        return r1
    r2, l2 = lossless(*v[3:6])
    if r2:
        return r2
    eta1, eta2 = l1[1], l2[1]
    r = wave_gamma_port(eta1, eta2, v[0:2], v[3:5]) if ux else fdiv(eta2 - eta1, eta2 + eta1)
    return [("f", r * r)]


def material_port13(fn, v, EPS0, MU0):
    """Row 13's port outputs for a material row, or None where Rust's result stands."""
    F = Fraction
    if fn in ("material::displacement_field", "material::b_field_from_h", "material::h_field_from_b"):
        x, w = v[0], v[1:4]
        if not math.isfinite(x):
            return None
        if fn == "material::h_field_from_b":
            if abs(x) < 1e-30:
                return None
            k, c, mode = fdiv(1.0, x * MU0), MU0, 1
        else:
            c = EPS0 if fn == "material::displacement_field" else MU0
            k, mode = x * c, 0
        return ok3(tuple(mat_cr_part(x, c, w[i], k, mode) for i in range(3)))
    if fn == "material::dielectric_energy_density":
        return okf(rn_mono([0.5, v[0], EPS0, v[1], v[1]], [])) if _fin(v[0], v[1]) else None
    if fn == "material::magnetic_energy_density_material":
        if not _fin(v[0], v[1]) or below30(Fraction(v[0]) * Fraction(MU0)):
            return None
        return okf(rn_mono([v[1], v[1]], [v[0], 2.0 * MU0]))
    if fn == "Material::refractive_index":
        e, m = v[0], v[1]
        if not _fin(e, m) or e == 0.0 or m == 0.0:
            return None
        if (e < 0.0) != (m < 0.0):
            return okf(math.nan)
        return okf(rn_sqrt(F(abs(e)) * F(abs(m))))
    if fn == "Material::impedance" or fn == "Material::wave_speed":
        e, m = v[0], v[1]
        if not (math.isfinite(e) and e > 0.0 and math.isfinite(m) and m > 0.0):
            return None
        if fn == "Material::impedance":
            return okf(rn_sqrt(F(m) * F(MU0) / (F(e) * F(EPS0))))
        return okf(rn_sqrt(1 / (F(e) * F(EPS0) * F(m) * F(MU0))))
    if fn == "Material::try_reflectance_at":
        return mat_reflectance(v, mat_lossless_port)
    return None


def material_cm_port(a, n, EPS0):
    """Clausius–Mossotti in the port (M2 part 2c-2, row 17): X ≥ 1 and ε_r ≤ 0 decided on the exact P = Nα, ε_r =
    (3ε₀ + 2P)/(3ε₀ − P) rounded once, and the catastrophe's X rounded once."""
    p, t = Fraction(n) * Fraction(a), 3 * Fraction(EPS0)
    if t - p <= 0:
        return ip_err(f"Nα/(3ε₀) = {rust_display(rn_frac(p / t))} ≥ 1: Clausius-Mossotti diverges (polarization "
                      "catastrophe), no physical ε_r")
    eps = rn_frac((t + 2 * p) / (t - p))
    if eps <= 0.0:
        return [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(eps)} (must be > 0)")]
    return okf(eps)


def material_port(fn, v, EPS0, MU0):
    """The port's outputs for a material row an ADR 0002 row changes, else None."""
    if fn == "material::classify_magnetic" and not math.isnan(v[0]):
        x = v[0]
        dia = Fraction(x) < -Fraction(1, 10 ** 15) if math.isfinite(x) else x < 0.0   # ±∞: Rust's test is exact
        exact = "Diamagnetic" if dia else "Ferromagnetic" if x > 1.0 else "Paramagnetic"
        return 17, [("e", "MagneticType." + exact)]
    if fn == "material::magnetic_energy_density_material" and _fin(v[0]):
        rust_below = abs(v[0] * MU0) < 1e-30
        exact_below = below30(Fraction(v[0]) * Fraction(MU0))
        if rust_below != exact_below:
            if exact_below:
                return 17, dz_err("permeability cannot be zero for energy density")
            m13 = material_port13(fn, v, EPS0, MU0)
            return 17, m13 if m13 is not None else okf(fdiv(v[1] * v[1], 2.0 * (v[0] * MU0)))
    if fn == "material::clausius_mossotti" and _fin(v[0], v[1]) and v[1] >= 0.0:
        return 17, material_cm_port(v[0], v[1], EPS0)
    if fn == "material::curie_law" and math.isnan(v[1]):
        return 19, ip_err(f"temperature must be positive, got {rust_display(v[1])} K")
    if fn == "material::curie_weiss" and math.isnan(v[1] - v[2]):
        return 19, ip_err(f"temperature ({rust_display(v[1])} K) must be above Curie temperature "
                          f"({rust_display(v[2])} K)")
    if fn == "Material::wave_speed":
        e, m = v[0], v[1]
        if not (math.isfinite(e) and e > 0.0):
            return 20, [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(e)} (must be > 0)")]
        if not (math.isfinite(m) and m > 0.0):
            return 20, [("E", "InvalidPermeability"), ("s", f"invalid permeability: {rust_display(m)} (must be > 0)")]
    if fn == "material::classify_magnetic" and math.isnan(v[0]):
        return 21, ip_err("magnetic susceptibility must not be NaN, got NaN")
    if fn in ("material::bound_surface_charge", "material::bound_surface_current"):
        # P·n̂ and M × n̂ are FieldVector::dot and ::cross, whose range edges row 18 already fixes (M1 part 5d-2).
        g = "FieldVector::dot" if fn.endswith("charge") else "FieldVector::cross"
        if all(math.isfinite(x) for x in v[0:6]) and fv_governed(g, v[0:6]) == 18:
            return 18, fv_model(g, v[0:6])
        return None
    if fn == "Material::try_reflectance_at":
        # Row 18 where the range edge's Γ (M2 part 2d-2c) moves the row, else row 13 (η rounded once).
        old13 = mat_reflectance(v, mat_lossless_port)
        new = mat_reflectance(v, mat_lossless_port, ux=True)
        return (18 if not toks_same(new, old13) else 13), new
    m13 = material_port13(fn, v, EPS0, MU0)
    return None if m13 is None else (13, m13)


def material_adr_rows(root: Path, path: Path) -> list:
    c = golden_consts(root)
    EPS0, MU0 = c["field::EPSILON_0"], c["field::MU_0"]
    out = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        toks = [] if ins == "-" else [parse_tok(t) for t in ins.split(" ")]
        r = material_port(fn, [b for _k, b in toks], EPS0, MU0)
        if r is None:
            continue
        row, model = r
        old = [(k, tok_text(b) if k == "s" else b) for k, b in (parse_tok(t) for t in outs.split(" "))]
        if not toks_same(model, old):
            out.append((fn, ins, wire(model), str(row), f"oracle {outs}; ADR 0002 row {row}"))
    return out

# ── wave (M2 part 1b): 1.2.0:src/wave.rs ───────────────────────────────────────────────────────────────────────
FRAC_PI_2 = PI / 2.0          # core::f64::consts::FRAC_PI_2, the same double (a halving is exact)
COS_TOL = 1e-6                # wave.rs's COS_THETA_TOLERANCE
WAVE_C_FNS = ("wave::plane_wave_e", "wave::snell_refraction_angle", "wave::critical_angle", "wave::brewster_angle",
              "wave::fresnel_rs", "wave::fresnel_rp", "wave::reflectance_s", "wave::reflectance_p",
              "wave::hertzian_dipole_pattern", "wave::half_wave_dipole_pattern")


def wave_consts(root: Path) -> dict:
    c = golden_consts(root)
    return {"EPS0": c["field::EPSILON_0"], "MU0": c["field::MU_0"], "C": c["field::SPEED_OF_LIGHT"]}


def okf(x):
    return [("f", x)]


def wave_lossless(e, m, s):
    """Material::lossless_optical_constants: (error tokens, None) or (None, (n, η))."""
    if not (math.isfinite(e) and e > 0.0):
        return [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(e)} (must be > 0)")], None
    if not (math.isfinite(m) and m > 0.0):
        return [("E", "InvalidPermeability"), ("s", f"invalid permeability: {rust_display(m)} (must be > 0)")], None
    if s != 0.0:
        return ip_err(f"Fresnel coefficients from Material are lossless-only; conductivity σ = {rust_display(s)} "
                      "S/m needs a frequency-dependent complex refractive index"), None
    return None, (fsqrt(e * m), fsqrt(fdiv(m, e)))


def wave_scaled_indices(v):
    """src/wave.cyr's indices at an edge (M2 part 2d-2c): n = √(ε_r μ_r) to 53 bits with an unbounded exponent, both
    scaled by the larger's binade into [1, 2), the smaller clamped at 2^-200 below it; and whether they are equal."""
    F = Fraction
    a1, a2 = rnd53_sqrt(F(v[0]) * F(v[1])), rnd53_sqrt(F(v[3]) * F(v[4]))
    b1, b2 = binade(a1), binade(a2)
    top = max(b1, b2)
    n1 = float(a1 / F(2) ** b1 * F(2) ** max(b1 - top, -200))
    n2 = float(a2 / F(2) ** b2 * F(2) ** max(b2 - top, -200))
    return n1, n2, a1 == a2


def wave_gamma_port(eta1, eta2, m1, m2):
    """src/crmath_vx.cyr's _bj_vx_gamma (M2 part 2d-2c, row 18's rule): Rust's Γ where both η's lie in (2^-1022,
    DBL_MAX] and their sum is finite; else on η = √(μ_r/ε_r) to 53 bits (m1, m2: (ε_r, μ_r)), the difference and
    sum to 53 bits, the quotient rounded once."""
    den = eta2 + eta1
    if VX_MN < eta1 <= DBL_MAX and VX_MN < eta2 <= DBL_MAX and den <= DBL_MAX:
        return fdiv(eta2 - eta1, den)
    F = Fraction
    h1, h2 = rnd53_sqrt(F(m1[1]) / F(m1[0])), rnd53_sqrt(F(m2[1]) / F(m2[0]))
    num = rnd53(h2 - h1)
    return 0.0 if num == 0 else rn_frac(num / rnd53(h2 + h1))


def wave_interface(v, lossless, exact=False, ux=False):
    """reflectance_at_interface on a lossless-constants function (Rust's, or the port's rounded once), the cosines
    Rust's or (exact) the port's; ux: the port's range edges (M2 part 2d-2c, row 18's rule): indices at or below
    2^-1022 as wave_scaled_indices, Γ as wave_gamma_port, the ratios on 53-bit η's where an η is outside (2^-1022,
    DBL_MAX]."""
    e1, l1 = lossless(*v[0:3])
    if e1:
        return e1
    e2, l2 = lossless(*v[3:6])
    if e2:
        return e2
    (n1, eta1), (n2, eta2) = l1, l2
    same = n1 == n2
    if ux and not (n1 > VX_MN and n2 > VX_MN):
        n1, n2, same = wave_scaled_indices(v)
    e, ci, ct = wave_cosines(n1, n2, v[6], exact)
    if e:
        return e
    if ct is None:
        return okf(1.0)
    if same:
        g = wave_gamma_port(eta1, eta2, v[0:2], v[3:5]) if ux else fdiv(eta2 - eta1, eta2 + eta1)
        return okf(g * g)
    if ux and not (VX_MN < eta1 <= DBL_MAX and VX_MN < eta2 <= DBL_MAX):
        F = Fraction
        h1, h2 = rnd53_sqrt(F(v[1]) / F(v[0])), rnd53_sqrt(F(v[4]) / F(v[3]))
        e, rs = wave_ratio_ux(h2, ci, h1, ct, False)
        if e:
            return e
        e, rp = wave_ratio_ux(h1, ci, h2, ct, False)
        if e:
            return e
        return okf(0.5 * (rs * rs + rp * rp))
    return wave_unpolarized(eta2, eta1, ci, ct, ux)


def wave_cosines(n1, n2, c, exact=False):
    """fresnel_cosines: (error tokens, None, None) or (None, cos θ_i, cos θ_t or None under TIR); with exact, the
    port's (M2 part 2c-3, row 17): TIR when n₂² − n₁²(1 − c²) < 0 exactly, cos θ_t = √(that)/n₂ rounded once."""
    if n2 == 0.0:
        return dz_err("refractive index n₂ cannot be zero"), None, None
    if not (math.isfinite(n1) and n1 > 0.0 and math.isfinite(n2) and n2 > 0.0):
        return ip_err(f"refractive indices must be positive and finite, got n₁={rust_display(n1)}, "
                      f"n₂={rust_display(n2)}"), None, None
    if 0.0 <= c <= 1.0:
        ci = c
    elif -COS_TOL <= c <= 1.0 + COS_TOL:
        ci = 0.0 if c < 0.0 else 1.0
    else:
        return ip_err("cos θ_i must lie in [0, 1] (measured against the incident-side normal), got "
                      + rust_display(c)), None, None
    if exact:
        d = Fraction(n2) ** 2 - Fraction(n1) ** 2 * (1 - Fraction(ci) ** 2)
        if d < 0:
            return None, ci, None
        return None, ci, 0.0 if d == 0 else rn_sqrt(d / Fraction(n2) ** 2)
    ratio = n1 / n2
    sin2_t = ratio * ratio * (1.0 - ci * ci)
    if sin2_t > 1.0:
        return None, ci, None
    return None, ci, fsqrt(1.0 - sin2_t)


def wave_ratio(num, den):
    if den == 0.0:
        return dz_err("Fresnel denominator is zero"), None
    return None, fdiv(num, den)


VX_MN = 2.0 ** -1022
DBL_MAX = sys.float_info.max


def vx_exact_p(a, b, p) -> bool:
    """src/crmath_vx.cyr's _bj_vx_exact: a zero factor, or |p| in (2^-1022, DBL_MAX]."""
    return a == 0.0 or b == 0.0 or VX_MN < abs(p) <= DBL_MAX


def wave_ratio_of(a, x, b, y, strict, ux):
    """(error tokens, None) or (None, r) for (a·x − b·y)/(a·x + b·y): Rust's chain, or with ux (ADR 0002 row 18's rule,
    M2 part 2d-2a) the unbounded one where Rust's is not (a product not exact for the chain, a sum past DBL_MAX): each
    step to 53 bits (exact.py's rnd53), the quotient rounded once. The denominator test: |den| < 1e-30 (strict, the angle
    forms; on the chain's den) or den = 0."""
    p, q = a * x, b * y
    num, den = p - q, p + q
    plain = (not _fin(a, x, b, y) or (vx_exact_p(a, x, p) and vx_exact_p(b, y, q)
                                      and abs(num) <= DBL_MAX and abs(den) <= DBL_MAX))
    if not ux or plain:
        if (strict and abs(den) < 1e-30) or den == 0.0:
            return dz_err("Fresnel denominator is zero"), None
        return None, fdiv(num, den)
    return wave_ratio_ux(Fraction(a), x, Fraction(b), y, strict)


def wave_ratio_ux(a, x, b, y, strict):
    """wave_ratio_of's unbounded chain for Fractions a and b (53-bit values) and doubles x and y."""
    P, Q = rnd53(a * Fraction(x)), rnd53(b * Fraction(y))
    N, D = rnd53(P - Q), rnd53(P + Q)
    if D == 0 or (strict and abs(D) < Fraction(1e-30)):
        return dz_err("Fresnel denominator is zero"), None
    if N == 0:
        return None, (0.0 if D > 0 else -0.0)
    return None, rn_frac(N / D)


def wave_flux_part(a, b, c, d, ci, k, k2, mode):
    """src/wave.cyr's _bj_wave_flux_part (ADR 0002 row 18's rule, M2 part 2d-2b): one part of S = cross·k (mode 0) or
    g = S·k2 (mode 1) from the port's cross component ci: Rust's chain where ci is normal and (for g) S finite, where
    ci is an exact 0 or past DBL_MAX for S, or an operand is not finite; else the chain from the products, each step
    to 53 bits (rnd53), the last product rounded once."""
    sv = ci * k
    r = sv if mode == 0 else sv * k2
    ac = abs(ci)
    if VX_MN <= ac <= DBL_MAX and (mode == 0 or abs(sv) <= DBL_MAX):
        return r
    if not _fin(a, b, c, d) or (mode == 0 and ac > DBL_MAX):
        return r
    if ci == 0.0 and vx_exact_p(a, b, a * b) and vx_exact_p(c, d, c * d):
        return r
    cc = rnd53(rnd53(Fraction(a) * Fraction(b)) - rnd53(Fraction(c) * Fraction(d)))
    if mode == 0:
        return rn_frac(cc * Fraction(k)) if cc != 0 else 0.0
    sw = rnd53(cc * Fraction(k))
    return rn_frac(sw * Fraction(k2)) if sw != 0 else 0.0


def wave_unpolarized(a1, a2, ci, ct, ux=False):
    """0.5·(r_s² + r_p²) with r_s = (a₁ cos θ_i − a₂ cos θ_t)/(a₁ cos θ_i + a₂ cos θ_t) and r_p the same with a₁, a₂
    swapped: the index form takes (n₁, n₂), the material form (η₂, η₁); ux as wave_ratio_of."""
    e, rs = wave_ratio_of(a1, ci, a2, ct, False, ux)
    if e:
        return e
    e, rp = wave_ratio_of(a2, ci, a1, ct, False, ux)
    if e:
        return e
    return okf(0.5 * (rs * rs + rp * rp))


def wave_direct(fn, n1, n2, c, exact=False, ux=False):
    """The trig-free family, transcribed (exact: on the port's cosines; ux: its ratios as wave_ratio_of)."""
    e, ci, ct = wave_cosines(n1, n2, c, exact)
    if e:
        return e
    if fn == "wave::snell_cos_theta_t":
        return [("n", "")] if ct is None else okf(ct)
    if fn in ("wave::fresnel_rs_direct", "wave::fresnel_rp_direct", "wave::reflectance_s_direct",
              "wave::reflectance_p_direct"):
        if ct is None:
            return [("n", "")] if "fresnel" in fn else okf(1.0)
        if n1 == n2:
            r = 0.0
        else:
            a, b = (n1, n2) if "_s_" in fn or "rs" in fn else (n2, n1)
            err, r = wave_ratio_of(a, ci, b, ct, False, ux)
            if err:
                return err
        return okf(r) if "fresnel" in fn else okf(r * r)
    if fn in ("wave::reflectance_unpolarized", "wave::transmittance_unpolarized"):
        if ct is None:
            out = okf(1.0)
        elif n1 == n2:
            out = okf(0.0)
        else:
            out = wave_unpolarized(n1, n2, ci, ct, ux)
        if fn.startswith("wave::trans") and out[0][0] == "f":
            return okf(1.0 - out[0][1])
        return out
    return None


def wave_reflectance_normal(n1, n2, exact=False, ux=False):
    den = n1 + n2
    if (below30(Fraction(n1) + Fraction(n2)) if exact and _fin(n1, n2) else abs(den) < 1e-30):
        return dz_err("sum of refractive indices cannot be zero")
    _e, r = wave_ratio_of(n1, 1.0, n2, 1.0, False, ux)
    return okf(r * r)


def wave_schlick(n1, n2, c, port=False, exact=False, ux=False):
    """schlick_reflectance; with port, R₀ without reflectance_normal's |n₁ + n₂| < 1e-30 guard (ADR 0002 row 24);
    with exact, on the port's cosines (row 17)."""
    e, ci, ct = wave_cosines(n1, n2, c, exact)
    if e:
        return e
    if n1 > n2:
        if ct is None:
            return okf(1.0)
        cos = ct
    else:
        cos = ci
    if port:
        _e, r = wave_ratio_of(n1, 1.0, n2, 1.0, False, ux)
        r0 = r * r
    else:
        r0t = wave_reflectance_normal(n1, n2)
        if r0t[0][0] != "f":
            return r0t
        r0 = r0t[0][1]
    omc = 1.0 - cos
    omc2 = omc * omc
    omc5 = omc2 * omc2 * omc
    return okf(r0 + (1.0 - r0) * omc5)


def wave_rect_check(a, b, m, n):
    if not (math.isfinite(a) and a > 0.0 and math.isfinite(b) and b > 0.0):
        return ip_err(f"waveguide dimensions must be positive and finite, got a={rust_display(a)}, b={rust_display(b)}")
    if m == 0 and n == 0:
        return ip_err("both m and n cannot be zero (no TE₀₀/TM₀₀ mode)")
    return None


def wave_positive(what, x):
    if not (math.isfinite(x) and x > 0.0):
        return ip_err(f"{what} must be positive and finite, got {rust_display(x)}")
    return None


def wave_rust(fn, v, P, K, ux=False):
    """wave.rs transcribed in its order of operations, its checks and error texts, on the primitives P (glibc's for
    the oracle, MPFR's for the corrected oracle); None for another name."""
    EPS0, MU0, C = K["EPS0"], K["MU0"], K["C"]
    if fn in ("wave::poynting_vector", "wave::momentum_density"):
        a, b = v[0:3], v[3:6]
        cr = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
        s = [x * fdiv(1.0, MU0) for x in cr]
        if fn == "wave::momentum_density":
            s = [x * fdiv(1.0, C * C) for x in s]
        return ok3(s)
    if fn == "wave::plane_wave_intensity":
        return okf(0.5 * C * EPS0 * v[0] * v[0])
    if fn == "wave::radiation_pressure_absorbed":
        return okf(fdiv(v[0], C))
    if fn == "wave::radiation_pressure_reflected":
        return okf(fdiv(2.0 * v[0], C))
    if fn == "wave::e_from_b":
        return okf(C * v[0])
    if fn == "wave::b_from_e":
        return okf(fdiv(v[0], C))
    if fn == "wave::plane_wave_e":
        e0, k, x, om, tt, ph = v
        kx, wt = k * x, om * tt
        d = kx - wt
        arg = d + ph
        plain = ((VX_MN < abs(kx) and VX_MN < abs(wt) and abs(d) <= DBL_MAX and abs(arg) <= DBL_MAX)
                 or not _fin(k, x, om, tt, ph, e0)
                 or (vx_exact_p(k, x, kx) and vx_exact_p(om, tt, wt) and abs(d) <= DBL_MAX and abs(arg) <= DBL_MAX))
        if not ux or plain:
            return okf(e0 * P["sin"](arg))
        # Row 18's rule (M2 part 2d-2b): the argument to 53 bits with an unbounded exponent, its sine to 53 bits
        # (MPFR's widest range past DBL_MAX), the product by E₀ rounded once.
        A = rnd53(rnd53(rnd53(Fraction(k) * Fraction(x)) - rnd53(Fraction(om) * Fraction(tt))) + Fraction(ph))
        if A == 0:
            return okf(e0 * 0.0)
        if abs(A) < Fraction(VX_MN):
            sn = A
        else:
            sn = mpfr_ref.wide("sin", A)
        return okf(rn_frac(Fraction(e0) * sn))
    if fn == "wave::wave_number":
        if abs(v[1]) < 1e-30:
            return dz_err("velocity cannot be zero for wave number")
        return okf(fdiv(2.0 * PI * v[0], v[1]))
    if fn == "wave::angular_frequency":
        return okf(2.0 * PI * v[0])
    if fn == "wave::snell_refraction_angle":
        n1, n2, th = v
        if abs(n2) < 1e-30:
            return dz_err("refractive index n₂ cannot be zero")
        sn = P["sin"](th)
        pp = n1 * sn
        st = fdiv(pp, n2)
        if ux and not abs(pp) > VX_MN and _fin(n1, sn, n2) and not vx_exact_p(n1, sn, pp):
            st = rn_frac(rnd53(Fraction(n1) * Fraction(sn)) / Fraction(n2))   # row 18's rule (M2 part 2d-2b)
        return [("n", "")] if abs(st) > 1.0 else okf(P["asin"](st))
    if fn == "wave::critical_angle":
        n1, n2 = v
        if abs(n1) < 1e-30:
            return dz_err("refractive index n₁ cannot be zero")
        r = fdiv(n2, n1)
        return [("n", "")] if r >= 1.0 else okf(P["asin"](r))
    if fn == "wave::brewster_angle":
        n1, n2 = v
        if abs(n1) < 1e-30:
            return dz_err("refractive index n₁ cannot be zero")
        return okf(P["atan"](fdiv(n2, n1)))
    if fn in ("wave::fresnel_rs", "wave::fresnel_rp", "wave::reflectance_s", "wave::reflectance_p"):
        n1, ti, n2, tt = v
        ci, ct = P["cos"](ti), P["cos"](tt)
        a, b = (n1, n2) if fn.endswith("s") else (n2, n1)
        e, r = wave_ratio_of(a, ci, b, ct, True, ux)
        if e:
            return e
        return okf(r) if "fresnel" in fn else okf(r * r)
    if fn == "wave::reflectance_normal":
        return wave_reflectance_normal(v[0], v[1])
    if fn == "wave::transmittance_normal":
        r = wave_reflectance_normal(v[0], v[1])
        return okf(1.0 - r[0][1]) if r[0][0] == "f" else r
    if fn == "wave::schlick_reflectance":
        return wave_schlick(v[0], v[1], v[2])
    direct = wave_direct(fn, *v) if fn.endswith(("_direct", "_unpolarized", "cos_theta_t")) else None
    if direct is not None:
        return direct
    if fn == "wave::reflectance_at_interface":
        return wave_interface(v, wave_lossless)
    if fn == "wave::reflectance_normal_materials":
        return material_rust("Material::try_reflectance_at", v, EPS0, MU0)
    if fn == "wave::material_reflection_coefficient":
        for part in (v[0:3], v[3:6]):
            e, _l = wave_lossless(*part)
            if e:
                return e
        eta1 = material_rust("Material::impedance", v[0:3], EPS0, MU0)[0][1]
        eta2 = material_rust("Material::impedance", v[3:6], EPS0, MU0)[0][1]
        den = eta2 + eta1
        if abs(den) < 1e-30:
            return dz_err("η₁ + η₂ = 0")
        return okf(fdiv(eta2 - eta1, den))
    if fn in ("wave::rectangular_waveguide_cutoff", "wave::rectangular_waveguide_cutoff_wavelength"):
        a, b, m, n = v[0:4]
        e = wave_rect_check(a, b, m, n)
        if e:
            return e
        if fn.endswith("cutoff"):
            e = wave_positive("wave velocity", v[4])
            if e:
                return e
        ma, nb = fdiv(float(m), a), fdiv(float(n), b)
        m2, n2 = ma * ma, nb * nb
        root = fsqrt(m2 + n2)
        # Row 18's rule (M2 part 2d-2c): where a square is at or below 2^-1022 (and not an exact 0) or their sum past
        # DBL_MAX, or v/2 at or below 2^-1022, the root runs to 53 bits with an unbounded exponent, f_c and λ_c
        # rounded once.
        plain = m2 + n2 <= DBL_MAX and (m == 0 or m2 > VX_MN) and (n == 0 or n2 > VX_MN)
        F = Fraction
        R = None
        if ux and not plain:
            q, p = rnd53(F(m) / F(a)), rnd53(F(n) / F(b))
            R = rnd53_sqrt(rnd53(rnd53(q * q) + rnd53(p * p)))
        if fn.endswith("cutoff"):
            hv = 0.5 * v[4]
            if ux and not (plain and hv > VX_MN):
                if R is None:
                    q, p = rnd53(F(m) / F(a)), rnd53(F(n) / F(b))
                    R = rnd53_sqrt(rnd53(rnd53(q * q) + rnd53(p * p)))
                return okf(rn_frac(F(v[4]) / 2 * R))
            return okf(hv * root)
        if R is not None:
            lam = rn_frac(2 / R)
            if lam <= DBL_MAX:
                return okf(lam)
            root = 0.0
        if math.isnan(root) or root <= 0.0:
            return ip_err(f"cutoff wavelength not representable for a={rust_display(a)}, b={rust_display(b)}")
        return okf(fdiv(2.0, root))
    if fn == "wave::guide_wavelength":
        lam, lc = v
        if lc == 0.0:
            return dz_err("cutoff wavelength cannot be zero")
        if math.isnan(lc) or lc < 0.0:
            return ip_err(f"cutoff wavelength must be positive, got {rust_display(lc)}")
        if not (math.isfinite(lam) and lam > 0.0):
            return ip_err(f"wavelength must be positive and finite, got {rust_display(lam)}")
        ratio = fdiv(lam, lc)
        rad = 1.0 - ratio * ratio
        if math.isnan(rad) or rad <= 0.0:
            return ip_err(f"frequency below cutoff: λ/λ_c = {rust_fixed(ratio, 4)} (must be < 1)")
        return okf(fdiv(lam, fsqrt(rad)))
    if fn == "wave::cylindrical_waveguide_cutoff":
        r, x, vel = v
        e = (wave_positive("waveguide radius", r) or wave_positive("Bessel root", x)
             or wave_positive("wave velocity", vel))
        return e or okf(fdiv(x * vel, 2.0 * PI * r))
    if fn == "wave::hertzian_dipole_pattern":
        s = P["sin"](v[0])
        return okf(s * s)
    if fn == "wave::half_wave_dipole_pattern":
        s = P["sin"](v[0])
        if abs(s) < 1e-15:
            return okf(0.0)
        f = fdiv(P["cos"](FRAC_PI_2 * P["cos"](v[0])), s)
        return okf(f * f)
    if fn == "wave::hertzian_dipole_directivity":
        return okf(1.5)
    if fn == "wave::half_wave_dipole_directivity":
        return okf(1.6409)
    if fn == "wave::half_wave_dipole_radiation_resistance":
        return okf(73.1)
    if fn == "wave::hertzian_dipole_radiation_resistance":
        if abs(v[1]) < 1e-30:
            return dz_err("wavelength cannot be zero")
        ratio = fdiv(v[0], v[1])
        return okf(80.0 * PI * PI * ratio * ratio)
    if fn == "wave::effective_aperture":
        lam, d = v
        if lam < 0.0:
            return ip_err(f"wavelength must be non-negative, got {rust_display(lam)}")
        return okf(fdiv(lam * lam * d, 4.0 * PI))
    if fn == "wave::friis_transmission":
        gt, gr, lam, d = v
        if abs(d) < 1e-30:
            return SINGULAR
        ratio = fdiv(lam, 4.0 * PI * d)
        return okf(gt * gr * ratio * ratio)
    return None


def wave_toks(outs):
    return [(k, tok_text(b) if k == "s" else b) for k, b in outs]


def validate_wave(root: Path, path: Path) -> list:
    header, rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    K = wave_consts(root)
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [b for _k, b in ins]
        want = wave_rust(fn, v, GLIBC_P, K)
        if want is None:
            errs.append(f"wave row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks(outs)):
            errs.append(f"wave row {n}: {fn}{tuple(v)} recorded {wave_toks(outs)}, transcription {want}")
    return errs


def wave_corrections(root: Path, path: Path):
    """The class-C wave rows whose outputs change when sin, cos, asin and atan are correctly rounded (MPFR)."""
    K = wave_consts(root)

    def fixes(_rows):
        out = []
        for line in path.read_text().splitlines():
            if line.startswith("#"):
                continue
            fn, cls, ins, outs, _note = line.split("\t")
            if cls != "C" or fn == "wave::half_wave_dipole_pattern":
                continue                    # (the pattern's rows are ADR 0002 row 28's mappings)
            v = [b for _k, b in (parse_tok(t) for t in ins.split(" "))]
            want = wave_rust(fn, v, MPFR_P, K)
            if not toks_same(want, wave_rust(fn, v, MPFR_P, K, ux=True)):
                continue                    # row 18's (M2 part 2d-2a): the range edge's chain moves it
            old = wave_toks([parse_tok(t) for t in outs.split(" ")])
            if toks_same(want, old):
                continue
            out.append((fn, ins, wire(want), f"oracle {outs}; correctly rounded primitives give {wire(want)}"))
        return out
    return fixes


# ADR 0002 rows 22–25 (M2 part 1b, the user's 2026-11-12 answers), and row 18 through FieldVector::cross. Row 22: the
# dipoles on bijli's η₀ = √(μ₀/ε₀) (maxwell's free_space_impedance) with Cin(2π) exact, where Rust has 120π's textbook
# figures: D = 4/Cin(2π), R = η₀·Cin(2π)/(4π), and the Hertzian (2π/3)·η₀·(dl/λ)² for 80π²(dl/λ)², each constant
# rounded once (src/wave_data.cyr). Row 23: effective_aperture refuses a NaN wavelength (`!(λ ≥ 0)`), as row 19.
# Row 24: Schlick's R₀ without reflectance_normal's |n₁ + n₂| < 1e-30 guard. Row 25: material_reflection_coefficient's
# Γ on the relative impedances √(μ_r/ε_r) its validation computes, so Γ² is reflectance_normal_materials' R.
def cin_2pi_frac(bits=700):
    """Cin(2π) = Σ_{k ≥ 1} (−1)^(k+1) (2π)^(2k) / (2k·(2k)!) as a Fraction, with π = crtables.pi_bits(bits)/2^bits
    (MPFR's const_bits must agree); its error is below 2^-(bits − 8)."""
    pb = crtables.pi_bits(bits)
    if pb != mpfr_ref.const_bits("pi", bits):
        raise SystemExit("π: crtables and MPFR disagree")
    x = 2 * Fraction(pb, 1 << bits)
    x2, term, total = x * x, Fraction(1), Fraction(0)
    for k in range(1, 120):
        term = term * x2 / ((2 * k - 1) * (2 * k))
        total += (term if k % 2 else -term) / (2 * k)
    return total, Fraction(pb, 1 << bits)


def frac_sqrt(q: Fraction, bits=700) -> Fraction:
    return Fraction(math.isqrt(q.numerator * (1 << (2 * bits)) // q.denominator), 1 << bits)


def frac_rn(q: Fraction, rel=Fraction(1, 1 << 600)) -> float:
    """q rounded to the nearest double, refused if q's error bound (relative `rel`) straddles a rounding boundary."""
    lo, hi = float(q * (1 - rel)), float(q * (1 + rel))
    if lo != hi:
        raise SystemExit(f"dipole constant {float(q)!r}: not decided at this precision")
    return lo


def dipole_consts(root: Path):
    """(D, R, K) of row 22, each the double nearest the exact value."""
    c = golden_consts(root)
    cin, pi = cin_2pi_frac()
    eta = frac_sqrt(Fraction(c["field::MU_0"]) / Fraction(c["field::EPSILON_0"]))
    return frac_rn(4 / cin), frac_rn(eta * cin / (4 * pi)), frac_rn(2 * pi / 3 * eta)


def render_wave_data(root: Path) -> str:
    d, r, k = dipole_consts(root)
    return "\n".join([
        "# wave_data.cyr — the dipole constants of src/wave.cyr (ADR 0002 row 22). Generated by scripts/oracle/validate.py",
        "# (python3 -I -B scripts/oracle/validate.py . --write) from π (Machin, checked against MPFR), Cin(2π) by its",
        "# series and η₀ = √(μ₀/ε₀) of BJ_MU_0 and BJ_EPSILON_0, all in exact rational arithmetic; do not edit.",
        "",
        "# The doubles, as bit patterns in typed f64 globals.",
        f"var _BJ_WAVE_HALF_WAVE_D: f64 = 0x{f_to_bits(d):016X};  # 4/Cin(2π) = {d!r}, nearest",
        f"var _BJ_WAVE_HALF_WAVE_R: f64 = 0x{f_to_bits(r):016X};  # η₀·Cin(2π)/(4π) = {r!r} Ω, nearest",
        f"var _BJ_WAVE_HERTZ_K: f64 = 0x{f_to_bits(k):016X};  # (2π/3)·η₀ = {k!r} Ω, nearest",
        "",
    ])


def check_wave_data(root: Path) -> list:
    path = root / "src/wave_data.cyr"
    text = render_wave_data(root)
    if WRITE:
        if not path.exists() or path.read_text() != text:
            path.write_text(text)
            print("wrote src/wave_data.cyr")
        return []
    if not path.exists() or path.read_text() != text:
        return ["src/wave_data.cyr: differs from its rendering (regenerate with --write)"]
    print("ok   src/wave_data.cyr: the dipole constants")
    return []


def wave_half_wave_port(theta):
    """ADR 0002 row 28 (M2's range-edge Part, the user's answer of 2026-11-12): the pattern's numerator
    cos((π/2)cos θ) as sin(π·sin²(θ/2)), or sin(π·cos²(θ/2)) where cos θ < 0, on correctly rounded sin and cos."""
    P = MPFR_P
    s = P["sin"](theta)
    if abs(s) < 1e-15:
        return okf(0.0)
    c = P["cos"](theta)
    h = 0.5 * theta
    if c >= 0.0:
        sh = P["sin"](h)
        m = sh * sh
    else:
        ch = P["cos"](h)
        m = ch * ch
    f = fdiv(P["sin"](PI * m), s)
    return okf(f * f)


# Row 13 (M2 part 2b-2, the user's "round once" decision of 2026-11-12): wave.rs's products and quotients of inputs and
# constants, correctly rounded where the operands are finite (exact values); a constant enters as its double, 2π and
# 4π as Rust's π times 2 and 4 (exact), the Hertzian factor as row 22's double; every error keeps Rust's result.
def wave_port13(fn, v, K, kh):
    """Row 13's port outputs for a wave row, or None where Rust's result stands."""
    C, EPS0 = K["C"], K["EPS0"]
    if fn == "wave::plane_wave_intensity":
        return okf(rn_mono([0.5, C, EPS0, v[0], v[0]], [])) if _fin(v[0]) else None
    if fn == "wave::radiation_pressure_reflected":
        return okf(rn_mono([2.0, v[0]], [C])) if _fin(v[0]) else None
    if fn == "wave::wave_number":
        if abs(v[1]) < 1e-30 or not _fin(v[0], v[1]):
            return None
        return okf(rn_mono([2.0 * PI, v[0]], [v[1]]))
    if fn == "wave::cylindrical_waveguide_cutoff":
        r, x, vel = v
        if (wave_positive("waveguide radius", r) or wave_positive("Bessel root", x)
                or wave_positive("wave velocity", vel)):
            return None
        return okf(rn_mono([x, vel], [2.0 * PI, r]))
    if fn == "wave::hertzian_dipole_radiation_resistance":
        if abs(v[1]) < 1e-30 or not _fin(v[0], v[1]):
            return None
        return okf(rn_mono([kh, v[0], v[0]], [v[1], v[1]]))
    if fn == "wave::effective_aperture":
        lam, d = v
        if not lam >= 0.0 or not _fin(lam, d):
            return None
        return okf(rn_mono([lam, lam, d], [4.0 * PI]))
    if fn == "wave::friis_transmission":
        gt, gr, lam, d = v
        if abs(d) < 1e-30 or not _fin(gt, gr, lam, d):
            return None
        return okf(rn_mono([gt, gr, lam, lam], [4.0 * PI, 4.0 * PI, d, d]))
    return None


WAVE_TRIG_FREE = ("wave::snell_cos_theta_t", "wave::fresnel_rs_direct", "wave::fresnel_rp_direct",
                  "wave::reflectance_s_direct", "wave::reflectance_p_direct", "wave::reflectance_unpolarized",
                  "wave::transmittance_unpolarized")


def wave_port(fn, v, K, consts):
    """The port's outputs for a wave row an ADR 0002 row changes, else None."""
    d, r, kh = consts
    if fn == "wave::half_wave_dipole_pattern":
        return 28, wave_half_wave_port(v[0])
    if fn in ("wave::poynting_vector", "wave::momentum_density"):
        # Row 18 through FieldVector::cross, and (M2 part 2d-2b) the flux parts' own edges.
        e, b = v[0:3], v[3:6]
        if all(math.isfinite(x) for x in v[0:6]) and fv_governed("FieldVector::cross", v[0:6]) == 18:
            cr = [x for _k, x in fv_model("FieldVector::cross", v[0:6])]
        else:
            cr = [e[1] * b[2] - e[2] * b[1], e[2] * b[0] - e[0] * b[2], e[0] * b[1] - e[1] * b[0]]
        k, k2 = fdiv(1.0, K["MU0"]), fdiv(1.0, K["C"] * K["C"])
        mode = 1 if fn == "wave::momentum_density" else 0
        parts = [(e[1], b[2], e[2], b[1]), (e[2], b[0], e[0], b[2]), (e[0], b[1], e[1], b[0])]
        out = ok3([wave_flux_part(*parts[i], cr[i], k, k2, mode) for i in range(3)])
        return None if toks_same(out, wave_rust(fn, v, None, K)) else (18, out)
    if fn == "wave::half_wave_dipole_directivity":
        return 22, okf(d)
    if fn == "wave::half_wave_dipole_radiation_resistance":
        return 22, okf(r)
    if fn == "wave::hertzian_dipole_radiation_resistance" and not abs(v[1]) < 1e-30:
        ratio = fdiv(v[0], v[1])
        old22 = okf(kh * ratio * ratio)
        new = wave_port13(fn, v, K, kh) or old22
        # Row 22 where bijli's factor alone moves the row, else row 13 (the product rounded once).
        return (22 if not toks_same(old22, wave_rust(fn, v, None, K)) else 13), new
    if fn == "wave::effective_aperture" and math.isnan(v[0]):
        return 23, ip_err("wavelength must be non-negative, got NaN")
    if fn in ("wave::fresnel_rs", "wave::fresnel_rp", "wave::reflectance_s", "wave::reflectance_p",
              "wave::plane_wave_e", "wave::snell_refraction_angle", "wave::rectangular_waveguide_cutoff",
              "wave::rectangular_waveguide_cutoff_wavelength"):
        # Row 18 (M2 parts 2d-2a to 2d-2c) where the range edge's chain moves the row, on correctly rounded primitives.
        new = wave_rust(fn, v, MPFR_P, K, ux=True)
        return (18, new) if not toks_same(new, wave_rust(fn, v, MPFR_P, K)) else None
    if fn == "wave::schlick_reflectance":
        # Row 18 where the range edge's chain alone moves the row, else row 24 where R₀'s guard does, else row 17 (the
        # exact TIR and cos θ_t).
        old24 = wave_schlick(v[0], v[1], v[2], port=True)
        old18 = wave_schlick(v[0], v[1], v[2], port=True, exact=True)
        new = wave_schlick(v[0], v[1], v[2], port=True, exact=True, ux=True)
        if not toks_same(new, old18):
            return 18, new
        return (24 if not toks_same(old24, wave_rust(fn, v, None, K)) else 17), new
    if fn in WAVE_TRIG_FREE:
        old18 = wave_direct(fn, v[0], v[1], v[2], exact=True)
        new = wave_direct(fn, v[0], v[1], v[2], exact=True, ux=True)
        return (18 if not toks_same(new, old18) else 17), new
    if fn == "wave::material_reflection_coefficient":
        for part in (v[0:3], v[3:6]):
            e, _l = wave_lossless(*part)
            if e:
                return None

        def gamma(eta1, eta2):
            den = eta2 + eta1
            if abs(den) < 1e-30:
                return dz_err("η₁ + η₂ = 0")
            return okf(fdiv(eta2 - eta1, den))
        rust = wave_rust(fn, v, None, K)
        old25 = gamma(wave_lossless(*v[0:3])[1][1], wave_lossless(*v[3:6])[1][1])
        p1, p2 = mat_lossless_port(*v[0:3])[1][1], mat_lossless_port(*v[3:6])[1][1]
        guarded = gamma(p1, p2)
        old = okf(fdiv(p2 - p1, p2 + p1))               # row 25 amended (M2 part 2d-1): the guard is gone
        new = okf(wave_gamma_port(p1, p2, v[0:2], v[3:5]))
        if not toks_same(new, old):
            return 18, new                              # the range edge's Γ (M2 part 2d-2c)
        # Row 25 where the relative η or the guard's removal alone moves the row, else row 13 (η rounded once).
        return (25 if not toks_same(old25, rust) or not toks_same(guarded, new) else 13), new
    if fn == "wave::reflectance_at_interface":
        # Row 18 where the range edge's chain alone moves the row, else row 17 where the exact TIR and cos θ_t do,
        # else row 13 (n and η rounded once).
        old17 = wave_interface(v, wave_lossless, exact=True)
        old18 = wave_interface(v, mat_lossless_port, exact=True)
        new = wave_interface(v, mat_lossless_port, exact=True, ux=True)
        if not toks_same(new, old18):
            return 18, new
        return (17 if not toks_same(old17, wave_rust(fn, v, None, K)) else 13), new
    if fn == "wave::reflectance_normal_materials":
        old13 = mat_reflectance(v, mat_lossless_port)
        new = mat_reflectance(v, mat_lossless_port, ux=True)
        return (18 if not toks_same(new, old13) else 13), new
    if fn in ("wave::reflectance_normal", "wave::transmittance_normal"):
        old18 = wave_reflectance_normal(v[0], v[1], exact=True)
        new = wave_reflectance_normal(v[0], v[1], exact=True, ux=True)
        if fn == "wave::transmittance_normal":
            old18 = okf(1.0 - old18[0][1]) if old18[0][0] == "f" else old18
            new = okf(1.0 - new[0][1]) if new[0][0] == "f" else new
        # Row 18 where the range edge's chain moves the row, else row 17 (the exact |n₁ + n₂| test).
        return (18 if not toks_same(new, old18) else 17), new
    m13 = wave_port13(fn, v, K, kh)
    return None if m13 is None else (13, m13)


def wave_adr_rows(root: Path, path: Path) -> list:
    K = wave_consts(root)
    consts = dipole_consts(root)
    out = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        toks = [] if ins == "-" else [parse_tok(t) for t in ins.split(" ")]
        r = wave_port(fn, [b for _k, b in toks], K, consts)
        if r is None:
            continue
        row, model = r
        old = wave_toks([parse_tok(t) for t in outs.split(" ")])
        if not toks_same(model, old):
            out.append((fn, ins, wire(model), str(row), f"oracle {outs}; ADR 0002 row {row}"))
    return out

# ── circuit (M2 part 1c): 1.2.0:src/circuit.rs ─────────────────────────────────────────────────────────────────
def circuit_lc(l, c):
    if not (math.isfinite(l) and l > 0.0 and math.isfinite(c) and c > 0.0):
        return ip_err(f"L and C must be finite and positive, got L={rust_display(l)}, C={rust_display(c)}")
    return None


def circuit_r(r):
    if not (math.isfinite(r) and r >= 0.0):
        return ip_err(f"resistance must be finite and non-negative, got {rust_display(r)}")
    return None


def circuit_combo(xs, what, parallel, which, ux=False):
    """The series/parallel combinations: a sum (Rust's Sum, a left fold from −0.0) or 1/Σ(1/x) with its two cuts; ux:
    a fold of finite values past DBL_MAX runs with an unbounded exponent, each step to 53 bits (exact.py's rnd53), the
    last rounded once (ADR 0002 row 18's rule, M2 part 2d-3a)."""
    if not xs:
        return ip_err(f"at least one {what} value is required")
    if not parallel:
        acc = -0.0
        for x in xs:
            acc = acc + x
        if ux and not math.isfinite(acc) and all(math.isfinite(x) for x in xs):
            a = Fraction(xs[0])
            for x in xs[1:-1]:
                a = rnd53(a + Fraction(x))
            return okf(rn_frac(a + Fraction(xs[-1])))
        return okf(acc)
    s = 0.0
    for x in xs:
        if abs(x) < 1e-30:
            return dz_err(f"{what} cannot be zero in {which} combination")
        s += fdiv(1.0, x)
    if abs(s) < 1e-30:
        return dz_err(f"sum of inverse {what}s is zero")
    return okf(fdiv(1.0, s))


def circuit_plain(tau, x, w, t, mode) -> bool:
    """src/circuit.cyr's _bj_circuit_plain: whether a transient's Rust chain is the unbounded one (M2 part 2d-3b)."""
    if not abs(tau) <= DBL_MAX:
        return False
    if not VX_MN < abs(x) <= DBL_MAX and t != 0.0:
        return False
    if not abs(w) <= DBL_MAX:
        return False
    return mode == 0 or abs(w) > VX_MN


def circuit_edge(av, asg, tau, t, mode):
    """A transient at a range edge (ADR 0002 row 18's rule, M2 part 2d-3b): asg·av·w for x = −t/τ to 53 bits,
    w = −expm1(x) (mode 0) or e^x (mode 1) at 53 bits in MPFR's widest range (mpfr_ref.wide), the product rounded once.
    av ≥ 0 and tau are 53-bit Fractions, asg the amplitude's sign; a zero amplitude or t gives IEEE's signed zero."""
    xsg = -math.copysign(1.0, t) * (1.0 if tau > 0 else -1.0)
    if t == 0:
        if mode == 1:
            return asg * 0.0 if av == 0 else math.copysign(rn_frac(av), asg)
        return asg * -xsg * 0.0
    if av == 0:
        return asg * (-xsg if mode == 0 else 1.0) * 0.0
    x = rnd53(Fraction(-t) / tau)
    if abs(x) > 100000:
        # e^±10^5 lies past 2^±144000: a charge's w is 1 for x < 0; otherwise the product overflows or rounds to zero
        # whatever the amplitude (between 2^-2098 and 2^1124). MPFR's widest range would hold e^x, but not as a Fraction.
        if mode == 0 and x < 0:
            return rn_frac(Fraction(asg) * av)
        if mode == 1 and x < 0:
            return asg * 0.0
        return asg * (-math.inf if mode == 0 else math.inf)
    w = mpfr_ref.wide("expm1" if mode == 0 else "exp", x)
    if mode == 0:
        w = -w
    if isinstance(w, float):                    # past even MPFR's widest range: ±∞, or e^x = 0
        return asg * w if w != 0 else asg * 0.0
    return rn_frac(Fraction(asg) * av * w)


def circuit_rust(fn, v, P, expm1=False, exact=False, ux=False):
    """circuit.rs transcribed in its order of operations, its checks and error texts, on the primitives P; None for
    another name. ux: the port's range edges (ADR 0002 row 18's rule, M2 part 2d-3a), the series folds and the
    impedance."""
    name = fn.split("::")[1]
    if name in ("resistance_series", "resistance_parallel", "capacitance_series", "capacitance_parallel",
                "inductance_series", "inductance_parallel"):
        what, kind = name.split("_")
        sums = {"resistance": "parallel", "capacitance": "series", "inductance": "parallel"}
        parallel = kind == sums[what]
        return circuit_combo(v, what, parallel, kind, ux)
    if name == "voltage" or name == "power" or name == "capacitor_charge" or name == "rc_time_constant":
        return okf(v[0] * v[1])
    if name == "current":
        return dz_err("resistance cannot be zero for Ohm's law") if abs(v[1]) < 1e-30 else okf(fdiv(v[0], v[1]))
    if name == "resistance":
        if abs(v[1]) < 1e-30:
            return dz_err("current cannot be zero for resistance calculation")
        return okf(fdiv(v[0], v[1]))
    if name == "resistance_from_geometry":
        if v[2] <= 0.0:
            return ip_err(f"cross-section area must be positive, got {rust_display(v[2])}")
        return okf(fdiv(v[0] * v[1], v[2]))
    if name == "parallel_plate_capacitance":
        if v[2] <= 0.0:
            return ip_err(f"plate separation must be positive, got {rust_display(v[2])}")
        return okf(fdiv(v[0] * v[1], v[2]))
    if name in ("capacitor_energy", "inductor_energy"):
        return okf(0.5 * v[0] * v[1] * v[1])
    if name == "solenoid_inductance":
        return okf(v[0] * v[1] * v[1] * v[2] * v[3])
    if name in ("rc_charging_voltage", "rc_discharging_voltage"):
        v0, r, c, tt = v
        tau = r * c
        instant = below30(Fraction(r) * Fraction(c)) if exact and _fin(r, c) else abs(tau) < 1e-30
        if instant:
            return okf(v0 if name.startswith("rc_charging") else 0.0)
        x = fdiv(-tt, tau)
        charge = name.startswith("rc_charging")
        if expm1 and charge:
            w = -mpfr_ref.cr("expm1", x)                # ADR 0002 row 29: −expm1(x), correctly rounded
        else:
            e = P["exp"](x)
            w = 1.0 - e if charge else e
        mode = 0 if charge else 1
        if ux and _fin(v0, r, c, tt) and not circuit_plain(tau, x, w, tt, mode):
            return okf(circuit_edge(abs(Fraction(v0)), math.copysign(1.0, v0), rnd53(Fraction(r) * Fraction(c)),
                                    tt, mode))
        return okf(v0 * w)
    if name == "rl_time_constant":
        if abs(v[1]) < 1e-30:
            return dz_err("resistance cannot be zero for RL time constant")
        return okf(fdiv(v[0], v[1]))
    if name in ("rl_current_rise", "rl_current_decay"):
        a, r, l, tt = v
        if abs(r) < 1e-30:
            return dz_err("resistance cannot be zero for RL current" if name.endswith("rise")
                          else "resistance cannot be zero for RL decay")
        tau = fdiv(l, r)
        instant = below30(Fraction(l) / Fraction(r)) if exact and _fin(l, r) else abs(tau) < 1e-30
        if instant:
            return okf(fdiv(a, r) if name.endswith("rise") else 0.0)
        x = fdiv(-tt, tau)
        rise = name.endswith("rise")
        amp = fdiv(a, r) if rise else a
        if expm1 and rise:
            w = -mpfr_ref.cr("expm1", x)
        else:
            e = P["exp"](x)
            w = 1.0 - e if rise else e
        mode = 0 if rise else 1
        amp_ok = not rise or a == 0.0 or VX_MN < abs(amp) <= DBL_MAX
        if ux and _fin(a, r, l, tt) and not (amp_ok and circuit_plain(tau, x, w, tt, mode)):
            F = Fraction
            av = abs(rnd53(F(a) / F(r))) if rise else abs(F(a))
            asg = math.copysign(1.0, a) * (math.copysign(1.0, r) if rise else 1.0)
            return okf(circuit_edge(av, asg, rnd53(F(l) / F(r)), tt, mode))
        return okf(amp * w)
    if name in ("resonant_frequency", "resonant_angular_frequency"):
        e = circuit_lc(v[0], v[1])
        if e:
            return e
        s = fsqrt(v[0] * v[1])
        return okf(fdiv(1.0, 2.0 * PI * s) if name == "resonant_frequency" else fdiv(1.0, s))
    if name == "quality_factor":
        r, l, c = v
        e = circuit_r(r)
        if e:
            return e
        if r < 1e-30:
            return dz_err("resistance cannot be zero for quality factor")
        e = circuit_lc(l, c)
        return e or okf(fdiv(fsqrt(fdiv(l, c)), r))
    if name == "damping_ratio":
        r, l, c = v
        e = circuit_r(r) or circuit_lc(l, c)
        return e or okf(r * 0.5 * fsqrt(fdiv(c, l)))
    if name == "rlc_impedance":
        r, l, c, w = v
        if abs(w) < 1e-30:
            return dz_err("angular frequency cannot be zero for impedance")
        if abs(c) < 1e-30:
            return dz_err("capacitance cannot be zero for impedance")
        x = w * l - fdiv(1.0, w * c)
        sq = r * r + x * x
        if ux and not 2.0 ** -900 <= sq <= DBL_MAX and _fin(r, l, c, w):
            # The unbounded chain, each step to 53 bits, √ rounded once (src/circuit.cyr's band guard on Rust's sum).
            F = Fraction
            xx = rnd53(rnd53(F(w) * F(l)) - rnd53(1 / rnd53(F(w) * F(c))))
            sv = rnd53(rnd53(F(r) * F(r)) + rnd53(xx * xx))
            return okf(0.0 if sv == 0 else rn_sqrt(sv))
        return okf(fsqrt(sq))
    return None


def circuit_vals(ins):
    """A row's inputs as values; a `v:n` slice becomes its list."""
    if ins and ins[0][0] == "v":
        return [b for _k, b in ins[1:]]
    return [b for _k, b in ins]


def validate_circuit(path: Path) -> list:
    header, rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = circuit_vals(ins)
        want = circuit_rust(fn, v, GLIBC_P)
        if want is None:
            errs.append(f"circuit row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks(outs)):
            errs.append(f"circuit row {n}: {fn}{tuple(v)} recorded {wave_toks(outs)}, transcription {want}")
    return errs


def circuit_corrections(path: Path):
    """The class-C circuit rows (the transients) whose outputs change when exp is correctly rounded (MPFR)."""
    def fixes(_rows):
        out = []
        for line in path.read_text().splitlines():
            if line.startswith("#"):
                continue
            fn, cls, ins, outs, _note = line.split("\t")
            if cls != "C" or fn in ("circuit::rc_charging_voltage", "circuit::rl_current_rise"):
                continue                    # (their rows are ADR 0002 row 29's mappings)
            v = circuit_vals([parse_tok(x) for x in ins.split(" ")])
            if fn in CIRCUIT_TRANSIENTS and circuit_flip17(fn, v):
                continue                    # (row 17's mappings: the exact τ test)
            want = circuit_rust(fn, v, MPFR_P)
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if toks_same(want, old):
                continue
            out.append((fn, ins, wire(want), f"oracle {outs}; correctly rounded primitives give {wire(want)}"))
        return out
    return fixes


# ADR 0002 row 26 (M2 part 1c, rows 19 and 23's rule): resistance_from_geometry and parallel_plate_capacitance test
# `A <= 0` and `d <= 0`, so a NaN area or separation passed as Ok(NaN); the port refuses unless it is positive.
# Row 13 (M2 part 2b-3, the user's "round once" decision of 2026-11-12): circuit.rs's products, quotients and roots of
# inputs and constants, correctly rounded where the operands are finite (exact values); 2π is Rust's π doubled; every
# error, and a zero R in the damping ratio, keeps Rust's result.
def circuit_port13(fn, v):
    """Row 13's port outputs for a circuit row, or None where Rust's result stands."""
    F = Fraction
    if fn in ("circuit::resistance_from_geometry", "circuit::parallel_plate_capacitance"):
        a, b, c = v
        if not c > 0.0 or not _fin(a, b, c):
            return None
        return okf(rn_mono([a, b], [c]))
    if fn in ("circuit::capacitor_energy", "circuit::inductor_energy"):
        return okf(rn_mono([0.5, v[0], v[1], v[1]], [])) if _fin(v[0], v[1]) else None
    if fn == "circuit::solenoid_inductance":
        return okf(rn_mono([v[0], v[1], v[1], v[2], v[3]], [])) if _fin(*v) else None
    if fn in ("circuit::resonant_frequency", "circuit::resonant_angular_frequency"):
        l, c = v
        if circuit_lc(l, c):
            return None
        if fn == "circuit::resonant_frequency":
            return okf(rn_sqrt(1 / (F(2.0 * PI) ** 2 * F(l) * F(c))))
        return okf(rn_sqrt(1 / (F(l) * F(c))))
    if fn in ("circuit::quality_factor", "circuit::damping_ratio"):
        r, l, c = v
        if circuit_r(r) or circuit_lc(l, c):
            return None
        if fn == "circuit::quality_factor":
            return None if r < 1e-30 else okf(rn_sqrt(F(l) / (F(c) * F(r) ** 2)))
        return None if r == 0.0 else okf(rn_sqrt(F(r) ** 2 * F(c) / (4 * F(l))))
    return None


CIRCUIT_TRANSIENTS = ("circuit::rc_charging_voltage", "circuit::rc_discharging_voltage", "circuit::rl_current_rise",
                      "circuit::rl_current_decay")


def circuit_flip17(fn, v) -> bool:
    """Whether the exact τ test (row 17's rule) decides a transient row differently from Rust's rounded one."""
    return not toks_same(circuit_rust(fn, v, MPFR_P, expm1=True), circuit_rust(fn, v, MPFR_P, expm1=True, exact=True))


# Row 17 (M2 part 2c-5, the user's "exact tests, accurate values" decision of 2026-11-12): the inverse combinations
# take 1/Σ 1/xᵢ from the exact sum (an ±∞ adds 0) rounded once, and refuse |Σ 1/xᵢ| < 10^-30 exactly; an empty slice,
# a value refused by the element test and a NaN value keep Rust's result (src/crmath_edge.cyr's _bj_cr_parallel).
CIRCUIT_INVERSE = ("circuit::resistance_parallel", "circuit::capacitance_series", "circuit::inductance_parallel")


def circuit_inverse17(fn, xs):
    """The port's result for an inverse combination row, or None where Rust's stands."""
    if not xs or any(abs(x) < 1e-30 for x in xs) or any(math.isnan(x) for x in xs):
        return None
    what = fn.split("::")[1].split("_")[0]
    s = sum(Fraction(1) / Fraction(x) for x in xs if math.isfinite(x))
    if abs(s) < E30:
        return dz_err(f"sum of inverse {what}s is zero")
    return okf(rn_frac(1 / s))


CIRCUIT_SERIES = ("circuit::resistance_series", "circuit::capacitance_parallel", "circuit::inductance_series")


def circuit_port(fn, v):
    if fn in CIRCUIT_SERIES or fn == "circuit::rlc_impedance":
        # Row 18 (M2 part 2d-3a) where the range edge's chain moves the row.
        new = circuit_rust(fn, v, MPFR_P, ux=True)
        return None if toks_same(new, circuit_rust(fn, v, MPFR_P)) else (18, new)
    if fn in CIRCUIT_INVERSE:
        m17 = circuit_inverse17(fn, v)
        return None if m17 is None else (17, m17)
    if fn in CIRCUIT_TRANSIENTS:
        model = circuit_rust(fn, v, MPFR_P, expm1=True, exact=True)
        new = circuit_rust(fn, v, MPFR_P, expm1=True, exact=True, ux=True)
        if not toks_same(new, model):
            return 18, new                              # the range edge's chain (M2 part 2d-3b)
        if circuit_flip17(fn, v):
            return 17, model
        if fn in ("circuit::rc_charging_voltage", "circuit::rl_current_rise"):
            return 29, model
        return None
    if fn == "circuit::resistance_from_geometry" and math.isnan(v[2]):
        return 26, ip_err("cross-section area must be positive, got NaN")
    if fn == "circuit::parallel_plate_capacitance" and math.isnan(v[2]):
        return 26, ip_err("plate separation must be positive, got NaN")
    m13 = circuit_port13(fn, v)
    return None if m13 is None else (13, m13)


def circuit_adr_rows(path: Path) -> list:
    out = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        toks = [] if ins == "-" else [parse_tok(x) for x in ins.split(" ")]
        r = circuit_port(fn, circuit_vals(toks))
        if r is None:
            continue
        row, model = r
        old = wave_toks([parse_tok(x) for x in outs.split(" ")])
        if not toks_same(model, old):
            out.append((fn, ins, wire(model), str(row), f"oracle {outs}; ADR 0002 row {row}"))
    return out

# ── relativity (M2 part 1d-1): 1.2.0:src/relativity.rs ─────────────────────────────────────────────────────────
# Each function transcribed in Rust's order on a set of vector operations: Rust's plain FieldVector chains (which must
# reproduce the oracle), or the port's, where FieldVector's magnitude, magnitude_sq, dot and cross take ADR 0002 row
# 18's unbounded chain at a range edge (fv_governed / fv_model, as material's and wave's). The port's model adds row 27.
def rel_exact_gamma(vs, c, mode):
    """ADR 0002 row 30: RN(c/√(c² − Σv²)) (mode 0) or RN(c²/(c² − Σv²)) (mode 1) from the exact difference, or None
    unless |v| < c exactly (src/crmath_gamma.cyr's _bj_cr_lorentz)."""
    if any(x != x or abs(x) >= c for x in vs):
        return None
    d = Fraction(c) ** 2 - sum(Fraction(x) ** 2 for x in vs)
    if d <= 0:
        return None
    q = Fraction(c) ** 2 / d
    return rn_sqrt(q) if mode == 0 else rn_frac(q)


# ── an unbounded-exponent chain with IEEE's signed zeros (M2 part 2d-3d) ──────────────────────────────────────────
# A chain value is a Fraction (nonzero, 53 bits) or the float ±0, so that zeros keep IEEE's signs as kimiya's
# _bj_k_ux_* do: a product's or quotient's zero takes the xor of the signs, x + ±0 = x, two zeros add as IEEE's,
# and an exact cancellation is +0. final=True rounds the operation once into binary64 instead of to 53 bits.
def uz(x):
    return x if x == 0 else Fraction(x)


def _uz_sign(a) -> float:
    return math.copysign(1.0, a) if isinstance(a, float) else (1.0 if a > 0 else -1.0)


def _uz_round(v, final):
    return rn_frac(v) if final else rnd53(v)


def uz_mul(a, b, final=False):
    if isinstance(a, float) or isinstance(b, float):
        return _uz_sign(a) * _uz_sign(b) * 0.0
    return _uz_round(a * b, final)


def uz_div(a, b, final=False):
    if isinstance(a, float):
        return _uz_sign(a) * _uz_sign(b) * 0.0
    return _uz_round(a / b, final)


def uz_add(a, b, final=False):
    if isinstance(a, float) and isinstance(b, float):
        return a + b
    if isinstance(b, float):
        return _uz_round(a, final) if final else a
    if isinstance(a, float):
        return _uz_round(b, final) if final else b
    v = a + b
    return 0.0 if v == 0 else _uz_round(v, final)


def uz_sub(a, b, final=False):
    return uz_add(a, -b, final)


def uz_out(a) -> float:
    """A chain value already rounded into binary64 (a final operation's result) as a float."""
    return a if isinstance(a, float) else float(a)


def uz_cross(a, b, i):
    j, k = (i + 1) % 3, (i + 2) % 3
    return uz_sub(uz_mul(uz(a[j]), uz(b[k])), uz_mul(uz(a[k]), uz(b[j])))


def uz_dot3(a, b):
    return uz_add(uz_add(uz_mul(uz(a[0]), uz(b[0])), uz_mul(uz(a[1]), uz(b[1]))), uz_mul(uz(a[2]), uz(b[2])))


def uz_sumsq(a):
    return uz_dot3(a, a)


def rel_box(xs, lo, hi) -> bool:
    """src/relativity.cyr's _bj_rel_box_n: each value ±0 or of biased exponent in [lo, hi] (NaN and ±∞ fail)."""
    for x in xs:
        if x == 0:
            continue
        if not math.isfinite(x):
            return False
        be = (struct.unpack("<Q", struct.pack("<d", abs(x)))[0] >> 52) & 0x7FF
        if be < lo or be > hi:
            return False
    return True


def rel_band(s) -> bool:
    """src/crmath_vx.cyr's band: |s| in [2^-900, DBL_MAX]."""
    return 2.0 ** -900 <= abs(s) <= DBL_MAX


def rel_dot4(a, b, d):
    """src/relativity.cyr's −a₀b₀ + a₁b₁ + a₂b₂ + a₃b₃ (M2 part 2d-3c): Rust's d in the band, for an exact 0 of exact
    products or a non-finite operand; else each product and sum to 53 bits (rnd53), the last sum rounded once."""
    fs = [-a[0]] + list(a[1:])
    if rel_band(d) or not _fin(*a, *b):
        return d
    if d == 0 and all(vx_exact_p(x, y, x * y) for x, y in zip(fs, b)):
        return d
    F = Fraction
    ps = [rnd53(F(x) * F(y)) for x, y in zip(fs, b)]
    return rn_frac(rnd53(rnd53(ps[0] + ps[1]) + ps[2]) + ps[3])


def rel_ff_row(r, u, q, sv):
    """One row of the port's four-force, q·(r₀u₀ + r₁u₁ + r₂u₂ + r₃u₃) (M2 part 2d-3c), given Rust's sum sv."""
    k = q * sv
    if rel_band(sv) or not _fin(*r, *u, q):
        return k
    if sv == 0 and all(vx_exact_p(x, y, x * y) for x, y in zip(r, u)):
        return k
    F = Fraction
    ps = [rnd53(F(x) * F(y)) for x, y in zip(r, u)]
    S = rnd53(rnd53(rnd53(ps[0] + ps[1]) + ps[2]) + ps[3])
    if S == 0:
        return q * 0.0
    if q == 0:
        return q * (1.0 if S > 0 else -1.0)
    return rn_frac(F(q) * S)


def rel_boost_edge(g, sp, pv, qv, d, C):
    """src/relativity.cyr's _bj_rel_boost_edge: γ(p − β·q) with β = v/c (M2 part 2d-3c)."""
    r = g * d
    if not _fin(pv, qv):
        return r
    b = fdiv(sp, C)
    if (abs(b) > VX_MN or sp == 0) and (vx_exact_p(b, qv, b * qv) or rel_band(d)):
        return r
    F = Fraction
    D = rnd53(F(pv) - rnd53(rnd53(F(sp) / F(C)) * F(qv)))
    return g * 0.0 if D == 0 else rn_frac(F(g) * D)


def rel_ops(port: bool, gamma=None, r13=None, r17=None):
    def gov(fn, args, plain):
        if port and all(math.isfinite(x) for x in args) and fv_governed(fn, args) == 18:
            return [b for _k, b in fv_model(fn, args)]
        return plain

    def mag(a):
        return gov("FieldVector::magnitude", list(a), [fsqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2])])[0]

    def mag_sq(a):
        return gov("FieldVector::magnitude_sq", list(a), [a[0] * a[0] + a[1] * a[1] + a[2] * a[2]])[0]

    def dot(a, b):
        return gov("FieldVector::dot", list(a) + list(b), [a[0] * b[0] + a[1] * b[1] + a[2] * b[2]])[0]

    def cross(a, b):
        plain = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
        return gov("FieldVector::cross", list(a) + list(b), plain)

    return {"mag": mag, "mag_sq": mag_sq, "dot": dot, "cross": cross, "port": port, "ux": port,
            "gamma": port if gamma is None else gamma, "r13": port if r13 is None else r13,
            "r17": port if r17 is None else r17}


def rel_r_below(a, b, r_mag, O) -> bool:
    """The Singularity test |a − b| < 10^-30: exact on the inputs (Σ (aᵢ − bᵢ)² < 10^-60, row 17's rule) for the port,
    Rust's r_mag < 1e-30 otherwise or for a non-finite input."""
    if O["r17"] and _fin(*a, *b):
        return sum((Fraction(a[i]) - Fraction(b[i])) ** 2 for i in range(3)) < E30 * E30
    return r_mag < 1e-30


# Row 13 (M2 part 2b-4, the user's "round once" decision of 2026-11-12): relativity.rs's products and quotients of
# inputs and constants, correctly rounded where the operands are finite (exact values; c³ of c's double, 4π and 6·π on
# Rust's π); the dual tensor's components are F's own (a non-finite one keeps Rust's chain).
REL13_FNS = ("EmTensor::dual", "relativity::retarded_scalar_potential", "relativity::retarded_vector_potential",
             "relativity::larmor_power")


def rel_dual13(c, rust):
    """The port's dual: Rust's tensor with each component whose source in F is finite replaced by ±that source."""
    out = [b for _k, b in rust]
    for k, src, s in ((1, 14, -1), (2, 7, -1), (3, 9, -1), (4, 14, 1), (8, 7, 1), (12, 9, 1), (6, 12, 1),
                      (7, 8, -1), (9, 12, -1), (11, 4, 1), (13, 8, 1), (14, 4, -1)):
        if math.isfinite(c[src]):
            out[k] = -c[src] if s < 0 else c[src]
    return [("f", x) for x in out]


def rel_consts(root: Path) -> dict:
    c = golden_consts(root)
    C, C2 = c["field::SPEED_OF_LIGHT"], c["field::SPEED_OF_LIGHT_SQ"]
    return {"C": C, "C2": C2, "C3": C * C2, "EPS0": c["field::EPSILON_0"], "MU0": c["field::MU_0"]}


def rel_from_fields(e, b, K):
    C = K["C"]
    ex, ey, ez = fdiv(e[0], C), fdiv(e[1], C), fdiv(e[2], C)
    return [0.0, -ex, -ey, -ez, ex, 0.0, -b[2], b[1], ey, b[2], 0.0, -b[0], ez, -b[1], b[0], 0.0]


def rel_gamma(speed, K, exact=False):
    if exact:
        g = rel_exact_gamma([speed], K["C"], 0)
        if g is None:
            return ip_err(f"speed ({rust_display(speed)} m/s) must be less than c"), None
        return None, g
    beta_sq = fdiv(speed * speed, K["C2"])
    if math.isnan(beta_sq) or beta_sq >= 1.0:
        return ip_err(f"speed ({rust_display(speed)} m/s) must be less than c"), None
    return None, fdiv(1.0, fsqrt(1.0 - beta_sq))


def rel_lw_e(v, O, K):
    """relativity.rs's lienard_wiechert_e transcribed on the vector operations O, and whether the port kept Rust's chain
    inside its box (its zeros exact there): (outputs, box)."""
    C, EPS0 = K["C"], K["EPS0"]
    q, r, bv, bd = v[0], v[1:4], v[4:7], v[7:10]
    r_mag = O["mag"](r)
    if O["port"] and math.isnan(r_mag):
        return ip_err("R vector must not contain NaN"), False
    if O["port"] and not _fin(*r):
        return ip_err("R vector must be finite"), False     # row 27 amended (M2 part 2d-3e)
    if rel_r_below(r, [0.0, 0.0, 0.0], r_mag, O):
        return SINGULAR, False
    if O["gamma"]:
        g2 = rel_exact_gamma(bv, 1.0, 1)
        if g2 is None:
            return ip_err("β must be < 1"), False
    else:
        b_sq = O["mag_sq"](bv)
        if math.isnan(b_sq) or b_sq >= 1.0:
            return ip_err("β must be < 1"), False
        g2 = fdiv(1.0, 1.0 - b_sq)
    inv = fdiv(1.0, r_mag)
    n = [x * inv for x in r]
    if O["r17"] and _fin(*r):
        if lw_below(r, bv):              # row 17 (M2 part 2c-4): κ < 10^-30 exactly, κ rounded once
            return dz_err("Liénard-Wiechert denominator (1 − n̂⋅β) is zero"), False
        kappa = rn_lw(r, bv, 1)
    else:
        kappa = 1.0 - O["dot"](n, bv)
        if abs(kappa) < 1e-30:
            return dz_err("Liénard-Wiechert denominator (1 − n̂⋅β) is zero"), False
    k3 = kappa * kappa * kappa
    pre = fdiv(q, 4.0 * PI * EPS0)
    nmb = [n[i] - bv[i] for i in range(3)]
    if O["r17"] and _fin(*r):                # row 17 (M2 part 2d-1): n̂ − β rounded once, part by part
        nmb = [rn_nb(r, bv, i) if r[i] != 0.0 else nmb[i] for i in range(3)]
    fv = fdiv(pre, g2 * k3 * r_mag * r_mag)
    vt = [x * fv for x in nmb]
    co = O["cross"](n, O["cross"](nmb, bd))
    fa = fdiv(pre, k3 * r_mag * C)
    at = [x * fa for x in co]
    box = ((q == 0 or 2.0 ** -100 <= abs(q) < 2.0 ** 201) and g2 < 2.0 ** 100 and rel_box(r + bd, 923, 1223)
           and rel_box(nmb, 923, 2046))
    if O["ux"] and not box and _fin(q, *bd):
        # Row 18's rule (M2 part 2d-3f): outside the box the whole tail to 53 bits, each part's sum rounded once.
        M = rnd53_sqrt(uz_sumsq(r))
        iv = uz_div(Fraction(1), M)
        nn = [uz_mul(uz(x), iv) for x in r]
        K = uz(kappa)
        k3u = uz_mul(uz_mul(K, K), K)
        pr = uz_div(uz(q), uz(4.0 * PI * EPS0))
        fvu = uz_div(pr, uz_mul(uz_mul(uz_mul(uz(g2), k3u), M), M))
        fau = uz_div(pr, uz_mul(uz_mul(k3u, M), uz(C)))
        inner = [uz_cross(nmb, bd, i) for i in range(3)]
        out = []
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            o = uz_sub(uz_mul(nn[j], inner[k]), uz_mul(nn[k], inner[j]))
            out.append(uz_out(uz_add(uz_mul(uz(nmb[i]), fvu), uz_mul(o, fau), True)))
        return ok3(out), False
    return ok3([vt[i] + at[i] for i in range(3)]), box


def rel_rust(fn, v, O, K):
    """relativity.rs transcribed on the vector operations O; None for another name."""
    C, C2, EPS0, MU0 = K["C"], K["C2"], K["EPS0"], K["MU0"]
    if fn == "relativity::lorentz_factor":
        e, g = rel_gamma(v[0], K, O["gamma"])
        return e or okf(g)
    if fn == "relativity::beta":
        return okf(fdiv(v[0], C))
    if fn == "EmTensor::from_fields":
        return [("f", x) for x in rel_from_fields(v[0:3], v[3:6], K)]
    if fn.startswith("EmTensor::"):
        c = v[0:16]
        ef = [c[4] * C, c[8] * C, c[12] * C]
        bf = [c[14], c[7], c[9]]
        if fn == "EmTensor::electric_field":
            return ok3(ef)
        if fn == "EmTensor::magnetic_field":
            return ok3(bf)
        F = Fraction
        fin = _fin(c[4], c[8], c[12], *bf)
        if fn == "EmTensor::first_invariant":
            d = O["mag_sq"](bf) - fdiv(O["mag_sq"](ef), C2)
            if O["ux"] and fin and not rel_band(d):
                # Row 18's rule (M2 part 2d-3c): E = c·F, E², B², E²/c² and the difference to 53 bits, 2D rounded once.
                E = [rnd53(F(x) * F(C)) for x in (c[4], c[8], c[12])]
                e2 = rnd53(rnd53(rnd53(E[0] ** 2) + rnd53(E[1] ** 2)) + rnd53(E[2] ** 2))
                b2 = rnd53(rnd53(rnd53(F(bf[0]) ** 2) + rnd53(F(bf[1]) ** 2)) + rnd53(F(bf[2]) ** 2))
                return okf(rn_frac(2 * rnd53(b2 - rnd53(e2 / F(C2)))))
            return okf(2.0 * d)
        if fn == "EmTensor::second_invariant":
            d = O["dot"](ef, bf)
            exact = all(vx_exact_p(x, C, x * C) for x in (c[4], c[8], c[12]))
            if O["ux"] and fin and not (VX_MN < abs(d) <= DBL_MAX and exact):
                # Row 18's rule: E = c·F, E⋅B to 53 bits, −E⋅B/c rounded once.
                E = [rnd53(F(x) * F(C)) for x in (c[4], c[8], c[12])]
                ps = [rnd53(E[k] * F(bf[k])) for k in range(3)]
                S = rnd53(rnd53(ps[0] + ps[1]) + ps[2])
                if S == 0:
                    # an exact 0: IEEE's signs where every product is 0, else a cancellation's +0
                    return okf(fdiv(-d, C)) if all(x == 0 for x in ps) else okf(-0.0)
                return okf(rn_frac(-S / F(C)))
            return okf(fdiv(-d, C))
        if fn == "EmTensor::dual":
            inv = -fdiv(1.0, C)
            rust = [("f", x) for x in rel_from_fields([x * C for x in bf], [x * inv for x in ef], K)]
            return rel_dual13(c, rust) if O["r13"] else rust
        if fn == "EmTensor::four_force":
            q, u = v[16], v[17:21]
            ul = [u[0], -u[1], -u[2], -u[3]]
            out = []
            for i in range(4):
                r = c[4 * i:4 * i + 4]
                sv = r[0] * ul[0] + r[1] * ul[1] + r[2] * ul[2] + r[3] * ul[3]
                out.append(("f", rel_ff_row(r, ul, q, sv) if O["ux"] else q * sv))
            return out
        return None
    if fn == "relativity::lorentz_transform_fields":
        e, b, w = v[0:3], v[3:6], v[6:9]
        if O["gamma"]:
            g = rel_exact_gamma(w, C, 0)
            if g is None:
                return ip_err("boost velocity must be less than c")
        else:
            v_sq = O["mag_sq"](w)
            if math.isnan(v_sq) or v_sq >= C2:
                return ip_err("boost velocity must be less than c")
            g = fdiv(1.0, fsqrt(1.0 - fdiv(v_sq, C2)))
        k = fdiv(g * g, (g + 1.0) * C2)
        vxb = O["cross"](w, b)
        ke = k * O["dot"](w, e)
        ep = [(e[i] + vxb[i]) * g - w[i] * ke for i in range(3)]
        vxe = O["cross"](w, e)
        inv = fdiv(1.0, C2)
        kb = k * O["dot"](w, b)
        bp = [(b[i] - vxe[i] * inv) * g - w[i] * kb for i in range(3)]
        if O["ux"] and not (rel_box(e + b + w, 723, 1923) and g < 2.0 ** 27) and _fin(*e, *b, *w):
            # Row 18's rule (M2 part 2d-3d): outside the box every step to 53 bits, each output's difference once.
            G = uz(g)
            kk = uz_div(uz_mul(G, G), uz_mul(uz_add(G, Fraction(1)), uz(C2)))
            ke2, kb2, iv = uz_mul(kk, uz_dot3(w, e)), uz_mul(kk, uz_dot3(w, b)), uz(inv)
            ep = [uz_out(uz_sub(uz_mul(uz_add(uz(e[i]), uz_cross(w, b, i)), G), uz_mul(uz(w[i]), ke2), True))
                  for i in range(3)]
            bp = [uz_out(uz_sub(uz_mul(uz_sub(uz(b[i]), uz_mul(uz_cross(w, e, i), iv)), G), uz_mul(uz(w[i]), kb2),
                                True)) for i in range(3)]
        return ok3(ep) + ok3(bp)
    if fn == "relativity::lorentz_transform_x":
        e, b, s = v[0:3], v[3:6], v[6]
        err, g = rel_gamma(s, K, O["gamma"])
        if err:
            return err
        ep = [e[0], g * (e[1] - s * b[2]), g * (e[2] + s * b[1])]
        bp = [b[0], g * (b[1] + fdiv(s * e[2], C2)), g * (b[2] - fdiv(s * e[1], C2))]
        if O["ux"] and not rel_box(e + b + [s], 723, 1923) and _fin(*e, *b):
            G, S, c2 = uz(g), uz(s), uz(C2)
            ep = [e[0], uz_out(uz_mul(G, uz_sub(uz(e[1]), uz_mul(S, uz(b[2]))), True)),
                  uz_out(uz_mul(G, uz_add(uz(e[2]), uz_mul(S, uz(b[1]))), True))]
            bp = [b[0], uz_out(uz_mul(G, uz_add(uz(b[1]), uz_div(uz_mul(S, uz(e[2])), c2)), True)),
                  uz_out(uz_mul(G, uz_sub(uz(b[2]), uz_div(uz_mul(S, uz(e[1])), c2)), True))]
        return ok3(ep) + ok3(bp)
    if fn == "FourVector::new":
        return [("f", x) for x in v[0:4]]
    if fn == "FourVector::from_time_position":
        return [("f", C * v[0]), ("f", v[1]), ("f", v[2]), ("f", v[3])]
    if fn == "FourVector::dot":
        a, b = v[0:4], v[4:8]
        d = -a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
        return okf(rel_dot4(a, b, d) if O["ux"] else d)
    if fn == "FourVector::interval_sq":
        a = v[0:4]
        d = -a[0] * a[0] + a[1] * a[1] + a[2] * a[2] + a[3] * a[3]
        return okf(rel_dot4(a, a, d) if O["ux"] else d)
    if fn == "FourVector::spatial_magnitude":
        a = v[0:4]
        return okf(O["mag"](a[1:4]) if O["ux"] else fsqrt(a[1] * a[1] + a[2] * a[2] + a[3] * a[3]))
    if fn == "FourVector::boost_x":
        a, s = v[0:4], v[4]
        err, g = rel_gamma(s, K, O["gamma"])
        if err:
            return err
        bv = fdiv(s, C)
        d1, d2 = a[0] - bv * a[1], a[1] - bv * a[0]
        t2, x2 = g * d1, g * d2
        if O["ux"] and not (abs(bv) > VX_MN and rel_band(d1) and rel_band(d2)):
            t2, x2 = rel_boost_edge(g, s, a[0], a[1], d1, C), rel_boost_edge(g, s, a[1], a[0], d2, C)
        return [("f", t2), ("f", x2), ("f", a[2]), ("f", a[3])]
    if fn == "relativity::retarded_scalar_potential":
        q, d = v
        e = radial_check(d)
        if e:
            return e
        if O["r13"] and _fin(q, d):
            return okf(rn_mono([q], [4.0 * PI, EPS0, d]))
        return okf(fdiv(q, 4.0 * PI * EPS0 * d))
    if fn == "relativity::retarded_vector_potential":
        q, w, d = v[0], v[1:4], v[4]
        e = radial_check(d)
        if e:
            return e
        k = fdiv(MU0 * q, 4.0 * PI * d)
        if O["r13"] and _fin(q, d):
            return ok3([rn_mono([MU0, q, x], [4.0 * PI, d]) if math.isfinite(x) else x * k for x in w])
        return ok3([x * k for x in w])
    if fn in ("relativity::lienard_wiechert_scalar_potential", "relativity::lienard_wiechert_vector_potential"):
        q, r, bv = v[0], v[1:4], v[4:7]
        r_mag = O["mag"](r)
        if math.isnan(r_mag):
            return ip_err("R vector must not contain NaN")
        if O["port"] and not _fin(*r):
            return ip_err("R vector must be finite")    # row 27 amended (M2 part 2d-3e, the user's answer)
        if rel_r_below(r, [0.0, 0.0, 0.0], r_mag, O):
            return SINGULAR
        if O["gamma"]:
            if rel_exact_gamma(bv, 1.0, 1) is None:
                return ip_err("β must be < 1")
        else:
            b_sq = O["mag_sq"](bv)
            if math.isnan(b_sq) or b_sq >= 1.0:
                return ip_err("β must be < 1")
        if O["r17"] and _fin(*r):
            r_eff = rn_lw(r, bv, 0)          # row 17 (M2 part 2c-4): R_eff from the exact S and P, rounded once
        else:
            r_eff = r_mag - O["dot"](r, bv)
        if fn.endswith("scalar_potential"):
            if O["ux"] and r_eff > DBL_MAX and math.isfinite(q):
                # Row 18's rule (M2 part 2d-3e): R_eff past DBL_MAX to 53 bits, 4πε₀R_eff too, the quotient once.
                d = uz_mul(uz(4.0 * PI * EPS0), rnd53_lw(r, bv))
                return okf(uz_out(uz_div(uz(q), d, True)))
            return okf(fdiv(q, 4.0 * PI * EPS0 * r_eff))
        mq = MU0 * q
        num = mq * C
        k = fdiv(num, 4.0 * PI * r_eff)
        plain = r_eff <= DBL_MAX and (q == 0 or (abs(mq) > VX_MN and VX_MN < abs(num) <= DBL_MAX
                                                 and VX_MN < abs(k) <= DBL_MAX))
        if O["ux"] and not plain and math.isfinite(q) and r_eff > 0:   # (R_eff ≥ 2^-367 in the port)
            reff = uz(r_eff) if r_eff <= DBL_MAX else rnd53_lw(r, bv)
            kk = uz_div(uz_mul(uz_mul(uz(MU0), uz(q)), uz(C)), uz_mul(uz(4.0 * PI), reff))
            return ok3([uz_out(uz_mul(uz(x), kk, True)) for x in bv])
        return ok3([x * k for x in bv])
    if fn == "relativity::lienard_wiechert_e":
        return rel_lw_e(v, O, K)[0]
    if fn == "relativity::lienard_wiechert_b":
        n, e = v[0:3], v[3:6]
        cr = O["cross"](n, e)
        inv = fdiv(1.0, C)
        if O["ux"] and _fin(*n, *e):
            # Row 18 (M2 part 2d-3h): a cross component that is normal or ±0 is its 53-bit value, so B's product
            # rounds once; one past DBL_MAX or subnormal takes the cross's 53-bit value (uz_cross), times 1/c, rounded
            # once.
            out = []
            for i in range(3):
                x = cr[i]
                if x == 0 or (math.isfinite(x) and abs(x) >= MIN_NORMAL):
                    out.append(x * inv)
                else:
                    out.append(uz_out(uz_mul(uz_cross(n, e, i), uz(inv), True)))
            return ok3(out)
        return ok3([x * inv for x in cr])
    if fn == "relativity::larmor_power":
        q, a = v
        if O["r13"] and _fin(q, a):
            return okf(rn_mono([q, q, a, a], [6.0, PI, EPS0, C, C, C]))
        return okf(fdiv(q * q * a * a, 6.0 * PI * EPS0 * K["C3"]))
    if fn == "relativity::relativistic_larmor_power":
        q, w, a = v[0], v[1:4], v[4:7]
        if O["gamma"]:
            g = rel_exact_gamma(w, C, 0)
            if g is None:
                return ip_err("velocity must be less than c")
        else:
            v_sq = O["mag_sq"](w)
            if math.isnan(v_sq) or v_sq >= C2:
                return ip_err("velocity must be less than c")
            g = fdiv(1.0, fsqrt(1.0 - fdiv(v_sq, C2)))
        g2 = g * g
        g6 = g2 * g2 * g2
        a_sq = O["mag_sq"](a)
        vxa_sq = O["mag_sq"](O["cross"](w, a))
        den = 6.0 * PI * EPS0 * K["C3"]
        pre = fdiv(q * q, den)
        if (O["ux"] and not (rel_box([q], 823, 1423) and rel_box(a, 823, 1503) and rel_box(w, 823, 2046)
                             and g < 2.0 ** 27) and _fin(q, *a)):
            G = uz(g)
            g2u = uz_mul(G, G)
            g6u = uz_mul(uz_mul(g2u, g2u), g2u)
            x = [uz_cross(w, a, i) for i in range(3)]
            x2 = uz_add(uz_add(uz_mul(x[0], x[0]), uz_mul(x[1], x[1])), uz_mul(x[2], x[2]))
            pr = uz_div(uz_mul(uz(q), uz(q)), uz(den))
            dd = uz_sub(uz_sumsq(a), uz_div(x2, uz(C2)))
            return okf(uz_out(uz_mul(uz_mul(pr, g6u), dd, True)))
        return okf(pre * g6 * (a_sq - fdiv(vxa_sq, C2)))
    return None


def validate_relativity(root: Path, path: Path) -> list:
    _header, rows = read_tsv(path)
    K, O = rel_consts(root), rel_ops(False)
    errs = check_platform(_header)
    if errs:
        return errs
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [b for _k, b in ins]
        if fn in ("relativity::solve_retarded_time", "relativity::lienard_wiechert_fields"):
            want = rel_solver_rust(fn, ins, GLIBC_P, O, K)
        else:
            want = rel_rust(fn, v, O, K)
        if want is None:
            errs.append(f"relativity row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks(outs)):
            errs.append(f"relativity row {n}: {fn}{tuple(v)} recorded {wave_toks(outs)}, transcription {want}")
    return errs


# ── relativity's solver (M2 part 1d-2): solve_retarded_time and lienard_wiechert_fields ──────────────────────────
# The trajectories of m_relativity.rs's `trajectory`, by number, on the primitives P (sin and cos for 2 and 4).
def rel_trajectory(tid, p, t, P, C):
    if tid == 0:
        return [p[0], p[1], p[2]], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
    if tid == 1:
        dt = t - p[6]
        return [p[0] + p[3] * dt, p[1] + p[4] * dt, p[2] + p[5] * dt], [p[3], p[4], p[5]], [0.0, 0.0, 0.0]
    if tid == 2:
        r, w = p[0], p[1]
        s, c = P["sin"](w * t), P["cos"](w * t)
        a2 = r * w * w
        return [r * c, r * s, 0.0], [-r * w * s, r * w * c, 0.0], [-a2 * c, -a2 * s, 0.0]
    if tid == 3:
        a = p[0]
        u = fdiv(a * t, C)
        g = fsqrt(1.0 + u * u)
        return [fdiv(C * C, a) * (g - 1.0), 0.0, 0.0], [fdiv(a * t, g), 0.0, 0.0], [fdiv(a, g * g * g), 0.0, 0.0]
    if tid == 4:
        amp, w = p[0], p[1]
        s, c = P["sin"](w * t), P["cos"](w * t)
        return [0.0, 0.0, amp * s], [0.0, 0.0, amp * w * c], [0.0, 0.0, -(amp * w * w) * s]
    return [p[0], p[1], p[2]], [0.0, 0.0, 0.0], [p[3], p[4], p[5]]


EPS52 = 2.0 ** -52
MIN_NORMAL = 2.0 ** -1022


def rel_sample_plain(dx, dy, dz, d2, light, dt, vel, mvt, m4, at) -> bool:
    """src/relativity.cyr's _bj_rel_sample_edge test (_bj_rel_sample's inline test is a case of it): whether the
    light-cone sample's Rust chain is the unbounded one."""
    if not _fin(dx, dy, dz):
        return False
    if not 2.0 ** -900 <= d2 <= DBL_MAX and not (dx == 0 and dy == 0 and dz == 0):
        return False
    if not (light <= DBL_MAX and (light > VX_MN or dt == 0)):
        return False
    if d2 > 0:
        ps = [dx * vel[0], dy * vel[1], dz * vel[2]]
        rv = ps[0] + ps[1] + ps[2]
        if not 2.0 ** -900 <= abs(rv) <= DBL_MAX:
            if rv != 0 or not all(vx_exact_p(a, b, a * b) for a, b in zip((dx, dy, dz), vel)):
                return False
    if not mvt <= DBL_MAX:
        return False
    if m4 >= 2.0 ** -900:
        return True
    return m4 == 0 and (at == 0 or max(abs(x) for x in vel) == 0)


def rel_sample_ux(obs, t, tau, pos, vel, C):
    """src/relativity.cyr's _bj_rel_sample_ux (M2 part 2d-3g): the light-cone sample with an unbounded exponent."""
    t_r = t - tau
    dt = t - t_r
    d = [uz_sub(uz(o), uz(p)) for o, p in zip(obs, pos)]
    s2 = uz_add(uz_add(uz_mul(d[0], d[0]), uz_mul(d[1], d[1])), uz_mul(d[2], d[2]))
    m = 0.0 if isinstance(s2, float) else rnd53_sqrt(s2)
    lt = uz_mul(uz(C), uz(dt))
    gg = uz_sub(m, lt)
    g = uz_out(uz_sub(m, lt, True))
    if isinstance(m, float):
        dg = -C
    else:
        rv = uz_add(uz_add(uz_mul(d[0], uz(vel[0])), uz_mul(d[1], uz(vel[1]))), uz_mul(d[2], uz(vel[2])))
        dg = uz_out(uz_sub(uz_div(rv, m), uz(C), True))

    def mabs(xs):
        return max(abs(x) for x in xs)
    cands = [m, lt, uz(mabs(obs)), uz(mabs(pos)), uz_mul(uz(mabs(vel)), uz(abs(t_r)))]
    mx = max(cands, key=lambda z: Fraction(0) if isinstance(z, float) else z)
    noise = uz_out(uz_mul(Fraction(1, 2 ** 51), mx, True)) if not isinstance(mx, float) else 0.0
    return {"tau": tau, "g": g, "G": gg, "dg": dg, "noise": noise}


def _gval(z):
    return Fraction(0) if isinstance(z, float) else z


BRACKET_ERR = ip_err("retarded time solver could not bracket the light-cone root (is the trajectory faster than light?)")


def rel_solve(obs, t, traj, max_it, C, port=False):
    """solve_retarded_time transcribed: ("ok", t_r) or ("err", tokens). traj(t) -> (pos, vel). port: a non-finite state
    met while the bracket expands reports the bracket error (ADR 0002 row 31, the user's answer of 2026-11-13), and
    (row 18's rule, M2 part 2d-3g) the light-cone sample runs with an unbounded exponent outside its guard, every
    decision on g taken on its 53-bit value G (τ₀ = G/c, the comparisons, the Newton point and step)."""
    vmax, vmin = (ieee_max, ieee_min) if port else (rust_max, rust_min)   # row 47
    if not (math.isfinite(t) and all(math.isfinite(c) for c in obs)):
        return "err", ip_err("observer position and time must be finite, got [" + ", ".join(rust_debug(c) for c in obs)
                             + f"] at t = {rust_display(t)}")

    def ev(tau):
        t_r = t - tau
        pos, vel = traj(t_r)
        if not all(math.isfinite(c) for c in pos + vel):
            return None, ip_err(f"trajectory returned a non-finite state at t = {rust_display(t_r)}")
        dx, dy, dz = obs[0] - pos[0], obs[1] - pos[1], obs[2] - pos[2]
        d2 = dx * dx + dy * dy + dz * dz
        dist = fsqrt(d2)
        dt = t - t_r
        light = C * dt
        dg = fdiv(dx * vel[0] + dy * vel[1] + dz * vel[2], dist) - C if dist > 0.0 else -C

        def mabs(v):
            return vmax(vmax(abs(v[0]), abs(v[1])), abs(v[2]))
        mvt = mabs(vel) * abs(t_r)
        m4 = vmax(vmax(vmax(vmax(dist, light), mabs(obs)), mabs(pos)), mvt)
        noise = 2.0 * EPS52 * m4
        g = dist - light
        if port and not rel_sample_plain(dx, dy, dz, d2, light, dt, vel, mvt, m4, abs(t_r)):
            return rel_sample_ux(obs, t, tau, pos, vel, C), None
        return {"tau": tau, "g": g, "G": uz(g) if port else None, "dg": dg, "noise": noise}, None

    def tol(tau):
        return 4.0 * EPS52 * vmax(abs(t), tau)

    def sign(s):
        z = _gval(s["G"]) if port else s["g"]
        return (z > 0) - (z < 0)

    def abs_lt(a, b):
        return abs(_gval(a["G"])) < abs(_gval(b["G"])) if port else abs(a["g"]) < abs(b["g"])

    def le_noise(s):
        return abs(_gval(s["G"])) <= Fraction(s["noise"]) if port else abs(s["g"]) <= s["noise"]

    def newton_pt(s):
        """(τ − g/dg, |g/dg|): Rust's doubles, or (port) g/dg to 53 bits and each rounded once."""
        if not port:
            gd = fdiv(s["g"], s["dg"])
            return s["tau"] - gd, abs(gd)
        q = uz_div(s["G"], uz(s["dg"]))
        return uz_out(uz_sub(uz(s["tau"]), q, True)), abs(uz_out(uz_mul(q, Fraction(1), True)))

    def g2_le(s, last_step):
        if not port:
            return abs(2.0 * s["g"]) <= abs(last_step * s["dg"])
        return abs(2 * _gval(s["G"])) <= abs(_gval(uz_mul(uz(last_step), uz(s["dg"]))))

    s0, e = ev(0.0)
    if e:
        return "err", e
    if sign(s0) == 0:
        return "ok", t
    lo = s0
    tau0 = uz_out(uz_div(s0["G"], uz(C), True)) if port else fdiv(s0["g"], C)
    hi, e = ev(vmax(tau0, MIN_NORMAL))
    if e:
        return "err", e
    expansions = 0
    while sign(hi) > 0:
        nxt = 2.0 * hi["tau"]
        if expansions >= 2100 or not math.isfinite(nxt):
            return "err", BRACKET_ERR
        lo = hi
        hi, e = ev(nxt)
        if e:
            return "err", BRACKET_ERR if port else e
        expansions += 1
    cur = lo if abs_lt(lo, hi) else hi
    last_step = hi["tau"] - lo["tau"]
    it = 0
    while True:
        if sign(cur) == 0:
            conv = cur["tau"]
            break
        if le_noise(cur):
            if cur["dg"] < 0.0:
                conv = vmin(vmax(newton_pt(cur)[0], lo["tau"]), hi["tau"])
            else:
                conv = cur["tau"]
            break
        if it == max_it:
            return "err", ip_err(f"retarded time solver did not converge in {max_it} iterations")
        it += 1
        newton, nstep = newton_pt(cur)
        use_newton = (cur["dg"] < 0.0 and newton >= lo["tau"] and newton <= hi["tau"] and g2_le(cur, last_step))
        if use_newton:
            nxt, step = newton, nstep
        else:
            half = 0.5 * (hi["tau"] - lo["tau"])
            nxt, step = lo["tau"] + half, half
        if step <= tol(nxt) or nxt == cur["tau"]:
            conv = nxt
            break
        last_step = step
        cur, e = ev(nxt)
        if e:
            return "err", e
        if sign(cur) > 0:
            lo = cur
        else:
            hi = cur
    return "ok", t - conv


def rel_solver_rust(fn, ins, P, O, K):
    """A solver or fields row's outputs, on the primitives P and vector operations O."""
    C = K["C"]
    if fn == "relativity::solve_retarded_time":
        tid, obs, t, mx = ins[0][1], [ins[1][1], ins[2][1], ins[3][1]], ins[4][1], ins[5][1]
        ps = [b for _k, b in ins[7:]]
        max_it = mx if mx >= 0 else mx + (1 << 64)
        kind, r = rel_solve(obs, t, lambda tt: rel_trajectory(tid, ps, tt, P, C)[0:2], max_it, C, O["port"])
        return okf(r) if kind == "ok" else r
    q, tid, obs, t = ins[0][1], ins[1][1], [ins[2][1], ins[3][1], ins[4][1]], ins[5][1]
    ps = [b for _k, b in ins[7:]]
    kind, r = rel_solve(obs, t, lambda tt: rel_trajectory(tid, ps, tt, P, C)[0:2], 200, C, O["port"])
    if kind == "err":
        return r
    t_r = r
    pos, vel, acc = rel_trajectory(tid, ps, t_r, P, C)
    if not all(math.isfinite(a) for a in acc):
        return ip_err(f"trajectory returned a non-finite acceleration at t = {rust_display(t_r)}")
    rv = [obs[i] - pos[i] for i in range(3)]
    r_mag = O["mag"](rv)
    if O["port"] and not _fin(*pos):                # row 27, amended 2.0.1 (H26): a non-finite retarded position
        if math.isnan(r_mag):
            return ip_err("R vector must not contain NaN")
        return ip_err("R vector must be finite")
    if rel_r_below(obs, pos, r_mag, O):
        return SINGULAR
    inv = fdiv(1.0, r_mag)
    n = [x * inv for x in rv]
    bv = [fdiv(x, C) for x in vel]
    bd = [fdiv(x, C) for x in acc]
    if O["ux"]:
        # Row 18 (M2 part 2d-3j): Rust's chain where its own values are the unbounded chain's, else every step to 53
        # bits; a non-finite charge keeps Rust's chain (NaN fields where R passes DBL_MAX: ∞ makes n̂ and κ NaN).
        if not math.isfinite(q):
            if not _fin(*rv):
                return ok3([math.nan] * 3) + ok3([math.nan] * 3)
        elif not rel_fields_plain(rv, n, bv, bd, vel, acc, r_mag):
            return rel_fields_edge(q, obs, pos, vel, acc, K)
        else:
            e, box = rel_lw_e([q] + rv + bv + bd, O, K)
            if e[0][0] == "E":
                return e
            if not all((x == 0 and box) or (x != 0 and math.isfinite(x) and abs(x) >= MIN_NORMAL)
                       for _k, x in e):
                return rel_fields_edge(q, obs, pos, vel, acc, K)
            return e + rel_rust("relativity::lienard_wiechert_b", n + [x for _k, x in e], O, K)
    e = rel_rust("relativity::lienard_wiechert_e", [q] + rv + bv + bd, O, K)
    if e[0][0] == "E":
        return e
    ev3 = [b for _k, b in e]
    b = rel_rust("relativity::lienard_wiechert_b", n + ev3, O, K)
    return e + b


def rel_fields_plain(rv, n, bv, bd, vel, acc, r_mag) -> bool:
    """src/relativity.cyr's _bj_rel_fields_plain: R finite, |R| ≤ 2^1022 (1/|R| normal), each part of n̂, β and β̇
    normal or the exact zero of a zero part of R, v or a."""
    if not r_mag <= 2.0 ** 1022:
        return False
    for i in range(3):
        if not abs(rv[i]) <= DBL_MAX:
            return False
        if not abs(n[i]) >= MIN_NORMAL and rv[i] != 0:
            return False
        if not abs(bv[i]) >= MIN_NORMAL and vel[i] != 0:
            return False
        if not abs(bd[i]) >= MIN_NORMAL and acc[i] != 0:
            return False
    return True


def rel_fields_edge(q, obs, pos, vel, acc, K):
    """src/relativity.cyr's _bj_rel_fields_edge, exactly: R, β and β̇ to 53 bits with an unbounded exponent; E's checks
    (|β| < 1, κ < 10^-30) and its κ, n̂ − β and γ² from the exact kernels; E's tail on the uz chain, each part rounded
    once (E's 53-bit values kept); B = n̂ × E/c from n̂'s and E's 53-bit values, rounded once."""
    C, EPS0 = K["C"], K["EPS0"]

    def d53(a, b):
        x = a - b
        return x if x == 0 else rnd53(Fraction(a) - Fraction(b))
    r = [d53(obs[i], pos[i]) for i in range(3)]
    bt = [uz_div(uz(x), uz(C)) for x in vel]
    dt = [uz_div(uz(x), uz(C)) for x in acc]
    g2 = rel_exact_gamma(bt, 1.0, 1)
    if g2 is None:
        return ip_err("β must be < 1")
    rf, bf = [Fraction(x) for x in r], [Fraction(x) for x in bt]
    if lw_below(rf, bf):
        return dz_err("Liénard-Wiechert denominator (1 − n̂⋅β) is zero")
    kappa = rn_lw(rf, bf, 1)
    nmb = []
    for i in range(3):
        if r[i] != 0:
            nmb.append(rn_nb(rf, bf, i))
        elif bt[i] != 0:
            nmb.append(-rn_frac(Fraction(bt[i])))
        else:
            nmb.append(r[i] - bt[i])
    M = rnd53_sqrt(uz_sumsq(r))
    iv = uz_div(Fraction(1), M)
    nn = [uz_mul(uz(x), iv) for x in r]
    ku = uz(kappa)
    k3u = uz_mul(uz_mul(ku, ku), ku)
    pr = uz_div(uz(q), uz(4.0 * PI * EPS0))
    fvu = uz_div(pr, uz_mul(uz_mul(uz_mul(uz(g2), k3u), M), M))
    fau = uz_div(pr, uz_mul(uz_mul(k3u, M), uz(C)))
    inner = [uz_cross(nmb, dt, i) for i in range(3)]
    e53, ed = [], []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        o = uz_sub(uz_mul(nn[j], inner[k]), uz_mul(nn[k], inner[j]))
        tv, ta = uz_mul(uz(nmb[i]), fvu), uz_mul(o, fau)
        e53.append(uz_add(tv, ta))
        ed.append(uz_out(uz_add(tv, ta, True)))
    ic = uz(fdiv(1.0, C))
    bo = [uz_out(uz_mul(uz_cross(nn, e53, i), ic, True)) for i in range(3)]
    return ok3(ed) + ok3(bo)


# ADR 0002 row 27 (M2 part 1d-1, row 20's rule): lienard_wiechert_e refuses a NaN R as its sibling potentials do
# ("R vector must not contain NaN"), where Rust's went on to Ok(NaN). Row 18 through FieldVector's operations.
def relativity_corrections(root: Path, path: Path):
    """The class-C solver rows (the circular orbit and the oscillation) whose outputs change when sin and cos are
    correctly rounded (MPFR), on the port's vector operations (ADR 0002 row 18). A row whose γ² (row 30) changes it is
    an ADR 0002 mapping instead (relativity_adr_rows), and so is one the exact |R| test (row 17) changes."""
    K, O, O18 = rel_consts(root), rel_ops(True), rel_ops(True, gamma=False, r17=False)
    O17 = rel_ops(True, r17=False)

    def fixes(_rows):
        out = []
        for line in path.read_text().splitlines():
            if line.startswith("#"):
                continue
            fn, cls, ins, outs, _note = line.split("\t")
            if cls != "C":
                continue
            toks = [parse_tok(x) for x in ins.split(" ")]
            want = rel_solver_rust(fn, toks, MPFR_P, O, K)
            if not toks_same(want, rel_solver_rust(fn, toks, MPFR_P, O17, K)):
                continue                    # row 17's
            if not toks_same(want, rel_solver_rust(fn, toks, MPFR_P, O18, K)):
                continue                    # row 30's
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if toks_same(want, old):
                continue
            out.append((fn, ins, wire(want), f"oracle {outs}; correctly rounded primitives give {wire(want)}"))
        return out
    return fixes


def relativity_adr_rows(root: Path, path: Path) -> list:
    K, R, P = rel_consts(root), rel_ops(False), rel_ops(True)
    P18 = rel_ops(True, gamma=False, r17=False)
    P17 = rel_ops(True, r17=False)                   # the port without row 17's exact |R| test
    out = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        toks = [] if ins == "-" else [parse_tok(x) for x in ins.split(" ")]
        v = [b for _k, b in toks]
        if fn in ("relativity::solve_retarded_time", "relativity::lienard_wiechert_fields"):
            if _cls == "C":
                # its trajectory's sin and cos: on correctly rounded primitives, a mapping only where γ² (row 30) or
                # the exact |R| test (row 17) changes it; a change from the primitives alone is the corrected
                # oracle's row
                full = rel_solver_rust(fn, toks, MPFR_P, P, K)
                if not toks_same(full, rel_solver_rust(fn, toks, MPFR_P, P17, K)):
                    out.append((fn, ins, wire(full), "17", f"oracle {outs}; ADR 0002 row 17"))
                elif not toks_same(full, rel_solver_rust(fn, toks, MPFR_P, P18, K)):
                    out.append((fn, ins, wire(full), "30", f"oracle {outs}; ADR 0002 row 30"))
                continue
            rust, port = rel_solver_rust(fn, toks, GLIBC_P, R, K), rel_solver_rust(fn, toks, GLIBC_P, P, K)
            r17 = rel_solver_rust(fn, toks, GLIBC_P, P17, K)
            r18 = rel_solver_rust(fn, toks, GLIBC_P, P18, K)
        else:
            rust, port = rel_rust(fn, v, R, K), rel_rust(fn, v, P, K)
            r17, r18 = rel_rust(fn, v, P17, K), rel_rust(fn, v, P18, K)
        if toks_same(rust, port):
            continue
        # 27: the NaN R; 17: the exact |R| test; 13: the round-once functions; 18: the vector operations alone; 30: γ
        # (alone or with the vector operations).
        if (fn in ("relativity::lienard_wiechert_e", "relativity::lienard_wiechert_fields")
                and port[0] == ("E", "InvalidParameter") and port[1][1].endswith("must not contain NaN")
                and rust[0][0] != "E"):
            row = 27
        elif port[0] == ("E", "InvalidParameter") and port[1][1].endswith("R vector must be finite"):
            row = 27                                     # amended (M2 part 2d-3e): an ∞ R refused
        elif (toks_same(port, BRACKET_ERR) and rust[0] == ("E", "InvalidParameter")
              and "trajectory returned a non-finite state" in str(rust[1][1])):
            row = 31                                     # M2 part 2d-3e, the user's answer of 2026-11-13
        elif not toks_same(port, r17):
            row = 17
        elif fn in REL13_FNS:
            row = 13
        elif toks_same(port, r18):
            row = 18
        else:
            row = 30
        out.append((fn, ins, wire(port), str(row), f"oracle {outs}; ADR 0002 row {row}"))
    return out


# ── polarization: 1.2.0:src/polarization.rs (M3 part 1a-1) ──────────────────────────────────────────────────────
# Jones vectors and matrices (hisab's Complex), Stokes vectors and Mueller matrices, transcribed in Rust's order. One
# transcription serves Rust and the port: they share every formula but the retarders, whose port forms are Rust's
# conjugated (Jones) and D·M·D (Mueller), each changed entry the exact negative of Rust's (ADR 0002 row 5, e^{+jωt});
# the port's complex products and |z|² take row 14's unbounded chain at a range edge (src/complex.cyr). M3 part 2a-1
# (ADR 0002 row 33): the port's waveplates are cancellation-free, the Jones form on cos 2θ and sin 2θ, the Mueller
# form's 1 − cos δ as 2·sin²(δ/2) where cos δ > 1/2. M3 part 2d-1a (ADR 0002 row 18): the port's Mueller matrices at
# their range edges, cos 2θ and sin 2θ past DBL_MAX, CS·2·sin²(δ/2) rounded once from the 53-bit square, and every
# four-term sum of `apply` and `compose` with finite inputs as the unbounded chain (pol_dot4); the parity harness
# checks the port's guard against it on every row.
POL_SQRT1_2 = bits_to_f("3fe6a09e667f3bcd")       # std::f64::consts::FRAC_1_SQRT_2
POL_PI_2 = bits_to_f("3ff921fb54442d18")          # FRAC_PI_2
POL_SAFE_MIN = 1e-290
POL_P_GLIBC = dict(GLIBC_P, hypot=LIBM.hypot)
POL_P_MPFR = dict(MPFR_P, hypot=lambda x, y: mpfr_ref.cr2("hypot", x, y))
POL_CONJ = ("JonesMatrix::waveplate", "JonesMatrix::half_wave_plate", "JonesMatrix::quarter_wave_plate")
POL_DMD = ("MuellerMatrix::waveplate", "MuellerMatrix::half_wave_plate", "MuellerMatrix::quarter_wave_plate")
POL_DMD_IDX = (7, 11, 13, 14)          # D·M·D on a retarder: its four S₃-coupling entries
POL_WAVEPLATES = POL_CONJ + POL_DMD


def pol_cos_sin_2t(t, P):
    """cos 2θ and sin 2θ, correctly rounded (ADR 0002 row 33): P's on the exact double 2θ, or MPFR's with an unbounded
    exponent where 2θ passes DBL_MAX (|θ| ≥ 2^1023)."""
    if math.isfinite(t) and abs(t) >= 2.0 ** 1023:
        a = 2 * Fraction(t)
        return float(mpfr_ref.wide("cos", a)), float(mpfr_ref.wide("sin", a))
    return P["cos"](2.0 * t), P["sin"](2.0 * t)


def pol_dot4(xs, ys, ux_chain) -> float:
    """Rust's Σ xs[k]·ys[k] from −0.0, left to right; with ux_chain and every input finite, the unbounded chain: each
    product and partial sum to 53 bits, the last sum rounded once, IEEE's signed zeros throughout (row 18)."""
    if ux_chain and all(math.isfinite(z) for z in list(xs) + list(ys)):
        acc = (Fraction(0), True)
        for x, y in zip(xs[:-1], ys[:-1]):
            acc = ux_add(acc, ux_mul(ux(x), ux(y)))
        return ux_fin(ux_add(acc, ux_mul(ux(xs[-1]), ux(ys[-1])), lambda t: t))
    acc = -0.0
    for x, y in zip(xs, ys):
        acc = acc + x * y
    return acc


def pol_half(t) -> float:
    """Half of an angle given to 53 bits (mpfr_ref.wide's Fraction, or a float ±0 or ±π/2), rounded once."""
    if isinstance(t, float):
        return 0.5 * t
    return rn_frac(t / 2)


def pol_eval(fn, v, P, wp=False, cx14=False, r33=True, r18=True):
    """polarization.rs's outputs for a row on the primitives P; wp=True for the port's retarders (e^{+jωt}), cx14=True
    for the port's complex products and |z|² (row 14 at a range edge), r33=False for the port's retarders without
    row 33's cancellation-free forms, r18=False for the port without row 18's range edges (wp=True only). None for
    another name."""
    e18 = wp and r18

    def c2s2(t):
        if e18:
            return pol_cos_sin_2t(t, P)
        a2 = 2.0 * t
        return P["cos"](a2), P["sin"](a2)

    def mul(a, b):
        w = [a[0], a[1], b[0], b[1]]
        if cx14 and cx_governed("Complex::mul", w) == 14:
            r = cx_model("Complex::mul", w)
            return (r[0], r[1])
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def nsq(a):
        if cx14 and cx_governed("Complex::norm_sq", [a[0], a[1]]) == 14:
            return cx_model("Complex::norm_sq", [a[0], a[1]])[0]
        return a[0] * a[0] + a[1] * a[1]

    def add(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def conj(a):
        return (a[0], -a[1])

    def scale(a, s):
        return (a[0] * s, a[1] * s)

    def fl(xs):
        return [("f", x) for x in xs]

    def jv(x, y):
        return fl([x[0], x[1], y[0], y[1]])

    def jm(m):
        return fl([z for c in m for z in c])

    def vec(w, k=0):
        return (w[k], w[k + 1]), (w[k + 2], w[k + 3])

    def mat(w, k=0):
        return [(w[k + 2 * i], w[k + 2 * i + 1]) for i in range(4)]

    def finite(*zs):
        return all(math.isfinite(t) for z in zs for t in z)

    def ux_cprod(a, x):
        """The parts of a·x with an unbounded exponent, each operation to 53 bits."""
        re = ux_sub(ux_mul(ux(a[0]), ux(x[0])), ux_mul(ux(a[1]), ux(x[1])))
        im = ux_add(ux_mul(ux(a[0]), ux(x[1])), ux_mul(ux(a[1]), ux(x[0])))
        return re, im

    def cdot(a, x, b, y, sub=False):
        """a·x ± b·y: the port's unbounded chain for finite inputs (row 18, M3 part 2d-1b), each part's last sum
        rounded once; else BjComplex's products."""
        if e18 and finite(a, x, b, y):
            p, q = ux_cprod(a, x), ux_cprod(b, y)
            op = ux_sub if sub else ux_add
            return ux_fin(op(p[0], q[0], lambda t: t)), ux_fin(op(p[1], q[1], lambda t: t))
        p, q = mul(a, x), mul(b, y)
        return (p[0] - q[0], p[1] - q[1]) if sub else add(p, q)

    def inten_ux(x, y):
        return ux_add(ux_sumsq(x[0], x[1]), ux_sumsq(y[0], y[1]))

    def inten(x, y):
        if e18 and finite(x, y):
            return ux_fin(ux_add(ux_sumsq(x[0], x[1]), ux_sumsq(y[0], y[1]), lambda t: t))
        return nsq(x) + nsq(y)

    def jerr(x, y):
        """Rust's rescale errors for one vector, or None."""
        if not finite(x, y):
            return ip_err("Jones vector components must be finite")
        if x[0] == 0 and x[1] == 0 and y[0] == 0 and y[1] == 0:
            return dz_err("zero Jones vector has no polarization state")
        return None

    def rescaled(x, y):
        parts = [x[0], x[1], y[0], y[1]]
        if not all(math.isfinite(p) for p in parts):
            return ip_err("Jones vector components must be finite")
        m = 0.0
        for p in parts:
            m = max(m, abs(p))                       # f64::max over finite parts
        if m == 0.0:
            return dz_err("zero Jones vector has no polarization state")
        s = 1.0 / m
        return scale(x, s), scale(y, s)

    def inner(x1, y1, x2, y2):
        return cdot(conj(x1), x2, conj(y1), y2)

    def waveplate(t, d):
        c, s = P["cos"](t), P["sin"](t)
        half = d / 2.0
        cd, sd = P["cos"](half), P["sin"](half)
        diff = c * c - s * s
        if wp and r33:
            c2, s2 = pol_cos_sin_2t(t, P)
            return [(cd, sd * c2), (0.0, sd * s2), (0.0, sd * s2), (cd, (-sd) * c2)]
        if wp:
            return [(cd, sd * diff), (0.0, sd * 2.0 * c * s), (0.0, sd * 2.0 * c * s), (cd, (-sd) * diff)]
        return [(cd, (-sd) * diff), (0.0, (-sd) * 2.0 * c * s), (0.0, (-sd) * 2.0 * c * s), (cd, sd * diff)]

    def diag(a, b, c, d):
        m = [0.0] * 16
        m[0], m[5], m[10], m[15] = a, b, c, d
        return m

    def mwaveplate(t, d):
        c2, s2 = c2s2(t)
        cd, sd = P["cos"](d), P["sin"](d)
        m = diag(1.0, 0.0, 0.0, cd)
        m[5] = c2 * c2 + s2 * s2 * cd
        om = 1.0 - cd
        cs = c2 * s2
        m[6] = m[9] = cs * om
        if wp and r33 and cd > 0.5:
            hs = P["sin"](d / 2.0)
            om = 2.0 * (hs * hs)
            m[6] = m[9] = cs * om
            if e18 and hs != 0 and hs * hs < MIN_NORMAL and cs != 0 and math.isfinite(cs):
                m[6] = m[9] = rn_frac(Fraction(cs) * 2 * rnd53(Fraction(hs) ** 2))
        m[10] = s2 * s2 + c2 * c2 * cd
        if wp:
            m[7], m[11], m[13], m[14] = s2 * sd, (-c2) * sd, (-s2) * sd, c2 * sd
        else:
            m[7], m[11], m[13], m[14] = (-s2) * sd, c2 * sd, s2 * sd, (-c2) * sd
        return m

    s = POL_SQRT1_2
    named = {"JonesVector::horizontal": [1.0, 0.0, 0.0, 0.0], "JonesVector::default": [1.0, 0.0, 0.0, 0.0],
             "JonesVector::vertical": [0.0, 0.0, 1.0, 0.0], "JonesVector::diagonal": [s, 0.0, s, 0.0],
             "JonesVector::anti_diagonal": [s, 0.0, -s, 0.0], "JonesVector::right_circular": [s, 0.0, 0.0, -s],
             "JonesVector::left_circular": [s, 0.0, 0.0, s],
             "JonesMatrix::identity": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
             "JonesMatrix::horizontal_polarizer": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
             "JonesMatrix::vertical_polarizer": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
             "StokesVector::default": [0.0, 0.0, 0.0, 0.0]}
    if fn in named:
        return fl(named[fn])
    if fn == "JonesVector::linear":
        return fl([P["cos"](v[0]), 0.0, P["sin"](v[0]), 0.0])
    if fn in ("JonesVector::new", "JonesMatrix::new", "StokesVector::new", "MuellerMatrix::new"):
        return fl(v)
    if fn == "JonesVector::intensity":
        return fl([inten(*vec(v))])
    if fn == "JonesVector::normalized" and e18:
        x, y = vec(v)                                  # the first branch with an unbounded exponent (row 18)
        err = jerr(x, y)
        if err is not None:
            return err
        k = rnd53(1 / rnd53_sqrt(inten_ux(x, y)[0]))
        return fl([ux_fin(ux_mul(ux(t), (k, False), lambda u: u)) for t in v[:4]])
    if fn == "JonesVector::overlap" and e18:
        x1, y1 = vec(v)
        x2, y2 = vec(v, 4)
        for x, y in ((x1, y1), (x2, y2)):
            err = jerr(x, y)
            if err is not None:
                return err
        den = ux_mul(inten_ux(x1, y1), inten_ux(x2, y2))
        p, q = ux_cprod(conj(x1), x2), ux_cprod(conj(y1), y2)
        wr, wi = ux_add(p[0], q[0]), ux_add(p[1], q[1])
        n = ux_add(ux_mul(wr, wr), ux_mul(wi, wi))
        return okf(ux_fin(ux_div(n, den, lambda t: t)))
    if fn == "JonesVector::normalized":
        x, y = vec(v)
        i = inten(x, y)
        if not (math.isfinite(i) and i >= POL_SAFE_MIN):
            r = rescaled(x, y)
            if isinstance(r, list):
                return r
            x, y = r
        k = 1.0 / fsqrt(inten(x, y))
        return jv(scale(x, k), scale(y, k))
    if fn == "JonesVector::inner":
        x1, y1 = vec(v)
        x2, y2 = vec(v, 4)
        return fl(list(inner(x1, y1, x2, y2)))
    if fn == "JonesVector::overlap":
        x1, y1 = vec(v)
        x2, y2 = vec(v, 4)
        den = inten(x1, y1) * inten(x2, y2)
        if math.isfinite(den) and den >= POL_SAFE_MIN:
            return okf(fdiv(nsq(inner(x1, y1, x2, y2)), den))
        a = rescaled(x1, y1)
        if isinstance(a, list):
            return a
        b = rescaled(x2, y2)
        if isinstance(b, list):
            return b
        return okf(fdiv(nsq(inner(a[0], a[1], b[0], b[1])), inten(*a) * inten(*b)))
    if fn == "JonesMatrix::linear_polarizer":
        c, s2 = P["cos"](v[0]), P["sin"](v[0])
        return jm([(c * c, 0.0), (c * s2, 0.0), (c * s2, 0.0), (s2 * s2, 0.0)])
    if fn == "JonesMatrix::rotator":
        c, s2 = P["cos"](v[0]), P["sin"](v[0])
        return jm([(c, 0.0), (-s2, 0.0), (s2, 0.0), (c, 0.0)])
    if fn == "JonesMatrix::waveplate":
        return jm(waveplate(v[0], v[1]))
    if fn == "JonesMatrix::half_wave_plate":
        return jm(waveplate(v[0], math.pi))
    if fn == "JonesMatrix::quarter_wave_plate":
        return jm(waveplate(v[0], POL_PI_2))
    if fn == "JonesMatrix::apply":
        a, b, c, d = mat(v)
        x, y = vec(v, 8)
        return jv(cdot(a, x, b, y), cdot(c, x, d, y))
    if fn == "JonesMatrix::compose":
        a, b, c, d = mat(v)
        e, f2, g, h = mat(v, 8)
        return jm([cdot(a, e, b, g), cdot(a, f2, b, h), cdot(c, e, d, g), cdot(c, f2, d, h)])
    if fn == "JonesMatrix::determinant":
        a, b, c, d = mat(v)
        return fl(list(cdot(a, d, b, c, sub=True)))
    if fn in ("StokesVector::unpolarized", "StokesVector::horizontal", "StokesVector::vertical",
              "StokesVector::right_circular", "StokesVector::left_circular"):
        i = v[0]
        return fl({"StokesVector::unpolarized": [i, 0.0, 0.0, 0.0], "StokesVector::horizontal": [i, i, 0.0, 0.0],
                   "StokesVector::vertical": [i, -i, 0.0, 0.0], "StokesVector::right_circular": [i, 0.0, 0.0, i],
                   "StokesVector::left_circular": [i, 0.0, 0.0, -i]}[fn])
    if fn == "StokesVector::from_jones" and e18 and finite(*vec(v)):
        x, y = vec(v)                                  # row 18 (M3 part 2d-1c): the unbounded chain
        ix, iy = ux_sumsq(x[0], x[1]), ux_sumsq(y[0], y[1])
        re, im = ux_cprod(x, conj(y))
        return fl([ux_fin(ux_add(ix, iy, lambda t: t)), ux_fin(ux_sub(ix, iy, lambda t: t)),
                   ux_fin((2 * re[0], re[1])), ux_fin((2 * im[0], im[1]))])
    if fn == "StokesVector::from_jones":
        x, y = vec(v)
        ix, iy = nsq(x), nsq(y)
        cr = mul(x, conj(y))
        return fl([ix + iy, ix - iy, 2.0 * cr[0], 2.0 * cr[1]])
    if fn == "StokesVector::intensity":
        return fl([v[0]])
    if fn == "StokesVector::degree_of_polarization":
        s0 = v[0]
        if s0 == 0.0:
            return dz_err("cannot compute DOP for zero-intensity light")
        if not (s0 > 0.0 and all(math.isfinite(x) for x in v)):
            return ip_err("Stokes vector must be finite with S₀ > 0, got [" + ", ".join(rust_debug(x) for x in v) + "]")
        if e18:                                        # each hypot to 53 bits, unbounded (row 18, M3 part 2d-1c)
            h = mpfr_ref.wide("hypot", mpfr_ref.wide("hypot", v[1], v[2]), v[3])
            return okf(0.0 if h == 0 else rn_frac(Fraction(h) / Fraction(s0)))
        return okf(fdiv(P["hypot"](P["hypot"](v[1], v[2]), v[3]), s0))
    if fn == "StokesVector::ellipticity_angle" and e18 and finite(v[1:4]):
        q = ux_sumsq(v[1], v[2])                       # √ and atan2 to 53 bits, unbounded; the half rounded once
        lin = rnd53_sqrt(q[0]) if q[0] != 0 else 0.0
        return fl([pol_half(mpfr_ref.wide("atan2", v[3], lin))])
    if fn == "StokesVector::ellipticity_angle":
        return fl([0.5 * P["atan2"](v[3], fsqrt(v[1] * v[1] + v[2] * v[2]))])
    if fn == "StokesVector::orientation_angle" and e18 and finite(v[1:3]):
        return fl([pol_half(mpfr_ref.wide("atan2", v[2], v[1]))])
    if fn == "StokesVector::orientation_angle":
        return fl([0.5 * P["atan2"](v[2], v[1])])
    if fn == "StokesVector::add":
        return fl([v[i] + v[4 + i] for i in range(4)])
    if fn == "MuellerMatrix::identity":
        return fl(diag(1.0, 1.0, 1.0, 1.0))
    if fn == "MuellerMatrix::depolarizer":
        return fl(diag(1.0, 0.0, 0.0, 0.0))
    if fn == "MuellerMatrix::attenuator":
        return fl(diag(v[0], v[0], v[0], v[0]))
    if fn in ("MuellerMatrix::horizontal_polarizer", "MuellerMatrix::vertical_polarizer"):
        m = diag(0.5, 0.5, 0.0, 0.0)
        m[1] = m[4] = 0.5 if fn == "MuellerMatrix::horizontal_polarizer" else -0.5
        return fl(m)
    if fn in ("MuellerMatrix::right_circular_polarizer", "MuellerMatrix::left_circular_polarizer"):
        m = diag(0.5, 0.0, 0.0, 0.5)
        m[3] = m[12] = 0.5 if fn == "MuellerMatrix::right_circular_polarizer" else -0.5
        return fl(m)
    if fn == "MuellerMatrix::linear_polarizer":
        c2, s2 = c2s2(v[0])
        m = diag(0.5, 0.0, 0.0, 0.0)
        hc, hs = 0.5 * c2, 0.5 * s2
        m[1], m[2], m[4], m[5], m[6], m[8], m[9], m[10] = hc, hs, hc, hc * c2, hc * s2, hs, hc * s2, hs * s2
        return fl(m)
    if fn == "MuellerMatrix::rotation":
        c2, s2 = c2s2(v[0])
        m = diag(1.0, c2, c2, 1.0)
        m[6], m[9] = s2, -s2
        return fl(m)
    if fn == "MuellerMatrix::waveplate":
        return fl(mwaveplate(v[0], v[1]))
    if fn == "MuellerMatrix::quarter_wave_plate":
        return fl(mwaveplate(v[0], POL_PI_2))
    if fn == "MuellerMatrix::half_wave_plate":
        return fl(mwaveplate(v[0], math.pi))
    if fn == "MuellerMatrix::apply":                 # Rust's f64 Sum starts from −0.0
        return fl([pol_dot4(v[4 * i:4 * i + 4], v[16:20], e18) for i in range(4)])
    if fn == "MuellerMatrix::compose":
        return fl([pol_dot4(v[4 * i:4 * i + 4], v[16 + j:32:4], e18) for i in range(4) for j in range(4)])
    return None


def pol_harness(fn, v, P, cx14=True, r33=True, r18=True):
    """The parity harness's reading of a row (tests/parity.tcyr's _par_polarization): the port's function on the row's
    numbers, a retarder's output mapped back to the oracle's convention (conjugated, or D·M·D)."""
    out = pol_eval(fn, v, P, wp=True, cx14=cx14, r33=r33, r18=r18)
    if fn in POL_CONJ:
        return [(k, -x if i % 2 == 1 else x) for i, (k, x) in enumerate(out)]
    if fn in POL_DMD:
        return [(k, -x if i in POL_DMD_IDX else x) for i, (k, x) in enumerate(out)]
    return out


def pol_lines(path: Path):
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, cls, ins, outs, _note = line.split("\t")
        toks = [] if ins == "-" else [parse_tok(x) for x in ins.split(" ")]
        yield fn, cls, ins, outs, [b for _k, b in toks]


def validate_polarization(path: Path) -> list:
    """polarization.rs transcribed (pol_eval, Rust's forms) on glibc's primitives, against every row."""
    errs = []
    for n, (fn, _cls, _ins, outs, v) in enumerate(pol_lines(path), 1):
        want = pol_eval(fn, v, POL_P_GLIBC)
        if want is None:
            errs.append(f"polarization row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            errs.append(f"polarization row {n}: {fn}{tuple(v)} -> {wire(want)}, oracle {outs}")
    return errs


def polarization_corrections(path: Path):
    """The class-C polarization rows whose outputs change when cos, sin, atan2 and hypot are correctly rounded, but
    those an ADR 0002 mapping holds (polarization_adr_rows: a row is in one file or the other, never both)."""
    def fixes(_rows):
        out = []
        for fn, cls, ins, outs, v in pol_lines(path):
            if cls != "C":
                continue
            want = pol_eval(fn, v, POL_P_MPFR)
            if not toks_same(pol_harness(fn, v, POL_P_MPFR), want):
                continue                    # an ADR 0002 mapping's (row 33's since M3 part 2a-1)
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if toks_same(want, old):
                continue
            out.append((fn, ins, wire(want), f"oracle {outs}; correctly rounded primitives give {wire(want)}"))
        return out
    return fixes


def polarization_adr_rows(path: Path) -> list:
    """ADR 0002 mappings for polarization.tsv: each row whose harness reading (pol_harness, on the port's correctly
    rounded primitives) differs from Rust's (the corrected oracle for class C). Row 18 where the range edges alone make
    the difference (M3 part 2d-1a), row 33 where the waveplates' cancellation-free forms do (M3 part 2a-1; with them
    goes the edge of their 2·sin²(δ/2)), row 14 where src/complex.cyr's range edges do; row 5 otherwise (the
    retarders' mapping, should one fail to be exact)."""
    out = []
    for fn, cls, ins, outs, v in pol_lines(path):
        P = POL_P_MPFR if cls == "C" else POL_P_GLIBC
        expect = pol_eval(fn, v, P)
        port = pol_harness(fn, v, P)
        if toks_same(port, expect):
            continue
        if toks_same(pol_harness(fn, v, P, r18=False), expect):
            row = 18
        elif fn in POL_WAVEPLATES and toks_same(pol_harness(fn, v, P, r33=False), expect):
            row = 33
        elif toks_same(pol_harness(fn, v, P, cx14=False), expect):
            row = 14
        elif toks_same(pol_harness(fn, v, P, cx14=False, r18=False), expect):
            row = 18                                # row 14's products inside a chain row 18 now rounds once
        else:
            row = 5
        out.append((fn, ins, wire(port), str(row), f"oracle {outs}; ADR 0002 row {row}"))
    return out


# ── scattering: 1.2.0:src/scattering.rs (M3 part 1b-1) ──────────────────────────────────────────────────────────
# Mie (Bohren & Huffman's recurrences) and Rayleigh, transcribed in Rust's order: hisab's Complex products and sums,
# the module's own reciprocal and Smith division, sin and cos of x, hypot of m, and cbrt, Rust's being CORE-MATH's
# correctly rounded one (port plan P3). The port runs Mie's recurrences on f64 locals in the same order (probe p8),
# so one transcription serves both; Rayleigh's m·m and |K|² are BjComplex's, which take row 14's unbounded chain at a
# range edge (src/complex.cyr).
SC_P_GLIBC = dict(GLIBC_P, hypot=LIBM.hypot, cbrt=lambda x: mpfr_ref.cr("cbrt", x))
SC_P_MPFR = dict(MPFR_P, hypot=lambda x, y: mpfr_ref.cr2("hypot", x, y), cbrt=lambda x: mpfr_ref.cr("cbrt", x))
SC_MAX_X, SC_MAX_MX = 1e5, 1e7
SC_SAMPLE = 128
SC_PI = bits_to_f("400921fb54442d18")
# A Mie row whose D_n recurrence starts past this many terms is checked through its primitives alone (sc_prims): its
# corrected reading equals the oracle's when sin, cos, hypot and cbrt agree at its arguments.
SC_PY_START = 2_000_000
SC_GAIN = ("Im(m) = {} > 0: bijli's Mie solver uses the e^{{+iωt}} convention, where absorbing media have Im(m) < 0 "
           "(m = n − iκ); for an index written as n + iκ pass m.conj()")


class ScDivZero(Exception):
    """scattering.rs's complex_div by an exact zero."""


def sc_normal(d: float) -> bool:
    return math.isfinite(d) and abs(d) >= 2.2250738585072014e-308


def sc_div(a, b):
    """scattering.rs's complex_div: Smith's algorithm."""
    if b[0] == 0.0 and b[1] == 0.0:
        raise ScDivZero
    if abs(b[0]) >= abs(b[1]):
        r = fdiv(b[1], b[0])
        den = b[0] + b[1] * r
        return (fdiv(a[0] + a[1] * r, den), fdiv(a[1] - a[0] * r, den))
    r = fdiv(b[0], b[1])
    den = b[0] * r + b[1]
    return (fdiv(a[0] * r + a[1], den), fdiv(a[1] * r - a[0], den))


def sc_recip(z):
    """scattering.rs's complex_recip: one division when |z|² is normal, complex_div otherwise."""
    d = z[0] * z[0] + z[1] * z[1]
    if sc_normal(d):
        inv = fdiv(1.0, d)
        return (z[0] * inv, -z[1] * inv)
    return sc_div((1.0, 0.0), z)


def sc_mul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def sc_digest(a, b) -> int:
    """The fold the frozen rows hold (m_scattering.rs's): plain FNV-1a, in which two changed sign bits cancel. The
    corpus can't change it, so tests/mie_data.cyr holds the mixed digest of the same series."""
    h = 0xCBF29CE484222325
    for (ar, ai), (br, bi) in zip(a, b):
        for w in (ar, ai, br, bi):
            h = ((h ^ f_to_bits(w)) * 0x100000001B3) & 0xFFFFFFFFFFFFFFFF
    return h - (1 << 64) if h >= 1 << 63 else h


def sc_mie_checks(x, mre, mim, P, port=False):
    """mie's argument checks: an error's tokens, or (|m|·x, None); port=True for the port's |m|·x > 10⁷ decided on the
    exact (Re m·x)² + (Im m·x)² against 10¹⁴ (ADR 0002 row 17, M3 part 2c-1), its message still quoting the rounded
    |m|·x."""
    if not (math.isfinite(x) and x > 0.0):
        return None, ip_err(f"size parameter x must be positive and finite, got {rust_display(x)}")
    if x > SC_MAX_X:
        return None, ip_err(f"size parameter x = {rust_display(x)} exceeds the supported maximum "
                            f"{rust_display(SC_MAX_X)}")
    if not (math.isfinite(mre) and math.isfinite(mim)):
        return None, ip_err(f"refractive index must be finite, got {cx_fmt(mre, mim)}")
    if mre == 0.0 and mim == 0.0:
        return None, ip_err("refractive index cannot be zero")
    if mim > 0.0:
        return None, ip_err(SC_GAIN.format(rust_display(mim)))
    mx_abs = P["hypot"](mre, mim) * x
    over = math.isnan(mx_abs) or mx_abs > SC_MAX_MX
    if port and not math.isnan(mx_abs):
        over = (Fraction(mre) * Fraction(x)) ** 2 + (Fraction(mim) * Fraction(x)) ** 2 > Fraction(SC_MAX_MX) ** 2
    if over:
        return None, ip_err(f"|m|·x = {rust_display(mx_abs)} exceeds the supported maximum {rust_display(SC_MAX_MX)}")
    if port and not math.isfinite(mx_abs):      # |m| past DBL_MAX, the exact |m·x| ≤ 10⁷ (2.0.1, H16)
        mx_abs = P["hypot"](mre * x, mim * x)
    return mx_abs, None


def sc_terms(x, mx_abs, P):
    """(n_max, n_start): Wiscombe's count and the start of the D_n recurrence."""
    n_max = max(int(math.ceil(x + 4.0 * P["cbrt"](x) + 2.0)), 4)
    n_start = int(math.ceil(rust_max(float(n_max), mx_abs + 4.0 * P["cbrt"](mx_abs)) + 15.0))
    return n_max, n_start


def sc_x_only(x, n_max, P):
    """Mie's x-only doubles as Rust computes them: per n = 1…n_max, (ψₙ, χₙ, ψₙ₋₁, χₙ₋₁, n/x)."""
    sin_x, cos_x = P["sin"](x), P["cos"](x)
    psi_prev = sin_x
    if x < 0.1:
        x2 = x * x
        psi_curr = fdiv(x2, 3.0) * (1.0 - fdiv(x2, 10.0) * (1.0 - fdiv(x2, 28.0) * (1.0 - fdiv(x2, 54.0)
                                                                                 * (1.0 - fdiv(x2, 88.0)))))
    else:
        psi_curr = fdiv(sin_x, x) - cos_x
    chi_prev = cos_x
    chi_curr = fdiv(cos_x, x) + sin_x
    out = []
    for n in range(1, n_max + 1):
        if n > 1:
            fct = fdiv(float(2 * n - 1), x)
            psi_prev, psi_curr = psi_curr, fct * psi_curr - psi_prev
            chi_prev, chi_curr = chi_curr, fct * chi_curr - chi_prev
        out.append((psi_curr, chi_curr, psi_prev, chi_prev, fdiv(float(n), x)))
    return out


class ScUnmodeled(Exception):
    """A Mie row whose unbounded path meets a non-finite x-only double, which the model does not follow."""


def sc_mie_ux(x, mre, mim, n_max, n_start, P):
    """Mie's series with every m-dependent operation to 53 bits and an unbounded exponent (M3 part 2d-2b, row 18):
    complex_recip's first branch, Smith's division on its branch decided exactly, the x-only ψₙ, χₙ, n/x, 2/x² and the
    n-only weights as Rust's doubles. Returns (q_sca, q_ext, q_abs, g, a, b) as doubles, each rounded once, or raises
    ScDivZero."""
    def neg(a):
        return -a[0], not a[1]

    def umul(a, b):
        return (ux_sub(ux_mul(a[0], b[0]), ux_mul(a[1], b[1])), ux_add(ux_mul(a[0], b[1]), ux_mul(a[1], b[0])))

    def ureal(a, k):
        return ux_mul(a[0], k), ux_mul(a[1], k)

    def uadd(a, b, sub=False):
        op = ux_sub if sub else ux_add
        return op(a[0], b[0]), op(a[1], b[1])

    def urecip(a):
        d = ux_add(ux_mul(a[0], a[0]), ux_mul(a[1], a[1]))
        if d[0] == 0:
            raise ScDivZero
        inv = ux_div(ux(1.0), d)
        return ux_mul(a[0], inv), ux_mul(neg(a[1]), inv)

    def udiv(a, b):
        if b[0][0] == 0 and b[1][0] == 0:
            raise ScDivZero
        if abs(b[0][0]) >= abs(b[1][0]):
            r = ux_div(b[1], b[0])
            den = ux_add(b[0], ux_mul(b[1], r))
            return (ux_div(ux_add(a[0], ux_mul(a[1], r)), den), ux_div(ux_sub(a[1], ux_mul(a[0], r)), den))
        r = ux_div(b[0], b[1])
        den = ux_add(ux_mul(b[0], r), b[1])
        return (ux_div(ux_add(ux_mul(a[0], r), a[1]), den), ux_div(ux_sub(ux_mul(a[1], r), a[0]), den))

    xo = sc_x_only(x, n_max, P)
    if not all(math.isfinite(t) for row in xo for t in row) or not math.isfinite(fdiv(2.0, x * x)):
        raise ScUnmodeled
    m = (ux(mre), ux(mim))
    iz = urecip(ureal(m, ux(x)))
    d_mx = [None] * (n_max + 1)
    d = (ux(0.0), ux(0.0))
    for n in range(n_start, 0, -1):
        ratio = ureal(iz, ux(float(n)))
        d = uadd(ratio, urecip(uadd(d, ratio)), sub=True)
        if n - 1 <= n_max:
            d_mx[n - 1] = d
    inv_m = urecip(m)
    sca = ext = gs = (Fraction(0), False)
    a_c, b_c = [], []
    a_prev = b_prev = None
    for n in range(1, n_max + 1):
        psi_c, chi_c, psi_p, chi_p, nox = xo[n - 1]
        dn = d_mx[n]
        coefs = []
        for f in (uadd(umul(dn, inv_m), (ux(nox), ux(0.0))), uadd(umul(m, dn), (ux(nox), ux(0.0)))):
            num = (ux_sub(ux_mul(f[0], ux(psi_c)), ux(psi_p)), ux_sub(ux_mul(f[1], ux(psi_c)), ux(0.0)))
            den = uadd(umul(f, (ux(psi_c), ux(chi_c))), (ux(psi_p), ux(chi_p)), sub=True)
            coefs.append(udiv(num, den))
        a_n, b_n = coefs
        nf = float(n)
        w = ux(2.0 * nf + 1.0)
        sq = ux_add(ux_add(ux_mul(a_n[0], a_n[0]), ux_mul(a_n[1], a_n[1])),
                    ux_add(ux_mul(b_n[0], b_n[0]), ux_mul(b_n[1], b_n[1])))
        sca = ux_add(sca, ux_mul(w, sq))
        ext = ux_add(ext, ux_mul(w, ux_add(a_n[0], b_n[0])))
        c1 = ux(fdiv(2.0 * nf + 1.0, nf * (nf + 1.0)))
        gs = ux_add(gs, ux_mul(c1, ux_add(ux_mul(a_n[0], b_n[0]), ux_mul(a_n[1], b_n[1]))))
        if n > 1:
            c2 = ux(fdiv((nf - 1.0) * (nf + 1.0), nf))
            t = ux_add(ux_add(ux_add(ux_mul(a_prev[0], a_n[0]), ux_mul(a_prev[1], a_n[1])),
                              ux_mul(b_prev[0], b_n[0])), ux_mul(b_prev[1], b_n[1]))
            gs = ux_add(gs, ux_mul(c2, t))
        a_prev, b_prev = a_n, b_n
        a_c.append((ux_fin(a_n[0]), ux_fin(a_n[1])))
        b_c.append((ux_fin(b_n[0]), ux_fin(b_n[1])))
    sc = ux(fdiv(2.0, x * x))
    q_sca = ux_fin(ux_mul(sc, sca, lambda t: t))
    q_ext = ux_fin(ux_mul(sc, ext, lambda t: t))
    q_abs = ux_fin(ux_sub(ux_mul(sc, ext), ux_mul(sc, sca), lambda t: t))
    g = ux_fin(ux_div((2 * gs[0], gs[1]), sca, lambda t: t)) if sca[0] > 0 else 0.0
    return q_sca, q_ext, q_abs, g, a_c, b_c


def sc_mie_flag_inputs(x, mre, mim) -> bool:
    """The port's input cues for Mie's unbounded path: a nonzero part of m outside [2^-511, 2^511), or |m|² or |mx|²
    (Rust's doubles) not normal."""
    def box(t):
        return t == 0 or 2.0 ** -511 <= abs(t) < 2.0 ** 511
    qm = mre * mre + mim * mim
    mxr, mxi = mre * x, mim * x
    qz = mxr * mxr + mxi * mxi
    return not (box(mre) and box(mim) and sc_normal(qm) and sc_normal(qz))


def sc_digest_mixed(a, b) -> int:
    """fd_digest of the same 4n words: no change of theirs cancels another as signs do in sc_digest."""
    return fd_digest([w for p, q in zip(a, b) for w in (*p, *q)])


def sc_mie(x, mre, mim, P, port=False, r18=False, force=False, digest=sc_digest):
    """mie's outputs as a row writes them (m_scattering.rs's mie_toks); port=True for the exact |m|·x limit, r18=True
    for the port's unbounded path where Rust's m-dependent chain leaves the range (M3 part 2d-2b), its cues mirrored
    on Rust's doubles; force=True takes that path whatever the cues (the guard's proof); digest is the fold of a series
    longer than SC_SAMPLE."""
    mx_abs, bad = sc_mie_checks(x, mre, mim, P, port)
    if bad:
        return bad
    m = (mre, mim)
    mx = (mre * x, mim * x)
    n_max, n_start = sc_terms(x, mx_abs, P)
    dz = dz_err("complex division by zero in scattering computation")
    r18 = r18 and x >= 1e-50                        # below 10⁻⁵⁰ Rust's chain stays (the user's tiny-x limit)
    flag = r18 and (force or sc_mie_flag_inputs(x, mre, mim))
    try:
        if flag:
            raise ScDivZero                             # straight to the unbounded path
        inv_mx = sc_recip(mx)
        d_mx = [(0.0, 0.0)] * (n_max + 1)
        d = (0.0, 0.0)
        for n in range(n_start, 0, -1):
            ratio = (inv_mx[0] * n, inv_mx[1] * n)
            sm = (d[0] + ratio[0], d[1] + ratio[1])
            if r18 and not sc_normal(sm[0] * sm[0] + sm[1] * sm[1]) and not (sm[0] == 0.0 and sm[1] == 0.0):
                flag = True
            q = sc_recip(sm)
            d = (ratio[0] - q[0], ratio[1] - q[1])
            if n - 1 <= n_max:
                d_mx[n - 1] = d
        if flag:
            raise ScDivZero
        sin_x, cos_x = P["sin"](x), P["cos"](x)
        psi_prev = sin_x
        if x < 0.1:
            x2 = x * x
            psi_curr = fdiv(x2, 3.0) * (1.0 - fdiv(x2, 10.0) * (1.0 - fdiv(x2, 28.0) * (1.0 - fdiv(x2, 54.0)
                                                                                     * (1.0 - fdiv(x2, 88.0)))))
        else:
            psi_curr = fdiv(sin_x, x) - cos_x
        chi_prev = cos_x
        chi_curr = fdiv(cos_x, x) + sin_x
        inv_m = sc_recip(m)
        a_c, b_c = [], []
        sca = ext = gs = 0.0
        a_prev = b_prev = (0.0, 0.0)
        for n in range(1, n_max + 1):
            dn = d_mx[n]
            if n > 1:
                fct = fdiv(float(2 * n - 1), x)
                psi_prev, psi_curr = psi_curr, fct * psi_curr - psi_prev
                chi_prev, chi_curr = chi_curr, fct * chi_curr - chi_prev
            xi_c, xi_p = (psi_curr, chi_curr), (psi_prev, chi_prev)
            nox = fdiv(float(n), x)
            af = sc_mul(dn, inv_m)
            af = (af[0] + nox, af[1] + 0.0)
            ax = sc_mul(af, xi_c)
            an, ad = (af[0] * psi_curr - psi_prev, af[1] * psi_curr - 0.0), (ax[0] - xi_p[0], ax[1] - xi_p[1])
            bf = sc_mul(m, dn)
            bf = (bf[0] + nox, bf[1] + 0.0)
            bx = sc_mul(bf, xi_c)
            bn, bd = (bf[0] * psi_curr - psi_prev, bf[1] * psi_curr - 0.0), (bx[0] - xi_p[0], bx[1] - xi_p[1])
            if r18 and all(math.isfinite(t) for t in (psi_curr, psi_prev, chi_curr, chi_prev, nox)) and not all(
                    math.isfinite(t) for t in (*af, *bf, *an, *ad, *bn, *bd)):
                flag = True
            a_n = sc_div(an, ad)
            b_n = sc_div(bn, bd)
            if r18 and all(math.isfinite(t) for t in (psi_curr, psi_prev, chi_curr, chi_prev, nox)) and not all(
                    t == 0 or 2.0 ** -511 <= abs(t) < 2.0 ** 511 for t in (*a_n, *b_n)):
                flag = True
            nf = float(n)
            w = 2.0 * nf + 1.0
            sca = sca + w * ((a_n[0] * a_n[0] + a_n[1] * a_n[1]) + (b_n[0] * b_n[0] + b_n[1] * b_n[1]))
            ext = ext + w * (a_n[0] + b_n[0])
            gs = gs + fdiv(w, nf * (nf + 1.0)) * (a_n[0] * b_n[0] + a_n[1] * b_n[1])
            if n > 1:
                gs = gs + fdiv((nf - 1.0) * (nf + 1.0), nf) * (a_prev[0] * a_n[0] + a_prev[1] * a_n[1]
                                                               + b_prev[0] * b_n[0] + b_prev[1] * b_n[1])
            a_prev, b_prev = a_n, b_n
            a_c.append(a_n)
            b_c.append(b_n)
        if flag:
            raise ScDivZero
    except ScDivZero:
        if not flag:
            return dz
        try:
            q_sca, q_ext, q_abs, g, a_c, b_c = sc_mie_ux(x, mre, mim, n_max, n_start, P)
        except ScDivZero:
            return dz
        flag = "done"
    if flag != "done":
        scale = fdiv(2.0, x * x)
        q_sca, q_ext = scale * sca, scale * ext
        q_abs = q_ext - q_sca
        g = fdiv(2.0 * gs, sca) if sca > 0.0 else 0.0
    if not (math.isfinite(q_sca) and math.isfinite(q_ext) and math.isfinite(g)):
        return ip_err(f"Mie series over/underflowed for x = {rust_display(x)}, m = {cx_fmt(mre, mim)}")
    n = len(a_c)
    out = [("f", q_sca), ("f", q_ext), ("f", q_abs), ("f", g), ("i", n)]
    ks = range(n) if n <= SC_SAMPLE else [j * (n - 1) // (SC_SAMPLE - 1) for j in range(SC_SAMPLE)]
    for k in ks:
        out += [("f", a_c[k][0]), ("f", a_c[k][1]), ("f", b_c[k][0]), ("f", b_c[k][1])]
    if n > SC_SAMPLE:
        out.append(("i", digest(a_c, b_c)))
    return out


def sc_big(x, mre, mim) -> bool:
    """A Mie row too long for the transcription: its checks pass and its D_n recurrence starts past SC_PY_START."""
    mx_abs, bad = sc_mie_checks(x, mre, mim, SC_P_GLIBC)
    return not bad and sc_terms(x, mx_abs, SC_P_GLIBC)[1] > SC_PY_START


def sc_prims_agree(x, mre, mim) -> bool:
    """sin and cos of x and hypot of m equal MPFR's (cbrt is correctly rounded in both)."""
    return (same(LIBM.sin(x), mpfr_ref.sin(x)) and same(LIBM.cos(x), mpfr_ref.cos(x))
            and same(LIBM.hypot(mre, mim), mpfr_ref.cr2("hypot", mre, mim)))


def sc_k2_ux(mre, mim):
    """|K|², K = (m² − 1)/(m² + 2), with an unbounded exponent: hisab's m·m, Smith's division (its branch on the exact
    |b.re| ≥ |b.im|) and re² + im², each operation to 53 bits (row 18, M3 part 2d-2). Raises ScDivZero for m² + 2 = 0."""
    re = ux_sub(ux_mul(ux(mre), ux(mre)), ux_mul(ux(mim), ux(mim)))
    im = ux_add(ux_mul(ux(mre), ux(mim)), ux_mul(ux(mim), ux(mre)))
    a = (ux_sub(re, ux(1.0)), ux_sub(im, ux(0.0)))
    b = (ux_add(re, ux(2.0)), ux_add(im, ux(0.0)))
    if b[0][0] == 0 and b[1][0] == 0:
        raise ScDivZero
    if abs(b[0][0]) >= abs(b[1][0]):
        r = ux_div(b[1], b[0])
        den = ux_add(b[0], ux_mul(b[1], r))
        kr = ux_div(ux_add(a[0], ux_mul(a[1], r)), den)
        ki = ux_div(ux_sub(a[1], ux_mul(a[0], r)), den)
    else:
        r = ux_div(b[0], b[1])
        den = ux_add(ux_mul(b[0], r), b[1])
        kr = ux_div(ux_add(ux_mul(a[0], r), a[1]), den)
        ki = ux_div(ux_sub(ux_mul(a[1], r), a[0]), den)
    return ux_add(ux_mul(kr, kr), ux_mul(ki, ki))


def sc_phase_ux(c):
    """0.75·(1 + c²) with an unbounded exponent, each operation to 53 bits."""
    return ux_mul(ux(0.75), ux_add(ux(1.0), ux_mul(ux(c), ux(c))))


def sc_eval(fn, v, P, cx14=False, r13=False, r17=False, r18=False, r49=False):
    """scattering.rs's outputs for a row on the primitives P; cx14=True for the port's BjComplex products and |z|² in
    Rayleigh (row 14 at a range edge), r13=True for its cross_section_from_efficiency rounded once (row 13, M3 part
    2b), r17=True for mie's exact |m|·x limit (row 17, M3 part 2c-1), r18=True for Rayleigh's chains with an unbounded
    exponent wherever the inputs are finite (row 18, M3 part 2d-2: the model is the chain itself, so the harness
    checks the port's boxes row by row). None for another name."""
    def mul(a, b):
        w = [a[0], a[1], b[0], b[1]]
        if cx14 and cx_governed("Complex::mul", w) == 14:
            r = cx_model("Complex::mul", w)
            return (r[0], r[1])
        return sc_mul(a, b)

    def nsq(a):
        if cx14 and cx_governed("Complex::norm_sq", [a[0], a[1]]) == 14:
            return cx_model("Complex::norm_sq", [a[0], a[1]])[0]
        return a[0] * a[0] + a[1] * a[1]

    def k2(mre, mim):
        m2 = mul((mre, mim), (mre, mim))
        return nsq(sc_div((m2[0] - 1.0, m2[1] - 0.0), (m2[0] + 2.0, m2[1] + 0.0)))

    def positive(name, x):
        if not (math.isfinite(x) and x > 0.0):
            return ip_err(f"{name} must be positive and finite, got {rust_display(x)}")
        return None

    dz = dz_err("complex division by zero in scattering computation")
    if fn == "scattering::mie":
        return sc_mie(v[0], v[1], v[2], P, r17, r18)
    if fn == "scattering::cross_section_from_efficiency":
        if r13 and math.isfinite(v[0]) and math.isfinite(v[1]):
            return [("f", rn_mono([v[0], SC_PI, v[1], v[1]], []))]
        return [("f", v[0] * SC_PI * v[1] * v[1])]
    if fn == "scattering::rayleigh_cross_section":
        a, lam, mre, mim = v
        bad = positive("radius", a) or positive("wavelength", lam)
        if bad:
            return bad
        if r49 and not (math.isfinite(mre) and math.isfinite(mim)):     # 2.0.1 (H27): mie's refusal
            return ip_err(f"refractive index must be finite, got {cx_fmt(mre, mim)}")
        if r18 and math.isfinite(mre) and math.isfinite(mim):
            try:
                k = sc_k2_ux(mre, mim)
            except ScDivZero:
                return dz
            x = ux_div(ux_mul(ux(2.0 * SC_PI), ux(a)), ux(lam))
            x4 = ux_mul(ux_mul(ux_mul(x, x), x), x)
            c = ux_mul(ux_mul(ux_mul(ux_mul(ux(fdiv(8.0, 3.0)), ux(SC_PI)), ux(a)), ux(a)), x4)
            return [("f", ux_fin(ux_mul(c, k, lambda t: t)))]
        x = fdiv(2.0 * SC_PI * a, lam)
        try:
            k = k2(mre, mim)
        except ScDivZero:
            return dz
        x4 = x * x * x * x
        return [("f", fdiv(8.0, 3.0) * SC_PI * a * a * x4 * k)]
    if fn == "scattering::rayleigh_efficiency":
        x, mre, mim = v
        bad = positive("size parameter", x)
        if bad:
            return bad
        if r49 and not (math.isfinite(mre) and math.isfinite(mim)):
            return ip_err(f"refractive index must be finite, got {cx_fmt(mre, mim)}")
        if r18 and math.isfinite(mre) and math.isfinite(mim):
            try:
                k = sc_k2_ux(mre, mim)
            except ScDivZero:
                return dz
            c = ux_mul(ux_mul(ux_mul(ux_mul(ux(fdiv(8.0, 3.0)), ux(x)), ux(x)), ux(x)), ux(x))
            return [("f", ux_fin(ux_mul(c, k, lambda t: t)))]
        try:
            k = k2(mre, mim)
        except ScDivZero:
            return dz
        return [("f", fdiv(8.0, 3.0) * x * x * x * x * k)]
    if fn == "scattering::rayleigh_phase_function":
        if r18 and math.isfinite(v[0]):
            c = v[0]
            return [("f", ux_fin(ux_mul(ux(0.75), ux_add(ux(1.0), ux_mul(ux(c), ux(c))), lambda t: t)))]
        return [("f", 0.75 * (1.0 + v[0] * v[0]))]
    if fn == "scattering::rayleigh_angular_intensity":
        cs, d, c = v
        if math.isnan(d):
            return ip_err("distance must not be NaN")
        if abs(d) < 1e-30:
            return [("E", "Singularity"), ("s", "singularity: field evaluation at source point (distance = 0)")]
        if r49 and not (math.isfinite(cs) and cs >= 0.0):            # 2.0.1 (H27)
            return ip_err(f"cross-section must be finite and non-negative, got {rust_display(cs)}")
        if r18 and math.isfinite(cs) and math.isfinite(d) and math.isfinite(c):
            q = ux_div(ux(cs), ux_mul(ux(d), ux(d)))
            return [("f", ux_fin(ux_div(ux_mul(q, sc_phase_ux(c)), ux(4.0 * SC_PI), lambda t: t)))]
        return [("f", fdiv(fdiv(cs, d * d) * (0.75 * (1.0 + c * c)), 4.0 * SC_PI))]
    return None


SC_R18_CACHE = {}


def sc_mie_r18(v):
    """A mie row's port reading where its m-dependent chain leaves the range (the unbounded path, M3 part 2d-2b, on
    MPFR's primitives), else None; cached, since the mapping and correction passes both ask."""
    k = tuple(f_to_bits(t) for t in v)
    if k not in SC_R18_CACHE:
        base = sc_mie(v[0], v[1], v[2], SC_P_MPFR, True)
        port = sc_mie(v[0], v[1], v[2], SC_P_MPFR, True, True)
        SC_R18_CACHE[k] = None if toks_same(base, port) else port
    return SC_R18_CACHE[k]


def sc_row17(v) -> bool:
    """A mie row whose checks the exact |m|·x limit decides otherwise than the rounded one (ADR 0002 row 17)."""
    return sc_mie_checks(*v, SC_P_MPFR, port=True)[1] != sc_mie_checks(*v, SC_P_MPFR)[1]


def sc_lines(path: Path):
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, cls, ins, outs, _note = line.split("\t")
        toks = [] if ins == "-" else [parse_tok(x) for x in ins.split(" ")]
        yield fn, cls, ins, outs, [b for _k, b in toks]


SC_UX_PROOF = 300         # the Mie rows whose D_n recurrence starts at most here are proved against the unbounded path


def validate_scattering(path: Path) -> list:
    """scattering.rs transcribed (sc_eval) on Rust's primitives, against every row; a Mie row past SC_PY_START is
    checked by its primitives alone (sc_prims_agree), as its correction would be. Mie's guard (M3 part 2d-2b): on
    every row with x ≥ 10⁻⁵⁰ whose cues keep Rust's chain and whose recurrence starts at most SC_UX_PROOF terms up,
    the unbounded path must give Rust's reading, bit for bit."""
    errs = []
    for n, (fn, _cls, _ins, _outs, v) in enumerate(sc_lines(path), 1):
        if fn != "scattering::mie" or sc_big(*v) or v[0] < 1e-50:
            continue
        mx_abs, bad = sc_mie_checks(*v, SC_P_MPFR, True)
        if bad or sc_terms(v[0], mx_abs, SC_P_MPFR)[1] > SC_UX_PROOF or sc_mie_r18(v) is not None:
            continue
        if not toks_same(sc_mie(*v, SC_P_MPFR, True), sc_mie(*v, SC_P_MPFR, True, True, True)):
            errs.append(f"scattering row {n}: mie{tuple(v)} keeps Rust's chain where the unbounded path differs")
    for n, (fn, _cls, _ins, outs, v) in enumerate(sc_lines(path), 1):
        if fn == "scattering::mie" and sc_big(*v):
            if not sc_prims_agree(*v):
                errs.append(f"scattering row {n}: {fn}{tuple(v)} is past SC_PY_START and its primitives differ "
                            "from MPFR's: transcribe it")
            continue
        want = sc_eval(fn, v, SC_P_GLIBC)
        if want is None:
            errs.append(f"scattering row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            errs.append(f"scattering row {n}: {fn}{tuple(v)} -> {wire(want)[:300]}, oracle {outs[:300]}")
    return errs


def scattering_corrections(path: Path):
    """The class-C scattering rows (mie) whose outputs change when sin, cos and hypot are correctly rounded."""
    def fixes(_rows):
        out = []
        for fn, cls, ins, outs, v in sc_lines(path):
            if cls != "C" or (fn == "scattering::mie" and (sc_big(*v) or sc_row17(v) or sc_mie_r18(v) is not None)):
                continue
            want = sc_eval(fn, v, SC_P_MPFR)
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if toks_same(want, old):
                continue
            out.append((fn, ins, wire(want), f"oracle {outs}; correctly rounded primitives give {wire(want)}"))
        return out
    return fixes


def render_mie_data(path: Path) -> str:
    """The text of tests/mie_data.cyr: for each mie row of scattering.tsv with more than SC_SAMPLE coefficients that the
    transcription can follow (sc_big's are left out), the sphere, n, and sc_digest_mixed of the port's reading
    (MPFR's primitives, ADR 0002 rows 17 and 18)."""
    rows = []
    for fn, _cls, _ins, outs, v in sc_lines(path):
        if fn != "scattering::mie" or sc_big(*v) or not outs.startswith("f:"):
            continue
        n = parse_tok(outs.split(" ", 5)[4])[1]
        if n <= SC_SAMPLE:
            continue
        toks = sc_mie(*v, SC_P_MPFR, True, True, digest=sc_digest_mixed)
        if toks[4] != ("i", n):
            raise SystemExit(f"scattering: mie{tuple(v)} has {toks[4]} terms where its row has {n}")
        rows.append([*(f"0x{f_to_bits(x):016X}" for x in v), str(n), f"0x{toks[-1][1] & FD_U64:016X}"])
    out = ["# mie_data.cyr — the long Mie series of tests/golden/scattering.tsv (more than 128 terms; all but those at the",
           "# |m|·x limit, whose recurrence is too long for the model), each with a digest of all its coefficients, for",
           "# tests/scattering.tcyr. The rows' own fold is blind to two changed signs.",
           "#",
           "# GENERATED from the reference model by scripts/oracle/validate.py. Regenerate:",
           "# python3 -I -B scripts/oracle/validate.py . --write", "",
           "# (x, m.re, m.im, n, digest).", f"const _T_MIE_N = {len(rows)};",
           f"var _T_MIE: i64[{5 * len(rows)}] = {{"]
    text = ["    " + ", ".join(r) for r in rows]
    return "\n".join(out + [t + "," for t in text[:-1]] + [text[-1], "};"]) + "\n"


def check_mie_data(root: Path) -> list:
    path = root / "tests/mie_data.cyr"
    text = render_mie_data(root / "tests/golden/scattering.tsv")
    if WRITE:
        path.write_text(text)
        print(f"wrote tests/mie_data.cyr ({len(text.splitlines())} lines)")
    elif not path.exists() or path.read_text() != text:
        return ["tests/mie_data.cyr is not the reference model's output (regenerate with --write)"]
    else:
        print("ok   mie_data: every coefficient of the corpus's long Mie series, by the model")
    return []


def scattering_adr_rows(path: Path) -> list:
    """ADR 0002 mappings for scattering.tsv: row 18 where Rayleigh's chains with an unbounded exponent change a row (M3
    part 2d-2; row 14's BjComplex edges held them before), row 13 for cross_section_from_efficiency rounded once (M3
    part 2b), row 17 where mie's exact |m|·x limit refuses a sphere that Rust's rounded |m|·x accepted (M3 part
    2c-1). The other flip, a sphere the exact limit accepts and Rust's refused, runs a 10⁷-step recurrence no
    transcription here can follow: the grid holds none, and one would fail."""
    out = []
    for fn, cls, ins, outs, v in sc_lines(path):
        if fn == "scattering::mie":
            if not sc_big(*v) and not sc_row17(v):
                port = sc_mie_r18(v)
                if port is not None:
                    out.append((fn, ins, wire(port), "18", f"oracle {outs[:200]}; ADR 0002 row 18"))
                continue
            if not sc_row17(v):
                continue
            port = sc_mie_checks(*v, SC_P_MPFR, port=True)[1]
            if port is None:
                raise SystemExit(f"scattering: mie{tuple(v)} is accepted by the exact |m|·x limit and refused by "
                                 "Rust's: no transcription can map it")
            out.append((fn, ins, wire(port), "17", f"oracle {outs}; ADR 0002 row 17"))
            continue
        P = SC_P_MPFR if cls == "C" else SC_P_GLIBC
        expect, port = sc_eval(fn, v, P), sc_eval(fn, v, P, cx14=True, r13=True, r18=True, r49=True)
        if toks_same(port, expect):
            continue
        row = "13" if fn == "scattering::cross_section_from_efficiency" else "18"
        if toks_same(port, sc_eval(fn, v, P, r49=True)) and port[0][0] == "E":
            row = "49"
        out.append((fn, ins, wire(port), row, f"oracle {outs}; ADR 0002 row {row}"))
    return out


# ── beam: 1.2.0:src/beam.rs (M3 part 1c-1) ──────────────────────────────────────────────────────────────────────
# Gaussian beams, ABCD matrices, resonators and the HG/LG modes, transcribed in Rust's order. One transcription
# serves Rust and the port: they share every formula but two. The port's Hermite–Gaussian field is Rust's conjugated
# part for part (ADR 0002 row 5, e^{+jωt}: (u·cos φ, −(u·sin φ))), and its Laguerre–Gaussian power for l = i32::MIN
# is (2r²/w²)^{2³¹}, where Rust's `unsigned_abs() as i32` wraps to −2³¹ (ADR 0002 row 32). M3 part 2a-2 (ADR 0002 row
# 34): the port decides a cavity's stability on the exact (1 − L/R₁)(1 − L/R₂) (bm_stable34, in Fractions) and the
# mode spacing's on the exact g₁·g₂, and computes w₀ from the Kogelnik form (bm_waist34, the port's operations). M3 part
# 2a-3 (ADR 0002 row 35): its beam transforms decide on the exact determinant (bm_transform, in Fractions).
BM_SQRT2 = bits_to_f("3ff6a09e667f3bcd")          # std::f64::consts::SQRT_2
BM_RES34 = ("beam::resonator_stability", "beam::resonator_beam_waist", "beam::transverse_mode_spacing")
BM_W_BIG = 2.0 ** 1020                             # inputs past it are scaled by 2^-4 for w₀'s sums
BM_W_ULPS = 4                                      # w₀'s bound against the exact value (ADR 0002 row 34)
BM_P_GLIBC = dict(GLIBC_P, acos=LIBM.acos)
BM_P_MPFR = dict(MPFR_P, acos=lambda x: mpfr_ref.cr("acos", x))


def bm_pos(x: float) -> bool:
    return math.isfinite(x) and x > 0.0


def bm_new(lam, w0, port=False):
    """GaussianBeam::new: the three fields, or the error's tokens; port=True for z_R = πw₀²/λ rounded once (ADR 0002
    row 13, M3 part 2b), which then decides the representability test."""
    if not bm_pos(lam):
        return ip_err(f"wavelength must be positive and finite, got {rust_display(lam)}")
    if not bm_pos(w0):
        return ip_err(f"beam waist must be positive and finite, got {rust_display(w0)}")
    zr = rn_mono([SC_PI, w0, w0], [lam]) if port else fdiv(SC_PI * w0 * w0, lam)
    if not bm_pos(zr):
        return ip_err(f"Rayleigh range πw₀²/λ = {rust_display(zr)} is not representable (w₀ = {rust_display(w0)}, "
                      f"λ = {rust_display(lam)})")
    return [("f", lam), ("f", w0), ("f", zr)]


def bm_spot(bm, z):
    ratio = fdiv(z, bm[2])
    return bm[1] * fsqrt(1.0 + ratio * ratio)


# M3 part 2d-3a (ADR 0002 row 18): the port's beam chains with an unbounded exponent, each operation to 53 bits and the
# last rounded once, wherever their inputs are finite (and z_R ≠ 0 where it divides). The model is the chain itself,
# so the harness checks the port's guards (src/crmath_vx.cyr's _bj_vx_bm_*) row by row.
BM_EXACT = lambda t: t                                  # noqa: E731  (the last operation, before ux_fin)
BM_MIN = Fraction(2) ** -1022


def bm_fin(*xs) -> bool:
    return all(math.isfinite(x) for x in xs)


def bm_one_sq(a, b):
    """1 + (a/b)², each operation to 53 bits with an unbounded exponent."""
    q = ux_div(ux(a), ux(b))
    return ux_add(ux(1.0), ux_mul(q, q))


def bm_spot53(bm, z):
    """w = w₀·√(1 + (z/z_R)²) to 53 bits."""
    return ux_mul(ux(bm[1]), ux_sqrt(bm_one_sq(z, bm[2])))


def bm_gouy_ux(z, zr, P) -> float:
    """arctan(z/z_R) rounded once from the 53-bit z/z_R: below 2^-1022 arctan t lies within |t|³ inside t, so it is t's
    rounding with a midpoint of the subnormal grid broken toward 0; past DBL_MAX it is ±RN(π/2)."""
    v = ux_div(ux(z), ux(zr))
    if v[0] == 0:
        return -0.0 if v[1] else 0.0
    if abs(v[0]) < BM_MIN:
        return rn_frac(v[0] * (1 - Fraction(2) ** -2000))
    if abs(v[0]) > Fraction(DBL_MAX):
        return P["atan"](-math.inf if v[0] < 0 else math.inf)
    return P["atan"](float(v[0]))


def bm_dot2(a, x, b, y) -> float:
    """a·x + b·y with each product to 53 bits, the sum rounded once."""
    return ux_fin(ux_add(ux_mul(ux(a), ux(x)), ux_mul(ux(b), ux(y)), BM_EXACT))


def bm_g53(L, r):
    """g = 1 − L/R to 53 bits (1 for a flat mirror)."""
    return (Fraction(1), False) if math.isinf(r) else ux_sub(ux(1.0), ux_div(ux(L), ux(r)))


def bm_w0(zr2, lam, port) -> float:
    """w₀′ = √(z_R′·λ′/π); port=True for row 18's chain from the doubles z_R′ > 0 and a positive finite λ′ with an
    unbounded exponent, its root rounded once."""
    if port and bm_pos(lam):
        return ux_fin_sqrt(ux_div(ux_mul(ux(zr2), ux(lam)), ux(SC_PI)))
    return fsqrt(fdiv(zr2 * lam, SC_PI))


def bm_hermite(n, x):
    if n == 0:
        return 1.0
    if n == 1:
        return 2.0 * x
    hp, hc = 1.0, 2.0 * x
    for k in range(2, n + 1):
        hp, hc = hc, 2.0 * x * hc - 2.0 * float(k - 1) * hp
    return hc


def bm_laguerre(p, l, x):
    if p == 0:
        return 1.0
    lf = float(l)
    if p == 1:
        return 1.0 + lf - x
    lp, lc = 1.0, 1.0 + lf - x
    for k in range(2, p + 1):
        kf = float(k)
        lp, lc = lc, fdiv((2.0 * kf + lf - 1.0 - x) * lc - (kf + lf - 1.0) * lp, kf)
    return lc


def bm_hermite53(n, s):
    """H_n(s) by its recurrence, each operation to 53 bits with an unbounded exponent (s a model pair; 2s and 2(k − 1)
    exact, as in Rust)."""
    if n == 0:
        return Fraction(1), False
    t = (2 * s[0], s[1])
    if n == 1:
        return t
    hp, hc = (Fraction(1), False), t
    for k in range(2, n + 1):
        hp, hc = hc, ux_sub(ux_mul(t, hc), ux_mul(ux(2.0 * float(k - 1)), hp))
    return hc


BM_ENV_ONE = Fraction(2) ** -60                    # below it e^{−q} is 1 at 53 bits
BM_ENV_FAR = Fraction(2) ** 47                     # from it the port's envelope is the far stand-in


def bm_hg_ux(bm, m, n, x, y, z) -> float:
    """bj_hermite_gaussian with an unbounded exponent (row 18, M3 part 2d-3b-1): w, √2x/w, √2y/w, H_m and H_n by their
    recurrences, x² + y², w·w, their quotient q, w₀/w and the partial products to 53 bits, e^{−q} at 53 bits from MPFR
    with its widest exponent range (1 below 2^-60), and the last product rounded once. A product whose binade lies more
    than 1200 below e^q's is ±0 without its envelope (whose Fraction could take billions of bits)."""
    w = bm_spot53(bm, z)
    sq = ux(BM_SQRT2)
    hm = bm_hermite53(m, ux_div(ux_mul(sq, ux(x)), w))
    hn = bm_hermite53(n, ux_div(ux_mul(sq, ux(y)), w))
    q = ux_div(ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y))), ux_mul(w, w))
    p2 = ux_mul(ux_mul(ux_div(ux(bm[1]), w), hm), hn)
    if p2[0] == 0:
        return -0.0 if p2[1] else 0.0
    if q[0] < BM_ENV_ONE:
        return rn_frac(p2[0])
    if q[0] >= BM_ENV_FAR or binade(p2[0]) - 1.4426950408889634 * float(q[0]) < -1200:
        return -0.0 if p2[0] < 0 else 0.0
    es, ee = mpfr_ref.wide_split("exp", -q[0])
    return rn_frac(p2[0] * Fraction(es) * Fraction(2) ** ee)


def bm_hg_amp53(bm, m, n, x, y, z):
    """The HG amplitude's 53-bit value (row 18, M3 part 2d-3c: the field's chain takes it unrounded): ("v", pair), or
    ("tiny", negative) / ("huge", negative) for one whose binade lies past ∓1300, where every field part it makes is
    ±0 or ±∞ (|cos φ| and |sin φ| exceed 2^-80 at every 53-bit φ but 0, where sin φ = ±0)."""
    w = bm_spot53(bm, z)
    sq = ux(BM_SQRT2)
    hm = bm_hermite53(m, ux_div(ux_mul(sq, ux(x)), w))
    hn = bm_hermite53(n, ux_div(ux_mul(sq, ux(y)), w))
    q = ux_div(ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y))), ux_mul(w, w))
    p2 = ux_mul(ux_mul(ux_div(ux(bm[1]), w), hm), hn)
    if p2[0] == 0:
        return "v", p2
    if q[0] < BM_ENV_ONE:
        return "v", p2
    if q[0] >= BM_ENV_FAR:
        return "tiny", p2[0] < 0
    lb = binade(p2[0]) - 1.4426950408889634 * float(q[0])
    if lb < -1300:
        return "tiny", p2[0] < 0
    if lb > 1300:
        return "huge", p2[0] < 0
    es, ee = mpfr_ref.wide_split("exp", -q[0])
    return "v", ux_mul(p2, (Fraction(es) * Fraction(2) ** ee, False))


def bm_hgf_ux(bm, m, n, x, y, z):
    """bj_hermite_gaussian_field with an unbounded exponent (row 18, M3 part 2d-3c): the amplitude's 53-bit value, k =
    2π/λ, every term of φ = k·z + ((k/2)·(x² + y²))·z/(z² + z_R²) − (m + n + 1)·ζ to 53 bits, ζ = arctan(z/z_R) and
    cos φ, sin φ at 53 bits from MPFR with its widest exponent range, the two last products rounded once: the port's
    (re, −im)."""
    lam, w0, zr = bm
    kind, amp = bm_hg_amp53(bm, m, n, x, y, z)
    k = ux_div(ux(2.0 * SC_PI), ux(lam))
    zp = ux(z)
    t1 = ux_mul(k, zp)
    inv = ux_div(zp, ux_add(ux_mul(zp, zp), ux_mul(ux(zr), ux(zr))))
    r2 = ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y)))
    t2 = ux_mul(ux_mul((k[0] / 2, k[1]), r2), inv)
    q = ux_div(zp, ux(zr))
    g = q if q[0] == 0 else (mpfr_ref.wide("atan", q[0]), q[0] < 0)
    t3 = ux_mul(ux(float(m) + float(n) + 1.0), g)
    ph = ux_sub(ux_add(t1, t2), t3)
    if ph[0] == 0:
        c, sn = (Fraction(1), False), ph
    else:
        c = (mpfr_ref.wide("cos", ph[0]), False)
        c = (c[0], c[0] < 0)
        sv = mpfr_ref.wide("sin", ph[0])
        sn = (sv, sv < 0)
    out = []
    for f in (c, sn):
        if kind == "v":
            v = ux_fin(ux_mul(amp, f, BM_EXACT))
        else:
            neg = amp != f[1]
            if kind == "huge" and f[0] != 0:
                v = -math.inf if neg else math.inf
            else:
                v = -0.0 if neg else 0.0
        out.append(v)
    return [("f", out[0]), ("f", -out[1])]


def bm_hg(bm, m, n, x, y, z, P, r18=False):
    if r18 and bm_fin(bm[1], bm[2], x, y, z) and bm[2] != 0 and bm[1] != 0:
        return bm_hg_ux(bm, m, n, x, y, z)
    w = bm_spot(bm, z)
    hm = bm_hermite(m, fdiv(BM_SQRT2 * x, w))
    hn = bm_hermite(n, fdiv(BM_SQRT2 * y, w))
    env = P["exp"](fdiv(-(x * x + y * y), w * w))
    return fdiv(bm[1], w) * hm * hn * env


def bm_hgf(bm, m, n, x, y, z, P, port=False, r18=True):
    if port and r18 and bm_fin(*bm, x, y, z) and bm[0] != 0 and bm[1] != 0 and bm[2] != 0:
        return bm_hgf_ux(bm, m, n, x, y, z)
    amp = bm_hg(bm, m, n, x, y, z, P, port and r18)
    k = fdiv(2.0 * SC_PI, bm[0])
    zr = bm[2]
    inv_r = fdiv(z, z * z + zr * zr)
    order = float(m) + float(n) + 1.0
    phase = k * z + 0.5 * k * (x * x + y * y) * inv_r - order * P["atan"](fdiv(z, zr))
    re, im = amp * P["cos"](phase), amp * P["sin"](phase)
    return [("f", re), ("f", -im if port else im)]


def bm_laguerre53(p, l, x):
    """L_p^l(x) by its recurrence, each operation to 53 bits with an unbounded exponent (x a model pair; the integer
    parts exact, as in Rust)."""
    if p == 0:
        return Fraction(1), False
    lf = float(l)
    lc = ux_sub(ux(1.0 + lf), x)
    if p == 1:
        return lc
    lp = (Fraction(1), False)
    for k in range(2, p + 1):
        kf = float(k)
        a = ux_mul(ux_sub(ux(2.0 * kf + lf - 1.0), x), lc)
        b = ux_mul(ux(kf + lf - 1.0), lp)
        lp, lc = lc, ux_div(ux_sub(a, b), ux(kf))
    return lc


def bm_me(a):
    """A model pair (Fraction, negative) as (m, e, negative): its value m·2^e with 1 ≤ |m| < 2 (m = 0 for a zero), so
    a product's exponent can pass what a Fraction holds (ρ²^(2³¹) has billions of bits)."""
    if a[0] == 0:
        return Fraction(0), 0, a[1]
    e = binade(a[0])
    return a[0] / Fraction(2) ** e, e, a[0] < 0


def bm_me_mul(a, b):
    """a·b to 53 bits with an unbounded exponent, on (m, e, negative) triples."""
    m = a[0] * b[0]
    if m == 0:
        return Fraction(0), 0, a[2] != b[2]
    m = rnd53(m)
    e = a[1] + b[1]
    if abs(m) >= 2:
        m, e = m / 2, e + 1
    return m, e, m < 0


def bm_powi_me(a, n):
    """a^n (n ≥ 0) in __powidf2's order, each product to 53 bits with an unbounded exponent, on triples."""
    m = (Fraction(1), 0, False)
    while n:
        if n & 1:
            m = bm_me_mul(m, a)
        n >>= 1
        if n:
            a = bm_me_mul(a, a)
    return m


def bm_lg_ux(bm, p, la, r, z) -> float:
    """bj_laguerre_gaussian_intensity with an unbounded exponent (row 18, M3 part 2d-3b-2), for la = |l| (2³¹ at
    i32::MIN, row 32): w, ρ = √2r/w, ρ², L_p^la(ρ²) by its recurrence, (2r)·r, w·w, their quotient q, w₀·w₀ and its
    quotient by w·w, ρ²^la in __powidf2's order and the partial products to 53 bits, e^{−q} at 53 bits from MPFR with
    its widest exponent range (1 below 2^-60), the last product rounded once. The power and the products run on (m, e)
    triples; a result whose binade lies past ±1200 is ±∞ or ±0 without its exact value."""
    w = bm_spot53(bm, z)
    rho = ux_div(ux_mul(ux(BM_SQRT2), ux(r)), w)
    x = ux_mul(rho, rho)
    lpv = bm_me(bm_laguerre53(p, la, x))
    q = ux_div(ux_mul((2 * Fraction(r), r < 0), ux(r)), ux_mul(w, w))
    sc = bm_me(ux_div(ux_mul(ux(bm[1]), ux(bm[1])), ux_mul(w, w)))
    p3 = bm_me_mul(bm_me_mul(bm_me_mul(sc, bm_powi_me(bm_me(x), la)), lpv), lpv)
    zero = -0.0 if p3[2] else 0.0
    if p3[0] == 0:
        return zero
    big = -math.inf if p3[2] else math.inf
    if q[0] < BM_ENV_ONE:
        es, ee = 1.0, 0
    elif q[0] >= BM_ENV_FAR:
        return zero
    else:
        es, ee = mpfr_ref.wide_split("exp", -q[0])
    e = p3[1] + ee
    if e > 1100:
        return big
    if e < -1200:
        return zero
    return rn_frac(p3[0] * Fraction(es) * Fraction(2) ** e)


def bm_lg(bm, p, l, r, z, P, port=False, r18=False):
    if r18 and bm_fin(bm[1], bm[2], r, z) and bm[2] != 0 and bm[1] != 0:
        return bm_lg_ux(bm, p, abs(l), r, z)
    w = bm_spot(bm, z)
    rho = fdiv(BM_SQRT2 * r, w)
    rs = rho * rho
    la = abs(l)
    lpv = bm_laguerre(p, la, rs)
    env = P["exp"](fdiv(-2.0 * r * r, w * w))
    scale = fdiv(bm[1] * bm[1], w * w)
    e = la if port or la < 1 << 31 else la - (1 << 32)   # Rust's `l.unsigned_abs() as i32`
    return scale * powidf2_ieee(rs, e) * lpv * lpv * env


def bm_propagate(m, q0, q1, port=False):
    """AbcdMatrix::propagate_beam; port=True for the port's (ADR 0002 row 17, M3 part 2c-2): for finite entries and
    q, |C·q + D|² < 10^-60 decided exactly and each part of q_out rounded once from the exact quotient, a part exactly
    0 keeping Rust's zero where Rust's chain gives one (+0 otherwise)."""
    a, b, c, d = m
    nr, ni = a * q0 + b, a * q1
    dr, di = c * q0 + d, c * q1
    dsq = dr * dr + di * di
    if port and all(math.isfinite(x) for x in (a, b, c, d, q0, q1)):
        A, B, C, D, Q0, Q1 = (Fraction(x) for x in (a, b, c, d, q0, q1))
        X, Y = C * Q0 + D, C * Q1
        den = X * X + Y * Y
        if den < Fraction(1, 10 ** 60):
            return dz_err("ABCD beam propagation denominator is zero")
        er = (A * Q0 + B) * X + (A * Q1) * Y
        ei = Q1 * (A * D - B * C)
        z0, z1 = fdiv(nr * dr + ni * di, dsq), fdiv(ni * dr - nr * di, dsq)
        re = (z0 if z0 == 0.0 else 0.0) if er == 0 else rn_frac(er / den)
        im = (z1 if z1 == 0.0 else 0.0) if ei == 0 else rn_frac(ei / den)
        return [("f", re), ("f", im)]
    if dsq < 1e-60:
        return dz_err("ABCD beam propagation denominator is zero")
    return [("f", fdiv(nr * dr + ni * di, dsq)), ("f", fdiv(ni * dr - nr * di, dsq))]


def bm_transform(m, bm, port=False, r35=True, r17=True, r18=True):
    """AbcdMatrix::transform_beam_with_waist_position; port=True for the port: ADR 0002 row 35 (unless r35=False), the
    exact AD − BC of finite entries deciding det > 0, keeping λ only when it is exactly 1 and giving λ·det rounded
    once (λ itself for a zero, infinite or NaN λ, which det > 0 leaves as it is); row 17 (unless r17=False), q_out
    from the port's propagate_beam (bm_propagate); row 13, the new beam's z_R rounded once (bm_new); and row 18
    (unless r18=False), the reason's det and w₀′ with an unbounded exponent (bm_dot2, bm_w0)."""
    a, b, c, d = m
    det = a * d - b * c
    if port and r18 and bm_fin(a, b, c, d):
        det = bm_dot2(a, d, -b, c)
    exact = port and r35 and all(math.isfinite(x) for x in m)
    D = Fraction(a) * Fraction(d) - Fraction(b) * Fraction(c) if exact else None
    if not (D > 0 if exact else bm_pos(det)):
        return ip_err(f"ABCD determinant must be positive and finite (det = n_in/n_out), got {rust_display(det)}")
    q = bm_propagate(m, 0.0, bm[2], port and r17)
    if q[0][0] == "E":
        return q
    zr2 = q[1][1]
    if not bm_pos(zr2):
        return ip_err("transformed beam has non-physical Rayleigh range")
    if exact:
        lam = bm[0] if D == 1 or bm[0] == 0.0 or not math.isfinite(bm[0]) else rn_frac(Fraction(bm[0]) * D)
    else:
        lam = bm[0] if abs(det - 1.0) <= 1e-12 else bm[0] * det
    out = bm_new(lam, bm_w0(zr2, lam, port and r18), port)
    if out[0][0] == "E":
        return out
    return out + [("f", -q[0][1])]


def bm_stability(L, r1, r2, r18=False):
    """g₁, g₂, g₁g₂ and Rust's stability test, or the error; r18=True for the port's g₁g₂ (row 18, M3 part 2d-3a): the
    53-bit g's product rounded once (Rust's own where both g are finite, which the harness checks)."""
    if not bm_pos(L):
        return None, ip_err(f"cavity length must be positive and finite, got {rust_display(L)}")
    if math.isnan(r1) or math.isnan(r2):
        return None, ip_err("mirror radii must not be NaN")
    if abs(r1) < 1e-30 or abs(r2) < 1e-30:
        return None, dz_err("mirror radius of curvature cannot be zero")
    g1, g2 = 1.0 - fdiv(L, r1), 1.0 - fdiv(L, r2)
    gp = g1 * g2
    if r18:
        gp = ux_fin(ux_mul(bm_g53(L, r1), bm_g53(L, r2), BM_EXACT))
    return (g1, g2, gp, 0.0 <= gp <= 1.0), None


def bm_stable34(L, r1, r2) -> bool:
    """ADR 0002 row 34: 0 ≤ (1 − L/R₁)(1 − L/R₂) ≤ 1 in exact arithmetic, a flat mirror's L/R being 0."""
    def g(r):
        return Fraction(1) if math.isinf(r) else 1 - Fraction(L) / Fraction(r)
    p = g(r1) * g(r2)
    return 0 <= p <= 1


def bm_two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def bm_sum3(a, b, c):
    """The port's compensated a + b + c (_bj_beam_sum3): two TwoSums, their errors added, then to the sum."""
    s1, t1 = bm_two_sum(a, b)
    s2, t2 = bm_two_sum(s1, c)
    return s2 + (t1 + t2)


def bm_ux(x):
    """kimiya's _bj_k_ux_from / _bj_k_ux_norm: (s, e), 1 ≤ |s| < 2, x = s·2^e; a zero or special as (x, 0)."""
    return bm_ux_norm(x, 0)


def bm_ux_norm(r, e):
    if r == 0.0 or not math.isfinite(r):
        return r, 0
    m, x = math.frexp(r)
    return m * 2.0, e + x - 1


def bm_ux_mul(a, b):
    return bm_ux_norm(a[0] * b[0], a[1] + b[1])


def bm_ux_div(a, b):
    return bm_ux_norm(fdiv(a[0], b[0]), a[1] - b[1])


def bm_ux_sqrt(a):
    s, e = a
    if s <= 0.0 or not math.isfinite(s):
        return fsqrt(s), 0
    odd = e & 1
    return bm_ux_norm(math.sqrt(s * 2.0 if odd else s), (e - odd) // 2)


def bm_waist34(L, r1, r2, lam):
    """The port's w₀ (ADR 0002 row 34) for a stable cavity, not planar nor confocal: w₀² = (λ/π)·√(L(R₁ − L)(R₂ − L)
    (R₁ + R₂ − L))/|R₁ + R₂ − 2L|, or (λ/π)·√(L(R − L)) with one flat mirror; its sums of the inputs (scaled by 2^-4
    past 2^1020) compensated, its products with an unbounded exponent, w₀ rounded once. None where R₁ + R₂ − 2L is 0."""
    k = 4 if max(abs(x) for x in (L, r1, r2) if math.isfinite(x)) >= BM_W_BIG else 0
    sc = 2.0 ** -k
    l, a, b = L * sc, r1 * sc, r2 * sc
    lp = bm_ux_div(bm_ux(lam), bm_ux(SC_PI))
    if math.isinf(r1) or math.isinf(r2):
        fv = (b if math.isinf(r1) else a) - l
        w = bm_ux_mul(bm_ux_sqrt(bm_ux_mul(bm_ux(L), bm_ux(abs(fv)))), lp)
    else:
        f1, f2 = a - l, b - l
        f3, f4 = bm_sum3(a, b, -l), bm_sum3(a, b, -(2.0 * l))
        if f4 == 0.0:
            return None
        pr = bm_ux_mul(bm_ux_mul(bm_ux_mul(bm_ux(L), bm_ux(abs(f1))), bm_ux(abs(f2))), bm_ux(abs(f3)))
        w = bm_ux_div(bm_ux_mul(bm_ux_sqrt(pr), lp), bm_ux(abs(f4)))
    if w[0] == 0.0:
        return 0.0
    return rn_sqrt(Fraction(w[0]) * Fraction(2) ** (w[1] + k // 2))


def bm_rn_root4(v: Fraction) -> float:
    """RN(v^(1/4)) for a rational v > 0, exactly (rn_sqrt's method: the integer fourth root, then the midpoint test)."""
    p, q = v.numerator, v.denominator
    lf = p.bit_length() - q.bit_length()
    if (p << max(0, -lf)) < (q << max(0, lf)):
        lf -= 1
    e = lf // 4
    k = max(e - 52, -1074)
    num, den = (p, q << (4 * k)) if k >= 0 else (p << (-4 * k), q)
    m = math.isqrt(math.isqrt(num // den))
    if 16 * num > (2 * m + 1) ** 4 * den or (16 * num == (2 * m + 1) ** 4 * den and m % 2 == 1):
        m += 1
    r = Fraction(m) * Fraction(2) ** k
    return math.inf if r >= Fraction(2) ** 1024 else float(r)


def bm_waist_exact(L, r1, r2, lam) -> float:
    """w₀ of the Kogelnik form in exact arithmetic (π as Rust's double), rounded once."""
    F = Fraction
    lp2 = F(lam) ** 2 / F(SC_PI) ** 2
    if math.isinf(r1) or math.isinf(r2):
        r = r2 if math.isinf(r1) else r1
        m4 = lp2 * F(L) * abs(F(r) - F(L))
    else:
        a, b, l = F(r1), F(r2), F(L)
        m4 = lp2 * l * abs((a - l) * (b - l) * (a + b - l)) / (a + b - 2 * l) ** 2
    return 0.0 if m4 == 0 else bm_rn_root4(m4)


def bm_eval(fn, v, P, port=False, r18=True):
    """beam.rs's outputs for a row on the primitives P; port=True for the port's field (conjugated), LG power
    (row 32), resonators (row 34) and, unless r18=False, its chains at their range edges (row 18, M3 part 2d-3a).
    None for another name."""
    fl = lambda xs: [("f", x) for x in xs]                       # noqa: E731
    e18 = port and r18
    if fn == "GaussianBeam::new":
        return bm_new(v[0], v[1], port)
    if fn.startswith("GaussianBeam::"):
        bm, z = v[:3], (v[3] if len(v) > 3 else None)
        name = fn.split("::")[1]
        if name == "q":
            return fl([z, bm[2]])
        ok3 = e18 and z is not None and bm_fin(bm[1], z, bm[2]) and bm[2] != 0
        if name == "spot_size":
            return fl([ux_fin(bm_spot53(bm, z)) if ok3 else bm_spot(bm, z)])
        if name == "radius_of_curvature":
            if abs(z) < 1e-30:
                return ip_err("radius of curvature is infinite at the beam waist")
            if e18 and bm_fin(z, bm[2]):
                return fl([ux_fin(ux_mul(ux(z), bm_one_sq(bm[2], z), BM_EXACT))])
            ratio = fdiv(bm[2], z)
            return fl([z * (1.0 + ratio * ratio)])
        if name == "gouy_phase":
            if e18 and bm_fin(z, bm[2]) and bm[2] != 0:
                return fl([bm_gouy_ux(z, bm[2], P)])
            return fl([P["atan"](fdiv(z, bm[2]))])
        if name == "divergence":
            if port and math.isfinite(bm[0]) and math.isfinite(bm[1]) and bm[1] != 0.0:
                return fl([rn_mono([bm[0]], [SC_PI, bm[1]])])          # row 13: rounded once
            return fl([fdiv(bm[0], SC_PI * bm[1])])
        if name == "peak_intensity_factor":
            if ok3:
                w = bm_spot53(bm, z)
                return fl([ux_fin(ux_div(ux(2.0), ux_mul(ux_mul(ux(SC_PI), w), w), BM_EXACT))])
            w = bm_spot(bm, z)
            return fl([fdiv(2.0, SC_PI * w * w)])
        if name in ("confocal_parameter", "depth_of_focus"):
            return fl([2.0 * bm[2]])
        return None
    if fn in ("AbcdMatrix::identity", "AbcdMatrix::default"):
        return fl([1.0, 0.0, 0.0, 1.0])
    if fn == "AbcdMatrix::new":
        return fl(v[:4])
    if fn == "AbcdMatrix::free_space":
        return fl([1.0, v[0], 0.0, 1.0])
    if fn in ("AbcdMatrix::thin_lens", "AbcdMatrix::curved_mirror"):
        what, k = ("focal length", -1.0) if fn.endswith("thin_lens") else ("mirror radius", -2.0)
        if math.isnan(v[0]):
            return ip_err(f"{what} must not be NaN")
        if abs(v[0]) < 1e-30:
            return dz_err(f"{what} cannot be zero")
        return fl([1.0, 0.0, fdiv(k, v[0]), 1.0])
    if fn == "AbcdMatrix::flat_interface":
        n1, n2 = v
        if math.isnan(n1) or math.isnan(n2):
            return ip_err("refractive indices must not be NaN")
        if abs(n2) < 1e-30:
            return dz_err("refractive index n₂ cannot be zero")
        return fl([1.0, 0.0, 0.0, fdiv(n1, n2)])
    if fn == "AbcdMatrix::curved_interface":
        n1, n2, rad = v
        if math.isnan(n1) or math.isnan(n2) or math.isnan(rad):
            return ip_err("refractive indices and radius must not be NaN")
        if abs(n2) < 1e-30:
            return dz_err("refractive index n₂ cannot be zero")
        if abs(rad) < 1e-30:
            return dz_err("interface radius cannot be zero")
        if e18 and bm_fin(n1, n2, rad):
            c = ux_fin(ux_div(ux_sub(ux(n1), ux(n2)), ux_mul(ux(n2), ux(rad)), BM_EXACT))
            return fl([1.0, 0.0, c, fdiv(n1, n2)])
        return fl([1.0, 0.0, fdiv(n1 - n2, n2 * rad), fdiv(n1, n2)])
    if fn.startswith("AbcdMatrix::"):
        a, b, c, d = v[:4]
        name = fn.split("::")[1]
        def dot2(p, x, q, y):
            return bm_dot2(p, x, q, y) if e18 and bm_fin(p, x, q, y) else p * x + q * y
        if name == "determinant":
            return fl([dot2(a, d, -b, c)])
        if name == "apply_ray":
            y, th = v[4:6]
            return fl([dot2(a, y, b, th), dot2(c, y, d, th)])
        if name == "compose":
            e, f_, g, h = v[4:8]
            return fl([dot2(a, e, b, g), dot2(a, f_, b, h), dot2(c, e, d, g), dot2(c, f_, d, h)])
        if name == "propagate_beam":
            return bm_propagate(v[:4], v[4], v[5], port)
        if name == "transform_beam_with_waist_position":
            return bm_transform(v[:4], v[4:7], port, r18=r18)
        if name == "transform_beam":
            out = bm_transform(v[:4], v[4:7], port, r18=r18)
            return out if out[0][0] == "E" else out[:3]
        return None
    if fn == "beam::resonator_stability":
        st, bad = bm_stability(*v, r18=e18)
        if bad:
            return bad
        return fl(st[:3]) + [("i", int(bm_stable34(*v) if port else st[3]))]
    if fn == "beam::resonator_beam_waist":
        L, r1, r2, lam = v
        st, bad = bm_stability(L, r1, r2, r18=e18)
        if bad:
            return bad
        g1, g2, gp, ok = st
        if port:
            ok = bm_stable34(L, r1, r2)
        if not ok:
            return ip_err(f"cavity is unstable (g₁g₂ = {rust_fixed(gp, 4)}), no confined mode exists")
        if not bm_pos(lam):
            return ip_err(f"wavelength must be positive and finite, got {rust_display(lam)}")
        if port:
            if math.isinf(r1) and math.isinf(r2):
                return dz_err("planar cavity (g₁ = g₂ = 1) has no confined mode")
            if r1 == L and r2 == L:
                return fl([rn_sqrt(Fraction(L) * Fraction(lam) / Fraction(2.0 * SC_PI))])   # row 13
            w = bm_waist34(L, r1, r2, lam)
            return dz_err("planar cavity (g₁ = g₂ = 1) has no confined mode") if w is None else fl([w])
        s = g1 + g2 - 2.0 * gp
        if s == 0.0:
            if g1 == 0.0 and g2 == 0.0:
                return fl([fsqrt(fdiv(L * lam, 2.0 * SC_PI))])
            return dz_err("planar cavity (g₁ = g₂ = 1) has no confined mode")
        return fl([fsqrt(fdiv(fdiv(L * lam, SC_PI) * fsqrt(gp * (1.0 - gp)), abs(s)))])
    if fn == "beam::transverse_mode_spacing":
        fsr, g1, g2 = v
        if not bm_pos(fsr):
            return ip_err(f"free spectral range must be positive and finite, got {rust_display(fsr)}")
        gp = g1 * g2
        ok = 0.0 <= gp <= 1.0
        if port and math.isfinite(g1) and math.isfinite(g2):
            ok = 0 <= Fraction(g1) * Fraction(g2) <= 1          # ADR 0002 row 34: the exact product
        if not ok:
            return ip_err(f"cavity is unstable (g₁g₂ = {rust_fixed(gp, 4)})")
        root = fsqrt(gp)
        arg = -root if (g1 < 0.0 or g2 < 0.0) else root
        if e18:
            # The chain to 53 bits: √(g₁g₂) is then a normal double or 0, or below 2^-1022, where arccos(±r) is
            # RN(π/2) as for 0 (more than 2^-55 from a midpoint), and Δν_FSR/π times it is rounded once.
            r53 = ux_sqrt(ux_mul(ux(g1), ux(g2)))
            ac = P["acos"](0.0) if abs(r53[0]) < BM_MIN else P["acos"](math.copysign(float(r53[0]), arg))
            return fl([ux_fin(ux_mul(ux_div(ux(fsr), ux(SC_PI)), ux(ac), BM_EXACT))])
        return fl([fdiv(fsr, SC_PI) * P["acos"](arg)])
    if fn == "beam::hermite_gaussian":
        return fl([bm_hg(v[:3], int(v[3]), int(v[4]), v[5], v[6], v[7], P, e18)])
    if fn == "beam::hermite_gaussian_field":
        return bm_hgf(v[:3], int(v[3]), int(v[4]), v[5], v[6], v[7], P, port, r18)
    if fn == "beam::laguerre_gaussian_intensity":
        return fl([bm_lg(v[:3], int(v[3]), int(v[4]), v[5], v[6], P, port, e18)])
    return None


def bm_harness(fn, v, P, r18=True):
    """The parity harness's reading of a row (tests/parity.tcyr's _par_beam): the port's function on the row's
    numbers, the Hermite–Gaussian field conjugated back to the oracle's convention; r18=False without row 18's
    range edges (M3 part 2d-3a)."""
    out = bm_eval(fn, v, P, port=True, r18=r18)
    if fn == "beam::hermite_gaussian_field":
        return [out[0], ("f", -out[1][1])]
    return out


def bm_lines(path: Path):
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, cls, ins, outs, _note = line.split("\t")
        toks = [] if ins == "-" else [parse_tok(x) for x in ins.split(" ")]
        yield fn, cls, ins, outs, [b for _k, b in toks]


def validate_beam(path: Path) -> list:
    """beam.rs transcribed (bm_eval, Rust's forms) on glibc's primitives, against every row; and the port's w₀ (ADR
    0002 row 34) within BM_W_ULPS of the exact value on every row it computes."""
    errs = []
    for n, (fn, _cls, _ins, outs, v) in enumerate(bm_lines(path), 1):
        want = bm_eval(fn, v, BM_P_GLIBC)
        if want is None:
            errs.append(f"beam row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            errs.append(f"beam row {n}: {fn}{tuple(v)} -> {wire(want)}, oracle {outs}")
        if fn == "beam::resonator_beam_waist":
            ulps = bm_waist_ulps(v)
            if ulps is not None and ulps > BM_W_ULPS:
                errs.append(f"beam row {n}: the port's w₀{tuple(v)} is {ulps} ulps from the exact value")
    return errs


def bm_waist_ulps(v):
    """The port's w₀ for a waist row against the exact one, in ulps (None where it computes no w₀: an error, the
    confocal limit, or a value past the range)."""
    L, r1, r2, lam = v
    out = bm_eval("beam::resonator_beam_waist", v, BM_P_GLIBC, port=True)
    if out[0][0] != "f" or (r1 == L and r2 == L) or not math.isfinite(out[0][1]):
        return None
    got, exact = out[0][1], bm_waist_exact(L, r1, r2, lam)
    if not math.isfinite(exact):
        return None
    return abs(f_to_bits(got) - f_to_bits(exact))


def beam_corrections(path: Path):
    """The class-C beam rows whose outputs change when atan, acos, exp, cos and sin are correctly rounded."""
    def fixes(_rows):
        out = []
        for fn, cls, ins, outs, v in bm_lines(path):
            if cls != "C":
                continue
            want = bm_eval(fn, v, BM_P_MPFR)
            if not toks_same(bm_harness(fn, v, BM_P_MPFR), want):
                continue                    # an ADR 0002 mapping's (a row is in one file or the other)
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if toks_same(want, old):
                continue
            out.append((fn, ins, wire(want), f"oracle {outs}; correctly rounded primitives give {wire(want)}"))
        return out
    return fixes


def beam_adr_rows(path: Path) -> list:
    """ADR 0002 mappings for beam.tsv: each row whose harness reading (bm_harness, on the port's correctly rounded
    primitives) differs from Rust's (the corrected oracle for class C): row 13 for z_R, the divergence and the confocal
    waist rounded once (M3 part 2b), row 32 for the LG power at l = i32::MIN, row 34 for the resonators (M3 part 2a-2),
    row 17 for propagate_beam's exact threshold and q_out (M3 part 2c-2), and for a transform the first of row 13
    (its new z_R rounded once), row 35 (its exact determinant, M3 part 2a-3) and row 17 (its q_out) that accounts for
    the whole difference on its own, row 35 where only both together do; row 18 wherever the range edges' chains
    (M3 part 2d-3a) change the reading, whatever else does; row 5 otherwise (the field's conjugation, should it fail
    to be exact)."""
    out = []
    for fn, cls, ins, outs, v in bm_lines(path):
        P = BM_P_MPFR if cls == "C" else BM_P_GLIBC
        expect = bm_eval(fn, v, P)
        port = bm_harness(fn, v, P)
        if toks_same(port, expect):
            continue
        if not toks_same(bm_harness(fn, v, P, r18=False), port):
            row = 18
        elif fn in ("GaussianBeam::new", "GaussianBeam::divergence") or (
                fn == "beam::resonator_beam_waist" and v[1] == v[0] and v[2] == v[0]):
            row = 13
        elif fn in BM_RES34:
            row = 34
        elif fn == "AbcdMatrix::propagate_beam":
            row = 17
        elif fn in ("AbcdMatrix::transform_beam", "AbcdMatrix::transform_beam_with_waist_position"):
            def alone(r35, r17):
                o = bm_transform(v[:4], v[4:7], port=True, r35=r35, r17=r17, r18=False)
                return o[:3] if fn == "AbcdMatrix::transform_beam" and o[0][0] != "E" else o
            if toks_same(alone(False, False), port):
                row = 13
            elif toks_same(alone(True, False), port):
                row = 35
            elif toks_same(alone(False, True), port):
                row = 17
            else:
                row = 35
        elif fn == "beam::laguerre_gaussian_intensity" and abs(int(v[4])) == 1 << 31:
            row = 32
        else:
            row = 5
        out.append((fn, ins, wire(port), str(row), f"oracle {outs}; ADR 0002 row {row}"))
    return out


# ── maxwell: 1.2.0:src/maxwell.rs ──────────────────────────────────────────────────────────
def validate_maxwell(root: Path, path: Path) -> list:
    """maxwell.rs transcribed in its order of operations (class A: + − × ÷ and sqrt), its checks and error texts."""
    c = golden_consts(root)
    EPS0, MU0 = c["field::EPSILON_0"], c["field::MU_0"]
    _header, rows = read_tsv(path)

    def material(e, m):
        if math.isnan(e) or e <= 0.0:
            return [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(e)} (must be > 0)")]
        if math.isnan(m) or m <= 0.0:
            return [("E", "InvalidPermeability"), ("s", f"invalid permeability: {rust_display(m)} (must be > 0)")]
        return None

    def positive(name, x, tail=""):
        if math.isnan(x) or x <= 0.0:
            return ip_err(f"{name} must be positive{tail}, got {rust_display(x)}")
        return None

    errs = []
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [b for _k, b in ins]
        if fn == "maxwell::gauss_electric_divergence":
            want = [("f", fdiv(v[0], EPS0))]
        elif fn == "maxwell::gauss_magnetic_divergence":
            want = [("f", 0.0)]
        elif fn == "maxwell::free_space_impedance":
            want = [("f", fsqrt(fdiv(MU0, EPS0)))]
        elif fn == "maxwell::displacement_current":
            want = ok3((v[0] * EPS0, v[1] * EPS0, v[2] * EPS0))
        elif fn in ("maxwell::wave_speed", "maxwell::refractive_index", "maxwell::impedance"):
            want = material(v[0], v[1])
            if want is None:
                if fn == "maxwell::wave_speed":
                    want = [("f", fdiv(1.0, fsqrt(v[0] * v[1])))]
                elif fn == "maxwell::refractive_index":
                    want = [("f", fsqrt(v[0] * v[1]))]
                else:
                    want = [("f", fsqrt(fdiv(v[1], v[0])))]
        elif fn in ("maxwell::wavelength", "maxwell::frequency"):
            first = "frequency" if fn == "maxwell::wavelength" else "wavelength"
            want = positive(first, v[0]) or positive("velocity", v[1]) or [("f", fdiv(v[1], v[0]))]
        elif fn == "maxwell::skin_depth":
            want = (positive("angular frequency", v[0], " for skin depth")
                    or positive("permeability", v[1], " for skin depth")
                    or positive("conductivity", v[2], " for skin depth"))
            if want is None:
                denom = v[0] * v[1] * v[2]
                want = [("f", fsqrt(fdiv(2.0, denom)))]
        else:
            errs.append(f"maxwell row {n}: no transcription for {fn}")
            continue
        rows_agree(fn, v, outs, want, "maxwell", n, errs)
    return errs


# ── charge: 1.2.0:src/charge.rs ────────────────────────────────────────────────────────────
def validate_charge(root: Path, path: Path, sink=None, P=None) -> list:
    """charge.rs transcribed in its order of operations (class A), its checks and error texts; the PointCharge
    methods through field.rs's transcriptions above. A sink as validate_field's (charge has no class-C row)."""
    c = golden_consts(root)
    K, MU0 = c["field::COULOMB_K"], c["field::MU_0"]
    E, ME, MP = c["charge::ELEMENTARY_CHARGE"], c["charge::ELECTRON_MASS"], c["charge::PROTON_MASS"]
    _header, rows = read_tsv(path)

    def pc(q, mass, pos, vel):
        return [("f", x) for x in [q, mass, *pos, *vel]]

    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])

    def lorentz(q, vel, e, b):
        vb = cross(vel, b)
        return ok3(tuple((e[i] + vb[i]) * q for i in range(3)))

    def check_mass(mass, what):
        if mass == 0.0:
            return dz_err(f"mass cannot be zero for {what}")
        if math.isnan(mass) or mass <= 0.0:
            return ip_err(f"mass must be positive for {what}, got {rust_display(mass)}")
        return None

    errs = []
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [b for _k, b in ins]
        if fn == "PointCharge::new":
            mass = v[1]
            if math.isnan(mass) or mass <= 0.0:
                want = ip_err("mass must be positive, got " + rust_display(mass))
            else:
                want = pc(v[0], mass, v[2:5], v[5:8])
        elif fn == "PointCharge::electron":
            want = pc(-E, ME, v[0:3], (0.0, 0.0, 0.0))
        elif fn == "PointCharge::proton":
            want = pc(E, MP, v[0:3], (0.0, 0.0, 0.0))
        elif fn == "PointCharge::electric_field_at":
            r = point_e_k(K, v[0], v[2:5], v[8:11])
            want = r if r is SINGULAR else r[0]
        elif fn == "PointCharge::electric_potential_at":
            want = point_v_k(K, v[0], v[2:5], v[8:11])
        elif fn == "PointCharge::magnetic_field_at":
            want = moving_b_k(MU0, v[0], v[2:5], v[5:8], v[8:11])
        elif fn == "PointCharge::lorentz_force_in":
            want = lorentz(v[0], v[5:8], v[8:11], v[11:14])
        elif fn == "charge::coulomb_force":
            q1, a, q2, b = v[0], v[2:5], v[8], v[10:13]
            dx, dy, dz = a[0] - b[0], a[1] - b[1], a[2] - b[2]
            r_sq = dx * dx + dy * dy + dz * dz
            if cut_r2(r_sq, a, b):
                want = SINGULAR
            else:
                inv_r = fdiv(1.0, fsqrt(r_sq))
                fct = K * q1 * q2 * inv_r * inv_r * inv_r
                want = ok3((fct * dx, fct * dy, fct * dz))
        elif fn == "charge::lorentz_force":
            want = lorentz(v[0], v[1:4], v[4:7], v[7:10])
        elif fn in ("charge::dipole_moment", "charge::potential_energy"):
            want = [("f", v[0] * v[1])]
        elif fn == "charge::coulomb_potential_energy":
            want = radial_check(v[2]) or [("f", fdiv(K * v[0] * v[1], v[2]))]
        elif fn == "charge::cyclotron_frequency":
            q, mass, bm = v
            want = check_mass(mass, "cyclotron frequency")
            if want is None and math.isnan(q):
                want = ip_err("charge must not be NaN")
            if want is None and (math.isnan(bm) or bm < 0.0):
                want = ip_err("|B| must be non-negative, got " + rust_display(bm))
            if want is None:
                want = [("f", fdiv(abs(q) * bm, mass))]
        elif fn == "charge::larmor_radius":
            mass, vp, q, bm = v
            want = check_mass(mass, "Larmor radius")
            if want is None and (math.isnan(vp) or math.isnan(q)):
                want = ip_err("v_perp and charge must not be NaN")
            if want is None and q == 0.0:
                want = dz_err("charge cannot be zero for Larmor radius")
            if want is None and bm == 0.0:
                want = dz_err("|B| cannot be zero for Larmor radius")
            if want is None and (math.isnan(bm) or bm <= 0.0):
                want = ip_err("|B| must be positive, got " + rust_display(bm))
            if want is None:
                want = [("f", fdiv(fdiv(mass * abs(vp), abs(q)), bm))]
        else:
            if sink is not None:
                sink.append(None)
                continue
            errs.append(f"charge row {n}: no transcription for {fn}")
            continue
        if sink is not None:
            sink.append(want)
            continue
        rows_agree(fn, v, outs, want, "charge", n, errs)
    return errs


# ── rf (M4 part 1a) ──────────────────────────────────────────────────────────────────────────────────────────────
# rf.rs transcribed on the primitives P: hisab's Complex (√(re² + im²) for norm, atan2 for arg, from_polar as
# r·cos θ, r·sin θ), the module's own Smith division and reciprocal, Rust's operation order. A usize input is its
# 64-bit word.
RF_P_GLIBC = dict(GLIBC_P, log10=LIBM.log10, acos=LIBM.acos)
RF_P_MPFR = dict(MPFR_P, log10=mpfr_ref.log10, acos=lambda x: mpfr_ref.cr("acos", x))
RF_TAU = 6.283185307179586


def rf_cdiv(a, b):
    """rf.rs's cdiv: Smith's algorithm (NaN for a zero divisor)."""
    if abs(b[0]) >= abs(b[1]):
        r = fdiv(b[1], b[0])
        den = b[0] + b[1] * r
        return (fdiv(a[0] + a[1] * r, den), fdiv(a[1] - a[0] * r, den))
    r = fdiv(b[0], b[1])
    den = b[0] * r + b[1]
    return (fdiv(a[0] * r + a[1], den), fdiv(a[1] * r - a[0], den))


def rf_crecip(z):
    """rf.rs's crecip: one division when |z|² is a normal double, Smith's otherwise."""
    d = z[0] * z[0] + z[1] * z[1]
    if sc_normal(d):
        inv = fdiv(1.0, d)
        return (z[0] * inv, -z[1] * inv)
    return rf_cdiv((1.0, 0.0), z)


def rf_fin(*xs) -> bool:
    return all(math.isfinite(x) for x in xs)


def rf_cx(z):
    return [("f", z[0]), ("f", z[1])]


def rf_sqrt_polar(P, z):
    """from_polar(√|z|, arg z / 2): hisab's Complex::sqrt, and the lossy impedance's and the propagation constant's
    last step."""
    return rf_cx(cx_polar(P, fsqrt(cx_abs(z[0], z[1])), P["atan2"](z[1], z[0]) / 2.0))


def rf_zin_ux(z0, zr, zi, beta, length):
    """The port's input impedance with an unbounded exponent (ADR 0002 row 18, M4 part 2d-1): every operation of
    Rust's chain rounded to 53 bits (rnd53, MPFR's widest range for βl's sine and cosine), the last products by Z₀
    once into binary64; (re, im), or the DivisionByZero tokens."""
    ident = lambda v: v                                # noqa: E731
    q = rf_zin_q_ux(z0, zr, zi, ux(beta), ux(length))
    if isinstance(q, list):
        return q
    return (ux_fin(ux_mul(q[0], ux(z0), ident)), ux_fin(ux_mul(q[1], ux(z0), ident)))


def rf_zin_q_ux(z0, zr, zi, beta, length):
    """src/rf.cyr's _bj_rf_zin_q53: the input impedance's 53-bit chain up to Smith's quotient q (Z_in = q·Z₀), for
    model pairs β and l; (q.re, q.im), or the DivisionByZero tokens."""
    r, x, z = ux(zr), ux(zi), ux(z0)
    bl = ux_mul(beta, length)
    s, c = w_trig("sin", bl), w_trig("cos", bl)
    nr, ni = ux_mul(r, c), ux_add(ux_mul(x, c), ux_mul(z, s))
    dr, di = ux_sub(ux_mul(z, c), ux_mul(x, s)), ux_mul(r, s)
    scale = ux_add(z, ux_sqrt(ux_add(ux_mul(r, r), ux_mul(x, x))))
    dm = ux_sqrt(ux_add(ux_mul(dr, dr), ux_mul(di, di)))
    if dm[0] <= ux_mul(ux(1e-15), scale)[0]:
        return dz_err("transmission line input impedance is unbounded (Z₀cos βl + jZ_L sin βl = 0)")
    return rf_cdiv_ux(nr, ni, dr, di)


def rf_cdiv_ux(nr, ni, dr, di, fin=False):
    """rf.rs's Smith division on model pairs, every operation rounded to 53 bits (row 18); with fin the two last
    divisions rounded once into binary64 (floats)."""
    last = (lambda a, b: ux_fin(ux_div(a, b, lambda v: v))) if fin else ux_div
    if abs(dr[0]) >= abs(di[0]):
        q = ux_div(di, dr)
        d = ux_add(dr, ux_mul(di, q))
        return last(ux_add(nr, ux_mul(ni, q)), d), last(ux_sub(ni, ux_mul(nr, q)), d)
    q = ux_div(dr, di)
    d = ux_add(ux_mul(dr, q), di)
    return last(ux_add(ux_mul(nr, q), ni), d), last(ux_sub(ux_mul(ni, q), nr), d)


def ux_atan2(y, x):
    """atan2 of two model pairs to 53 bits (MPFR's widest range); a zero part leaves only the signs, as IEEE's."""
    if y[0] == 0 or x[0] == 0:
        def sgn(a):
            if a[0] == 0:
                return -0.0 if a[1] else 0.0
            return 1.0 if a[0] > 0 else -1.0
        return ux(math.atan2(sgn(y), sgn(x)))
    return wv("atan2", y[0], x[0])


def rf_sqrt_polar_ux(re, im):
    """hisab's z.sqrt() on model pairs (row 18, M4 part 2d-2): |z| = √(re² + im²) and √|z| to 53 bits, arg z / 2
    exactly, the polar products rounded once."""
    ident = lambda t: t                                # noqa: E731
    mag = ux_sqrt(ux_sqrt(ux_add(ux_mul(re, re), ux_mul(im, im))))
    g = ux_atan2(im, re)
    th = (g[0] / 2, g[1])
    return [("f", ux_fin(ux_mul(mag, w_trig("cos", th), ident))),
            ("f", ux_fin(ux_mul(mag, w_trig("sin", th), ident)))]


def rf_lossy_ux(r, l, g, c, w):
    """The port's lossy Z₀ for finite inputs with an unbounded exponent (row 18, M4 part 2d-2)."""
    num, den = (ux(r), ux_mul(ux(w), ux(l))), (ux(g), ux_mul(ux(w), ux(c)))
    if g == 0.0 and den[1][0] == 0:
        if w == 0.0 and c > 0.0:
            if r == 0.0:
                return rf_sqrt_polar_ux(ux_div(ux(l), ux(c)), (Fraction(0), False))
            if r > 0.0:
                return [("f", math.inf), ("f", -math.inf)]
        return [("f", math.nan), ("f", math.nan)]
    return rf_sqrt_polar_ux(*rf_cdiv_ux(num[0], num[1], den[0], den[1]))


def rf_gamma_ux(r, l, g, c, w):
    """The port's propagation constant for finite inputs with an unbounded exponent (row 18, M4 part 2d-2)."""
    a, b = (ux(r), ux_mul(ux(w), ux(l))), (ux(g), ux_mul(ux(w), ux(c)))
    pr = ux_sub(ux_mul(a[0], b[0]), ux_mul(a[1], b[1]))
    pi = ux_add(ux_mul(a[0], b[1]), ux_mul(a[1], b[0]))
    return rf_sqrt_polar_ux(pr, pi)


def rf_zin(P, z0, zr, zi, beta, length):
    """input_impedance_lossless_complex: (re, im), or an error's tokens. With RF18 on, the port's: Rust's chain at
    an unbounded exponent (rf_zin_ux)."""
    if not (math.isfinite(z0) and z0 > 0.0):
        return ip_err(f"Z₀ must be finite and positive, got {rust_display(z0)}")
    if not rf_fin(zr, zi):
        return ip_err(f"Z_L must be finite, got {cx_fmt(zr, zi)}")
    bl = beta * length
    if not (rf_fin(beta, length) if RF18["on"] else math.isfinite(bl)):
        return ip_err(f"electrical length βl must be finite, got β={rust_display(beta)}, l={rust_display(length)}")
    if RF18["on"]:
        return rf_zin_ux(z0, zr, zi, beta, length)
    s, c = P["sin"](bl), P["cos"](bl)
    num = (zr * c, zi * c + z0 * s)
    den = (z0 * c - zi * s, zr * s)
    scale = z0 + cx_abs(zr, zi)
    den_mag = cx_abs(den[0], den[1])
    if math.isnan(den_mag) or den_mag <= 1e-15 * scale:
        return dz_err("transmission line input impedance is unbounded (Z₀cos βl + jZ_L sin βl = 0)")
    q = rf_cdiv(num, den)
    return (q[0] * z0, q[1] * z0)


def rf_insertion(P, g):
    if g >= 1.0:
        return ip_err("total reflection — infinite insertion loss")
    if math.isnan(g) or g < 0.0:
        return ip_err(f"|Γ| must be in [0, 1), got {rust_display(g)}")
    return [("f", -10.0 * P["log10"](1.0 - g * g))]


RF_2M480 = 2.0 ** -480


def k_two_prod(a, b):
    """src/crmath_kx.cyr's _bj_k_two_prod, operation for operation (Dekker's TwoProduct, Veltkamp's split)."""
    p = a * b
    ca = 134217729.0 * a
    ah = ca - (ca - a)
    al = a - ah
    cb = 134217729.0 * b
    bh = cb - (cb - b)
    bl = b - bh
    return p, (al * bl) - (((p - (ah * bh)) - (al * bh)) - (ah * bl))


def fast_two_sum(a, b):
    s = a + b
    return s, b - (s - a)


def g_grow(ex, b):
    """src/crmath_gamma.cyr's _bj_g_grow: Shewchuk's Grow-Expansion with zero elimination."""
    q, out = b, []
    for e in ex:
        ss = q + e
        bb = ss - q
        hh = (q - (ss - bb)) + (e - bb)
        if hh != 0.0:
            out.append(hh)
        q = ss
    if q != 0.0:
        out.append(q)
    return out


def g_compress(ex):
    """src/crmath_gamma.cyr's _bj_g_compress: Shewchuk's Compress, then its top two components renormalised."""
    k = len(ex)
    g = [0.0] * 16
    q0, bottom = ex[k - 1], k - 1
    for i in range(k - 2, -1, -1):
        s, r = fast_two_sum(q0, ex[i])
        if r != 0.0:
            g[bottom] = s
            bottom -= 1
            q0 = r
        else:
            q0 = s
    g[bottom] = q0
    q1, rs = g[bottom], []
    for m in range(bottom + 1, k):
        s2, r2 = fast_two_sum(g[m], q1)
        if r2 != 0.0:
            rs.append(r2)
        q1 = s2
    return fast_two_sum(q1, rs[-1] if rs else 0.0)


def rf_stub_root(rl, xl, z0, disc):
    """src/rf.cyr's _bj_rf_stub_root (ADR 0002 row 39): the cancelling root N/(Z₀(X_L ± disc)),
    N = R_L(Z₀ − R_L) − X_L² from TwoProduct's parts in one expansion, on inputs scaled into max(Z₀, |X_L|) ∈ [1, 2);
    NaN to keep Rust's."""
    ax = abs(xl)
    if xl > 0.0:
        if 2.0 * disc < xl or disc > 2.0 * xl:
            return math.nan
    elif xl == 0.0 or 2.0 * disc < ax or disc > 2.0 * ax:
        return math.nan
    m = max(z0, ax)
    be = (f_to_bits(m) >> 52) & 2047
    if be < 1 or be > 2045:
        return math.nan
    s = struct.unpack("<d", struct.pack("<Q", (2046 - be) << 52))[0]
    r, z, x, d = rl * s, z0 * s, xl * s, disc * s
    if r < RF_2M480 or z < RF_2M480 or abs(x) < RF_2M480:
        return math.nan
    return rf_stub_root_core(r, z, x, d, xl)


def rf_stub_root_core(r, z, x, d, xl):
    """src/rf.cyr's _bj_rf_stub_root_core: N = r·z − r² − x² from TwoProduct's parts, grown and compressed, over
    z·(x ± d)."""
    (a1, b1), (a2, b2), (a3, b3) = k_two_prod(r, z), k_two_prod(r, r), k_two_prod(x, x)
    ex = []
    for part in (a1, -a2, -a3, b1, -b2, -b3):
        ex = g_grow(ex, part)
    n = g_compress(ex)[0] if ex else 0.0
    w = x - d if xl < 0.0 else x + d
    return n / (z * w)


def rf_stub_root_ux(rl, xl, z0, disc):
    """src/rf.cyr's _bj_rf_stub_root_ux (M4 part 2d-3b): the region test on the 53-bit disc, the scaling by
    max(Z₀, |X_L|)'s exponent, each scaled value rounded into binary64, the same core; NaN to keep the formula."""
    if xl == 0.0:
        return math.nan
    ax = Fraction(abs(xl))
    if 2 * disc[0] < ax or disc[0] > 2 * ax:
        return math.nan
    me = binade(max(Fraction(z0), ax))
    sc = Fraction(2) ** -me
    r, z, xa, d = (rn_frac(Fraction(v) * sc) for v in (rl, z0, ax, disc[0]))
    if r < RF_2M480 or z < RF_2M480 or xa < RF_2M480:
        return math.nan
    return rf_stub_root_core(r, z, xa if xl > 0 else -xa, d, xl)


def rf_stub_exact(rl, xl, z0):
    """The two roots (X_L ± disc)/(R_L − Z₀) to 200 digits, as Decimals: the accuracy check's reference."""
    with decimal.localcontext() as ctx:
        ctx.prec = 200
        r, x, z = decimal.Decimal(rl), decimal.Decimal(xl), decimal.Decimal(z0)
        disc = (r * ((z - r) ** 2 + x * x) / z).sqrt()
        return (x + disc) / (r - z), (x - disc) / (r - z)


def rf_atan53(t):
    """src/crmath_vx.cyr's _bj_vx_bm_atan53 on a model pair: t itself below 2^-1022, ±RN(π/2) from 2^1024, else the
    double t's correctly rounded arctangent."""
    if t[0] == 0 or binade(t[0]) < -1022:
        return t
    if binade(t[0]) > 1023:
        return ux(-math.pi / 2 if t[0] < 0 else math.pi / 2)
    return ux(MPFR_P["atan"](float(t[0])))


def rf_stub_d_ux(t):
    """src/rf.cyr's _bj_rf_stub_d_ux: (d rounded once from its last operation, d's 53-bit value)."""
    ident = lambda v: v                                # noqa: E731
    a, tau, half = rf_atan53(t), ux(RF_TAU), ux(0.5)
    d = ux_div(a, tau)
    if d[0] < 0:
        return ux_fin(ux_add(d, half, ident)), ux_add(d, half)
    return ux_fin(ux_div(a, tau, ident)) + 0.0, (d[0], False) if d[0] == 0 else d


def rf_stub_len_ux(rl, xl, z0, d):
    """src/rf.cyr's _bj_rf_stub_len_ux: ℓ/λ for the 53-bit d, or the input impedance's DivisionByZero tokens."""
    ident = lambda v: v                                # noqa: E731
    q = rf_zin_q_ux(z0, rl, xl, ux(RF_TAU), d)
    if isinstance(q, list):
        return q
    z = ux(z0)
    zr, zi = ux_mul(q[0], z), ux_mul(q[1], z)
    inv = ux_div(ux(1.0), ux_add(ux_mul(zr, zr), ux_mul(zi, zi)))
    yim = ux_mul((-zi[0], not zi[1]), inv)
    g = ux_atan2(ux_div(ux(1.0), z), yim)
    return ux_fin(ux_div(g, ux(RF_TAU), ident))


def rf_stub_ux(rl, xl, z0, port):
    """The port's stub match with an unbounded exponent (ADR 0002 row 18, M4 part 2d-3b): [d₁, ℓ₁, d₂, ℓ₂] sorted by
    d, or an error's tokens. port: 2a-1's cancellation-free root (row 39); RF17: the exact band."""
    if rf_within12(rl, z0, z0):
        sols = [rf_stub_d_ux(ux_div(ux(-xl), ux_mul(ux(2.0), ux(z0)))), (0.25, (Fraction(1, 4), False))]
    else:
        r, x, z = ux(rl), ux(xl), ux(z0)
        zd = ux_sub(z, r)
        disc = ux_sqrt(ux_div(ux_mul(r, ux_add(ux_mul(zd, zd), ux_mul(x, x))), z))
        df = ux_sub(r, z)
        ta, tb = ux_div(ux_add(x, disc), df), ux_div(ux_sub(x, disc), df)
        tc = rf_stub_root_ux(rl, xl, z0, disc) if port else math.nan
        if not math.isnan(tc):
            if xl > 0.0:
                tb = ux(tc)
            else:
                ta = ux(tc)
        sols = [rf_stub_d_ux(ta), rf_stub_d_ux(tb)]
    out = []
    for dv, dc in sols:
        lv = rf_stub_len_ux(rl, xl, z0, dc)
        if isinstance(lv, list):
            return lv
        out.append((dv, lv))
    if out[1][0] < out[0][0]:
        out = [out[1], out[0]]
    return [("f", out[0][0]), ("f", out[0][1]), ("f", out[1][0]), ("f", out[1][1])]


def rf_stub(P, zr, zi, z0, port=False):
    """single_stub_match_complex: [d₁, ℓ₁, d₂, ℓ₂] sorted by d, or an error's tokens. port: the cancelling
    root without its cancellation (ADR 0002 row 39)."""
    if not (math.isfinite(z0) and z0 > 0.0):
        return ip_err(f"Z₀ must be finite and positive, got {rust_display(z0)}")
    if not rf_fin(zr, zi):
        return ip_err(f"Z_L must be finite, got {cx_fmt(zr, zi)}")
    rl, xl = zr, zi
    if rl <= 0.0:
        return ip_err(f"load resistance must be positive for a stub match, got {rust_display(rl)}")
    if RF18["on"]:
        return rf_stub_ux(rl, xl, z0, port)

    def d_from_t(t):
        d = P["atan"](t) / RF_TAU
        return d + 0.5 if d < 0.0 else d + 0.0

    if rf_within12(rl, z0, z0):
        d1, d2 = d_from_t(fdiv(-xl, 2.0 * z0)), 0.25
    else:
        disc = fsqrt(fdiv(rl * ((z0 - rl) * (z0 - rl) + xl * xl), z0))
        ta, tb = fdiv(xl + disc, rl - z0), fdiv(xl - disc, rl - z0)
        tc = rf_stub_root(rl, xl, z0, disc) if port else math.nan
        if not math.isnan(tc):
            if xl > 0.0:
                tb = tc
            else:
                ta = tc
        d1, d2 = d_from_t(ta), d_from_t(tb)
    y0 = fdiv(1.0, z0)
    sols = []
    for d in (d1, d2):
        zin = rf_zin(P, z0, zr, zi, RF_TAU, d)
        if isinstance(zin, list):
            return zin
        y = rf_crecip(zin)
        sols.append((d, P["atan2"](y0, y[1]) / RF_TAU))
    if sols[1][0] < sols[0][0]:
        sols = [sols[1], sols[0]]
    return [("f", sols[0][0]), ("f", sols[0][1]), ("f", sols[1][0]), ("f", sols[1][1])]


def rf_linear(P, n, d, k, beta, theta) -> float:
    n &= (1 << 64) - 1
    if n == 0:
        return 0.0
    if n == 1:
        return 1.0
    if RF18["on"] and rf_fin(d, k, beta, theta):          # row 18 (M4 part 2d-5): the whole chain unbounded
        nf = float(n)
        psi = ux_add(ux_mul(ux_mul(ux(k), ux(d)), ux(P["cos"](theta))), ux(beta))
        half = (psi[0] / 2, psi[1])
        s_n = ux_fin(w_trig("sin", ux_mul(ux(nf), half)))
        s_h = ux_fin(w_trig("sin", half))
        if abs(s_h) < 1e-15:
            return 1.0
        return abs(fdiv(s_n, nf * s_h))
    psi = k * d * P["cos"](theta) + beta
    half = psi / 2.0
    nf = float(n)
    s_n = P["sin"](nf * half)
    s_h = P["sin"](half)
    if abs(s_h) < 1e-15:
        return 1.0
    return abs(fdiv(s_n, nf * s_h))


def rf_eval(fn, v, P, port=False):
    """rf.rs's outputs for a row on the primitives P (M4 part 1a). None for another name. port: the port's where ADR
    0002 changes them (row 39, the stub match's cancelling root)."""
    if fn in ("rf::characteristic_impedance_lossless", "rf::phase_velocity"):
        l, c = v
        if not (math.isfinite(l) and l > 0.0 and math.isfinite(c) and c > 0.0):
            if fn == "rf::phase_velocity":
                return ip_err("L' and C' must be finite and positive")
            return ip_err(f"L' and C' must be finite and positive, got L'={rust_display(l)}, C'={rust_display(c)}")
        if port:                                            # ADR 0002 row 13 (M4 part 2b): rounded once
            q = 1 / (Fraction(l) * Fraction(c)) if fn == "rf::phase_velocity" else Fraction(l) / Fraction(c)
            return [("f", rn_sqrt(q))]
        if fn == "rf::phase_velocity":
            return [("f", fdiv(1.0, fsqrt(l * c)))]
        return [("f", fsqrt(fdiv(l, c)))]
    if fn == "rf::characteristic_impedance_lossy":
        r, l, g, c, w = v
        if RF18["on"] and rf_fin(*v):
            return rf_lossy_ux(*v)
        num, den = (r, w * l), (g, w * c)
        if den[0] == 0.0 and den[1] == 0.0:
            if w == 0.0 and g == 0.0 and c > 0.0:
                if r == 0.0:
                    return rf_sqrt_polar(P, (fdiv(l, c), 0.0))
                if r > 0.0:
                    return [("f", math.inf), ("f", -math.inf)]
            return [("f", math.nan), ("f", math.nan)]
        return rf_sqrt_polar(P, rf_cdiv(num, den))
    if fn == "rf::propagation_constant":
        r, l, g, c, w = v
        if RF18["on"] and rf_fin(*v):
            return rf_gamma_ux(*v)
        return rf_sqrt_polar(P, sc_mul((r, w * l), (g, w * c)))
    if fn == "rf::input_impedance_lossless_complex":
        z = rf_zin(P, *v)
        return z if isinstance(z, list) else rf_cx(z)
    if fn == "rf::reflection_coefficient":
        zl, z0 = v
        if not rf_fin(zl, z0):
            return ip_err(f"Z_L and Z₀ must be finite, got Z_L={rust_display(zl)}, Z₀={rust_display(z0)}")
        den = zl + z0
        if RF17["on"]:                                      # ADR 0002 row 17 (M4 part 2c): exactly
            if abs(Fraction(zl) + Fraction(z0)) < Fraction(1, 10 ** 30):
                return dz_err("Z_L + Z₀ = 0")
        elif abs(den) < 1e-30:
            return dz_err("Z_L + Z₀ = 0")
        if RF18["on"]:                                      # row 18 (M4 part 2d-3a): the sums to 53 bits
            a, b = ux(zl), ux(z0)
            return [("f", ux_fin(ux_div(ux_sub(a, b), ux_add(a, b), lambda q: q)))]
        return [("f", fdiv(zl - z0, den))]
    if fn == "rf::reflection_coefficient_complex":
        a0, a1, b0, b1 = v
        if not rf_fin(a0, a1, b0, b1):
            return ip_err(f"Z_L and Z₀ must be finite, got Z_L={cx_fmt(a0, a1)}, Z₀={cx_fmt(b0, b1)}")
        den = (a0 + b0, a1 + b1)
        if RF17["on"]:                                      # ADR 0002 row 17 (M4 part 2c): exactly
            if (Fraction(a0) + Fraction(b0)) ** 2 + (Fraction(a1) + Fraction(b1)) ** 2 < Fraction(1, 10 ** 60):
                return dz_err("Z_L + Z₀ = 0")
        elif den[0] * den[0] + den[1] * den[1] < 1e-60:
            return dz_err("Z_L + Z₀ = 0")
        if RF18["on"]:                                      # row 18 (M4 part 2d-3a)
            a, b, c, d = ux(a0), ux(a1), ux(b0), ux(b1)
            return rf_cx(rf_cdiv_ux(ux_sub(a, c), ux_sub(b, d), ux_add(a, c), ux_add(b, d), fin=True))
        return rf_cx(rf_cdiv((a0 - b0, a1 - b1), den))
    if fn == "rf::vswr":
        g = v[0]
        if g >= 1.0:
            return ip_err(f"|Γ| must be < 1, got {rust_display(g)}")
        if math.isnan(g) or g < 0.0:
            return ip_err(f"|Γ| must be ≥ 0, got {rust_display(g)}")
        return [("f", fdiv(1.0 + g, 1.0 - g))]
    if fn == "rf::return_loss":
        g = v[0]
        if not (g > 0.0 and g <= 1.0):
            return ip_err(f"|Γ| must be in (0, 1] for return loss, got {rust_display(g)}")
        return [("f", -20.0 * P["log10"](g))]
    if fn in ("rf::insertion_loss", "rf::mismatch_loss"):
        return rf_insertion(P, v[0])
    if fn == "rf::normalize_impedance":
        zr, zi, z0 = v
        if not math.isfinite(z0):
            return ip_err(f"reference impedance Z₀ must be finite, got {rust_display(z0)}")
        if abs(z0) < 1e-30:
            return dz_err("reference impedance Z₀ cannot be zero")
        if port:                                            # ADR 0002 row 13 (M4 part 2b): one division a part
            return rf_cx((zr / z0, zi / z0))
        s = fdiv(1.0, z0)
        return rf_cx((zr * s, zi * s))
    if fn == "rf::denormalize_impedance":
        zr, zi, z0 = v
        return rf_cx((zr * z0, zi * z0))
    if fn in ("rf::gamma_from_z", "rf::z_from_gamma"):
        re, im = v
        if math.isnan(re) or math.isnan(im):
            return rf_cx((math.nan, math.nan))
        if math.isinf(re) or math.isinf(im):
            return rf_cx((1.0, 0.0) if fn == "rf::gamma_from_z" else (-1.0, 0.0))
        if fn == "rf::gamma_from_z":
            den, num = (re + 1.0, im + 0.0), (re - 1.0, im - 0.0)
        else:
            den, num = (1.0 - re, 0.0 - im), (1.0 + re, 0.0 + im)
        if den[0] == 0.0 and den[1] == 0.0:
            return rf_cx((math.inf, 0.0))
        if RF18["on"]:                                      # row 18 (M4 part 2d-3a): z ± 1 never overflow
            return rf_cx(rf_cdiv_ux(ux(num[0]), ux(num[1]), ux(den[0]), ux(den[1]), fin=True))
        return rf_cx(rf_cdiv(num, den))
    if fn == "rf::quarter_wave_transformer":
        z0, zl = v
        if not (math.isfinite(z0) and z0 > 0.0 and math.isfinite(zl) and zl > 0.0):
            return ip_err("Z₀ and Z_L must be finite and positive for a quarter-wave transformer, got "
                          f"Z₀={rust_display(z0)}, Z_L={rust_display(zl)}")
        if port:                                            # ADR 0002 row 13 (M4 part 2b): rounded once
            return [("f", rn_sqrt(Fraction(z0) * Fraction(zl)))]
        return [("f", fsqrt(z0 * zl))]
    if fn == "rf::single_stub_match":
        zl, z0 = v
        if not (math.isfinite(zl) and zl > 0.0):
            return ip_err(f"Z_L must be finite and positive, got {rust_display(zl)}")
        out = rf_stub(P, zl, 0.0, z0)
        return out if out[0][0] != "f" else out[:2]
    if fn == "rf::single_stub_match_complex":
        return rf_stub(P, *v, port=port)
    if fn == "rf::linear_array_factor":
        return [("f", rf_linear(P, *v))]
    if fn == "rf::planar_array_factor":
        nx, ny, dx, dy, k, bx, by, theta, phi = v
        st = P["sin"](theta)
        af_x = rf_linear(P, nx, dx, k, bx, P["acos"](st * P["cos"](phi)))
        af_y = rf_linear(P, ny, dy, k, by, P["acos"](st * P["sin"](phi)))
        return [("f", af_x * af_y)]
    if fn == "rf::circular_array_factor":
        n, a, k, theta, phi, beta = v
        n &= (1 << 64) - 1
        if n == 0:
            return [("f", 0.0)]
        nf = float(n)
        sr, si = 0.0, 0.0
        wide = RF18["on"] and rf_fin(a, k, theta, phi, beta)   # row 18 (M4 part 2d-5): each ψₙ unbounded
        for j in range(n):
            fj = float(j)
            phi_n = fdiv(2.0 * math.pi * fj, nf)
            if wide:
                p = ux_mul(ux_mul(ux_mul(ux(k), ux(a)), ux(P["sin"](theta))), ux(P["cos"](phi - phi_n)))
                t = ux_add(p, ux_mul(ux(beta), ux(fj)))
                sr += ux_fin(w_trig("cos", t))
                si += ux_fin(w_trig("sin", t))
                continue
            psi = k * a * P["sin"](theta) * P["cos"](phi - phi_n) + beta * fj
            sr += P["cos"](psi)
            si += P["sin"](psi)
        return [("f", fdiv(fsqrt(sr * sr + si * si), nf))]
    return None


# M4 part 1b: the S-parameter matrices. A matrix is {"ports", "s" (row-major (re, im)), "z0"}; the tokens hold only
# consistent shapes (ADR 0002 row 36). port=True for the port's z0_equal, which requires both values finite (row 37).
RF_U64 = (1 << 64) - 1


def rf_sm_read(toks, k):
    """The matrix at token k, and the index after it."""
    n = toks[k][1] & RF_U64
    m = int(toks[k + 1][1])
    ents = [toks[k + 2 + j][1] for j in range(m)]
    zk = k + 2 + m
    nz = int(toks[zk][1])
    z0 = [toks[zk + 1 + j][1] for j in range(nz)]
    return {"ports": n, "s": [(ents[2 * j], ents[2 * j + 1]) for j in range(m // 2)], "z0": z0}, zk + 1 + nz


def rf_sm_toks(m):
    out = [("i", m["ports"]), ("v", str(2 * len(m["s"])))]
    for re, im in m["s"]:
        out += [("f", re), ("f", im)]
    return out + [("v", str(len(m["z0"])))] + [("f", z) for z in m["z0"]]


def rf_cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def rf_csub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def rf_cneg(a):
    return (-a[0], -a[1])


def rf_nsq(a):
    return a[0] * a[0] + a[1] * a[1]


def rf_fmax(a, b):
    """f64::max: a NaN operand is ignored."""
    if math.isnan(a):
        return b
    if math.isnan(b):
        return a
    return a if a >= b else b


def rf_z0_equal(a, b, port):
    """rf.rs's z0_equal; the port's also requires both values finite (ADR 0002 row 37), and decides exactly with row
    17 on."""
    if port and not (math.isfinite(a) and math.isfinite(b)):
        return False
    if RF17["on"] and math.isfinite(a) and math.isfinite(b):
        return rf_within12(a, b, max(abs(a), abs(b)))
    return abs(a - b) <= 1e-12 * rf_fmax(abs(a), abs(b))


def rf_within12(a, b, m):
    """|a − b| ≤ 10⁻¹²·m: with row 17 on (M4 part 2c) exactly, the decimal 10⁻¹²; else Rust's rounded test."""
    if RF17["on"]:
        return abs(Fraction(a) - Fraction(b)) * 10 ** 12 <= Fraction(m)
    return abs(a - b) <= 1e-12 * m


def rf_uniform_z0(m, port):
    """The common reference impedance (a float), or an error's tokens."""
    if not m["z0"]:
        return ip_err("SMatrix has no reference impedances")
    first = m["z0"][0]
    if not (math.isfinite(first) and first > 0.0):
        return ip_err(f"port reference impedance must be finite and positive, got {rust_display(first)}")
    if any(not rf_z0_equal(z, first, port) for z in m["z0"]):
        return ip_err("all port reference impedances must be equal, got [" +
                      ", ".join(rust_debug(z) for z in m["z0"]) + "]")
    return first


def rf_two_port(s11, s12, s21, s22, z0):
    return {"ports": 2, "s": [s11, s12, s21, s22], "z0": [z0, z0]}


def rf_s_to_t(s):
    s11, s12, s21, s22 = s
    if RF17["on"] and rf_fin(*s21):                       # ADR 0002 row 17 (M4 part 2c): exactly
        if Fraction(s21[0]) ** 2 + Fraction(s21[1]) ** 2 < Fraction(1, 10 ** 60):
            return dz_err("S21 = 0, cannot convert to T-parameters")
    elif rf_nsq(s21) < 1e-60:
        return dz_err("S21 = 0, cannot convert to T-parameters")
    inv = rf_crecip(s21)
    det = rf_csub(sc_mul(s11, s22), sc_mul(s12, s21))
    return [[rf_cneg(sc_mul(det, inv)), sc_mul(s11, inv)], [rf_cneg(sc_mul(s22, inv)), inv]]


def rf_cascade_exact(sa, sb):
    """The port's cascade for finite entries (ADR 0002 row 17, M4 part 2a-2): Redheffer's star product, S11 = A11 +
    A12·A21·B11/D, S12 = A12·B12/D, S21 = A21·B21/D, S22 = B22 + A22·B12·B21/D with D = 1 − A22·B11, each part RN of
    the exact value (None for an exact 0, whose sign the caller picks); None when |T22|² < 10^-60 exactly
    (10^60·|D|² < |A21|²·|B21|²)."""
    a = [(Fraction(z[0]), Fraction(z[1])) for z in sa]
    b = [(Fraction(z[0]), Fraction(z[1])) for z in sb]

    def mul(x, y):
        return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]
    p = mul(a[3], b[0])
    d = (1 - p[0], -p[1])
    den = d[0] * d[0] + d[1] * d[1]
    if 10 ** 60 * den < (a[2][0] ** 2 + a[2][1] ** 2) * (b[2][0] ** 2 + b[2][1] ** 2):
        return None

    def quot(pp, a0=(0, 0)):
        nr = a0[0] * den + pp[0] * d[0] + pp[1] * d[1]
        ni = a0[1] * den + pp[1] * d[0] - pp[0] * d[1]
        return (None if nr == 0 else rn_frac(nr / den), None if ni == 0 else rn_frac(ni / den))
    return [quot(mul(mul(a[1], a[2]), b[0]), a[0]), quot(mul(a[1], b[1])), quot(mul(a[2], b[2])),
            quot(mul(mul(a[3], b[1]), b[2]), b[3])]


def rf_cascade(a, b, port):
    """SMatrix::cascade. port: the port's z0_equal (row 37); with RF17 on, its star product for finite entries (row
    17, M4 part 2a-2) and its exact tests (2c)."""
    if a["ports"] != 2 or b["ports"] != 2:
        return ip_err("cascade requires two 2-port networks")
    z0 = rf_uniform_z0(a, port)
    if isinstance(z0, list):
        return z0
    z0o = rf_uniform_z0(b, port)
    if isinstance(z0o, list):
        return z0o
    if not rf_z0_equal(z0, z0o, port):
        return ip_err(f"cascade requires equal reference impedances, got {rust_display(z0)} Ω and "
                      f"{rust_display(z0o)} Ω")
    t1 = rf_s_to_t(a["s"])
    if isinstance(t1[0], tuple):
        return t1
    t2 = rf_s_to_t(b["s"])
    if isinstance(t2[0], tuple):
        return t2
    chain = rf_cascade_chain(t1, t2)
    if port and RF17["on"] and all(math.isfinite(x) for z in a["s"] + b["s"] for x in z):
        s = rf_cascade_exact(a["s"], b["s"])
        if s is None:
            return dz_err("T22 = 0, cannot convert to S-parameters")
        # A part exactly 0 keeps Rust's zero where Rust's chain gives one, +0 otherwise.
        rust = [x for z in chain for x in z] if chain else [math.nan] * 8
        parts = [x for z in s for x in z]
        parts = [(r if r == 0.0 else 0.0) if x is None else x for x, r in zip(parts, rust)]
        return rf_sm_toks(rf_two_port(*zip(parts[0::2], parts[1::2]), z0))
    if chain is None:
        return dz_err("T22 = 0, cannot convert to S-parameters")
    return rf_sm_toks(rf_two_port(*chain, z0))


def rf_cascade_chain(t1, t2):
    """Rust's cascade from the transfer matrices: T = t1·t2, then [S11, S12, S21, S22], or None when the rounded
    |T22|² < 10^-60."""
    def dot(r, c):
        return rf_cadd(sc_mul(t1[r][0], t2[0][c]), sc_mul(t1[r][1], t2[1][c]))
    t = [[dot(0, 0), dot(0, 1)], [dot(1, 0), dot(1, 1)]]
    if rf_nsq(t[1][1]) < 1e-60:
        return None
    inv = rf_crecip(t[1][1])
    s11 = sc_mul(t[0][1], inv)
    s12 = sc_mul(rf_csub(sc_mul(t[0][0], t[1][1]), sc_mul(t[0][1], t[1][0])), inv)
    s22 = rf_cneg(sc_mul(t[1][0], inv))
    return [s11, s12, inv, s22]


def rf_s2z_chain(s, z0v):
    """Rust's S → Z: [Z11, Z12, Z21, Z22], or None when the rounded |det(I − S)|² < 10^-60."""
    s11, s12, s21, s22 = s
    one, z0, two = (1.0, 0.0), (z0v, 0.0), (2.0, 0.0)
    det = rf_csub(sc_mul(rf_csub(one, s11), rf_csub(one, s22)), sc_mul(s12, s21))
    if rf_nsq(det) < 1e-60:
        return None
    inv = rf_crecip(det)
    z11 = sc_mul(sc_mul(z0, rf_cadd(sc_mul(rf_cadd(one, s11), rf_csub(one, s22)), sc_mul(s12, s21))), inv)
    z12 = sc_mul(sc_mul(sc_mul(z0, two), s12), inv)
    z21 = sc_mul(sc_mul(sc_mul(z0, two), s21), inv)
    z22 = sc_mul(sc_mul(z0, rf_cadd(sc_mul(rf_csub(one, s11), rf_cadd(one, s22)), sc_mul(s12, s21))), inv)
    return [z11, z12, z21, z22]


def rf_s2z_exact(s, z0v):
    """The port's S → Z for finite entries (ADR 0002 row 17, M4 part 2a-3): each part of Z = Z₀(I + S)(I − S)⁻¹ RN of
    the exact value (None for an exact 0, whose sign the caller picks), as 8 values; None when |det(I − S)|² < 10^-60
    exactly."""
    a, b, c, d = [(Fraction(z[0]), Fraction(z[1])) for z in s]
    z0 = Fraction(z0v)

    def mul(x, y):
        return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]
    ad, bc = mul(a, d), mul(b, c)
    det = (1 - a[0] - d[0] + ad[0] - bc[0], -a[1] - d[1] + ad[1] - bc[1])
    den = det[0] ** 2 + det[1] ** 2
    if 10 ** 60 * den < 1:
        return None
    out = []
    n11 = (1 + a[0] - d[0] - ad[0] + bc[0], a[1] - d[1] - ad[1] + bc[1])
    n22 = (1 - a[0] + d[0] - ad[0] + bc[0], -a[1] + d[1] - ad[1] + bc[1])
    for n in (n11, (2 * b[0], 2 * b[1]), (2 * c[0], 2 * c[1]), n22):
        nr = z0 * (n[0] * det[0] + n[1] * det[1])
        ni = z0 * (n[1] * det[0] - n[0] * det[1])
        out += [None if nr == 0 else rn_frac(nr / den), None if ni == 0 else rn_frac(ni / den)]
    return out


def rf_s_to_z(m, port):
    """rf::s_to_z. port: the port's z0_equal (row 37); with RF17 on, its rounding once for finite entries (row 17,
    M4 part 2a-3)."""
    if m["ports"] != 2:
        return ip_err("S→Z conversion requires 2-port network")
    z0v = rf_uniform_z0(m, port)
    if isinstance(z0v, list):
        return z0v
    chain = rf_s2z_chain(m["s"], z0v)
    if port and RF17["on"] and all(math.isfinite(x) for z in m["s"] for x in z):
        parts = rf_s2z_exact(m["s"], z0v)
        if parts is None:
            return dz_err("singular S→Z conversion")
        # A part exactly 0 keeps Rust's zero where Rust's chain gives one, +0 otherwise.
        rust = [x for z in chain for x in z] if chain else [math.nan] * 8
        parts = [(r if r == 0.0 else 0.0) if x is None else x for x, r in zip(parts, rust)]
        return [("f", x) for x in parts]
    if chain is None:
        return dz_err("singular S→Z conversion")
    return sum((rf_cx(z) for z in chain), [])


def rf_index_err(n, a, b):
    """get's and set's index check: an error's tokens, or None."""
    if a == 0 or b == 0 or a > n or b > n:
        return ip_err(f"port indices must be 1..={n}, got ({a}, {b})")
    return None


def rf_sm_eval(fn, toks, port=False):
    """The S-parameter rows (M4 part 1b) from their raw input tokens. None for another name. port: the port's row 37
    (row 17's with RF17 on)."""
    if fn == "SMatrix::new":
        n, z0 = toks[0][1] & RF_U64, toks[1][1]
        return rf_sm_toks({"ports": n, "s": [(0.0, 0.0)] * (n * n), "z0": [z0] * n})
    if fn == "SMatrix::two_port":
        v = [t[1] for t in toks]
        return rf_sm_toks(rf_two_port((v[0], v[1]), (v[2], v[3]), (v[4], v[5]), (v[6], v[7]), v[8]))
    if fn in ("SMatrix::get", "SMatrix::set"):
        m, k = rf_sm_read(toks, 0)
        a, b = toks[k][1] & RF_U64, toks[k + 1][1] & RF_U64
        bad = rf_index_err(m["ports"], a, b)
        if fn == "SMatrix::get":
            return bad or rf_cx(m["s"][(a - 1) * m["ports"] + b - 1])
        if bad:
            return bad + rf_sm_toks(m)
        s = list(m["s"])
        s[(a - 1) * m["ports"] + b - 1] = (toks[k + 2][1], toks[k + 3][1])
        return [("i", 0)] + rf_sm_toks(dict(m, s=s))
    if fn == "SMatrix::cascade":
        a, k = rf_sm_read(toks, 0)
        b, _ = rf_sm_read(toks, k)
        return rf_cascade(a, b, port)
    if fn == "rf::s_to_z":
        return rf_s_to_z(rf_sm_read(toks, 0)[0], port)
    return None


# M4 part 1c-1: parse_touchstone. Rust's text semantics are restated, not borrowed from Python's: `lines()` splits at
# '\n' and drops one '\r' before it; `trim` and `split_whitespace` use Unicode's White_Space (PropList.txt: 25 code
# points; Python's isspace adds U+001C–U+001F and the like); `parse::<f64>` has Rust's grammar (no '_', ASCII digits,
# inf/infinity/nan in any case), its value Python's correctly rounded float(); `{:?}` of a str escapes per the oracle's
# own table (src/touchstone_data.cyr, generated from the oracle's core: rustc's Unicode, not Python's).
RF_WS = frozenset([0x9, 0xA, 0xB, 0xC, 0xD, 0x20, 0x85, 0xA0, 0x1680] + list(range(0x2000, 0x200B)) +
                  [0x2028, 0x2029, 0x202F, 0x205F, 0x3000])
RF_FLOAT = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
RF_SPECIAL = re.compile(r"[+-]?(?:inf|infinity|nan)", re.IGNORECASE)
RF_ESC_CACHE = []


def rf_esc_ranges(root: Path):
    """The (start, end) ranges src/touchstone_data.cyr's _bj_ts_esc holds."""
    if not RF_ESC_CACHE:
        text = (root / "src/touchstone_data.cyr").read_text()
        at = text.index('var _bj_ts_esc = "') + len('var _bj_ts_esc = "')
        body = text[at:text.index('";', at)]
        for w in re.findall(r"[0-9A-F]{12}", body):
            RF_ESC_CACHE.append((int(w[:6], 16), int(w[6:], 16)))
    return RF_ESC_CACHE


def rf_debug_str(root: Path, s: str) -> str:
    """`format!("{:?}", s)` for a str."""
    out = ['"']
    rng = rf_esc_ranges(root)
    for ch in s:
        u = ord(ch)
        special = {0: "\\0", 9: "\\t", 10: "\\n", 13: "\\r", 0x22: '\\"', 0x5C: "\\\\"}
        if u in special:
            out.append(special[u])
        elif any(a <= u <= b for a, b in rng):
            out.append("\\u{%x}" % u)
        else:
            out.append(ch)
    return "".join(out) + '"'


def rf_snippet(s: str) -> str:
    return s[:32] + "…" if len(s) > 32 else s


def rf_trim(s: str) -> str:
    a, b = 0, len(s)
    while a < b and ord(s[a]) in RF_WS:
        a += 1
    while b > a and ord(s[b - 1]) in RF_WS:
        b -= 1
    return s[a:b]


def rf_split_ws(s: str) -> list:
    out, cur = [], []
    for ch in s:
        if ord(ch) in RF_WS:
            if cur:
                out.append("".join(cur))
                cur = []
        else:
            cur.append(ch)
    if cur:
        out.append("".join(cur))
    return out


def rf_lines(s: str) -> list:
    """`str::lines`: split after each '\\n', drop it and one '\\r' before it; no line after a final '\\n'."""
    out, start = [], 0
    while start < len(s):
        nl = s.find("\n", start)
        if nl < 0:
            out.append(s[start:])
            break
        line = s[start:nl]
        out.append(line[:-1] if line.endswith("\r") else line)
        start = nl + 1
    return out


def rf_parse_f64(tok: str):
    """`tok.parse::<f64>()`: the value, or None for an invalid token."""
    if RF_FLOAT.fullmatch(tok):
        return float(tok)
    if RF_SPECIAL.fullmatch(tok):
        return float(tok.replace("inity", "").replace("INITY", ""))
    return None


def rf_upper(s: str) -> str:
    return "".join(chr(ord(c) - 32) if "a" <= c <= "z" else c for c in s)


def rf_parse_touchstone(root: Path, P, content: str, ports: int):
    """parse_touchstone: the data's tokens, or an error's."""
    if ports == 0 or ports > 256:
        return ip_err(f"Touchstone port count must be in 1..=256, got {ports}")
    record_len = 1 + 2 * ports * ports
    freqs, mats = [], []
    z0, fmt, mult = 50.0, "MA", 1e9
    seen_option, noise, record = False, False, []
    for idx, raw in enumerate(rf_lines(content)):
        line_no = idx + 1
        line = rf_trim(raw.split("!")[0])
        if not line:
            continue
        if line.startswith("#"):
            if seen_option:
                continue
            if freqs or record or noise:
                return ip_err(f"Touchstone line {line_no}: option line must precede the network data")
            seen_option = True
            toks = rf_split_ws(line[1:])
            k = 0
            while k < len(toks):
                tok = toks[k]
                up = rf_upper(tok)
                k += 1
                if up in ("HZ", "KHZ", "MHZ", "GHZ"):
                    mult = {"HZ": 1.0, "KHZ": 1e3, "MHZ": 1e6, "GHZ": 1e9}[up]
                elif up == "S":
                    pass
                elif up in ("Y", "Z", "H", "G"):
                    return ip_err(f"Touchstone line {line_no}: only S-parameter data is supported, got parameter "
                                  f"type {tok}")
                elif up in ("MA", "RI", "DB"):
                    fmt = up
                elif up == "R":
                    if k >= len(toks):
                        return ip_err(f"Touchstone line {line_no}: option R must be followed by the reference "
                                      "impedance")
                    value = toks[k]
                    k += 1
                    r = rf_parse_f64(value)
                    if r is None or not (math.isfinite(r) and r > 0.0):
                        return ip_err(f"Touchstone line {line_no}: reference impedance must be a finite positive "
                                      f"number, got {rf_debug_str(root, rf_snippet(value))}")
                    z0 = r
                else:
                    return ip_err(f"Touchstone line {line_no}: unrecognized option "
                                  f"{rf_debug_str(root, rf_snippet(tok))}")
            continue
        if line.startswith("["):
            return ip_err(f"Touchstone line {line_no}: Touchstone 2.0 keywords are not supported (v1.1 only)")
        for tok in rf_split_ws(line):
            value = rf_parse_f64(tok)
            if value is None or not math.isfinite(value):
                return ip_err(f"Touchstone line {line_no}: expected a finite number, got "
                              f"{rf_debug_str(root, rf_snippet(tok))}")
            if noise:
                continue
            if not record:
                freq = value * mult
                if not (math.isfinite(freq) and freq >= 0.0):
                    return ip_err(f"Touchstone line {line_no}: frequency must be finite and non-negative, got "
                                  f"{rust_display(value)}")
                if ports == 2 and freqs and freq <= freqs[-1]:
                    noise = True
                    continue
            record.append(value)
            if len(record) == record_len:
                s = []
                for k in range(ports * ports):
                    v1, v2 = record[1 + 2 * k], record[2 + 2 * k]
                    if fmt == "RI":
                        c = (v1, v2)
                    elif RF18["on"]:
                        c = rf_ts_polar_ux(fmt, v1, v2)
                    else:
                        mag = v1 if fmt == "MA" else P["pow"](10.0, v1 / 20.0)
                        c = tuple(cx_polar(P, mag, v2 * TO_RADIANS))
                    if not rf_fin(*c):
                        i, j = (k % 2, k // 2) if ports == 2 else (k // ports, k % ports)
                        return ip_err(f"Touchstone record ending at line {line_no}: S{i + 1}{j + 1} = "
                                      f"({rust_display(v1)}, {rust_display(v2)}) is not representable")
                    s.append(c)
                if ports == 2:
                    s = [s[0], s[2], s[1], s[3]]
                freqs.append(record[0] * mult)
                mats.append({"ports": ports, "s": s, "z0": [z0] * ports})
                record = []
    if record:
        return ip_err(f"Touchstone data ends with an incomplete record: {len(record)} of {record_len} values")
    if not freqs:
        return ip_err("no valid data found in Touchstone content")
    out = [("i", ports), ("f", z0), ("v", str(len(freqs)))] + [("f", x) for x in freqs]
    for m in mats:
        out += rf_sm_toks(m)
    return out


def rf_ts_polar_ux(fmt, v1, v2):
    """A record's (r·cos θ, r·sin θ) with an unbounded exponent (row 18, M4 part 2d-4a): r = v₁ (MA) or 10^(v₁/20)
    to 53 bits (DB), θ = v₂·π/180 to 53 bits, its sine and cosine to 53 bits, each product rounded once."""
    ident = lambda t: t                                # noqa: E731
    mag = ux(v1) if fmt == "MA" else wv_pow((Fraction(10), False), v1 / 20.0)
    th = ux_mul(ux(v2), ux(TO_RADIANS))
    return (ux_fin(ux_mul(mag, w_trig("cos", th), ident)), ux_fin(ux_mul(mag, w_trig("sin", th), ident)))


# M4 part 1c-2: try_write_touchstone. The data's tokens are parse_touchstone's outputs; the format is the port's enum
# (0 MagnitudeAngle, 1 RealImag, 2 DbAngle). port=True for the port's z0_equal (ADR 0002 row 37).
RF_FMT_NAMES = ["MagnitudeAngle", "RealImag", "DbAngle"]
RF_FMT_CODES = ["MA", "RI", "DB"]


def rf_ts_read(toks):
    """The data at token 0 ({"ports", "z0", "freqs", "mats"}), and the index after it."""
    np = int(toks[2][1])
    d = {"ports": toks[0][1] & RF_U64, "z0": toks[1][1], "freqs": [toks[3 + j][1] for j in range(np)], "mats": []}
    k = 3 + np
    for _ in range(np):
        m, k = rf_sm_read(toks, k)
        d["mats"].append(m)
    return d, k


def rf_write_touchstone(P, d, fmt, port=False):
    """try_write_touchstone: the text's token, or an error's tokens."""
    n, z0 = d["ports"], d["z0"]
    if n == 0 or n > 256:
        return ip_err(f"Touchstone port count must be in 1..=256, got {n}")
    if not (math.isfinite(z0) and z0 > 0.0):
        return ip_err(f"Touchstone reference impedance must be finite and positive, got {rust_display(z0)}")
    prev = None
    for k, (f, m) in enumerate(zip(d["freqs"], d["mats"])):
        if not (math.isfinite(f) and f >= 0.0):
            return ip_err(f"frequency #{k} must be finite and non-negative, got {rust_display(f)}")
        if prev is not None and f <= prev:
            return ip_err(f"Touchstone frequencies must be strictly increasing (#{k}: {rust_display(f)})")
        prev = f
        if any(not rf_z0_equal(z, z0, port) for z in m["z0"]):
            return ip_err(f"S-matrix #{k} reference impedances [" + ", ".join(rust_debug(z) for z in m["z0"]) +
                          f"] differ from the file's R {rust_display(z0)}")
        if not all(rf_fin(a, b) for a, b in m["s"]):
            return ip_err(f"S-matrix #{k} contains non-finite values")
    out = ["! Touchstone file generated by bijli\n", f"# GHz S {RF_FMT_CODES[fmt]} R {rust_display(z0)}\n"]

    def pair(re, im):
        if fmt == 1:
            v1, v2 = re, im
        elif RF18["on"]:
            v1, v2 = rf_ts_pair_ux(P, re, im, fmt)
        else:
            nrm = cx_abs(re, im)
            v1 = nrm if fmt == 0 else 20.0 * P["log10"](rf_fmax(nrm, 2.2250738585072014e-308))
            v2 = P["atan2"](im, re) * TO_DEGREES
        if not rf_fin(v1, v2):
            return ip_err(f"S-parameter {cx_fmt(re, im)} cannot be written in {RF_FMT_NAMES[fmt]} format")
        out.append(f"  {rust_exp(v1)}  {rust_exp(v2)}")
        return None

    for f, m in zip(d["freqs"], d["mats"]):
        out.append(rust_exp(f / 1e9))
        s = m["s"]
        if n == 2:
            for c in (s[0], s[2], s[1], s[3]):
                bad = pair(*c)
                if bad:
                    return bad
        else:
            first = True
            for i in range(n):
                for j in range(n):
                    if j % 4 == 0:
                        if not first:
                            out.append("\n ")
                        first = False
                    bad = pair(*s[i * n + j])
                    if bad:
                        return bad
        out.append("\n")
    return [("s", "".join(out))]


def rf_ts_pair_ux(P, re, im, fmt):
    """A written entry's (|S| or its dB, arg S in degrees) with an unbounded exponent (row 18, M4 part 2d-4b): |S| as
    complex abs's (re² + im² to 53 bits, the root rounded once), DB's log₁₀ of the 53-bit |S| past DBL_MAX (MPFR's
    widest range) and of max(|S|, 2^-1022) below it, arg S to 53 bits, its degrees rounded once."""
    ident = lambda t: t                                # noqa: E731
    ss = ux_sumsq(re, im)
    if fmt == 0:
        v1 = ux_fin_sqrt(ss)
    else:
        mag = ux_sqrt(ss)
        if mag[0] >= Fraction(2) ** 1024:
            v1 = 20.0 * float(wv("log10", mag[0])[0])
        else:
            v1 = 20.0 * P["log10"](rf_fmax(ux_fin_sqrt(ss), 2.2250738585072014e-308))
    g = ux_atan2(ux(im), ux(re))
    return v1, ux_fin(ux_mul(g, ux(TO_DEGREES), ident))


def rf_write_eval(P, ins: str, port=False):
    toks = [parse_tok(x) for x in ins.split(" ")]
    d, k = rf_ts_read(toks)
    return rf_write_touchstone(P, d, toks[k][1], port)


# M4 part 2b, ADR 0002 row 13 (round once): the single root, product or quotient formulas.
RF_ROW13 = ("rf::characteristic_impedance_lossless", "rf::phase_velocity", "rf::quarter_wave_transformer",
            "rf::normalize_impedance")


# M4 part 2c: ADR 0002 row 17's exact tests (and 2a-2's and 2a-3's rounding once) apply while RF17["on"]; Rust's
# rounded ones otherwise. rf_adr_rows turns it on for the port's values.
RF17 = {"on": False}
RF18 = {"on": False}                                    # row 18's unbounded chains (M4 part 2d)


def rf_eval17(on, f, on18=None):
    RF17["on"] = on
    RF18["on"] = on if on18 is None else on18
    try:
        return f()
    finally:
        RF17["on"] = False
        RF18["on"] = False


def rf_any_eval(fn, ins, v, port, root=None):
    """A row's outputs on the corrected primitives: Rust's (port False) or the port's (rows 13, 37 and 39)."""
    if fn == "rf::try_write_touchstone":
        return rf_write_eval(RF_P_MPFR, ins, port=port)
    if fn == "rf::parse_touchstone":
        return rf_parse_touchstone(root, RF_P_MPFR, tok_text(v[0]), v[1] & RF_U64)
    out = rf_eval(fn, v, RF_P_MPFR, port=port)
    if out is None:
        out = rf_sm_eval(fn, [parse_tok(x) for x in ins.split(" ")], port=port)
    return out


def rf_adr_rows(path: Path) -> list:
    """ADR 0002 mappings for rf.tsv, on the corrected primitives: row 13 where the four single-operation formulas
    (RF_ROW13) are rounded once (M4 part 2b); row 37 where an infinite Z₀, which Rust's z0_equal accepts as equal to
    the first port's or the file's R (∞ ≤ 10⁻¹²·∞), is refused by the port's (M4 parts 1b, 1c-2); row 39 where the
    stub match's cancelling root, taken without its cancellation, moves a (d, ℓ) (M4 part 2a-1); row 17 where the
    cascade's star product (2a-2) or S → Z (2a-3) rounded once with its threshold exact, or the exact tests of M4 part
    2c (|Z_L + Z₀|, |S21|, the stub's band, z0_equal), change a row; row 18 where a chain with an unbounded exponent
    does (M4 part 2d; the Touchstone reader's pairs from 2d-4a, the writer's from 2d-4b, the array factors from 2d-5).
    A row takes the first of its rows that accounts for its whole change."""
    out, root = [], path.parents[2]
    for fn, _cls, ins, outs, v in sc_lines(path):
        rust = rf_eval17(False, lambda: rf_any_eval(fn, ins, v, False, root))
        if rust is None:
            continue
        full = rf_eval17(True, lambda: rf_any_eval(fn, ins, v, True, root))
        if toks_same(rust, full):
            continue
        row = "17"
        if toks_same(full, rf_eval17(False, lambda: rf_any_eval(fn, ins, v, True, root))):
            row = "13" if fn in RF_ROW13 else ("39" if fn == "rf::single_stub_match_complex" else "37")
        elif (toks_same(full, rf_eval17(False, lambda: rf_any_eval(fn, ins, v, False, root), on18=True))
              or toks_same(full, rf_eval17(False, lambda: rf_any_eval(fn, ins, v, True, root), on18=True))):
            row = "18"                                      # row 18's chain (with the port's 13, 37 or 39 too)
        out.append((fn, ins, wire(full), row, f"oracle {outs[:200]}; ADR 0002 row {row}"))
    return out


def rf_port_differs(fn, ins, v, root) -> bool:
    """True when ADR 0002 maps the row (rf_adr_rows' test), so rf.cr.tsv leaves it to rf.adr.tsv."""
    rust = rf_eval17(False, lambda: rf_any_eval(fn, ins, v, False, root))
    full = rf_eval17(True, lambda: rf_any_eval(fn, ins, v, True, root))
    return rust is not None and not toks_same(rust, full)


def validate_rf(path: Path) -> list:
    """rf.rs transcribed (rf_eval, and rf_sm_eval for the S-parameter matrices) on Rust's primitives, against every
    row."""
    header, _rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    worst = [0, 0, 0]
    for n, (fn, _cls, ins, outs, v) in enumerate(sc_lines(path), 1):
        want = rf_eval(fn, v, RF_P_GLIBC)
        if want is None:
            want = rf_sm_eval(fn, [parse_tok(x) for x in ins.split(" ")])
        if want is None and fn == "rf::parse_touchstone":
            want = rf_parse_touchstone(path.parents[2], RF_P_GLIBC, tok_text(v[0]), v[1] & RF_U64)
        if want is None and fn == "rf::try_write_touchstone":
            want = rf_write_eval(RF_P_GLIBC, ins)
        if want is None:
            errs.append(f"rf row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            errs.append(f"rf row {n}: {fn}{tuple(v)} -> {wire(want)[:300]}, oracle {outs[:300]}")
        if fn == "rf::single_stub_match_complex":
            errs += rf_stub_accuracy(n, *v, worst)
    print(f"     rf: the stub match's cancellation-free root (ADR 0002 row 39) on {worst[1]} rows, within "
          f"{worst[0]} ulp of the exact root; Rust's root within {worst[2]}")
    return errs


def rf_stub_accuracy(n, rl, xl, z0, worst) -> list:
    """The port's cancelling root within RF_STUB_ULPS ulps of the exact one, Rust's measured beside it (worst: the
    port's largest distance, the rows counted, Rust's largest)."""
    if not (rf_fin(rl, xl) and math.isfinite(z0) and z0 > 0.0 and rl > 0.0) or abs(rl - z0) <= 1e-12 * z0:
        return []
    disc = fsqrt(fdiv(rl * ((z0 - rl) * (z0 - rl) + xl * xl), z0))
    tc = rf_stub_root(rl, xl, z0, disc)
    if math.isnan(tc):
        return []
    k = 1 if xl > 0.0 else 0
    rust = fdiv(xl - disc, rl - z0) if k else fdiv(xl + disc, rl - z0)
    ref = float(rf_stub_exact(rl, xl, z0)[k])
    got, had = ulp_gap(tc, ref), ulp_gap(rust, ref)
    worst[0], worst[1], worst[2] = max(worst[0], got), worst[1] + 1, max(worst[2], had)
    if got > RF_STUB_ULPS:
        return [f"rf row {n}: the stub root for ({rl!r}, {xl!r}, {z0!r}) is {got} ulps from the exact {ref!r}"]
    return []


RF_STUB_ULPS = 4


def ulp_gap(a: float, b: float) -> int:
    """The number of doubles between a and b (0 when equal; the two signs' zeros are one value)."""
    def key(x):
        w = f_to_bits(x)
        return -(w & ~(1 << 63)) if w >> 63 else w
    return abs(key(a) - key(b))


def rf_corrections(path: Path):
    """The class-C rf rows whose outputs change when atan2, sin, cos, atan, log10, acos and pow are correctly rounded."""
    def fixes(_rows):
        out = []
        for fn, cls, ins, outs, v in sc_lines(path):
            if cls != "C":
                continue
            if rf_port_differs(fn, ins, v, path.parents[2]):
                continue                                    # ADR 0002's: rf.adr.tsv maps it
            want = rf_eval(fn, v, RF_P_MPFR)
            if fn == "rf::parse_touchstone":
                want = rf_parse_touchstone(path.parents[2], RF_P_MPFR, tok_text(v[0]), v[1] & RF_U64)
            if fn == "rf::try_write_touchstone":
                want = rf_write_eval(RF_P_MPFR, ins)
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if toks_same(want, old):
                continue
            out.append((fn, ins, wire(want), f"oracle {outs}; correctly rounded primitives give {wire(want)}"))
        return out
    return fixes


def field_corrections(root: Path):
    """The field rows whose class-C outputs change when the primitives are correctly rounded (MPFR)."""
    c = golden_consts(root)
    K, EPS0, MU0 = c["field::COULOMB_K"], c["field::EPSILON_0"], c["field::MU_0"]

    def fixes(rows):
        out = []
        for fn, cls, ins, outs in rows:
            if cls != "C":
                continue
            v = [tok_text(b) if k == "s" else b for k, b in ins]
            want = field_3b(fn, v, ins, MPFR_P, K, EPS0, MU0)
            if want is None or any(k != "f" for k, _ in want) or any(k != "f" for k, _ in outs):
                continue
            global EXACT_THR
            EXACT_THR = True
            w17 = field_3b(fn, v, ins, MPFR_P, K, EPS0, MU0)
            EXACT_THR = False
            if any(k != "f" for k, _ in w17):
                continue                    # the exact threshold makes it Singularity: row 17's mapping
            if fn in FV_FNS and all(isinstance(x, float) and math.isfinite(x) for x in v) and fv_governed(fn, v):
                continue                    # row 18's unbounded chain sets it
            old = [b for k, b in outs]
            new = [b for _, b in want]
            if len(old) == len(new) and all(same(a, b) for a, b in zip(old, new)):
                continue
            raw_ins = []
            for k, b in ins:
                raw_ins.append(f"f:{f_to_bits(b):016x}" if k == "f" else f"{k}:{b}")
            outs_old = " ".join(f"f:{f_to_bits(a):016x}" for a in old)
            outs_new = " ".join(f"f:{f_to_bits(a):016x}" for a in new)
            out.append((fn, " ".join(raw_ins), outs_new, f"oracle {outs_old}; correctly rounded primitives give "
                        f"{outs_new}"))
        return out
    return fixes


# ── json (M1 part 4): serde_json 1.0.154 on the serializable types ──────────────────────────────────────────────
# Recomputed from Python's json module and a transcription of serde's derive semantics, every number correctly
# rounded (Python's float): the writer rows' shape and values, the reader rows' outcome, and their `unchecked` flags
# (ADR 0002 row 12). Where serde_json's best-effort decimal parse misrounds a number, or judges an overflow on a
# misrounded value, the correctly rounded reading goes to tests/golden/json.cr.tsv (ADR 0002 row 11).

# Each struct's fields in declaration order, each of a type: "f64", "bool" (`i:0` or `i:1` in a row, the literal
# `false` or `true` in a document), another struct's name, ("arr", n, type) for Rust's `[type; n]`, or ("vec", type)
# for a `Vec<type>`, whose row tokens are `i:` its length, then its elements. M2 part 1a added Material, M3 part 1a-2
# polarization's four structs, M3 part 1b-2 MieResult, M3 part 1c-2 beam's three structs (and "bool"), M4 part 1d
# rf's SMatrix and TouchstoneData (and "usize", `i:` its word) and TouchstoneFormat (JSON_ENUMS), M5 part 1f the FDTD
# types, M6 part 1d CpmlParams and Mode2d (JSON_ENUMS).
JSON_FIELDS = {
    "Complex": [("re", "f64"), ("im", "f64")],
    "FieldVector": [("x", "f64"), ("y", "f64"), ("z", "f64")],
    "PointCharge": [("charge", "f64"), ("mass", "f64"), ("position", ("arr", 3, "f64")),
                    ("velocity", ("arr", 3, "f64"))],
    "Material": [("eps_r", "f64"), ("mu_r", "f64"), ("conductivity", "f64")],
    "JonesVector": [("x", "Complex"), ("y", "Complex")],
    "JonesMatrix": [("m", ("arr", 2, ("arr", 2, "Complex")))],
    "StokesVector": [("s", ("arr", 4, "f64"))],
    "MuellerMatrix": [("m", ("arr", 4, ("arr", 4, "f64")))],
    "MieResult": [("q_sca", "f64"), ("q_ext", "f64"), ("q_abs", "f64"), ("g", "f64"), ("a", ("vec", "Complex")),
                  ("b", ("vec", "Complex"))],
    "GaussianBeam": [("wavelength", "f64"), ("waist", "f64"), ("rayleigh_range", "f64")],
    "AbcdMatrix": [("a", "f64"), ("b", "f64"), ("c", "f64"), ("d", "f64")],
    "ResonatorStability": [("g1", "f64"), ("g2", "f64"), ("g_product", "f64"), ("is_stable", "bool")],
    "SMatrix": [("ports", "usize"), ("s", ("vec", ("vec", "Complex"))), ("z0", ("vec", "f64"))],
    "TouchstoneData": [("ports", "usize"), ("z0", "f64"), ("frequencies", ("vec", "f64")),
                       ("s_matrices", ("vec", "SMatrix"))],
    # M5 part 1f: the FDTD types.
    "LossyMaterial": [("eps_r", "f64"), ("conductivity", "f64")],
    "DrudeMaterial": [("eps_inf", "f64"), ("omega_p", "f64"), ("gamma", "f64")],
    "LorentzMaterial": [("eps_inf", "f64"), ("delta_eps", "f64"), ("omega_0", "f64"), ("gamma", "f64")],
    "DebyeMaterial": [("eps_inf", "f64"), ("eps_s", "f64"), ("tau", "f64")],
    "NonUniformGrid": [("dx", ("vec", "f64")), ("dy", ("vec", "f64")), ("dz", ("vec", "f64"))],
    "EigenmodeResult": [("frequencies", ("vec", "f64")), ("quality_factors", ("vec", "f64")),
                        ("amplitudes", ("vec", "f64"))],
    # M6 part 1d: the 2D FDTD's CPML grading.
    "CpmlParams": [("thickness", "usize"), ("grading_order", "f64"), ("sigma_ratio", "f64"), ("kappa_max", "f64"),
                   ("alpha_max", "f64")],
}
# M4 part 1d: a unit enum, written as its variant's name and read from it or from a one-key map to `null`; its row
# token is `i:` the port's enum value.
JSON_ENUMS = {"TouchstoneFormat": ["MagnitudeAngle", "RealImag", "DbAngle"], "Mode2d": ["Tm", "Te"]}


class JsonCount(int):
    """A `Vec`'s length among a reading's values: an `i:` token."""


class JsonBool(int):
    """A bool among a reading's values: an `i:` token, 1 for true."""


class JsonUsize(int):
    """A usize among a reading's values (M4 part 1d): an `i:` token, its 64-bit word."""


class JsonEnum(int):
    """A unit enum's variant (M4 part 1d): an `i:` token, its index in JSON_ENUMS."""


class JsonStr(str):
    """A String among a reading's values (M7 part 1b-2): an `s:` token."""


class JsonF32Text(float):
    """An f32 among a writer's values (M7 part 1b-2): serde_json writes its shortest f32 digits (f32_shortest), whose
    f64 parse is the row's `f:` token, or `null`."""



def json_writer_parts(ty, xs: list, at: int, parts: list) -> int:
    """serde_json's text of a value of type ty from the f64 xs[at..], as parts (text runs and f64), appended to
    parts; the index past the values used."""
    if ty == "f64":
        parts.append(xs[at])
        return at + 1
    if ty == "bool":
        if isinstance(xs[at], float) or xs[at] not in (0, 1):
            raise ValueError(f"a bool's token is i:0 or i:1, not {xs[at]!r}")
        parts.append("true" if xs[at] else "false")
        return at + 1
    if ty == "usize":
        parts.append(float(xs[at] & 0xFFFFFFFFFFFFFFFF))
        return at + 1
    if ty == "f32":
        parts.append(JsonF32Text(xs[at]))
        return at + 1
    if ty == "string":
        parts.append(serde_json_str(xs[at]))
        return at + 1
    if isinstance(ty, tuple) and ty[0] == "vec":
        count, at = xs[at], at + 1
        parts.append("[")
        for k in range(count):
            if k:
                parts.append(",")
            at = json_writer_parts(ty[1], xs, at, parts)
        parts.append("]")
        return at
    if isinstance(ty, tuple):
        parts.append("[")
        for k in range(ty[1]):
            if k:
                parts.append(",")
            at = json_writer_parts(ty[2], xs, at, parts)
        parts.append("]")
        return at
    parts.append("{")
    for k, (name, fty) in enumerate(JSON_FIELDS[ty]):
        parts.append(("," if k else "") + f'"{name}":')
        at = json_writer_parts(fty, xs, at, parts)
    parts.append("}")
    return at


def json_writer_tokens(kind: str, xs: list) -> list:
    """The parsed-token form of serde_json's document for the fields xs: `s:` runs and `f:` numbers, with `null`
    for NaN and ±∞ inside a run."""
    if kind in JSON_ENUMS:
        return [("s", '"' + JSON_ENUMS[kind][xs[0]] + '"')]
    parts = []
    if json_writer_parts(kind, xs, 0, parts) != len(xs):
        raise ValueError(f"{kind}: {len(xs)} values")
    toks, run = [], ""
    for p in parts:
        if isinstance(p, JsonF32Text):
            p = f32_json_value(float(p))
        if isinstance(p, str):
            run += p
        elif math.isfinite(p):
            if run:
                toks.append(("s", run))
                run = ""
            toks.append(("f", p))
        else:
            run += "null"
    if run:
        toks.append(("s", run))
    return toks


class JsonRefused(Exception):
    """A refused document; `overflow` when the cause is a number past f64's range."""

    def __init__(self, why: str, overflow: bool = False):
        super().__init__(why)
        self.overflow = overflow


class JsonObj(list):
    """A JSON object: its (key, value) pairs in document order. A plain list is a JSON array."""


def json_tree(doc: str):
    """The document as Python values (objects as JsonObj, numbers as ("num", text)), or JsonRefused. Python's json
    refuses what serde_json's grammar refuses (RFC 8259: JSON whitespace only, no BOM, no NaN or Infinity, no
    leading zero, no trailing comma, no raw control character in a string) and takes a lone surrogate escape, which
    serde_json refuses only where it reads the string (json_read)."""
    def constant(c):
        raise JsonRefused(f"no {c}")
    try:
        return json.loads(doc, object_pairs_hook=JsonObj, parse_int=lambda t: ("num", t),
                          parse_float=lambda t: ("num", t), parse_constant=constant)
    except (ValueError, RecursionError) as e:
        raise JsonRefused(str(e)) from None


def json_has_surrogate(s: str) -> bool:
    return any(0xD800 <= ord(c) <= 0xDFFF for c in s)


def json_f64(v) -> float:
    """An f64 field: a number, correctly rounded (`-0` is -0.0, as serde_json reads it), refused past f64's range."""
    if not (isinstance(v, tuple) and v[0] == "num"):
        raise JsonRefused("invalid type, expected f64")
    text = v[1]
    if text == "-0":
        return -0.0
    try:
        x = float(int(text)) if re.fullmatch(r"-?\d+", text) else float(text)
    except OverflowError:
        raise JsonRefused("number out of range", True) from None
    if math.isinf(x):
        raise JsonRefused("number out of range", True)
    return x


def json_value(ty, v) -> list:
    """A value of type ty: an f64 (json_f64), a bool only the literal `true` or `false` (serde_json never reads a
    number or a string as one), a `[T; n]` an array of exactly n T, a `Vec<T>` an array of any length, or a struct
    (json_read)."""
    if ty == "f64":
        return [json_f64(v)]
    if ty == "f32":
        return [json_f32(v)]
    if ty == "string":
        if isinstance(v, str):
            if json_has_surrogate(v):
                raise JsonRefused("lone surrogate in a string")
            return [JsonStr(v)]
        raise JsonRefused("invalid type, expected a string")
    if ty == "bool":
        if isinstance(v, bool):
            return [JsonBool(v)]
        raise JsonRefused("invalid type, expected a boolean")
    if ty == "usize":
        # serde_json reads a usize from an integer of ASCII digits up to u64::MAX: never a float (`2.0`, `2e0`), a
        # sign (`-0` is the float −0.0, `-1` out of range) or a string.
        if isinstance(v, tuple) and v[0] == "num" and re.fullmatch(r"\d+", v[1]) and int(v[1]) < 1 << 64:
            return [JsonUsize(int(v[1]))]
        raise JsonRefused("invalid type, expected usize")
    if isinstance(ty, tuple) and ty[0] == "vec":
        if isinstance(v, JsonObj) or not isinstance(v, list):
            raise JsonRefused("invalid type, expected a sequence")
        return [JsonCount(len(v))] + [x for e in v for x in json_value(ty[1], e)]
    if isinstance(ty, tuple):
        _arr, n, ety = ty
        if isinstance(v, JsonObj) or not isinstance(v, list):
            raise JsonRefused(f"invalid type, expected an array of length {n}")
        if len(v) != n:
            raise JsonRefused(f"invalid length, expected an array of length {n}")
        return [x for e in v for x in json_value(ety, e)]
    return json_read(ty, v)


def json_read(kind: str, v) -> list:
    """serde's derive on a parsed document: an object by field name (unknown keys skipped unread, a repeated field
    refused, a key with a lone surrogate refused: serde_json parses every key it meets) or an array of exactly the
    fields, each field read by its type (json_value)."""
    if kind in JSON_ENUMS:
        names = JSON_ENUMS[kind]
        if isinstance(v, str) and v in names:
            return [JsonEnum(names.index(v))]
        if isinstance(v, JsonObj) and len(v) == 1 and v[0][0] in names and v[0][1] is None:
            return [JsonEnum(names.index(v[0][0]))]
        raise JsonRefused(f"invalid {kind}")
    fields = JSON_FIELDS[kind]
    names = [n for n, _ in fields]
    if isinstance(v, JsonObj):
        found = {}
        for key, val in v:
            if json_has_surrogate(key):
                raise JsonRefused("lone surrogate in a key")
            if key in names:
                if key in found:
                    raise JsonRefused(f"duplicate field `{key}`")
                found[key] = val
        for n in names:
            if n not in found:
                raise JsonRefused(f"missing field `{n}`")
        vals = [found[n] for n in names]
    elif isinstance(v, list):
        if len(v) != len(fields):
            raise JsonRefused("invalid length")
        vals = v
    else:
        raise JsonRefused(f"invalid type, expected struct {kind}")
    return [x for (_name, ty), val in zip(fields, vals) for x in json_value(ty, val)]


def json_same(x, tok) -> bool:
    """A reading's value against a row token: a length or a bool against `i:`, an f64 against `f:` bit for bit."""
    if isinstance(x, (JsonCount, JsonBool, JsonEnum)):
        return tok[0] == "i" and tok[1] == x
    if isinstance(x, JsonUsize):
        return tok[0] == "i" and tok[1] & 0xFFFFFFFFFFFFFFFF == x
    return tok[0] == "f" and same(x, tok[1])


def json_unchecked(tree) -> int:
    """ADR 0002 row 12's flags of a parsed document: 1 a key repeated in any object, 2 a lone surrogate in any
    string, 4 containers nested past 128 levels."""
    flags, stack = 0, [(tree, 1)]
    while stack:
        v, depth = stack.pop()
        if isinstance(v, list):
            if depth > 128:
                flags |= 4
            if isinstance(v, JsonObj):
                keys = [k for k, _ in v]
                if len(set(keys)) != len(keys):
                    flags |= 1
                if any(json_has_surrogate(k) for k in keys):
                    flags |= 2
                stack += [(x, depth + 1) for _k, x in v]
            else:
                stack += [(x, depth + 1) for x in v]
        elif isinstance(v, str) and json_has_surrogate(v):
            flags |= 2
    return flags


def json_model(kind: str, doc: str):
    """A reader row's expected reading: ("ok", the f64, flags) or ("err", the reason, overflow)."""
    try:
        tree = json_tree(doc)
        return "ok", json_read(kind, tree), json_unchecked(tree)
    except JsonRefused as e:
        return "err", str(e), e.overflow


def json_row(fn: str, ins):
    """(type, document, flags) of a reader row."""
    return fn.split("::")[1], tok_text(ins[0][1]), ins[1][1]


def validate_json(path: Path) -> list:
    _h, rows = read_tsv(path)
    notes = [l.split("\t")[4] for l in path.read_text().splitlines() if not l.startswith("#")]
    errs = []
    for n, ((fn, cls, ins, outs), note) in enumerate(zip(rows, notes), 1):
        if fn.endswith("::to_string") and cls == "A":
            want = json_writer_tokens(fn.split("::")[1], [t[1] for t in ins])
            got = [(k, tok_text(b) if k == "s" else b) for k, b in outs]
            if len(want) != len(got) or not all(w[0] == g[0] and (w[1] == g[1] if w[0] == "s" else same(w[1], g[1]))
                                                for w, g in zip(want, got)):
                errs.append(f"json row {n}: {fn} {want} != {got}")
            continue
        if not fn.endswith("::from_str") or cls != "C" or len(ins) != 2:
            errs.append(f"json row {n}: unexpected {fn} class {cls}")
            continue
        kind, doc, flags = json_row(fn, ins)
        outcome, val, extra = json_model(kind, doc)
        row_ok = not (outs and outs[0][0] == "E")
        if outcome == "ok" and row_ok:
            if flags != extra:
                errs.append(f"json row {n}: {fn} unchecked flags {flags}, Python's {extra}")
            if len(val) != len(outs):
                errs.append(f"json row {n}: {fn} {len(outs)} outputs, Python's {len(val)}")
            elif any(isinstance(x, (JsonCount, JsonBool, JsonUsize, JsonEnum)) and not json_same(x, t)
                     for x, t in zip(val, outs)):
                errs.append(f"json row {n}: {fn} a length or a bool differs from Python's")
        elif outcome == "err" and not row_ok:
            if flags != 0:
                errs.append(f"json row {n}: {fn} flags {flags} on a refused document")
        elif outcome == "ok" and "number out of range" in note:
            pass  # serde_json judged an overflow on a misrounded value: a correction
        elif outcome == "err" and extra:
            pass  # a number serde_json read overflows correctly rounded: a correction
        else:
            errs.append(f"json row {n}: {fn} oracle {'Ok' if row_ok else 'Err'}, Python {outcome} ({val}): {note[:160]}")
    return errs


def json_tok_text(x) -> str:
    """A reading's value as its row token's text."""
    if isinstance(x, JsonUsize):
        return f"i:{x - (1 << 64) if x >= 1 << 63 else int(x)}"
    if isinstance(x, (JsonCount, JsonBool, JsonEnum)):
        return f"i:{int(x)}"
    return f"f:{f_to_bits(x):016x}"


def json_sm_shape(outs, k):
    """The SMatrix at token k of a reading: (ports word, consistent: s is ports × ports and z0 ports long), and the
    index after it."""
    ports, nrows = outs[k][1], outs[k + 1][1]
    ok = ports >= 0 and nrows == ports
    k += 2
    for _ in range(nrows):
        n = outs[k][1]
        ok = ok and n == ports
        k += 1 + 2 * n
    nz = outs[k][1]
    return ports, ok and nz == ports, k + 1 + nz


def json_row36(fn, outs, flags) -> bool:
    """A reader row serde reads Ok whose value the port's fixed structs can't hold (ADR 0002 row 36): a matrix whose s
    isn't ports × ports or whose z0 isn't ports long, data whose frequencies and matrices differ in number or whose
    matrices aren't ports-port, a port count past 2^63 − 1 (the port's i64 word), (M5 part 1f) an eigenmode result
    whose three vectors differ in length, or (M6 part 1d) a CPML thickness past 2^63 − 1 (bayan's tree keeps no exact
    integer past it). A row with row-12 flags is that row's (the port refuses it whatever its shape)."""
    if flags or not outs or outs[0][0] == "E":
        return False
    if fn == "json::CpmlParams::from_str":
        return outs[0][1] < 0
    if fn == "json::SMatrix::from_str":
        return not json_sm_shape(outs, 0)[1]
    if fn == "json::EigenmodeResult::from_str":
        n0 = outs[0][1]
        n1 = outs[1 + n0][1]
        n2 = outs[2 + n0 + n1][1]
        return not n0 == n1 == n2
    if fn != "json::TouchstoneData::from_str":
        return False
    ports, nf = outs[0][1], outs[2][1]
    k = 3 + nf
    nm = outs[k][1]
    ok = ports >= 0 and nm == nf
    k += 1
    for _ in range(nm):
        p, good, k = json_sm_shape(outs, k)
        ok = ok and good and p == ports
    return not ok


def json_adr_rows(path: Path) -> list:
    """ADR 0002 mappings for json.tsv: row 36's (M4 part 1d, M5 part 1f, M6 part 1d), each refused by the port as
    Deserialize."""
    out = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        if fn not in ("json::SMatrix::from_str", "json::TouchstoneData::from_str", "json::EigenmodeResult::from_str",
                      "json::CpmlParams::from_str"):
            continue
        toks_in = [parse_tok(t) for t in ins.split(" ")]
        toks_out = [parse_tok(t) for t in outs.split(" ")]
        if json_row36(fn, toks_out, toks_in[1][1]):
            why = ("a thickness past 2^63 − 1, which bayan's tree keeps no exact integer for"
                   if fn == "json::CpmlParams::from_str" else "a shape the port's fixed structs can't hold")
            out.append((fn, ins, "E:Deserialize", "36", f"oracle {outs[:120]}; ADR 0002 row 36: {why}"))
    return out


def json_corrections(rows) -> list:
    """The reader rows serde_json misread, each with its correctly rounded reading: a number misrounded by its
    best-effort parse, or an overflow judged (or missed) on a misrounded value."""
    out = []
    for fn, cls, ins, outs in rows:
        if cls != "C" or not fn.endswith("::from_str"):
            continue
        kind, doc, flags = json_row(fn, ins)
        if json_row36(fn, outs, flags):
            continue                                        # ADR 0002 row 36's: json.adr.tsv maps it
        outcome, val, _extra = json_model(kind, doc)
        row_ok = not (outs and outs[0][0] == "E")
        old = " ".join(f"f:{f_to_bits(t[1]):016x}" if t[0] == "f" else f"{t[0]}:{t[1]}" for t in outs)
        new = (" ".join(json_tok_text(x) for x in val) if outcome == "ok" else "E:Deserialize")
        if outcome == "ok" and row_ok and all(json_same(a, b) for a, b in zip(val, outs)):
            continue
        if outcome == "err" and not row_ok:
            continue
        why = {(True, True): "serde_json's best-effort parse misrounds",
               (True, False): "serde_json refuses it as out of range; every number is finite correctly rounded",
               (False, True): "a number serde_json read overflows correctly rounded"}[(outcome == "ok", row_ok)]
        out.append((fn, f"s:{ins[0][1]} i:{flags}", new, f"oracle {old}; {why}"))
    return out


# ── ADR 0002 mappings (M1 part 5): tests/golden/<module>.adr.tsv ─────────────────────────────────────────────────────
# A golden row whose port result an ADR 0002 row changes, with the port's expected outputs: fn<TAB>inputs<TAB>outputs
# <TAB>ADR 0002 row<TAB>note. Each expectation is computed exactly (scripts/oracle/exact.py), never from the port.
# Row 13 (the user's "round once" decision of 2026-11-12): one product, quotient or root of inputs and constants,
# correctly rounded where its operands are finite; an infinite or NaN operand, and every error, keeps Rust's result.

from exact import lw_below, rn_lw, rn_mono, rn_nb, rn_sqrt, rnd53_lw  # noqa: E402


def _fin(*xs) -> bool:
    return all(math.isfinite(x) for x in xs)


# Row 17's rule over M2 (part 2c-1, the user's "exact thresholds" decision of 2026-11-12): a test against 10^-30 of one
# rounded product, quotient or sum of two inputs, or of |R|, decided on the exact value (Fraction); a non-finite input
# keeps Rust's test.
E30 = Fraction(1, 10 ** 30)


def below30(x) -> bool:
    """|x| < 10^-30 exactly, for an exact rational x."""
    return abs(x) < E30


def adr13(root: Path):
    """fn -> (inputs -> the port's f64, or None where the oracle's value stands)."""
    c = golden_consts(root)
    K, EPS0, MU0 = c["field::COULOMB_K"], c["field::EPSILON_0"], c["field::MU_0"]
    F = Fraction
    inf = float("inf")
    return {
        "maxwell::wave_speed": lambda x: 0.0 if inf in x else rn_sqrt(1 / (F(x[0]) * F(x[1]))),
        "maxwell::refractive_index": lambda x: inf if inf in x else rn_sqrt(F(x[0]) * F(x[1])),
        "maxwell::impedance": lambda x: None if inf in x else rn_sqrt(F(x[1]) / F(x[0])),
        "maxwell::free_space_impedance": lambda x: rn_sqrt(F(MU0) / F(EPS0)),
        "maxwell::skin_depth": lambda x: 0.0 if inf in x else rn_sqrt(2 / (F(x[0]) * F(x[1]) * F(x[2]))),
        "charge::coulomb_potential_energy": lambda x: rn_mono([K, x[0], x[1]], [x[2]]) if _fin(*x) else None,
        "charge::cyclotron_frequency": lambda x: rn_mono([abs(x[0]), x[2]], [x[1]]) if _fin(*x) else None,
        "charge::larmor_radius": lambda x: rn_mono([x[0], abs(x[1])], [abs(x[2]), x[3]]) if _fin(*x) else None,
        "field::electric_energy_density": lambda x: rn_mono([0.5, EPS0, x[0], x[0]], []) if _fin(*x) else None,
        "field::magnetic_energy_density": lambda x: rn_mono([x[0], x[0]], [2.0 * MU0]) if _fin(*x) else None,
        "field::electric_field_charged_sphere": lambda x: rn_mono([K, x[0]], [x[1], x[1]]) if _fin(*x) else None,
        "field::electric_field_inside_sphere":
            lambda x: rn_mono([K, x[0], x[2]], [x[1], x[1], x[1]]) if _fin(x[0]) else None,
        "field::electric_field_infinite_line":
            lambda x: rn_mono([x[0]], [2.0 * PI, EPS0, x[1]]) if _fin(*x) else None,
        "field::electric_field_outside_cylinder":
            lambda x: rn_mono([x[0]], [2.0 * PI, EPS0, x[1]]) if _fin(*x) else None,
        "field::electric_field_inside_cylinder": lambda x: rn_mono([x[0], x[1]], [2.0 * EPS0]) if _fin(*x) else None,
    }


def pct(text: str) -> str:
    """tsv.rs's `s:` body: bytes 0x21–0x7e as they are (but %), the rest as %XX."""
    return "".join(chr(b) if 0x21 <= b <= 0x7E and b != 0x25 else f"%{b:02X}" for b in text.encode())


def wire(toks) -> str:
    out = []
    for k, b in toks:
        if k == "f":
            out.append(f"f:{f_to_bits(b):016x}")
        elif k == "s":
            out.append("s:" + pct(b))
        else:
            out.append(f"{k}:{b}")
    return " ".join(out)


def toks_same(x, y) -> bool:
    if x is None or y is None:
        return x is y
    return len(x) == len(y) and all(a[0] == b[0] and (same(a[1], b[1]) if a[0] == "f" else a[1] == b[1])
                                    for a, b in zip(x, y))


def adr17_rows(root: Path, module: str, path: Path) -> list:
    """Row 17's mappings: the golden rows whose outcome the exact Singularity threshold changes (Rust's chain with the
    exact test against Rust's, both on glibc's primitives as the oracle ran them), with the port's outputs (the exact
    test, MPFR's correctly rounded primitives)."""
    global EXACT_THR
    check = validate_field if module == "field" else validate_charge
    rust, exact, port = [], [], []
    try:
        EXACT_THR = False
        check(root, path, rust)
        EXACT_THR = True
        check(root, path, exact)
        check(root, path, port, MPFR_P)
    finally:
        EXACT_THR = False
    lines = [l for l in path.read_text().splitlines() if not l.startswith("#")]
    out = []
    for line, w0, w1, wp in zip(lines, rust, exact, port):
        if toks_same(w0, w1):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        out.append((fn, ins, wire(wp), "17", f"oracle {outs}; ADR 0002 row 17: the exact threshold"))
    return out


# Row 18 (M1 part 5d-2): field.rs's and charge.rs's vector chains at a range edge, as row 14's complex ones. The model
# is the chain with an unbounded exponent, exact values rounded to 53 bits (rnd53), the last operation once into
# binary64; normalized is its first branch, |v| then each quotient, wherever the port leaves Rust's code.
PC_FNS = ("field::electric_field_point_charge", "field::electric_potential_point_charge",
          "field::magnetic_field_moving_charge", "field::electric_field_superposition", "charge::coulomb_force",
          "PointCharge::electric_field_at", "PointCharge::electric_potential_at", "PointCharge::magnetic_field_at",
          "field::greens_function_static", "field::greens_function_scalar")
D4_FNS = ("field::electric_dipole_field", "field::magnetic_dipole_field", "field::electric_dipole_potential",
          "field::electric_quadrupole_potential", "field::electric_field_ring_axis", "field::electric_field_disk_axis",
          "field::image_charge_sphere")
FV_FNS = ("FieldVector::magnitude", "FieldVector::magnitude_sq", "FieldVector::dot", "FieldVector::cross",
          "FieldVector::normalized", "field::image_charge_plane", "field::image_charge_dielectric",
          "charge::lorentz_force", "PointCharge::lorentz_force_in", "field::trace_field_line") + PC_FNS + D4_FNS + (
    "field::maxwell_stress_tensor", "field::stress_tensor_force", "field::poynting_flux_surface",
    "field::multipole_moment", "field::spherical_multipole_moment")


VX_LO, VX_HI = 2.0 ** -900, sys.float_info.max


def vx_band(x) -> bool:
    """src/crmath_vx.cyr's band: |x| in [2^-900, DBL_MAX] (NaN: False)."""
    return VX_LO <= abs(x) <= VX_HI


def vx_exact(a, b) -> bool:
    p = a * b
    return a == 0.0 or b == 0.0 or MIN_NORMAL < abs(p) <= VX_HI


def vx_nonfinite(*xs) -> bool:
    return not all(math.isfinite(x) for x in xs)


def sumsq_plain(x, y, z) -> bool:
    s = x * x + y * y + z * z
    return vx_band(s) or (x == 0.0 and y == 0.0 and z == 0.0) or vx_nonfinite(x, y, z)


def cross1_plain(a, b, c, d) -> bool:
    r = a * b - c * d
    return vx_band(r) or vx_nonfinite(a, b, c, d) or (r == 0.0 and vx_exact(a, b) and vx_exact(c, d))


def lorentz1_plain(e, a, b, c, d, q) -> bool:
    s = e + (a * b - c * d)
    return (vx_band(s) or vx_nonfinite(q, e) or vx_nonfinite(a, b, c, d)
            or (s == 0.0 and vx_exact(a, b) and vx_exact(c, d)))


def fv_sumsq(x, y, z):
    return ux_add(ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y))), ux_mul(ux(z), ux(z)))


def fv_cross1(a, b, c, d, r=None):
    return ux_sub(ux_mul(ux(a), ux(b)), ux_mul(ux(c), ux(d)), r or rnd53)


def fv_lorentz(q, vel, e, b):
    ident = lambda t: t                                  # noqa: E731
    vb = [fv_cross1(vel[1], b[2], vel[2], b[1]), fv_cross1(vel[2], b[0], vel[0], b[2]),
          fv_cross1(vel[0], b[1], vel[1], b[0])]
    return ok3(tuple(ux_fin(ux_mul(ux_add(ux(e[i]), vb[i]), ux(q), ident)) for i in range(3)))


# M1 part 5d-3's chains: the point charges, coulomb_force and the Green's functions. pc_parts gives the inputs in the
# port's terms; pc_plain mirrors src/field.cyr's and src/charge.cyr's guards on Rust's binary64 values; pc_model is the
# exact chain rounded to 53 bits, the exact threshold first (row 17).
def pc_parts(fn, v):
    """(kind, charges [(q, pos)], second charge, field point, velocity, k) of a 5d-3 row."""
    if fn in ("field::electric_field_point_charge", "field::electric_potential_point_charge"):
        return v[0], v[1:4], v[4:7], None, None
    if fn == "field::magnetic_field_moving_charge":
        return v[0], v[1:4], v[7:10], v[4:7], None
    if fn in ("PointCharge::electric_field_at", "PointCharge::electric_potential_at", "PointCharge::magnetic_field_at"):
        return v[0], v[2:5], v[8:11], v[5:8], None
    if fn in ("field::greens_function_static", "field::greens_function_scalar"):
        return None, v[3:6], v[0:3], None, (v[6] if fn.endswith("scalar") else None)
    return None


def nrm(x) -> bool:
    """A biased exponent in [2, 2046]: 2^-1021 ≤ |x| ≤ DBL_MAX."""
    return 2.0 ** -1021 <= abs(x) <= VX_HI


def unit_ok(h, d) -> bool:
    return d == 0.0 or nrm(h)


def pc_rust(c, f):
    """Rust's offset, r², 1/r in binary64."""
    d = [f[i] - c[i] for i in range(3)]
    r_sq = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
    rt = fsqrt(r_sq)
    return d, r_sq, rt, fdiv(1.0, rt)


def pc_plain(fn, v) -> bool:
    """The port takes Rust's chain for this (finite, non-singular) row."""
    c0 = golden_consts_cached()
    K, MU0 = c0["field::COULOMB_K"], c0["field::MU_0"]
    if fn == "charge::coulomb_force":
        q1, a, q2, b = v[0], v[2:5], v[8], v[10:13]
        d, r_sq, rt, inv = pc_rust(b, a)
        kq = K * q1
        kq2 = kq * q2
        fct = kq2 * inv * inv * inv
        return r_sq <= VX_HI and ((nrm(kq) and nrm(kq2) and nrm(fct)) or q1 == 0.0 or q2 == 0.0)
    if fn == "field::electric_field_superposition":
        cnt = int(len(v) - 3) // 4
        cs, at = v[0:4 * cnt], v[4 * cnt:4 * cnt + 3]
        tot = [0.0, 0.0, 0.0]
        ok = True
        for j in range(cnt):
            q, c = cs[4 * j], cs[4 * j + 1:4 * j + 4]
            d, r_sq, rt, inv = pc_rust(c, at)
            kq = K * q
            fct = kq * inv * inv * inv
            e = [fct * d[i] for i in range(3)]
            tot = [tot[i] + e[i] for i in range(3)]
            if not (r_sq <= VX_HI and (q == 0.0 or (nrm(kq) and nrm(fct) and all(unit_ok(e[i], d[i]) for i in range(3))))):
                ok = False
        return ok and all(math.isfinite(t) for t in tot)
    q, c, f, vel, k = pc_parts(fn, v)
    d, r_sq, rt, inv = pc_rust(c, f)
    if fn.startswith("field::greens_function"):
        den = 4.0 * PI * rt
        if fn.endswith("static"):
            return den <= VX_HI
        fct = fdiv(1.0, den)
        kr = k * rt
        return den <= VX_HI and nrm(fct) and (nrm(kr) or k == 0.0)
    if fn.endswith("magnetic_field_moving_charge") or fn.endswith("magnetic_field_at"):
        h = [d[i] * inv for i in range(3)]
        cr = [vel[1] * h[2] - vel[2] * h[1], vel[2] * h[0] - vel[0] * h[2], vel[0] * h[1] - vel[1] * h[0]]
        mq = fdiv(MU0, 4.0 * PI) * q
        fct = mq * inv * inv
        pairs = [(vel[1], h[2], vel[2], h[1]), (vel[2], h[0], vel[0], h[2]), (vel[0], h[1], vel[1], h[0])]
        crok = all(vx_band(cr[i]) or (cr[i] == 0.0 and (a == 0.0 or b == 0.0) and (x == 0.0 or y == 0.0))
                   for i, (a, b, x, y) in enumerate(pairs))
        return r_sq <= VX_HI and (q == 0.0 or (nrm(mq) and nrm(fct))) and all(unit_ok(h[i], d[i]) for i in range(3)) and crok
    kq = K * q
    if fn.endswith("potential_point_charge") or fn.endswith("potential_at"):
        return r_sq <= VX_HI and (q == 0.0 or nrm(kq))
    fct = kq * inv * inv * inv
    return r_sq <= VX_HI and (q == 0.0 or (nrm(kq) and nrm(fct)))


_CONSTS = {}


def golden_consts_cached():
    if not _CONSTS:
        _CONSTS.update(golden_consts(Path(__file__).resolve().parents[2]))
    return _CONSTS


ONE = (Fraction(1), False)


def pc_offset_ux(c, f):
    d = [ux_sub(ux(f[i]), ux(c[i])) for i in range(3)]
    r2 = ux_add(ux_add(ux_mul(d[0], d[0]), ux_mul(d[1], d[1])), ux_mul(d[2], d[2]))
    rt = ux_sqrt(r2)
    return d, rt, ux_div(ONE, rt)


def pc_factor_ux(K, q1, q2, inv):
    m = ux_mul(ux_mul(ux(K), ux(q1)), ux(q2))
    for _ in range(3):
        m = ux_mul(m, inv)
    return m


def pc_model(fn, v):
    """The port's outputs for a 5d-3 row with finite inputs: the exact threshold, then the unbounded chain."""
    ident = lambda t: t                                  # noqa: E731
    c0 = golden_consts_cached()
    K, MU0 = c0["field::COULOMB_K"], c0["field::MU_0"]
    if fn == "charge::coulomb_force":
        q1, a, q2, b = v[0], v[2:5], v[8], v[10:13]
        if exact_sq(a, b) < Fraction(1, 10 ** 30):
            return SINGULAR
        d, rt, inv = pc_offset_ux(b, a)
        fct = pc_factor_ux(K, q1, q2, inv)
        return ok3(tuple(ux_fin(ux_mul(fct, d[i], ident)) for i in range(3)))
    if fn == "field::electric_field_superposition":
        cnt = int(len(v) - 3) // 4
        cs, at = v[0:4 * cnt], v[4 * cnt:4 * cnt + 3]
        acc = [(Fraction(0), False)] * 3
        fin = [0.0, 0.0, 0.0]
        for j in range(cnt):
            q, c = cs[4 * j], cs[4 * j + 1:4 * j + 4]
            if exact_sq(c, at) < Fraction(1, 10 ** 30):
                return SINGULAR
            d, rt, inv = pc_offset_ux(c, at)
            fct = pc_factor_ux(K, q, 1.0, inv)
            for i in range(3):
                g = ux_mul(fct, d[i])
                if j == cnt - 1:
                    fin[i] = ux_fin(ux_add(acc[i], g, ident))
                else:
                    acc[i] = ux_add(acc[i], g)
        return ok3(tuple(fin))
    q, c, f, vel, k = pc_parts(fn, v)
    if fn.startswith("field::greens_function"):
        if exact_sq(c, f) < Fraction(1, 10 ** 60):
            return SINGULAR
        d, rt, inv = pc_offset_ux(c, f)
        den = ux_mul(ux(4.0 * PI), rt)
        if fn.endswith("static"):
            return [("f", ux_fin(ux_div(ONE, den, ident)))]
        fct = ux_div(ONE, den)
        kr = ux_mul(ux(k), rt)
        return [("f", ux_fin(ux_mul(fct, w_trig("cos", kr), ident))),
                ("f", ux_fin(ux_mul(fct, w_trig("sin", kr), ident)))]
    if exact_sq(c, f) < Fraction(1, 10 ** 30):
        return SINGULAR
    d, rt, inv = pc_offset_ux(c, f)
    if fn.endswith("magnetic_field_moving_charge") or fn.endswith("magnetic_field_at"):
        h = [ux_mul(d[i], inv) for i in range(3)]
        cr = [ux_sub(ux_mul(ux(vel[1]), h[2]), ux_mul(ux(vel[2]), h[1])),
              ux_sub(ux_mul(ux(vel[2]), h[0]), ux_mul(ux(vel[0]), h[2])),
              ux_sub(ux_mul(ux(vel[0]), h[1]), ux_mul(ux(vel[1]), h[0]))]
        fct = ux_mul(ux_mul(ux_mul(ux(fdiv(MU0, 4.0 * PI)), ux(q)), inv), inv)
        return ok3(tuple(ux_fin(ux_mul(fct, cr[i], ident)) for i in range(3)))
    kq = ux_mul(ux(K), ux(q))
    if fn.endswith("potential_point_charge") or fn.endswith("potential_at"):
        return [("f", ux_fin(ux_div(kq, rt, ident)))]
    fct = pc_factor_ux(K, q, 1.0, inv)
    return ok3(tuple(ux_fin(ux_mul(fct, d[i], ident)) for i in range(3)))


# M1 part 5d-4's chains: the dipoles, the quadrupole, the ring and disk axes, the sphere image. d4_plain mirrors
# src/field.cyr's guards on Rust's binary64 values (rng: a biased exponent in [lo, 2046]); d4_model is the exact chain.
def rng(x, lo) -> bool:
    return (2.0 ** -1021 if lo == 2 else 2.0 ** -900) <= abs(x) <= VX_HI


def d4_rust_dipole(M, W, magnetic, EPS0, MU0):
    r_sq = W[0] * W[0] + W[1] * W[1] + W[2] * W[2]
    inv = fdiv(1.0, fsqrt(r_sq))
    h = [W[i] * inv for i in range(3)]
    pd = M[0] * h[0] + M[1] * h[1] + M[2] * h[2]
    inv3 = inv * inv * inv
    fct = fdiv(MU0 * inv3, 4.0 * PI) if magnetic else fdiv(inv3, 4.0 * PI * EPS0)
    return inv, h, pd, inv3, fct


def d4_plain(fn, v) -> bool:
    c0 = golden_consts_cached()
    K, EPS0, MU0 = c0["field::COULOMB_K"], c0["field::EPSILON_0"], c0["field::MU_0"]
    if fn in ("field::electric_dipole_field", "field::magnetic_dipole_field", "field::electric_dipole_potential"):
        M, W = v[0:3], v[3:6]
        inv, h, pd, inv3, fct = d4_rust_dipole(M, W, fn == "field::magnetic_dipole_field", EPS0, MU0)
        zd = all(M[i] == 0.0 or W[i] == 0.0 for i in range(3))
        units = all(rng(h[i], 2) or W[i] == 0.0 for i in range(3)) and (rng(pd, 123) or zd)
        if fn == "field::electric_dipole_potential":
            t2 = pd * inv * inv
            return units and (rng(t2, 2) or zd)
        t3 = 3.0 * pd
        k = t3 * fct
        e = [h[i] * k - M[i] * fct for i in range(3)]
        return (units and rng(inv3, 2) and rng(fct, 2) and (rng(t3, 2) or zd) and (rng(k, 2) or zd)
                and all(rng(e[i], 123) or ((W[i] == 0.0 or zd) and M[i] == 0.0) for i in range(3)))
    if fn == "field::electric_quadrupole_potential":
        qt, p = v[0:9], v[9:12]
        r_sq = p[0] * p[0] + p[1] * p[1] + p[2] * p[2]
        r = fsqrt(r_sq)
        r5 = r_sq * r_sq * r
        d = 8.0 * PI * EPS0 * r5
        tot = 0.0
        ok = rng(r_sq, 2) and rng(r5, 2) and rng(d, 2)
        for i in range(3):
            for j in range(3):
                a = qt[3 * i + j] * p[i]
                t = a * p[j]
                tot += t
                if qt[3 * i + j] != 0.0 and p[i] != 0.0 and not (rng(a, 2) and (p[j] == 0.0 or rng(t, 2))):
                    ok = False
        return ok and math.isfinite(tot)
    q, rr, z = v[0], v[1], v[2]
    if fn == "field::electric_field_ring_axis":
        if not (rr >= 0.0 and math.isfinite(rr)) or not math.isfinite(z) or z == 0.0:
            return True
        d_sq = z * z + rr * rr
        denom = d_sq * fsqrt(d_sq)
        kq = K * q
        return rng(d_sq, 123) and rng(denom, 2) and (q == 0.0 or (rng(kq, 2) and rng(kq * z, 2)))
    if fn == "field::electric_field_disk_axis":
        if not (rr > 0.0 and math.isfinite(rr)) or not math.isfinite(z):
            return True
        s2 = z * z + rr * rr
        r = fsqrt(s2)
        g1, rz = fdiv(rr, r), r + abs(z)
        g2 = fdiv(rr, rz)
        sd = fdiv(math.copysign(1.0, z) * q, 2.0 * EPS0)
        return (rng(s2, 123) and rng(g1, 2) and rz <= VX_HI and rng(g2, 2) and rng(g1 * g2, 2)
                and (q == 0.0 or rng(sd, 2)))
    q, p, rr = v[0], v[1:4], v[4]
    if not (rr > 0.0 and math.isfinite(rr)):
        return True
    d_sq = p[0] * p[0] + p[1] * p[1] + p[2] * p[2]
    if not rng(d_sq, 123):
        return False
    d = fsqrt(d_sq)
    if d <= rr:
        return True
    ratio = fdiv(rr, d)
    return rng(ratio, 2) and rng(ratio * ratio, 2)


def d4_model(fn, v):
    """The port's outputs for a 5d-4 row with finite inputs."""
    ident = lambda t: t                                  # noqa: E731
    c0 = golden_consts_cached()
    K, EPS0, MU0 = c0["field::COULOMB_K"], c0["field::EPSILON_0"], c0["field::MU_0"]
    if fn in ("field::electric_dipole_field", "field::magnetic_dipole_field", "field::electric_dipole_potential"):
        M, W = v[0:3], v[3:6]
        if exact_sq(W, ORIGIN) < Fraction(1, 10 ** 30):
            return SINGULAR
        d, rt, inv = pc_offset_ux(ORIGIN, W)
        h = [ux_mul(d[i], inv) for i in range(3)]
        pd = ux_add(ux_add(ux_mul(ux(M[0]), h[0]), ux_mul(ux(M[1]), h[1])), ux_mul(ux(M[2]), h[2]))
        if fn == "field::electric_dipole_potential":
            t2 = ux_mul(ux_mul(pd, inv), inv)
            return [("f", ux_fin(ux_div(t2, ux(4.0 * PI * EPS0), ident)))]
        inv3 = ux_mul(ux_mul(inv, inv), inv)
        if fn == "field::magnetic_dipole_field":
            fct = ux_div(ux_mul(ux(MU0), inv3), ux(4.0 * PI))
        else:
            fct = ux_div(inv3, ux(4.0 * PI * EPS0))
        k = ux_mul(ux_mul(ux(3.0), pd), fct)
        return ok3(tuple(ux_fin(ux_sub(ux_mul(h[i], k), ux_mul(ux(M[i]), fct), ident)) for i in range(3)))
    if fn == "field::electric_quadrupole_potential":
        qt, p = v[0:9], v[9:12]
        if exact_sq(p, ORIGIN) < Fraction(1, 10 ** 30):
            return SINGULAR
        r2 = fv_sumsq(*p)
        r = ux_sqrt(r2)
        r5 = ux_mul(ux_mul(r2, r2), r)
        d = ux_mul(ux(8.0 * PI * EPS0), r5)
        acc = (Fraction(0), False)
        for i in range(3):
            for j in range(3):
                acc = ux_add(acc, ux_mul(ux_mul(ux(qt[3 * i + j]), ux(p[i])), ux(p[j])))
        return [("f", ux_fin(ux_div(acc, d, ident)))]
    if fn in ("field::electric_field_ring_axis", "field::electric_field_disk_axis"):
        q, rr, z = v[0], v[1], v[2]
        w = field_3b(fn, v, None, MPFR_P, K, EPS0, MU0)
        if w[0][0] == "E" or (fn.endswith("ring_axis") and z == 0.0):
            return w
        r2 = ux_add(ux_mul(ux(z), ux(z)), ux_mul(ux(rr), ux(rr)))
        r = ux_sqrt(r2)
        if fn.endswith("ring_axis"):
            num = ux_mul(ux_mul(ux(K), ux(q)), ux(z))
            return [("f", ux_fin(ux_div(num, ux_mul(r2, r), ident)))]
        geo = ux_mul(ux_div(ux(rr), r), ux_div(ux(rr), ux_add(r, ux(abs(z)))))
        sd = ux_div(ux(math.copysign(1.0, z) * q), ux(2.0 * EPS0))
        return [("f", ux_fin(ux_mul(sd, geo, ident)))]
    q, p, rr = v[0], v[1:4], v[4]
    w = field_3b(fn, v, None, MPFR_P, K, EPS0, MU0)
    if not (rr > 0.0 and math.isfinite(rr)):
        return w
    d = ux_sqrt(fv_sumsq(*p))
    if d[0] <= Fraction(rr):
        dd = ux_fin(d)
        return ip_err(f"charge must be outside the sphere (|r| = {rust_display(dd)} > R = {rust_display(rr)})")
    ratio = ux_div(ux(rr), d)
    sc = ux_mul(ratio, ratio)
    return ([("f", ux_fin(ux_mul(ux(-q), ratio, ident)))]
            + [("f", ux_fin(ux_mul(ux(p[i]), sc, ident))) for i in range(3)])


# M1 part 5d-5's chains: the stress tensor, the force from it, the Poynting flux, the multipoles and a field line's
# steps. m5_plain mirrors src/field.cyr's guards on Rust's binary64 values; m5_model is the whole unbounded chain.
M5_FNS = ("field::maxwell_stress_tensor", "field::stress_tensor_force", "field::poynting_flux_surface",
          "field::multipole_moment", "field::spherical_multipole_moment")
HALF = (Fraction(1, 2), False)
TRACE_FN = None                                         # validate_field's trace, registered by each run


def chk(r, a, b) -> bool:
    """src/field.cyr's _bj_fv_chk: the product or quotient r = a ⊗ b is normal above 2^-1022, or 0 with a zero
    operand."""
    if r == 0.0:
        return a == 0.0 or b == 0.0
    return nrm(r)


def ux_neg(a):
    return -a[0], not a[1]


def ux_sum(terms):
    """Σ terms from 0 in order, each addition to 53 bits but the last, the result rounded once (+0 for none)."""
    if not terms:
        return 0.0
    acc = (Fraction(0), False)
    for t in terms[:-1]:
        acc = ux_add(acc, t)
    return ux_fin(ux_add(acc, terms[-1], lambda t: t))


def m5_box(xs, lo, hi) -> bool:
    """_bj_fv_box: each part ±0 or with its biased exponent in [lo, hi)."""
    for x in xs:
        a = f_to_bits(x) & 0x7FFFFFFFFFFFFFFF
        if a != 0 and not (lo <= a >> 52 < hi):
            return False
    return True


def m5_consts():
    c0 = golden_consts_cached()
    return c0["field::EPSILON_0"], c0["field::MU_0"]


def m5_coords_k(p, ok):
    """_bj_spherical_coords on Rust's values: (r, cos θ, sin θ, φ) or None at the origin; clears ok[0]."""
    x, y, z = p
    xx, yy, zz = x * x, y * y, z * z
    ok[0] &= chk(xx, x, x) and chk(yy, y, y) and chk(zz, z, z)
    rho_sq = xx + yy
    sq = rho_sq + zz
    r = fsqrt(sq)
    if not math.isfinite(sq):
        ok[0] = False
    if r == 0.0:
        if x != 0.0 or y != 0.0 or z != 0.0:
            ok[0] = False
        return None
    c0 = fdiv(z, r)
    rho = fsqrt(rho_sq)
    s0 = fdiv(rho, r)
    ok[0] &= chk(c0, z, r) and chk(s0, rho, r)
    g = MPFR_P["atan2"](y, x)
    if y != 0.0 and abs(g) < 2.0 ** -1021:
        ok[0] = False
    return r, rust_clamp(c0, -1.0, 1.0), rust_clamp(s0, 0.0, 1.0), g


def m5_rpow(r, ll):
    return powidf2_ieee(r, ll) if ll <= 2147483647 else MPFR_P["pow"](r, float(ll))


def m5_legendre_k(ll, m, x, s, ok):
    if m > ll:
        return 0.0
    pmm, fact = 1.0, 1.0
    for _ in range(m):
        t = -fact * s
        p2 = pmm * t
        ok[0] &= chk(t, -fact, s) and chk(p2, pmm, t)
        pmm = p2
        fact += 2.0
    if ll == m:
        return pmm
    mf = float(m)
    c1 = 2.0 * mf + 1.0
    u = x * c1
    pmmp1 = u * pmm
    ok[0] &= chk(u, x, c1) and chk(pmmp1, u, pmm)
    if ll == m + 1:
        return pmmp1
    pll = 0.0
    for k in range(m + 2, ll + 1):
        kf = float(k)
        c2 = 2.0 * kf - 1.0
        u2 = x * c2
        a = u2 * pmmp1
        c3 = kf + mf - 1.0
        b = c3 * pmm
        c4 = kf - mf
        dd = a - b
        pll = fdiv(dd, c4)
        ok[0] &= chk(u2, x, c2) and chk(a, u2, pmmp1) and chk(b, c3, pmm) and chk(pll, dd, c4)
        pmm, pmmp1 = pmmp1, pll
    return pll


def m5_nlegendre_k(ll, m, x, s, ok):
    if m > ll:
        return 0.0
    pmm = 1.0
    for k in range(1, m + 1):
        kf = float(k)
        sr = fsqrt(fdiv(2.0 * kf - 1.0, 2.0 * kf))
        t = -s * sr
        p2 = pmm * t
        ok[0] &= chk(t, -s, sr) and chk(p2, pmm, t)
        pmm = p2
    mf = float(m)
    c = fsqrt(fdiv(2.0 * mf + 1.0, 4.0 * PI))
    p3 = pmm * c
    ok[0] &= chk(p3, pmm, c)
    pmm = p3
    if ll == m:
        return pmm
    s3 = fsqrt(2.0 * mf + 3.0)
    u = x * s3
    pmmp1 = u * pmm
    ok[0] &= chk(u, x, s3) and chk(pmmp1, u, pmm)
    if ll == m + 1:
        return pmmp1
    m_sq = mf * mf
    a_prev = fsqrt(fdiv(4.0 * (mf + 1.0) * (mf + 1.0) - 1.0, (mf + 1.0) * (mf + 1.0) - m_sq))
    pll = 0.0
    for k in range(m + 2, ll + 1):
        kf = float(k)
        a = fsqrt(fdiv(4.0 * kf * kf - 1.0, kf * kf - m_sq))
        xa = x * pmmp1
        pb = fdiv(pmm, a_prev)
        inner = xa - pb
        pll = a * inner
        ok[0] &= chk(xa, x, pmmp1) and chk(pb, pmm, a_prev) and chk(pll, a, inner)
        pmm, pmmp1, a_prev = pmmp1, pll, a
    return pll


def m5_charges(v):
    cnt = int(v[2]) // 4
    return v[0], v[1], v[3:3 + 4 * cnt]


def m5_plain(fn, v) -> bool:
    """The port keeps Rust's chain for this row (finite parts, no error)."""
    EPS0, MU0 = m5_consts()
    inv_mu0 = fdiv(1.0, MU0)
    if fn == "field::maxwell_stress_tensor":
        return m5_box(v[0:6], 773, 1273)
    if fn == "field::stress_tensor_force":
        tt, n = v[0:9], v[9:12]
        for i in range(3):
            acc = 0.0
            for j in range(3):
                acc += tt[3 * i + j] * n[j]
            if not (vx_band(acc) or (acc == 0.0 and all(vx_exact(tt[3 * i + j], n[j]) for j in range(3)))):
                return False
        return True
    if fn == "field::poynting_flux_surface":
        cnt = int(v[0]) // 10
        sm = v[1:1 + 10 * cnt]
        total, ok, tz = 0.0, True, True
        for j in range(cnt):
            p = sm[10 * j:10 * j + 10]
            dt = 0.0
            for k in range(3):
                j1, j2 = (k + 1) % 3, (k + 2) % 3
                ck = p[j1] * p[3 + j2] - p[j2] * p[3 + j1]
                if not (vx_band(ck) or (ck == 0.0 and vx_exact(p[j1], p[3 + j2]) and vx_exact(p[j2], p[3 + j1]))):
                    ok = False
                sk = ck * inv_mu0
                dt = sk * p[6 + k] if k == 0 else dt + sk * p[6 + k]
            if not vx_band(dt):
                if dt != 0.0:
                    ok = False
                else:
                    for k in range(3):
                        j1, j2 = (k + 1) % 3, (k + 2) % 3
                        sk = (p[j1] * p[3 + j2] - p[j2] * p[3 + j1]) * inv_mu0
                        if not vx_exact(sk, p[6 + k]):
                            ok = False
            tm = dt * p[9]
            tz = tz and vx_exact(dt, p[9])
            total += tm
        return ok and (vx_band(total) or (total == 0.0 and tz))
    ll, m, cs = m5_charges(v)
    ma = abs(m)
    mf = float(ma)
    ok = [True]
    if fn == "field::multipole_moment":
        mom = 0.0
        for j in range(len(cs) // 4):
            q = cs[4 * j]
            c = m5_coords_k(cs[4 * j + 1:4 * j + 4], ok)
            if c is None:
                if ll == 0:
                    mom += q
                continue
            ang = mf * c[3]
            ok[0] &= chk(ang, mf, c[3])
            az = MPFR_P["cos"](ang) if m >= 0 else MPFR_P["sin"](ang)
            rp = m5_rpow(c[0], ll)
            if ll != 0 and not nrm(rp):
                ok[0] = False
            pl = m5_legendre_k(ll, ma, c[1], c[2], ok)
            t1 = q * rp
            t2 = t1 * pl
            term = t2 * az
            ok[0] &= chk(t1, q, rp) and chk(t2, t1, pl) and chk(term, t2, az)
            mom += term
        return ok[0] and math.isfinite(mom)
    neg = 1.0 if ma % 2 == 0 else -1.0
    sp = fsqrt(PI)
    re = im = 0.0
    for j in range(len(cs) // 4):
        q = cs[4 * j]
        c = m5_coords_k(cs[4 * j + 1:4 * j + 4], ok)
        if c is None:
            if ll == 0:
                qh = q * 0.5
                y00 = fdiv(qh, sp)
                ok[0] &= chk(qh, q, 0.5) and chk(y00, qh, sp)
                re += y00
            continue
        rp = m5_rpow(c[0], ll)
        if ll != 0 and not nrm(rp):
            ok[0] = False
        pl = m5_nlegendre_k(ll, ma, c[1], c[2], ok)
        t1 = q * rp
        w = t1 * pl
        ang = mf * c[3]
        ok[0] &= chk(t1, q, rp) and chk(w, t1, pl) and chk(ang, mf, c[3])
        sv, cv = MPFR_P["sin"](ang), MPFR_P["cos"](ang)
        if m >= 0:
            wc, ws = w * cv, w * sv
            ok[0] &= chk(wc, w, cv) and chk(ws, w, sv)
            re += wc
            im -= ws
        else:
            g = neg * w
            nc, ns = g * cv, g * sv
            ok[0] &= chk(nc, g, cv) and chk(ns, g, sv)
            re += nc
            im += ns
    return ok[0] and math.isfinite(re) and math.isfinite(im)


def m5_clamp(a, lo, hi):
    if a[0] < lo[0]:
        return lo
    if a[0] > hi[0]:
        return hi
    return a


def m5_coords_ux(p):
    """_bj_ux_sph: (r, cos θ, sin θ, φ) as model pairs, None at the origin."""
    x, y, z = p
    if x == 0.0 and y == 0.0 and z == 0.0:
        return None
    r2 = ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y)))
    r = ux_sqrt(ux_add(r2, ux_mul(ux(z), ux(z))))
    c = m5_clamp(ux_div(ux(z), r), (Fraction(-1), True), (Fraction(1), False))
    sn = ux_div(ux_sqrt(r2), r)
    if sn[0] > 1:
        sn = (Fraction(1), False)
    g = MPFR_P["atan2"](y, x)
    phi = ux(g) if (y == 0.0 or abs(g) > 2.0 ** -1022) else ux_div(ux(y), ux(x))
    return r, c, sn, phi


def m5_rpow_ux(r, ll):
    if ll > 2147483647:
        return wv_pow(r, float(ll))
    a, acc, p = r, (Fraction(1), False), ll
    while True:
        if p & 1:
            acc = ux_mul(acc, a)
        p >>= 1
        if p == 0:
            break
        a = ux_mul(a, a)
    return acc


def m5_legendre_ux(ll, m, x, s):
    if m > ll:
        return Fraction(0), False
    pmm, fact = (Fraction(1), False), 1.0
    for _ in range(m):
        pmm = ux_mul(pmm, ux_mul(ux(-fact), s))
        fact += 2.0
    if ll == m:
        return pmm
    mf = float(m)
    pmmp1 = ux_mul(ux_mul(x, ux(2.0 * mf + 1.0)), pmm)
    if ll == m + 1:
        return pmmp1
    pll = (Fraction(0), False)
    for k in range(m + 2, ll + 1):
        kf = float(k)
        a = ux_mul(ux_mul(x, ux(2.0 * kf - 1.0)), pmmp1)
        b = ux_mul(ux(kf + mf - 1.0), pmm)
        pll = ux_div(ux_sub(a, b), ux(kf - mf))
        pmm, pmmp1 = pmmp1, pll
    return pll


def m5_nlegendre_ux(ll, m, x, s):
    if m > ll:
        return Fraction(0), False
    pmm = (Fraction(1), False)
    for k in range(1, m + 1):
        kf = float(k)
        pmm = ux_mul(pmm, ux_mul(ux_neg(s), ux(fsqrt(fdiv(2.0 * kf - 1.0, 2.0 * kf)))))
    mf = float(m)
    pmm = ux_mul(pmm, ux(fsqrt(fdiv(2.0 * mf + 1.0, 4.0 * PI))))
    if ll == m:
        return pmm
    pmmp1 = ux_mul(ux_mul(x, ux(fsqrt(2.0 * mf + 3.0))), pmm)
    if ll == m + 1:
        return pmmp1
    m_sq = mf * mf
    a_prev = fsqrt(fdiv(4.0 * (mf + 1.0) * (mf + 1.0) - 1.0, (mf + 1.0) * (mf + 1.0) - m_sq))
    pll = (Fraction(0), False)
    for k in range(m + 2, ll + 1):
        kf = float(k)
        a = fsqrt(fdiv(4.0 * kf * kf - 1.0, kf * kf - m_sq))
        inner = ux_sub(ux_mul(x, pmmp1), ux_div(pmm, ux(a_prev)))
        pll = ux_mul(ux(a), inner)
        pmm, pmmp1, a_prev = pmmp1, pll, a
    return pll


def m5_model(fn, v):
    """The port's outputs under row 18 (finite parts, no error)."""
    ident = lambda t: t                                  # noqa: E731
    EPS0, MU0 = m5_consts()
    inv_mu0 = fdiv(1.0, MU0)
    if fn == "field::maxwell_stress_tensor":
        e, b = v[0:3], v[3:6]
        he, hb = ux_mul(HALF, fv_sumsq(*e)), ux_mul(HALF, fv_sumsq(*b))
        out = []
        for i in range(3):
            for j in range(3):
                p, qq = ux_mul(ux(e[i]), ux(e[j])), ux_mul(ux(b[i]), ux(b[j]))
                t = ux_sub(p, he if i == j else ux(0.0))
                u = ux_sub(qq, hb if i == j else ux(0.0))
                out.append(("f", ux_fin(ux_add(ux_mul(ux(EPS0), t), ux_mul(ux(inv_mu0), u), ident))))
        return out
    if fn == "field::stress_tensor_force":
        tt, n = v[0:9], v[9:12]
        return ok3(tuple(ux_sum([ux_mul(ux(tt[3 * i + j]), ux(n[j])) for j in range(3)]) for i in range(3)))
    if fn == "field::poynting_flux_surface":
        cnt = int(v[0]) // 10
        sm = v[1:1 + 10 * cnt]
        terms = []
        for j in range(cnt):
            p = sm[10 * j:10 * j + 10]
            dt = None
            for k in range(3):
                j1, j2 = (k + 1) % 3, (k + 2) % 3
                ck = fv_cross1(p[j1], p[3 + j2], p[j2], p[3 + j1])
                dk = ux_mul(ux_mul(ck, ux(inv_mu0)), ux(p[6 + k]))
                dt = dk if k == 0 else ux_add(dt, dk)
            terms.append(ux_mul(dt, ux(p[9])))
        return [("f", ux_sum(terms))]
    ll, m, cs = m5_charges(v)
    ma = abs(m)
    mf = ux(float(ma))
    if fn == "field::multipole_moment":
        terms = []
        for j in range(len(cs) // 4):
            q = ux(cs[4 * j])
            c = m5_coords_ux(cs[4 * j + 1:4 * j + 4])
            if c is None:
                if ll == 0:
                    terms.append(q)
                continue
            az = w_trig("cos" if m >= 0 else "sin", ux_mul(mf, c[3]))
            pl = m5_legendre_ux(ll, ma, c[1], c[2])
            terms.append(ux_mul(ux_mul(ux_mul(q, m5_rpow_ux(c[0], ll)), pl), az))
        return [("f", ux_sum(terms))]
    neg = ux(1.0 if ma % 2 == 0 else -1.0)
    sp = ux(fsqrt(PI))
    tr, ti = [], []
    for j in range(len(cs) // 4):
        q = ux(cs[4 * j])
        c = m5_coords_ux(cs[4 * j + 1:4 * j + 4])
        if c is None:
            if ll == 0:
                tr.append(ux_div(ux_mul(q, HALF), sp))
            continue
        w = ux_mul(ux_mul(q, m5_rpow_ux(c[0], ll)), m5_nlegendre_ux(ll, ma, c[1], c[2]))
        ang = ux_mul(mf, c[3])
        sv, cv = w_trig("sin", ang), w_trig("cos", ang)
        if m >= 0:
            tr.append(ux_mul(w, cv))
            ti.append(ux_neg(ux_mul(w, sv)))
        else:
            g = ux_mul(neg, w)
            tr.append(ux_mul(g, cv))
            ti.append(ux_mul(g, sv))
    return [("f", ux_sum(tr)), ("f", ux_sum(ti))]


def m5_step(pos, f, h):
    """One field-line step with an unbounded exponent: pos + h·F/|F|, each new position rounded once."""
    mg = ux_sqrt(fv_sumsq(*f))
    return tuple(ux_fin(ux_add(ux(pos[i]), ux_mul(ux(h), ux_div(ux(f[i]), mg)), lambda t: t)) for i in range(3))


def m5_step_plain(f, h) -> bool:
    """The trace's step guard on Rust's values: |F|² in the band, h < 2^1023, and each part F_i = 0 or v_i normal above
    2^-1022, v_i = h·F_i/|F| for h ≤ 1 (then |F_i/|F|| ≥ |v_i|) and F_i/|F| for h > 1 (then |h·F_i/|F|| ≥ it)."""
    ms = f[0] * f[0] + f[1] * f[1] + f[2] * f[2]
    if not vx_band(ms) or h >= 2.0 ** 1023:
        return False
    mag = math.sqrt(ms)
    return all(f[i] == 0.0 or 2.0 ** -1021 <= abs(h * (f[i] / mag) if h <= 1.0 else f[i] / mag) for i in range(3))


def m5_trace_field(sid, p, pos, rust):
    """The port's field for a trace scenario: the field function's row-18 model where its guard leaves Rust's chain,
    else Rust's tokens (`rust`); and whether it was governed."""
    if sid == 1:
        fn, vv = "field::electric_field_point_charge", [p[0], p[1], p[2], p[3], *pos]
    elif sid in (2, 8):
        fn = "field::magnetic_dipole_field" if sid == 8 else "field::electric_dipole_field"
        vv = [p[0], p[1], p[2], *pos]
    elif sid == 3:
        fn = "field::electric_field_superposition"
        vv = [p[0], 0.0, 0.0, p[1], p[0], 0.0, 0.0, -p[1], -2.0 * p[0], 0.0, 0.0, 0.0, *pos]
    else:
        return rust, False
    if not all(math.isfinite(x) for x in vv) or fv_governed(fn, vv) == 0:
        return rust, False
    return fv_model(fn, vv), True


def fv_args(fn, v):
    """The parts a row-18 function's chain reads (None for the images)."""
    if fn in D4_FNS:
        return list(v[0:12] if fn.endswith("quadrupole_potential") else v[0:6] if "dipole" in fn else
                    v[0:5] if fn.endswith("sphere") else v[0:3])
    if fn == "charge::coulomb_force":
        return [v[0], v[8]] + v[2:5] + v[10:13]
    if fn == "field::electric_field_superposition":
        return list(v)
    if fn in PC_FNS:
        q, c, f, vel, k = pc_parts(fn, v)
        return [x for x in [q, k] if x is not None] + list(c) + list(f) + (list(vel) if vel is not None else [])
    if fn in ("FieldVector::magnitude", "FieldVector::magnitude_sq", "FieldVector::normalized"):
        return v[0:3]
    if fn in ("FieldVector::dot", "FieldVector::cross"):
        return v[0:6]
    if fn == "charge::lorentz_force":
        return [v[0]] + v[1:10]
    if fn == "PointCharge::lorentz_force_in":
        return [v[0]] + v[5:8] + v[8:14]
    if fn == "field::maxwell_stress_tensor":
        return v[0:6]
    if fn == "field::stress_tensor_force":
        return v[0:12]
    if fn == "field::poynting_flux_surface":
        return v[1:1 + int(v[0])]
    if fn in ("field::multipole_moment", "field::spherical_multipole_moment"):
        return m5_charges(v)[2]
    return None


def fv_governed(fn, v) -> int:
    """18 where the port takes the unbounded chain for this row (any component), else 0 (Rust's chain): the guards of
    src/field.cyr and src/charge.cyr, on Rust's binary64 values."""
    if fn in PC_FNS:
        return 0 if (pc_model(fn, v) is SINGULAR or pc_plain(fn, v)) else 18
    if fn in D4_FNS:
        return 0 if (d4_model(fn, v) is SINGULAR or d4_plain(fn, v)) else 18
    if fn in M5_FNS:
        return 0 if m5_plain(fn, v) else 18
    if fn == "field::image_charge_plane":
        pz, z = v[4], v[3]
        return 18 if math.isfinite(pz) and abs(pz) >= 2.0 ** 1023 and math.isfinite(z) else 0
    if fn == "field::image_charge_dielectric":
        q, p, e1, e2 = v[0], v[1:4], v[4], v[5]
        if not (p[2] > 0.0 and math.isfinite(p[2]) and all(x > 0.0 and math.isfinite(x) for x in (e1, e2))):
            return 0
        if not math.isfinite(q):
            return 0
        nq, diff = -q, e2 - e1
        num, den = nq * diff, e1 + e2
        if not math.isfinite(den):
            return 18
        if num == 0.0:
            return 0 if (nq == 0.0 or diff == 0.0) else 18
        return 0 if MIN_NORMAL < abs(num) < math.inf else 18
    if fn in ("FieldVector::magnitude", "FieldVector::magnitude_sq", "FieldVector::normalized"):
        return 0 if sumsq_plain(*v[0:3]) else 18
    if fn == "FieldVector::dot":
        a, b = v[0:3], v[3:6]
        s = a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
        ok = vx_band(s) or vx_nonfinite(*a, *b) or (s == 0.0 and all(vx_exact(a[i], b[i]) for i in range(3)))
        return 0 if ok else 18
    if fn == "FieldVector::cross":
        a, b = v[0:3], v[3:6]
        ok = (cross1_plain(a[1], b[2], a[2], b[1]) and cross1_plain(a[2], b[0], a[0], b[2])
              and cross1_plain(a[0], b[1], a[1], b[0]))
        return 0 if ok else 18
    q, vel, e, b = (v[0], v[1:4], v[4:7], v[7:10]) if fn == "charge::lorentz_force" else (v[0], v[5:8], v[8:11],
                                                                                         v[11:14])
    ok = (lorentz1_plain(e[0], vel[1], b[2], vel[2], b[1], q) and lorentz1_plain(e[1], vel[2], b[0], vel[0], b[2], q)
          and lorentz1_plain(e[2], vel[0], b[1], vel[1], b[0], q))
    return 0 if ok else 18


def fv_model(fn, v):
    """The port's outputs under row 18 for a governed row (finite parts)."""
    ident = lambda t: t                                  # noqa: E731
    if fn in PC_FNS:
        return pc_model(fn, v)
    if fn in D4_FNS:
        return d4_model(fn, v)
    if fn in M5_FNS:
        return m5_model(fn, v)
    if fn == "FieldVector::magnitude":
        return [("f", ux_fin_sqrt(fv_sumsq(*v[0:3])))]
    if fn == "FieldVector::magnitude_sq":
        x, y, z = v[0:3]
        return [("f", ux_fin(ux_add(ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y))), ux_mul(ux(z), ux(z)),
                                    ident)))]
    if fn == "FieldVector::dot":
        a, b = v[0:3], v[3:6]
        return [("f", ux_fin(ux_add(ux_add(ux_mul(ux(a[0]), ux(b[0])), ux_mul(ux(a[1]), ux(b[1]))),
                                    ux_mul(ux(a[2]), ux(b[2])), ident)))]
    if fn == "FieldVector::cross":
        a, b = v[0:3], v[3:6]
        return ok3((ux_fin(fv_cross1(a[1], b[2], a[2], b[1], ident)), ux_fin(fv_cross1(a[2], b[0], a[0], b[2], ident)),
                    ux_fin(fv_cross1(a[0], b[1], a[1], b[0], ident))))
    if fn == "FieldVector::normalized":
        m = ux_sqrt(fv_sumsq(*v[0:3]))
        return ok3(tuple(ux_fin(ux_div(ux(c), m, ident)) for c in v[0:3]))
    if fn == "field::image_charge_plane":
        q, p, pz = v[0], v[1:4], v[4]
        two = ux(pz)
        iz = ux_fin(ux_sub((2 * two[0], two[1]), ux(p[2]), ident))
        return [("f", -q), ("f", p[0]), ("f", p[1]), ("f", iz)]
    if fn == "field::image_charge_dielectric":
        q, p, e1, e2 = v[0], v[1:4], v[4], v[5]
        diff = ux_sub(ux(e2), ux(e1))
        num = ux_mul(ux(-q), diff)
        den = ux_add(ux(e1), ux(e2))
        return [("f", ux_fin(ux_div(num, den, ident))), ("f", p[0]), ("f", p[1]), ("f", -p[2])]
    if fn == "charge::lorentz_force":
        return fv_lorentz(v[0], v[1:4], v[4:7], v[7:10])
    return fv_lorentz(v[0], v[5:8], v[8:11], v[11:14])


def fv_rows(root: Path, module: str, path: Path):
    """(row-18 mappings, problems) for field.tsv or charge.tsv: each governed row whose model differs from the oracle's
    outputs is mapped; on every other row of these functions, the port keeps Rust's chain, and the check that the
    unbounded chain gives the same value there is the guard's proof, row by row (Rust's chain from validate_field's
    or validate_charge's transcription)."""
    global EXACT_THR
    check = validate_field if module == "field" else validate_charge
    rust, rounded = [], []
    try:
        EXACT_THR = True
        check(root, path, rust, MPFR_P)
        EXACT_THR = False
        check(root, path, rounded, MPFR_P)
    finally:
        EXACT_THR = False
    lines = [l for l in path.read_text().splitlines() if not l.startswith("#")]
    out, errs = [], []
    for n, (line, want, w_round) in enumerate(zip(lines, rust, rounded), 1):
        fn, _cls, ins, outs, _note = line.split("\t")
        if fn not in FV_FNS or ins == "-":
            continue
        if not toks_same(want, w_round):
            continue                                    # row 17's (the exact threshold changes it)
        toks = [parse_tok(t) for t in ins.split(" ")]
        v = [b for _k, b in toks]
        if fn == "field::electric_field_superposition":
            v = v[1:]                                   # the charges' count token
        if fn == "field::trace_field_line":
            try:
                EXACT_THR = True
                res = TRACE_FN(v, toks, port=True)
            finally:
                EXACT_THR = False
            model, gov, perr = res if isinstance(res, tuple) else (res, False, [])     # an error: no step ran
            errs += [f"{module} row {n}: {e}" for e in perr]
            if not gov:
                if not toks_same(model, want):
                    errs.append(f"{module} row {n}: {fn}: the port's trace {model} differs from Rust's {want} where "
                                f"every step keeps Rust's chain")
                continue
            old = [(k, tok_text(b) if k == "s" else b) for k, b in (parse_tok(t) for t in outs.split(" "))]
            if not toks_same(model, old):
                out.append((fn, ins, wire(model), "18", f"oracle {outs}; ADR 0002 row 18"))
            continue
        if fn in M5_FNS and want[0][0] == "E":
            continue                                    # an order error: no chain
        args = fv_args(fn, v)
        if args is not None and not all(isinstance(x, float) and math.isfinite(x) for x in args):
            continue                                    # a non-finite part keeps Rust's chain
        row = fv_governed(fn, v)
        if row == 0:
            if fn == "field::image_charge_plane":
                proof = all(math.isfinite(x) for x in v)
            elif fn == "field::image_charge_dielectric":
                proof = all(math.isfinite(x) for x in v) and v[3] > 0.0 and v[4] > 0.0 and v[5] > 0.0
            elif fn == "FieldVector::normalized":
                proof = all(math.isfinite(x) for x in args) and any(x != 0.0 for x in args)
            else:
                proof = all(math.isfinite(x) for x in args)
            if proof:
                if not toks_same(fv_model(fn, v), want):
                    errs.append(f"{module} row {n}: {fn}{tuple(v)}: the unbounded model {fv_model(fn, v)} differs "
                                f"from Rust's chain {want} where the port keeps the chain")
            continue
        model = fv_model(fn, v)
        old = [(k, tok_text(b) if k == "s" else b) for k, b in (parse_tok(t) for t in outs.split(" "))]
        if toks_same(model, old):
            continue
        out.append((fn, ins, wire(model), "18", f"oracle {outs}; ADR 0002 row 18"))
    return out, errs


def math_adr_rows(path: Path) -> list:
    """Row 47's mappings (M7 part 2b, the user's answer of 2026-11-18): the f64::max and f64::min rows whose ±0 tie
    rustc's x86-64 code broke toward its second operand, where the port's IEEE 754-2019 rule (−0 < +0) gives the
    other zero."""
    out = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        if fn not in ("f64::max", "f64::min"):
            continue
        a, b = (parse_tok(t)[1] for t in ins.split(" "))
        want = (ieee_max if fn == "f64::max" else ieee_min)(a, b)
        old = parse_tok(outs)[1]
        if not same(want, old):
            out.append((fn, ins, f"f:{f_to_bits(want):016x}", "47",
                        f"oracle {outs}; ADR 0002 row 47: −0 < +0 (rustc's x86-64 code returns the second operand)"))
    return out


def adr_rows(root: Path, module: str, path: Path) -> list:
    """(fn, raw inputs, outputs, ADR 0002 row, note) for each golden row of `module` an ADR 0002 row changes."""
    if module == "math":
        return math_adr_rows(path)
    if module == "complex":
        return cx_rows(path)[0]
    if module == "material":
        return material_adr_rows(root, path)
    if module == "wave":
        return wave_adr_rows(root, path)
    if module == "circuit":
        return circuit_adr_rows(path)
    if module == "relativity":
        return relativity_adr_rows(root, path)
    if module == "polarization":
        return polarization_adr_rows(path)
    if module == "scattering":
        return scattering_adr_rows(path)
    if module == "beam":
        return beam_adr_rows(path)
    if module == "rf":
        return rf_adr_rows(path)
    if module == "json":
        return json_adr_rows(path)
    if module == "fdtd":
        return fdtd_adr_rows(root, path)
    if module == "fdtd_2d3d":
        return fdtd_2d3d_adr_rows(root, path)
    maps = {13: adr13(root)}
    out = adr17_rows(root, module, path) if module in ("field", "charge") else []
    if module in ("field", "charge"):
        out += fv_rows(root, module, path)[0]
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fn, _cls, ins, outs, _note = line.split("\t")
        for row, fns in maps.items():
            if fn not in fns:
                continue
            if outs.startswith("E:"):
                continue                                # an error keeps Rust's
            xs = [] if ins == "-" else [bits_to_f(t[2:]) for t in ins.split(" ")]
            want = fns[fn](xs)
            if want is None:
                continue
            got = outs.split(" ")[0]
            new = f"f:{f_to_bits(want):016x}"
            if got != new:
                out.append((fn, ins, new, str(row), f"oracle {outs}; ADR 0002 row {row}: rounded once"))
    return out


# Rows 14, 15 and 16 (M1 part 5c): BjComplex's range edges. At an edge (a finite, nonzero component outside
# [2^-511, 2^511)) hisab's chain runs with an unbounded exponent, each operation rounded to 53 bits, the last one once
# into binary64 (IEEE's signed zeros throughout); in range the chain IS hisab's, which cx_model checks row by row.
# powf has no cutoff (row 15). Row 16 extends the unbounded chain to its transcendental operations: e^re, cosh and
# sinh, ln and pow of an |z| or a power past either end, and the angles arg z / 2 and n·arg z.
from exact import binade, rn_frac, rn_sqrt, rnd53, rnd53_sqrt  # noqa: E402

UX_LO, UX_HI = 2.0 ** -511, 2.0 ** 511


def cx_ok(x: float) -> bool:
    return x == 0 or UX_LO <= abs(x) < UX_HI


def cx_plain(x: float, y: float) -> bool:
    return not (math.isfinite(x) and math.isfinite(y)) or (cx_ok(x) and cx_ok(y))


def ux(x: float):
    """An exact value with its zero's sign: (Fraction, negative)."""
    return Fraction(x), math.copysign(1.0, x) < 0


def ux_mul(a, b, r=rnd53):
    v = a[0] * b[0]
    return r(v), (a[1] != b[1]) if v == 0 else v < 0


def ux_div(a, b, r=rnd53):
    if b[0] == 0:                                       # IEEE's x/±0: NaN for 0/0, else ±∞
        if a[0] == 0:
            return float("nan"), False
        return (-math.inf if (a[0] < 0) != b[1] else math.inf), False
    v = a[0] / b[0]
    return r(v), (a[1] != b[1]) if v == 0 else v < 0


def ux_add(a, b, r=rnd53):
    v = a[0] + b[0]
    if v == 0:
        both = a[0] == 0 and b[0] == 0
        return Fraction(0), (a[1] and b[1]) if both else False
    return r(v), v < 0


def ux_sub(a, b, r=rnd53):
    return ux_add(a, (-b[0], not b[1]), r)


def ux_sqrt(a):
    return rnd53_sqrt(a[0]), a[1] if a[0] == 0 else False


def ux_fin(a) -> float:
    """The value rounded once into binary64, a zero keeping its sign."""
    if isinstance(a[0], float):
        return a[0]
    if a[0] == 0:
        return -0.0 if a[1] else 0.0
    return rn_frac(a[0])


def ux_fin_sqrt(a) -> float:
    if a[0] == 0:
        return -0.0 if a[1] else 0.0
    return rn_sqrt(a[0])


def ux_sumsq(x, y):
    return ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y)))


# Row 16 (M1 part 5c-2): the transcendental operations of the chain with an unbounded exponent too. Each is MPFR's
# value at 53 bits with its widest exponent range (mpfr_ref.wide), whatever the port's guard: the model is the whole
# unbounded chain, so on the rows the port keeps hisab's chain for, cx_rows proves the guard as it does row 14's.
# A value past 2^5000 (or below 2^-5000) stands as 2^±6000: any product of it with a nonzero double overflows (rounds
# to zero) exactly as the true value's does, and an exact one would be billions of bits.
W_FAR = 5000


def wv(name, *xs):
    """mpfr_ref.wide as a model pair (Fraction, negative): float arguments keep their zeros' signs."""
    r = mpfr_ref.wide(name, *xs)
    if isinstance(r, float):
        if r != r or r in (math.inf, -math.inf):
            raise ValueError(f"{name}{xs}: {r} in the widest exponent range")
        return Fraction(0), math.copysign(1.0, r) < 0
    return r, r < 0


def w_log2(a) -> float:
    """log2 of a positive Fraction, to a double's precision (it may be far outside the binary64 range)."""
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if a < Fraction(2) ** e:
        e -= 1
    return e + math.log2(float(a / Fraction(2) ** e))


def wv_exp(x: float):
    if x > W_FAR:
        return Fraction(2) ** 6000, False
    if x < -W_FAR:
        return Fraction(2) ** -6000, False
    return wv("exp", x)


def wv_hyp(name, x: float):
    if abs(x) > W_FAR:
        return (Fraction(2) ** 6000) * (-1 if name == "sinh" and x < 0 else 1), name == "sinh" and x < 0
    return wv(name, x)


def wv_pow(a, n: float):
    """|z|^n for the model pair a (positive) and a finite n."""
    if n == 0:
        return Fraction(1), False
    t = n * w_log2(a[0])
    if t > 4 * W_FAR:                                   # past 2^20000: its products overflow
        return Fraction(2) ** 30000, False
    if t < -4 * W_FAR:
        return Fraction(2) ** -30000, False
    return wv("pow", a[0], n)


def w_trig(name, t):
    """cos or sin of the model pair t, to 53 bits: of ±0, 1 and ±0."""
    if t[0] == 0:
        return (Fraction(1), False) if name == "cos" else t
    return wv(name, t[0])


def ux_abs(re, im):
    return ux_sqrt(ux_sumsq(re, im))


def ux_is_normal(a) -> bool:
    return a[0] != 0 and -1022 <= binade(a[0]) <= 1023


MIN_NORMAL = 2.0 ** -1022


def powf_plain(r, g, th, n, im) -> bool:
    """src/complex.cyr's _bj_cx_powf_plain: every intermediate of powf's binary64 chain a 53-bit value."""
    def nrm(x):
        return MIN_NORMAL < abs(x) < math.inf
    if not nrm(r):
        return False
    if im != 0 and not abs(g) > MIN_NORMAL:
        return False
    if th == 0:
        return g == 0 or n == 0
    return nrm(th)


def cx_powf_path(re, im, n) -> str:
    """The path src/complex.cyr's powf takes for a finite z ≠ 0 and a finite n: "plain" (hisab's chain), "abs" (the
    unbounded |z|, rounded, then hisab's chain: row 14) or "edge" (the unbounded chain: row 16)."""
    P = MPFR_P
    g = P["atan2"](im, re)
    th = g * n
    if cx_plain(re, im):
        return "plain" if powf_plain(P["pow"](cx_abs(re, im), n), g, th, n, im) else "edge"
    a = ux_abs(re, im)
    if ux_is_normal(a) and powf_plain(P["pow"](float(a[0]), n), g, th, n, im):
        return "abs"
    return "edge"


def cx_sqrt_tiny(re, im) -> bool:
    """src/complex.cyr's sqrt: im ≠ 0 and |arg z| < 2^-1020 take the unbounded angle (row 16)."""
    return im != 0 and abs(MPFR_P["atan2"](im, re)) < 2.0 ** -1020


def cx_model(fn, v):
    """The port's outputs for a complex row with finite inputs, under rows 14 and 15 (MPFR's correctly rounded
    primitives for the transcendentals), or None for a function the rows don't touch."""
    P = MPFR_P
    if fn in ("Complex::abs", "ComplexExt::norm"):
        return [ux_fin_sqrt(ux_sumsq(v[0], v[1]))]
    if fn == "Complex::norm_sq":
        return [ux_fin(ux_add(ux_mul(ux(v[0]), ux(v[0])), ux_mul(ux(v[1]), ux(v[1])), lambda t: t))]
    if fn == "Complex::mul":
        a, b, c, d = (ux(x) for x in v)
        return [ux_fin(ux_sub(ux_mul(a, c), ux_mul(b, d), lambda t: t)),
                ux_fin(ux_add(ux_mul(a, d), ux_mul(b, c), lambda t: t))]
    if fn == "Complex::inv":
        d = ux_sumsq(v[0], v[1])
        return [ux_fin(ux_div(ux(v[0]), d, lambda t: t)), ux_fin(ux_div(ux(-v[1]), d, lambda t: t))]
    if fn == "Complex::div":
        a, b, c, dd = (ux(x) for x in v)
        den = ux_sumsq(v[2], v[3])
        nr = ux_add(ux_mul(a, c), ux_mul(b, dd))
        ni = ux_sub(ux_mul(b, c), ux_mul(a, dd))
        return [ux_fin(ux_div(nr, den, lambda t: t)), ux_fin(ux_div(ni, den, lambda t: t))]
    if fn == "Complex::is_zero":
        ns = ux_sumsq(v[0], v[1])[0]
        t2 = ux_mul(ux(v[2]), ux(v[2]))[0]
        return [int(ns < t2)]
    ident = lambda t: t                                  # noqa: E731
    if fn == "Complex::sqrt":
        r = ux_sqrt(ux_abs(v[0], v[1]))
        g = wv("atan2", v[1], v[0])
        th = (g[0] / 2, g[1])
        return [ux_fin(ux_mul(r, w_trig("cos", th), ident)), ux_fin(ux_mul(r, w_trig("sin", th), ident))]
    if fn == "Complex::ln":
        a = ux_abs(v[0], v[1])
        lv = float(mpfr_ref.wide("log", a[0])) if a[0] != 0 else -math.inf
        return [lv, P["atan2"](v[1], v[0])]
    if fn == "Complex::powf":
        re, im, n = v
        if re == 0 and im == 0:
            if n != n:
                return [n, n]
            return [0.0 if n > 0 else (1.0 if n == 0 else float("inf")), 0.0]
        pw = wv_pow(ux_abs(re, im), n)
        g = wv("atan2", im, re)
        th = ux_mul(g, ux(n))
        return [ux_fin(ux_mul(pw, w_trig("cos", th), ident)), ux_fin(ux_mul(pw, w_trig("sin", th), ident))]
    if fn == "Complex::exp":
        e = wv_exp(v[0])
        return [ux_fin(ux_mul(e, ux(P["cos"](v[1])), ident)), ux_fin(ux_mul(e, ux(P["sin"](v[1])), ident))]
    if fn in ("Complex::sin", "Complex::cos"):
        ch, sh = wv_hyp("cosh", v[1]), wv_hyp("sinh", v[1])
        s, c = P["sin"](v[0]), P["cos"](v[0])
        if fn == "Complex::sin":
            return [ux_fin(ux_mul(ux(s), ch, ident)), ux_fin(ux_mul(ux(c), sh, ident))]
        return [ux_fin(ux_mul(ux(c), ch, ident)), ux_fin(ux_mul(ux(-s), sh, ident))]
    return None


def cx_governed(fn, v) -> int:
    """The ADR 0002 row whose model sets this complex row's expectation (14, 15 or 16), or 0 where hisab's chain (with
    the corrected oracle's primitives) still does: the path src/complex.cyr takes."""
    if fn not in ("Complex::abs", "ComplexExt::norm", "Complex::norm_sq", "Complex::mul", "Complex::inv",
                  "Complex::div", "Complex::is_zero", "Complex::sqrt", "Complex::ln", "Complex::powf",
                  "Complex::exp", "Complex::sin", "Complex::cos"):
        return 0
    if not all(math.isfinite(x) for x in v):
        return 0
    if fn == "Complex::exp":
        return 0 if -708.0 <= v[0] <= 709.0 else 16
    if fn in ("Complex::sin", "Complex::cos"):
        return 0 if abs(v[1]) <= 710.0 else 16
    if fn == "Complex::powf":
        re, im, n = v
        if (re == 0 and im == 0) or re * re + im * im < TINY_300:
            return 15
        return {"plain": 0, "abs": 14, "edge": 16}[cx_powf_path(re, im, n)]
    if fn in ("Complex::mul", "Complex::div"):
        return 0 if all(cx_ok(x) for x in v) else 14
    if fn == "Complex::is_zero":
        return 0 if all(cx_ok(x) for x in v) else 14
    if fn == "Complex::ln":
        if cx_plain(v[0], v[1]):
            return 0
        return 14 if ux_is_normal(ux_abs(v[0], v[1])) else 16
    if fn == "Complex::sqrt" and cx_sqrt_tiny(v[0], v[1]):
        return 16
    return 0 if cx_plain(v[0], v[1]) else 14


def cx_rows(path: Path):
    """(adr rows, problems) for complex.tsv: each governed row whose model differs from the oracle's outputs; and,
    for every in-scope row with finite inputs that hisab's chain still sets, the check that the unbounded model gives
    the same value (the guard's proof, row by row)."""
    out, errs = [], []
    for n, line in enumerate((l for l in path.read_text().splitlines() if not l.startswith("#")), 1):
        fn, _cls, ins, outs, _note = line.split("\t")
        v = [] if ins == "-" else [parse_tok(t)[1] for t in ins.split(" ")]
        model = cx_model(fn, v) if all(isinstance(x, float) and math.isfinite(x) for x in v) else None
        if model is None:
            continue
        row = cx_governed(fn, v)
        old = [parse_tok(t)[1] for t in outs.split(" ")]
        if row == 0:
            want = COMPLEX[fn](MPFR_P, v)
            if not all((a == b if isinstance(b, int) else same(a, b)) for a, b in zip(model, want)):
                errs.append(f"complex row {n}: {fn}{tuple(v)}: the unbounded model {model} differs from hisab's "
                            f"chain {want} where the port keeps the chain")
            continue
        if all((a == b if isinstance(b, int) else same(a, b)) for a, b in zip(model, old)):
            continue
        toks = " ".join(f"i:{x}" if isinstance(x, int) else f"f:{f_to_bits(x):016x}" for x in model)
        out.append((fn, ins, toks, str(row), f"oracle {outs}; ADR 0002 row {row}"))
    return out, errs


def check_adr(root: Path, module: str, path: Path) -> list:
    fixes = adr_rows(root, module, path)
    target = path.with_name(f"{module}.adr.tsv")
    rel = f"tests/golden/{module}.adr.tsv"
    text = ""
    if fixes:
        head = [
            f"# bijli ADR 0002 mappings, format 1: {module}",
            "# Generated by scripts/oracle/validate.py from exact values (scripts/oracle/exact.py); do not edit.",
            "# regenerate: python3 -I -B scripts/oracle/validate.py . --write",
            "# columns: fn<TAB>inputs<TAB>outputs<TAB>row<TAB>note (fn, inputs: the golden row's, byte for byte; outputs:"
            " the port's, as the ADR 0002 row gives them; row: that row's number; note: the oracle's outputs)",
            f"# rows: {len(fixes)}",
        ]
        text = "\n".join(head + ["\t".join(f) for f in fixes]) + "\n"
    big = too_big(rel, text)
    if WRITE:
        if text:
            target.write_text(text)
            print(f"wrote {rel} ({len(fixes)} rows)")
        elif target.exists():
            target.unlink()
            print(f"removed {rel}")
        return big
    if not text:
        return [f"{rel}: no row needs a mapping, but the file exists"] if target.exists() else []
    if not target.exists() or target.read_text() != text:
        return [f"{rel}: differs from the ADR 0002 mappings (regenerate with --write)"]
    if big:
        return big
    print(f"ok   {module}.adr.tsv: {len(fixes)} mapped rows")
    return []


# ── fdtd (M5) ─────────────────────────────────────────────────────────────────────────────────────────────────────────

FD_U64 = (1 << 64) - 1


def fd_digest(xs) -> int:
    """m_fdtd.rs's digest: FNV-1a with the harness's v2 mix (an arithmetic shift by 29), every NaN as 0x7ff8…, as an
    i64."""
    h = 0xCBF29CE484222325
    for x in xs:
        w = 0x7FF8000000000000 if math.isnan(x) else f_to_bits(x)
        y = ((h ^ w) * 0x100000001B3) & FD_U64
        h = y ^ (((y - (1 << 64) if y >> 63 else y) >> 29) & FD_U64)
    return h - (1 << 64) if h >= 1 << 63 else h


def fd_mur(dt, dx, eps_r, mu_r, c):
    """fdtd.rs's `mur_coefficient`: (v·dt − dx)/(v·dt + dx), v·dt = c·dt/√(ε_r μ_r)."""
    v_dt = fdiv(c * dt, fsqrt(eps_r * mu_r))
    return fdiv(v_dt - dx, v_dt + dx)


def fd_prod_ok(z, x, y) -> bool:
    """The product z = x·y kept the normal range: z normal, or 0 from a zero factor."""
    return fs_normal(z) and not (z == 0.0 and x != 0.0 and y != 0.0)


def fd_source18(step, dt, freq, amp, P, r18):
    """`run`'s soft source sample amplitude·sin(2π·f·t), t = `step as f64`·dt, in Rust's chain; with r18 (ADR 0002 row
    18: M5 part 2d-2b for the 1D grid, M6 part 4f for the 2D and 3D grids and GpuFdtd2d) t, 2πf and the phase to 53
    bits with an unbounded exponent where one left the normal range for finite dt, f and amplitude, the sine of the
    53-bit phase (Payne–Hanek past DBL_MAX), the product rounded once."""
    sf = float(step)
    t = sf * dt
    wf = 2.0 * math.pi * freq
    arg = wf * t
    v = amp * P["sin"](arg)
    if r18 and all(math.isfinite(x) for x in (dt, freq, amp)) and not (
            fd_prod_ok(t, sf, dt) and fd_prod_ok(wf, 2.0 * math.pi, freq) and fd_prod_ok(arg, wf, t)):
        ph = ux_mul(ux_mul(ux(2.0 * math.pi), ux(freq)), ux_mul(ux(sf), ux(dt)))
        v = ux_fin(ux_mul(ux(amp), fs_sin53(ph), r=lambda q: q))
    return v


def fd_cell18(d, k, a, b):
    """d + k·(a − b) as the port updates a cell (ADR 0002 row 18, M5 parts 2d-2a and 2d-3): for finite operands, a − b
    and the product to 53 bits with an unbounded exponent and the sum rounded once. Rust's binary64 chain is that one
    wherever its product is normal, or 0 from an exact zero (k = 0 or a = b), so those cells take it; every other cell
    (the product ±∞, NaN, subnormal, or ±0 from a nonzero exact product) runs on Fractions. A non-finite operand keeps
    Rust's chain."""
    p = k * (a - b)
    if not (math.isfinite(d) and math.isfinite(k) and math.isfinite(a) and math.isfinite(b)):
        return d + p
    if math.isfinite(p) and (abs(p) >= 2.2250738585072014e-308 or (p == 0.0 and (k == 0.0 or a == b))):
        return d + p
    return ux_fin(ux_add(ux(d), ux_mul(ux(k), ux_sub(ux(a), ux(b))), r=lambda v: v))


FD_MUR_LO, FD_MUR_HI = 2.0 ** -400, 2.0 ** 400
FD_PORT = frozenset({"40", "13", "17", "18"})   # the port's ADR 0002 rows in the 1D and TF/SF models
FD_MUR_ULPS = 8                             # the cancellation-free form's accuracy gate against the exact coefficient
FD_MUR_SEEN = {}                            # (dt, dx, ε_r, μ_r) -> its error in ulps, each band call measured once


def fd_mur_exact(dt, dx, eps_r, mu_r, c):
    """(c·dt − dx·√(ε_rμ_r))/(c·dt + dx·√(ε_rμ_r)) to 80 digits, as a Decimal."""
    with decimal.localcontext() as ctx:
        ctx.prec = 80
        D = decimal.Decimal
        a, b = D(c) * D(dt), D(dx) * (D(eps_r) * D(mu_r)).sqrt()
        return (a - b) / (a + b)


def fd_mur_band(dt, dx, eps_r, mu_r, c, cx, rx):
    """The cancellation-free form on dt and dx scaled by 2^-e, c·dt in [2^e, 2^(e + 1)) (M5 parts 2a-1b and 2d-2b), for
    the 53-bit c·dt = cx and √(ε_rμ_r) = rx; None where a scaled value isn't a normal double."""
    F = Fraction
    e = binade(cx)
    dt2, dx2 = F(dt) / F(2) ** e, F(dx) / F(2) ** e

    def normal(q):
        return q == 0 or -1022 <= binade(abs(q)) <= 1023
    if not (normal(dt2) and normal(dx2)):
        return None
    n = rn_frac(F(c) ** 2 * dt2 ** 2 - F(eps_r) * F(mu_r) * dx2 ** 2)
    b2 = rnd53(dx2 * rx)
    if not normal(b2):
        return None
    s = float(cx / F(2) ** e) + float(b2)
    return n / (s * s)


def fd_mur_port(dt, dx, eps_r, mu_r, c, r18=False):
    """The port's Mur coefficient: Rust's chain, but for finite, positive arguments where the unbounded v·dt lies in
    (2dx/3, 2dx), the cancellation-free form at any scale (ADR 0002 row 40, M5 parts 2a-1b and 2d-2b); and with r18,
    elsewhere, where an intermediate leaves the normal range, the chain with an unbounded exponent, the quotient
    rounded once (row 18, M5 part 2d-2b)."""
    em = eps_r * mu_r
    root = fsqrt(em)
    cdt = c * dt
    v_dt = fdiv(cdt, root)
    num, den = v_dt - dx, v_dt + dx
    k = fdiv(num, den)
    if not all(math.isfinite(x) and x > 0 for x in (dt, dx, eps_r, mu_r)):
        return k
    r_ux = ux_sqrt(ux_mul(ux(eps_r), ux(mu_r)))
    c_ux = ux_mul(ux(c), ux(dt))
    v_ux = ux_div(c_ux, r_ux)
    d2 = 2 * Fraction(dx)
    if rnd53(3 * v_ux[0]) > d2 and v_ux[0] < d2:
        kb = fd_mur_band(dt, dx, eps_r, mu_r, c, c_ux[0], r_ux[0])
        if kb is not None:
            key = (dt, dx, eps_r, mu_r)
            if key not in FD_MUR_SEEN:
                ex = fd_mur_exact(dt, dx, eps_r, mu_r, c)
                with decimal.localcontext() as ctx:
                    ctx.prec = 80
                    u = math.ulp(float(ex)) if ex != 0 else 0.0
                    FD_MUR_SEEN[key] = 0.0 if u == 0.0 and kb == 0.0 else float(abs(decimal.Decimal(kb) - ex)
                                                                               / decimal.Decimal(u or 5e-324))
            return kb
    if not r18 or all(fs_normal(z) for z in (em, root, cdt, v_dt, num, den)):
        return k
    return ux_fin(ux_div(ux_sub(v_ux, ux(dx)), ux_add(v_ux, ux(dx)), r=lambda v: v))


def fd_pos(x) -> bool:
    return x > 0.0 and math.isfinite(x)


class Fd1:
    """fdtd.rs's `Fdtd1d`, transcribed: every operation in Rust's order on binary64 (Python floats round each + − × ÷
    and √ correctly, as Rust's do)."""

    def __init__(self, n, dx, K, port=frozenset()):
        self.c, self.eps0, self.mu0 = K
        r18 = "18" in port
        self.mur = (lambda *a: fd_mur_port(*a, r18=r18)) if "40" in port else fd_mur
        self.r13, self.r18 = "13" in port, "18" in port
        self.n, self.dx, self.step = n, dx, 0
        self.dt = dx / (2.0 * self.c)
        ce, ch = self.coeff(self.eps0, 1.0), self.coeff(self.mu0, 1.0)
        self.e, self.h = [0.0] * n, [0.0] * n
        self.eps, self.mu, self.ce, self.ch = [1.0] * n, [1.0] * n, [ce] * n, [ch] * n
        self.al = self.ar = self.mur(self.dt, dx, 1.0, 1.0, self.c)
        self.errs = []

    def copy(self):
        o = Fd1.__new__(Fd1)
        o.__dict__.update({k: (list(v) if isinstance(v, list) else v) for k, v in self.__dict__.items()})
        return o

    def coeff(self, k0, m):
        """dt/(k₀·dx·m): Rust's (dt/(k₀·dx))/m, or rounded once (ADR 0002 row 13, M5 part 2b) where dt and dx are
        finite and dx ≠ 0."""
        if self.r13 and math.isfinite(self.dt) and math.isfinite(self.dx) and self.dx != 0.0:
            return rn_mono([self.dt], [k0, self.dx, m])
        return fdiv(fdiv(self.dt, k0 * self.dx), m)

    def time(self):
        """step·dt: Rust's `step as f64 * dt`, or rounded once past 2^53 (row 13) for a finite dt."""
        if self.r13 and self.step > 1 << 53 and math.isfinite(self.dt):
            return rn_frac(Fraction(self.step) * Fraction(self.dt))
        return float(self.step) * self.dt

    def update_abc(self):
        n = self.n
        self.al = self.mur(self.dt, self.dx, self.eps[1], self.mu[0], self.c)
        self.ar = self.mur(self.dt, self.dx, self.eps[n - 2], self.mu[n - 2], self.c)

    def set_material(self, which, start, end, x):
        if not fd_pos(x):
            name = "permittivity" if which == 1 else "permeability"
            self.errs += [("E", "InvalidPermittivity" if which == 1 else "InvalidPermeability"),
                          ("s", f"invalid {name}: {rust_display(x)} (must be > 0)")]
            return
        end = min(end & FD_U64, self.n)
        k0 = self.eps0 if which == 1 else self.mu0
        coef = self.coeff(k0, x)
        arr, cs = (self.eps, self.ce) if which == 1 else (self.mu, self.ch)
        for i in range(start & FD_U64, end):
            arr[i] = x
            cs[i] = coef
        self.update_abc()

    def add_source(self, cell, v):
        if cell & FD_U64 < self.n:
            self.e[cell] = self.e[cell] + v

    def step_once(self):
        n, e, h, ce, ch = self.n, self.e, self.h, self.ce, self.ch
        e_left, e_right = e[1], e[n - 2]
        if self.r18:                                # ADR 0002 row 18 (M5 part 2d-2a): each cell at its range edge
            for i in range(n - 1):
                h[i] = fd_cell18(h[i], ch[i], e[i + 1], e[i])
            for i in range(1, n - 1):
                e[i] = fd_cell18(e[i], ce[i], h[i], h[i - 1])
            e[0] = fd_cell18(e_left, self.al, e[1], e[0])
            e[n - 1] = fd_cell18(e_right, self.ar, e[n - 2], e[n - 1])
            self.step += 1
            return
        for i in range(n - 1):
            h[i] = h[i] + ch[i] * (e[i + 1] - e[i])
        for i in range(1, n - 1):
            e[i] = e[i] + ce[i] * (h[i] - h[i - 1])
        e[0] = e_left + self.al * (e[1] - e[0])
        e[n - 1] = e_right + self.ar * (e[n - 2] - e[n - 1])
        self.step += 1

    def run(self, steps, cell, freq, amp, P):
        for _ in range(steps):
            if cell is not None:
                self.add_source(cell, fd_source18(self.step, self.dt, freq, amp, P, self.r18))
            self.step_once()

    def energy(self):
        s, ok = -0.0, True
        for e, h, eps, mu in zip(self.e, self.h, self.eps, self.mu):
            a1 = 0.5 * eps
            a2 = a1 * self.eps0
            a3 = a2 * e
            a = a3 * e
            b1 = 0.5 * mu
            b2 = b1 * self.mu0
            b3 = b2 * h
            b = b3 * h
            s = s + (a + b)
            if ok and self.r18:
                ok = (fd_prod_ok(a1, 0.5, eps) and fd_prod_ok(a2, a1, self.eps0) and fd_prod_ok(a3, a2, e)
                      and fd_prod_ok(a, a3, e) and fd_prod_ok(b1, 0.5, mu) and fd_prod_ok(b2, b1, self.mu0)
                      and fd_prod_ok(b3, b2, h) and fd_prod_ok(b, b3, h) and fs_normal(a + b) and fs_normal(s))
        en = s * self.dx
        if not ok and all(math.isfinite(x) for x in self.e + self.h + self.eps + self.mu + [self.dx]):
            ss = (Fraction(0), True)                # row 18, M5 part 2d-2b: the chain with an unbounded exponent
            for e, h, eps, mu in zip(self.e, self.h, self.eps, self.mu):
                a = ux_mul(ux_mul(ux_mul(ux(0.5), ux(eps)), ux(self.eps0)), ux(e))
                b = ux_mul(ux_mul(ux_mul(ux(0.5), ux(mu)), ux(self.mu0)), ux(h))
                ss = ux_add(ss, ux_add(ux_mul(a, ux(e)), ux_mul(b, ux(h))))
            en = ux_fin(ux_mul(ss, ux(self.dx), r=lambda q: q))
        return en

    def state(self):
        n = self.n
        out = list(self.errs)
        out += [("i", self.step), ("f", self.dt), ("f", self.time()), ("f", self.energy()),
                ("f", self.al), ("f", self.ar)]
        out += [("i", fd_digest(a)) for a in (self.e, self.h, self.eps, self.mu, self.ce, self.ch)]
        probes = (0, 1, n // 2, n - 2, n - 1)
        out += [("f", self.e[p]) for p in probes] + [("f", self.h[p]) for p in probes]
        return out


def fd_ops(toks):
    """A script's operations from its input tokens (after the grid's two): (opcode, args) each."""
    ops, k = [], 0
    while k < len(toks):
        code = toks[k][1]
        if code in (1, 2):
            ops.append((code, toks[k + 1][1], toks[k + 2][1], toks[k + 3][1]))
            k += 4
        elif code == 3:
            ops.append((3, toks[k + 1][1], toks[k + 2][1]))
            k += 3
        elif code == 4:
            ops.append((4, toks[k + 1][1]))
            k += 2
        elif code == 5:
            cell = None if toks[k + 2][0] == "n" else toks[k + 2][1] & FD_U64
            ops.append((5, toks[k + 1][1] & FD_U64, cell, toks[k + 3][1], toks[k + 4][1]))
            k += 5
        elif code == 6:
            ops.append((6, toks[k + 1][1] & FD_U64, toks[k + 2][1] & FD_U64, toks[k + 3][1], toks[k + 4][1]))
            k += 5
        else:
            raise ValueError(f"unknown fdtd opcode {code}")
    return ops


def fd_apply(sim, op, P):
    if op[0] in (1, 2):
        sim.set_material(op[0], op[1], op[2], op[3])
    elif op[0] == 3:
        sim.add_source(op[1], op[2])
    elif op[0] == 4:
        for _ in range(op[1] & FD_U64):
            sim.step_once()
    elif op[0] == 5:
        sim.run(op[1], op[2], op[3], op[4], P)
    else:
        for _ in range(op[1]):
            v = (float(sim.step) * sim.dt, op[3], op[4])
            sim.add_source(op[2], fd_pulse_port("gaussian_pulse", v) if sim.r18 else fd_pulse("gaussian_pulse", v, P))
            sim.step_once()


class FdScripts:
    """Replays fdtd.tsv's scripts on primitives P. A row whose inputs extend the previous row's continues from that
    row's grid (the frames of one scenario), so each scenario runs once."""

    def __init__(self, root: Path, P, port=frozenset()):
        c = golden_consts(root)
        self.port = port
        self.K = (c["field::SPEED_OF_LIGHT"], c["field::EPSILON_0"], c["field::MU_0"])
        self.eps0 = c["field::EPSILON_0"]
        self.c12 = (c["fdtd::FOURTH_ORDER_C1"], c["fdtd::FOURTH_ORDER_C2"])
        self.P = P
        self.prev, self.sim = None, None

    def eval(self, fn, ins_raw):
        if fn.startswith("fdtd::"):
            return [("f", fd_pulse(fn[6:], [b for _k, b in (parse_tok(x) for x in ins_raw.split(" "))], self.P))]
        if fn.startswith("TfsfSource::"):
            return self.tf_eval(fn, ins_raw)
        raw = ins_raw.split(" ")
        toks = [parse_tok(x) for x in raw]
        n, dx = toks[0][1] & FD_U64, toks[1][1]
        if n < 2:
            return [("E", "InsufficientResolution"),
                    ("s", f"grid resolution too coarse: {n} cells for domain size {rust_display(float(n) * dx)}")]
        if not fd_pos(dx):
            return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
        if self.prev is not None and raw[:len(self.prev)] == self.prev and self.sim is not None:
            sim, done = self.sim.copy(), fd_ops(toks[2:len(self.prev)])
        else:
            sim, done = Fd1(n, dx, self.K, self.port), []
        for op in fd_ops(toks[2:])[len(done):]:
            fd_apply(sim, op, self.P)
        self.prev, self.sim = raw, sim
        return sim.state()

    def tf_eval(self, fn, ins_raw, port=False):
        """A TF/SF script: Rust's `new` clamps (or, port=True, refuses as try_new does: ADR 0002 row 3)."""
        raw = ins_raw.split(" ")
        toks = [parse_tok(x) for x in raw]
        nx, bx, dx, dt = toks[0][1] & FD_U64, toks[1][1] & FD_U64, toks[2][1], toks[3][1]
        bad = tf_check(nx, bx, dx, dt, self.K, "17" in self.port)
        if bad is not None and (fn != "TfsfSource::new" or port or self.port):
            return bad
        cached = getattr(self, "tf_prev", None)
        if cached is not None and raw[:len(cached[0])] == cached[0] and cached[2] == fn:
            src, done = cached[1].copy(), len(tf_ops(toks[4:len(cached[0])]))
        else:
            src, done = Tf(*tf_sanitize(nx, bx, dx, dt, self.K), self.K, self.port), 0
        for op in tf_ops(toks[4:])[done:]:
            tf_apply(src, op, self.P)
        self.tf_prev = (raw, src, fn)
        return src.state()


def fm_perm(x):
    if fd_pos(x):
        return None
    return [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(x)} (must be > 0)")]


def fm_nonneg(name, x):
    if x >= 0.0 and math.isfinite(x):
        return None
    return ip_err(f"{name} must be finite and non-negative, got {rust_display(x)}")


def fm_positive(name, x):
    return None if fd_pos(x) else ip_err(f"{name} must be finite and positive, got {rust_display(x)}")


def fm_first(*checks):
    """The first failing check's tokens, or None (each check a thunk, so later ones aren't evaluated)."""
    for c in checks:
        e = c()
        if e is not None:
            return e
    return None


def fm_eval(fn, v, EPS0):
    """fdtd.rs's media and subpixel averages transcribed, on binary64: the outputs of a class-A row, or None."""
    fl = lambda xs: [("f", x) for x in xs]  # noqa: E731
    if fn in ("LossyMaterial::new", "DrudeMaterial::new", "LorentzMaterial::new", "DebyeMaterial::new"):
        return fl(v)
    if fn == "LossyMaterial::try_new":
        return fm_first(lambda: fm_perm(v[0]), lambda: fm_nonneg("conductivity", v[1])) or fl(v)
    if fn == "DrudeMaterial::try_new":
        return fm_first(lambda: fm_perm(v[0]), lambda: fm_nonneg("plasma frequency omega_p", v[1]),
                        lambda: fm_nonneg("damping gamma", v[2])) or fl(v)
    if fn == "LorentzMaterial::try_new":
        return fm_first(lambda: fm_perm(v[0]), lambda: fm_nonneg("oscillator strength delta_eps", v[1]),
                        lambda: fm_positive("resonance frequency omega_0", v[2]),
                        lambda: fm_nonneg("damping gamma", v[3])) or fl(v)
    if fn == "DebyeMaterial::try_new":
        msg = f"Debye eps_s ({rust_display(v[1])}) must be >= eps_inf ({rust_display(v[0])})"
        order = lambda: ip_err(msg) if v[1] < v[0] else None  # noqa: E731
        return fm_first(lambda: fm_perm(v[0]), lambda: fm_perm(v[1]), order,
                        lambda: fm_positive("relaxation time tau", v[2])) or fl(v)
    if fn == "DrudeMaterial::gold":
        return fl([1.0, 1.37e16, 4.05e13])
    if fn == "DrudeMaterial::silver":
        return fl([1.0, 1.39e16, 2.73e13])
    if fn == "DebyeMaterial::water":
        return fl([4.9, 78.4, 8.27e-12])
    if fn == "LossyMaterial::update_coefficients":
        eps_r, sigma, dt, dx = v
        eps = eps_r * EPS0
        s = fdiv(sigma * dt, 2.0 * eps)
        return fl([fdiv(1.0 - s, 1.0 + s), fdiv(fdiv(dt, eps * dx), 1.0 + s)])
    if fn == "DrudeMaterial::ade_coefficients":
        eps_inf, wp, g, dt = v
        gdt = g * dt
        return fl([fdiv(2.0 - gdt, 2.0 + gdt), fdiv(EPS0 * wp * wp * dt, 2.0 + gdt), fdiv(dt, EPS0 * eps_inf)])
    if fn == "LorentzMaterial::ade_coefficients":
        _eps_inf, de, w0, g, dt = v
        gdt, w0dt = g * dt, w0 * dt
        den = 1.0 + gdt / 2.0
        return fl([fdiv(2.0 - w0dt * w0dt, den), fdiv(-(1.0 - gdt / 2.0), den), fdiv(EPS0 * de * w0dt * w0dt, den)])
    if fn == "DebyeMaterial::ade_coefficients":
        eps_inf, eps_s, tau, dt = v
        tdt = fdiv(tau, dt)
        return fl([fdiv(2.0 * tdt - 1.0, 2.0 * tdt + 1.0), fdiv(EPS0 * (eps_s - eps_inf), 2.0 * tdt + 1.0)])
    if fn.startswith("fdtd::subpixel_permittivity_"):
        e1, e2, f = v
        bad_f = ip_err(f"fill_fraction must be in [0, 1], got {rust_display(f)}")
        check = fm_first(lambda: fm_perm(e1), lambda: fm_perm(e2), lambda: None if 0.0 <= f <= 1.0 else bad_f)
        if fn == "fdtd::subpixel_permittivity_parallel":
            return check or fl([f * e2 + (1.0 - f) * e1])
        if not (fd_pos(e1) and fd_pos(e2)):
            perp = math.nan
        else:
            ff = 0.0 if math.isnan(f) else (0.0 if f < 0.0 else (1.0 if f > 1.0 else f))
            perp = fdiv(1.0, fdiv(ff, e2) + fdiv(1.0 - ff, e1))
        if fn == "fdtd::subpixel_permittivity_perpendicular":
            return fl([perp])
        if fn == "fdtd::subpixel_permittivity_perpendicular_checked":
            return check or fl([perp])
    return None


def fu_seq(toks, k):
    """A `v:<len>` sequence at toks[k]: (its floats, the index after it)."""
    n = int(toks[k][1])
    return [b for _kind, b in toks[k + 1:k + 1 + n]], k + 1 + n


def fu_seq_toks(xs):
    return [("v", str(len(xs)))] + [("f", x) for x in xs]


def fu_grid(toks):
    dx, k = fu_seq(toks, 0)
    dy, k = fu_seq(toks, k)
    dz, k = fu_seq(toks, k)
    return dx, dy, dz, k


def fu_validate(dx, dy, dz):
    for name, axis in (("dx", dx), ("dy", dy), ("dz", dz)):
        if not axis:
            return [("E", "InsufficientResolution"), ("s", "grid resolution too coarse: 0 cells for domain size 0")]
        for v in axis:
            if not fd_pos(v):
                return ip_err(f"{name} contains invalid cell size {rust_display(v)}")
    return None


def fu_min_spacing(dx, dy, dz):
    m = []
    for axis in (dx, dy, dz):
        acc = math.inf
        for v in axis:
            acc = rust_min(acc, v)
        m.append(acc)
    return rust_min(rust_min(m[0], m[1]), m[2])


def fu_try_courant(dx, dy, dz, C):
    bad = fu_validate(dx, dy, dz)
    if bad is not None:
        return bad
    return [("f", fdiv(fu_min_spacing(dx, dy, dz), 2.0 * math.sqrt(3.0) * C))]


def fu_sum(axis):
    s = -0.0
    for v in axis:
        s = s + v
    return s


FU18 = {"on": False}                       # the utilities at their range edges (ADR 0002 row 18, M5 part 2d-5)


def fu_sum18(axis):
    """`extents`' sum as the port's: for finite widths the left fold from −0.0 with each sum to 53 bits and an unbounded
    exponent, rounded once (Rust's where any width isn't finite)."""
    if not all(math.isfinite(v) for v in axis):
        return fu_sum(axis)
    s = ux(-0.0)
    for v in axis:
        s = ux_add(s, ux(v))
    return ux_fin(s)


def fu_fourth18(field, dx, C1, C2):
    """`fourth_order_derivative` as the port's: each cell's differences, c₁Δ, c₂Δ′, their sum and 1/dx to 53 bits with
    an unbounded exponent, the product rounded once; Rust's chain where a sample it reads isn't finite."""
    n = len(field)
    d = [0.0] * n
    if n < 2 or not fd_pos(dx):
        return d
    rust = fu_fourth(field, dx, C1, C2)
    inv = ux_div(ux(1.0), ux(dx))
    fin = [math.isfinite(x) for x in field]
    for i in range(1, n - 2):
        if not all(fin[i - 1:i + 3]):
            d[i] = rust[i]
            continue
        a = ux_mul(ux(C1), ux_sub(ux(field[i + 1]), ux(field[i])))
        b = ux_mul(ux(C2), ux_sub(ux(field[i + 2]), ux(field[i - 1])))
        d[i] = ux_fin(ux_mul(inv, ux_add(a, b), r=lambda v: v))
    for i in (0, n - 2):
        if not (fin[i] and fin[i + 1]):
            d[i] = rust[i]
            continue
        d[i] = ux_fin(ux_mul(ux_sub(ux(field[i + 1]), ux(field[i])), inv, r=lambda v: v))
    return d


def fu_graded18(n, d_min, d_max):
    """`graded` as the port's (ADR 0002 rows 42 and 18): each cell d_min·ratio^i from q = d_max/d_min to 53 bits, the
    ratio q^(1/(n − 1)) to 53 bits by MPFR at its widest range, ratio^i by Rust's powi's products each to 53 bits, the
    cell rounded once; then no cell past d_max and the last exactly d_max."""
    q = ux_div(ux(d_max), ux(d_min))[0]
    e = 1.0 / float(n - 1)
    rs, re2 = mpfr_ref.wide_split("pow", q, e)
    ratio = Fraction(rs) * Fraction(2) ** re2
    up = d_max > d_min
    cells = []
    for i in range(n):
        mul, a, p = Fraction(1), ratio, i
        while p:
            if p & 1:
                mul = rnd53(mul * a)
            p >>= 1
            if p:
                a = rnd53(a * a)
        x = rn_frac(Fraction(d_min) * mul)
        if up and x > d_max:
            x = d_max
        if not up and x < d_max:
            x = d_max
        cells.append(x)
    cells[-1] = d_max
    return cells


def fu_fourth(field, dx, C1, C2):
    n = len(field)
    d = [0.0] * n
    if n < 2 or not fd_pos(dx):
        return d
    inv = 1.0 / dx
    for i in range(1, n - 2):
        d[i] = inv * (C1 * (field[i + 1] - field[i]) + C2 * (field[i + 2] - field[i - 1]))
    d[0] = (field[1] - field[0]) * inv
    d[n - 2] = (field[n - 1] - field[n - 2]) * inv
    return d


MU0_NF = 1.25663706212e-06
EPS0_NF = 8.8541878128e-12


def cw_k(k):
    """A coefficient of the CW sums (a ux pair, 53 bits) as the port takes it: the double where it is one (0, or normal),
    else the pair itself (below 2^-1022)."""
    v = k[0]
    if v == 0:
        return -0.0 if k[1] else 0.0
    if Fraction(FS_DMIN) <= abs(v) < Fraction(2) ** 1024:
        return float(v)
    return k


def cw_cell(d, k, x):
    """d + x·k as the port's CW sums (ADR 0002 row 18, M5 part 2d-4a): the per-cell rule where k is a double (x − 0 is
    x exactly), else RN(d + RN53(x·k)) for finite d and x, and IEEE's specials (the sign of k) otherwise."""
    if isinstance(k, float):
        return fd_cell18(d, k, x, 0.0)
    if math.isfinite(d) and math.isfinite(x):
        return ux_fin(ux_add(ux(d), ux_mul(ux(x), k), r=lambda v: v))
    return d + x * (1.0 if k[0] > 0 else -1.0)


class Cw:
    """fdtd.rs's `CwAccumulator`, transcribed on the primitives P; under row 18 (M5 part 2d-4a) the sums at their range
    edges, the scalars with an unbounded exponent where they leave the range, and the amplitude at its edge."""

    def __init__(self, n, freq, dt, port=frozenset()):
        self.n, self.dt, self.omega = n, dt, 2.0 * math.pi * freq
        self.r18 = "18" in port
        self.w53 = ux_mul(ux(2.0 * math.pi), ux(freq)) if math.isfinite(freq) else None
        self.re, self.im, self.ns, self.errs = [0.0] * n, [0.0] * n, 0, []

    def accumulate(self, field, step, P):
        sf = float(step)
        t = sf * self.dt
        arg = self.omega * t
        s, c = P["sin"](arg), P["cos"](arg)
        cos_dt, sin_dt = c * self.dt, s * self.dt
        if not self.r18:
            for k in range(min(len(field), self.n)):
                self.re[k] = self.re[k] + field[k] * cos_dt
                self.im[k] = self.im[k] - field[k] * sin_dt
            self.ns += 1
            return
        kc, ks = cos_dt, -sin_dt                     # imag −= f·sin_dt is imag += f·(−sin_dt), the same bits
        ok = (fd_prod_ok(t, sf, self.dt) and fd_prod_ok(arg, self.omega, t) and fd_prod_ok(cos_dt, c, self.dt)
              and fd_prod_ok(sin_dt, s, self.dt))
        if not ok and math.isfinite(self.dt) and self.w53 is not None:
            d53 = ux(self.dt)
            a53 = ux_mul(self.w53, ux_mul(ux(sf), d53))
            kc = cw_k(ux_mul(fs_cos53(a53), d53))
            sk = ux_mul(fs_sin53(a53), d53)
            ks = cw_k((-sk[0], not sk[1]))
        for k in range(min(len(field), self.n)):
            self.re[k] = cw_cell(self.re[k], kc, field[k])
            self.im[k] = cw_cell(self.im[k], ks, field[k])
        self.ns += 1

    def amp(self, r, q):
        if self.r18 and math.isfinite(r) and math.isfinite(q) and not cx_plain(r, q):
            return ux_fin_sqrt(ux_sumsq(r, q))
        return fsqrt(r * r + q * q)

    def state(self, P):
        n = self.n
        amp = [self.amp(r, q) for r, q in zip(self.re, self.im)]
        ph = [P["atan2"](q, r) for r, q in zip(self.re, self.im)]
        out = list(self.errs) + [("i", self.ns), ("f", self.omega), ("f", self.dt), ("i", n),
                                 ("i", fd_digest(self.re)), ("i", fd_digest(self.im)), ("i", fd_digest(amp)),
                                 ("i", fd_digest(ph))]
        if n > 0:
            for p in (0, n // 2, n - 1):
                out += [("f", self.re[p]), ("f", self.im[p]), ("f", amp[p]), ("f", ph[p])]
        return out


def fu_cw(fn, toks, P, port=frozenset()):
    n, freq, dt = toks[0][1] & FD_U64, toks[1][1], toks[2][1]
    if fn != "CwAccumulator::new":
        bad = fm_first(lambda: fm_nonneg("CW frequency", freq), lambda: fm_positive("dt", dt))
        if bad is not None:
            return bad
    acc, k = Cw(n, freq, dt, port), 3
    while k < len(toks):
        code = toks[k][1]
        if code in (1, 2):
            step = toks[k + 1][1] & FD_U64
            field, k = fu_seq(toks, k + 2)
            if code == 2 and len(field) != n:
                acc.errs += ip_err(f"CwAccumulator expects {n} samples, got {len(field)}")
            else:
                acc.accumulate(field, step, P)
        else:
            cnt, s0, a, b = toks[k + 1][1] & FD_U64, toks[k + 2][1] & FD_U64, toks[k + 3][1], toks[k + 4][1]
            for j in range(cnt):
                acc.accumulate([a * float((s0 + j + c) % 11) - b for c in range(n)], s0 + j, P)
            k += 5
    return acc.state(P)


def fu_dft(signal, omega, dt, P):
    """fdtd.rs's `dft_magnitude`: the phasor recurrence, reseeded every 1024 samples."""
    od = omega * dt
    wr, wi = P["cos"](od), -P["sin"](od)
    re = im = 0.0
    for start in range(0, len(signal), 1024):
        arg = omega * float(start) * dt
        zr, zi = P["cos"](arg), -P["sin"](arg)
        for s in signal[start:start + 1024]:
            re += s * zr
            im += s * zi
            zr, zi = zr * wr - zi * wi, zr * wi + zi * wr
    return fsqrt(re * re + im * im) * dt


FU_ABSORB = 2.0 ** -960                    # a sum's other term at least this absorbs an underflowed product


def ux_double(a):
    """The double a ux pair is, where it is one (0, or normal: binary64's rounding of it is exact), else None."""
    v = a[0]
    if isinstance(v, float):
        return None
    if v == 0:
        return -0.0 if a[1] else 0.0
    if Fraction(FS_DMIN) <= abs(v) < Fraction(2) ** 1024:
        return float(v)
    return None


def fu_kept(p, x, y, other) -> bool:
    """Rust's p = RN(x·y) leaves its sum with `other` as the unbounded chain's: p normal, or 0 from a zero factor, or
    an underflow (a nonzero subnormal, or 0 from nonzero factors) beside |other| ≥ 2^-960, whose ulp/4 exceeds it."""
    if math.isfinite(p) and abs(p) >= FS_DMIN:
        return True
    if p == 0.0 and (x == 0.0 or y == 0.0):
        return True
    if not math.isfinite(p):
        return False
    return abs(other) >= FU_ABSORB


def fu_dft_ux(signal, w53, dt):
    """dft_magnitude with an unbounded exponent throughout: each operation to 53 bits, the sines and cosines of the
    53-bit angles by MPFR (its widest range past DBL_MAX), the product with dt rounded once."""
    d53 = ux(dt)
    od = ux_mul(w53, d53)
    wr, s1 = fs_cos53(od), fs_sin53(od)
    wi = (-s1[0], not s1[1])
    re = im = (Fraction(0), False)
    for start in range(0, len(signal), 1024):
        g = ux_mul(ux_mul(w53, ux(float(start))), d53)
        zr, s0 = fs_cos53(g), fs_sin53(g)
        zi = (-s0[0], not s0[1])
        for x in signal[start:start + 1024]:
            u = ux(x)
            re, im = ux_add(re, ux_mul(u, zr)), ux_add(im, ux_mul(u, zi))
            zr, zi = ux_sub(ux_mul(zr, wr), ux_mul(zi, wi)), ux_add(ux_mul(zr, wi), ux_mul(zi, wr))
    m = ux_sqrt(ux_add(ux_mul(re, re), ux_mul(im, im)))
    return ux_fin(ux_mul(m, d53, r=lambda v: v))


def fu_dft_port(signal, w53, dt, omega):
    """The port's dft_magnitude (ADR 0002 row 18, M5 part 2d-4b-1): Rust's recurrence on correctly rounded primitives
    where it is the unbounded chain, judged operation by operation (every product and sum, the rotation's included),
    else fu_dft_ux; a non-finite ω, dt or sample keeps Rust's."""
    P = MPFR_P
    if w53 is None or not math.isfinite(dt) or any(not math.isfinite(x) for x in signal):
        return fu_dft(signal, omega, dt, P)
    d53 = ux(dt)
    od = ux_double(ux_mul(w53, d53))
    if od is None:
        return fu_dft_ux(signal, w53, dt)
    wr, wi = P["cos"](od), -P["sin"](od)
    re = im = 0.0
    for start in range(0, len(signal), 1024):
        arg = ux_double(ux_mul(ux_mul(w53, ux(float(start))), d53))
        if arg is None:
            return fu_dft_ux(signal, w53, dt)
        zr, zi = P["cos"](arg), -P["sin"](arg)
        for x in signal[start:start + 1024]:
            pr, pi = x * zr, x * zi
            if not (fu_kept(pr, x, zr, re) and fu_kept(pi, x, zi, im)):
                return fu_dft_ux(signal, w53, dt)
            re, im = re + pr, im + pi
            p1, p2, p3, p4 = zr * wr, zi * wi, zr * wi, zi * wr
            if not (fu_kept(p1, zr, wr, p2) and fu_kept(p2, zi, wi, p1) and fu_kept(p3, zr, wi, p4)
                    and fu_kept(p4, zi, wr, p3)):
                return fu_dft_ux(signal, w53, dt)
            zr, zi = p1 - p2, p3 + p4
    if not (math.isfinite(re) and math.isfinite(im)):
        return fu_dft_ux(signal, w53, dt)
    if cx_plain(re, im):
        r = fsqrt(re * re + im * im)
        r2 = r * dt
        if fd_prod_ok(r2, r, dt):
            return r2
    return ux_fin(ux_mul(ux_sqrt(ux_sumsq(re, im)), d53, r=lambda v: v))


def fu_half_power(spec, peak, d):
    hp = spec[peak] / 1.4142135623730951
    i = peak
    while True:
        nxt = i + d
        if nxt < 0 or nxt >= len(spec):
            return None
        a_next, a_cur = spec[nxt], spec[i]
        if a_next < hp:
            return float(abs(i - peak)) + fdiv(a_cur - hp, a_cur - a_next)
        if a_next > a_cur:
            return None
        i = nxt


def fu_half_power_ux(spec, peak, d):
    """`half_power_offset` with an unbounded exponent: hp = spec[peak]/√2 to 53 bits, the walk's a_next < hp exact,
    the offset |i − peak| + (a_cur − hp)/(a_cur − a_next) to 53 bits (a ux pair), or None."""
    hp = ux_div(ux(spec[peak]), ux(1.4142135623730951))
    i = peak
    while True:
        nxt = i + d
        if nxt < 0 or nxt >= len(spec):
            return None
        a_next, a_cur = spec[nxt], spec[i]
        if Fraction(a_next) < hp[0]:
            frac = ux_div(ux_sub(ux(a_cur), hp), ux_sub(ux(a_cur), ux(a_next)))
            return ux_add(ux(float(abs(i - peak))), frac)
        if a_next > a_cur:
            return None
        i = nxt


def fu_eigen18(signal, dt, fmin, fmax, n_freq):
    """The port's `find_eigenmodes` past validation (ADR 0002 row 18, M5 parts 2d-4b-1 and 2d-4b-2), every step of the
    search on Fractions: df, each f_i and ω_i to 53 bits with an unbounded exponent, the spectrum by fu_dft_port, the
    10 % floor max·0.1 to 53 bits and compared exactly, the frequencies rounded once, and Q = f₀/(bw·df) from the
    53-bit offsets (fu_half_power_ux), rounded once."""
    df53 = ux_div(ux(fmax - fmin), ux(float(n_freq - 1)))
    f53 = [ux_add(ux(fmin), ux_mul(ux(float(i)), df53)) for i in range(n_freq)]
    w2 = ux(2.0 * math.pi)
    spec = [fu_dft_port(signal, ux_mul(w2, f), dt, 0.0) for f in f53]
    mx = 0.0
    for a in spec:
        mx = ieee_max(mx, a)
    thr = ux_mul(ux(mx), ux(0.1))[0] if math.isfinite(mx) else None   # an ∞ spectrum's floor ∞: no peak passes it
    fr, qs, am = [], [], []
    for i in range(1, n_freq - 1):
        a = spec[i]
        if thr is not None and Fraction(a) > thr and a > spec[i - 1] and a > spec[i + 1]:
            lft, rgt = fu_half_power_ux(spec, i, -1), fu_half_power_ux(spec, i, 1)
            if lft is not None and rgt is not None:
                bw = ux_add(lft, rgt)
            elif lft is not None or rgt is not None:
                bw = ux_mul(ux(2.0), lft if lft is not None else rgt)
            else:
                bw = None
            q = 0.0
            if bw is not None and bw[0] > 0:
                q = ux_fin(ux_div(f53[i], ux_mul(bw, df53), r=lambda v: v))
            fr.append(ux_fin(f53[i]))
            qs.append(q)
            am.append(a)
    return fu_seq_toks(fr) + fu_seq_toks(qs) + fu_seq_toks(am)


def fu_eigen(toks, P, port=frozenset()):
    if toks[0][0] == "v":
        signal, k = fu_seq(toks, 0)
    else:
        n, g = toks[0][1], int(toks[1][1])
        gens = [[b for _kind, b in toks[2 + 4 * j:6 + 4 * j]] for j in range(g)]
        signal = [0.0] * n
        for gi, (x0, x1, a, b) in enumerate(gens):
            prev, cur = x0, x1
            for kk in range(n):
                if kk == 0:
                    x = x0
                elif kk == 1:
                    x = x1
                else:
                    x = a * cur + b * prev
                    prev, cur = cur, x
                signal[kk] = x if gi == 0 else signal[kk] + x
        k = 2 + 4 * g
    dt, fmin, fmax, n_freq = toks[k][1], toks[k + 1][1], toks[k + 2][1], toks[k + 3][1] & FD_U64
    if not signal:
        return ip_err("time signal is empty")
    if n_freq < 2:
        return ip_err(f"need at least two frequency points, got {n_freq}")
    if not fd_pos(dt):
        return ip_err(f"dt must be finite and positive, got {rust_display(dt)}")
    if not (fmin >= 0.0 and fmin < fmax and math.isfinite(fmax)):
        return ip_err(f"need 0 <= freq_min < freq_max < inf, got freq_min = {rust_display(fmin)}, "
                      f"freq_max = {rust_display(fmax)}")
    if any(not math.isfinite(s) for s in signal):
        return ip_err("time signal contains non-finite values")
    df = (fmax - fmin) / float(n_freq - 1)
    if "18" in port:                                # ADR 0002 row 18 (M5 part 2d-4b): the search at its range edges
        return fu_eigen18(signal, dt, fmin, fmax, n_freq)
    spec = [fu_dft(signal, 2.0 * math.pi * (fmin + float(i) * df), dt, P) for i in range(n_freq)]
    mx = 0.0
    for a in spec:
        mx = rust_max(mx, a)
    thr = mx * 0.1
    fr, qs, am = [], [], []
    for i in range(1, n_freq - 1):
        a = spec[i]
        if a > thr and a > spec[i - 1] and a > spec[i + 1]:
            f0 = fmin + float(i) * df
            lft, rgt = fu_half_power(spec, i, -1), fu_half_power(spec, i, 1)
            if lft is not None and rgt is not None:
                bw = lft + rgt
            elif lft is not None or rgt is not None:
                bw = 2.0 * (lft if lft is not None else rgt)
            else:
                bw = None
            fr.append(f0)
            qs.append(fdiv(f0, bw * df) if bw is not None and bw > 0.0 else 0.0)
            am.append(a)
    return fu_seq_toks(fr) + fu_seq_toks(qs) + fu_seq_toks(am)


FU17 = {"on": False}                       # NF2FF's agreement test decided exactly (ADR 0002 row 17, M5 part 2c)


def fu_nf2ff_port(fn, ins, K, c12):
    """NF2FF on correctly rounded primitives: as the port computes it (ADR 0002 rows 17 and 18, M5 parts 2c and 2d-6:
    nf_eval18), with row 17's exact agreement test alone, and Rust's."""
    base = fu_eval(fn, ins, MPFR_P, K, c12)
    FU17["on"] = True
    try:
        want17 = fu_eval(fn, ins, MPFR_P, K, c12)
    finally:
        FU17["on"] = False
    want = nf_eval18([parse_tok(x) for x in ins.split(" ")], K)
    return want, want17, base


def fu_eval(fn, ins_raw, P, K, C12):
    """fdtd.rs's part-1d functions transcribed on the primitives P: a row's outputs, or None."""
    toks = [parse_tok(x) for x in ins_raw.split(" ")] if ins_raw != "-" else []
    if fn in ("NonUniformGrid::uniform", "NonUniformGrid::try_uniform"):
        nx, ny, nz, s = toks[0][1] & FD_U64, toks[1][1] & FD_U64, toks[2][1] & FD_U64, toks[3][1]
        if fn == "NonUniformGrid::try_uniform":
            if min(nx, ny, nz) == 0:
                return [("E", "InsufficientResolution"), ("s", "grid resolution too coarse: 0 cells for domain size 0")]
            if not fd_pos(s):
                return ip_err(f"grid spacing must be finite and positive, got {rust_display(s)}")
        return fu_seq_toks([s] * nx) + fu_seq_toks([s] * ny) + fu_seq_toks([s] * nz)
    if fn == "NonUniformGrid::graded":
        n, a, b = toks[0][1] & FD_U64, toks[1][1], toks[2][1]
        if n < 2:
            return ip_err(f"need at least 2 cells for grading, got {n}")
        if not fd_pos(a) or not fd_pos(b):
            return ip_err(f"cell sizes must be finite and positive, got {rust_display(a)}, {rust_display(b)}")
        if FU18["on"]:                              # ADR 0002 rows 42 and 18 (M5 parts 2a-3 and 2d-5)
            return fu_seq_toks(fu_graded18(n, a, b))
        ratio = P["pow"](b / a, 1.0 / float(n - 1))
        return fu_seq_toks([a * powidf2_ieee(ratio, i) for i in range(n)])
    if fn.startswith("NonUniformGrid::"):
        dx, dy, dz, _k = fu_grid(toks)
        if fn == "NonUniformGrid::validate":
            return fu_validate(dx, dy, dz) or [("i", 0)]
        if fn == "NonUniformGrid::min_spacing":
            return [("f", fu_min_spacing(dx, dy, dz))]
        if fn == "NonUniformGrid::try_courant_dt":
            return fu_try_courant(dx, dy, dz, K[0])
        if fn == "NonUniformGrid::courant_dt":
            r = fu_try_courant(dx, dy, dz, K[0])
            return r if r[0][0] == "f" else [("f", 0.0)]
        if fn == "NonUniformGrid::extents":
            sm = fu_sum18 if FU18["on"] else fu_sum
            return [("f", sm(dx)), ("f", sm(dy)), ("f", sm(dz))]
    if fn == "fdtd::fourth_order_derivative":
        field, k = fu_seq(toks, 0)
        fo = fu_fourth18 if FU18["on"] else fu_fourth
        return fu_seq_toks(fo(field, toks[k][1], *C12))
    if fn.startswith("CwAccumulator::"):
        return fu_cw(fn, toks, P)
    if fn == "fdtd::find_eigenmodes":
        return fu_eigen(toks, P)
    if fn == "fdtd::nf2ff_2d_phasor":
        return nf_eval(toks, P, K)
    return None


def nf_acc(toks, k):
    """An NF2FF row's accumulator at toks[k]: n, the frequency, dt, the exact generator and the overrides."""
    n, freq, dt = toks[k][1] & FD_U64, toks[k + 1][1], toks[k + 2][1]
    p, q, m = toks[k + 3][1] & FD_U64, toks[k + 4][1] & FD_U64, toks[k + 5][1] & FD_U64
    a, b, c, d = toks[k + 6][1], toks[k + 7][1], toks[k + 8][1], toks[k + 9][1]
    re = [a * float((i * p + q) % m) - b for i in range(n)]
    im = [c * float((i * p + q + 7) % m) - d for i in range(n)]
    cnt = int(toks[k + 10][1])
    for j in range(cnt):
        at = k + 11 + 3 * j
        idx = toks[at][1] & FD_U64
        re[idx], im[idx] = toks[at + 1][1], toks[at + 2][1]
    return {"n": n, "freq": freq, "omega": 2.0 * math.pi * freq, "dt": dt, "re": re, "im": im}, k + 11 + 3 * cnt


def nf_core(ez, hx, hy, rot, nx, ny, dx, k, margin, n_angles, P):
    """fdtd.rs's `nf2ff_tm_core`, transcribed: (pattern, angles)."""
    x0, x1, y0, y1 = margin, nx - 1 - margin, margin, ny - 1 - margin
    xc, yc = 0.5 * float(x0 + x1), 0.5 * float(y0 + y1)

    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def at(f, i):
        return (f["re"][i], f["im"][i])

    sides = []
    for y, sign in ((y0, 1.0), (y1, -1.0)):
        last, smp = x1 - x0, []
        for i, x in enumerate(range(x0, x1 + 1)):
            w = 0.5 * dx if i in (0, last) else dx
            ha, hb = at(hx, (y - 1) * nx + x), at(hx, y * nx + x)
            ht = ((ha[0] + hb[0]) * 0.5, (ha[1] + hb[1]) * 0.5)
            e = at(ez, y * nx + x)
            j = cmul(ht, rot)
            sw = sign * w
            smp.append(((j[0] * sw, j[1] * sw), (e[0] * sw, e[1] * sw), (0.0, 0.0)))
        sides.append(((float(x0) - xc) * dx, (float(y) - yc) * dx, 1.0, 0.0, smp))
    for x, sign in ((x0, -1.0), (x1, 1.0)):
        last, smp = y1 - y0, []
        for i, y in enumerate(range(y0, y1 + 1)):
            w = 0.5 * dx if i in (0, last) else dx
            ha, hb = at(hy, y * nx + x - 1), at(hy, y * nx + x)
            ht = ((ha[0] + hb[0]) * 0.5, (ha[1] + hb[1]) * 0.5)
            e = at(ez, y * nx + x)
            j = cmul(ht, rot)
            sw = sign * w
            smp.append(((j[0] * sw, j[1] * sw), (0.0, 0.0), (e[0] * sw, e[1] * sw)))
        sides.append(((float(x) - xc) * dx, (float(y0) - yc) * dx, 0.0, 1.0, smp))
    eta0 = math.sqrt(fdiv(MU0_NF, EPS0_NF))
    norm = fsqrt(fdiv(k, 8.0 * math.pi))
    angles = [2.0 * math.pi * float(i) / float(n_angles) for i in range(n_angles)]
    pattern = []
    for phi in angles:
        sp, cp = P["sin"](phi), P["cos"](phi)
        nz, lx, ly = (0.0, 0.0), (0.0, 0.0), (0.0, 0.0)
        for sx, sy, dxd, dyd, smp in sides:
            arg = k * (sx * cp + sy * sp)
            rot2 = (P["cos"](arg), P["sin"](arg))
            sarg = k * dx * (dxd * cp + dyd * sp)
            step = (P["cos"](sarg), P["sin"](sarg))
            for jz, mx, my in smp:
                a = cmul(jz, rot2)
                nz = (nz[0] + a[0], nz[1] + a[1])
                a = cmul(mx, rot2)
                lx = (lx[0] + a[0], lx[1] + a[1])
                a = cmul(my, rot2)
                ly = (ly[0] + a[0], ly[1] + a[1])
                rot2 = cmul(rot2, step)
        nsp = -sp
        lp = (ly[0] * cp + lx[0] * nsp, ly[1] * cp + lx[1] * nsp)
        tot = (nz[0] * eta0 + lp[0] * -1.0, nz[1] * eta0 + lp[1] * -1.0)
        pattern.append(norm * P["hypot"](tot[0], tot[1]))
    return pattern, angles


def nf_eval(toks, P, K):
    """`nf2ff_2d_phasor` transcribed on the primitives P: the row's outputs."""
    if "hypot" not in P:
        P = dict(P, hypot=LIBM.hypot if P is GLIBC_P else (lambda x, y: mpfr_ref.cr2("hypot", x, y)))
    ez, k = nf_acc(toks, 0)
    hx, k = nf_acc(toks, k)
    hy, k = nf_acc(toks, k)
    nx, ny, dx = toks[k][1] & FD_U64, toks[k + 1][1] & FD_U64, toks[k + 2][1]
    margin, na = toks[k + 3][1] & FD_U64, toks[k + 4][1] & FD_U64

    def same(a, b):
        if FU17["on"] and math.isfinite(a) and math.isfinite(b):   # ADR 0002 row 17 (M5 part 2c): the decimal 10⁻¹²
            return abs(Fraction(a) - Fraction(b)) * 10 ** 12 <= max(abs(Fraction(a)), abs(Fraction(b)))
        return abs(a - b) <= 1e-12 * rust_max(abs(a), abs(b))

    if not (same(ez["omega"], hx["omega"]) and same(ez["omega"], hy["omega"]) and same(ez["dt"], hx["dt"])
            and same(ez["dt"], hy["dt"])):
        return ip_err("NF2FF phasor accumulators must share frequency and dt")
    freq = ez["omega"] / (2.0 * math.pi)
    if na == 0:
        return ip_err("need at least one observation angle")
    if margin == 0 or margin >= nx // 2 or margin >= ny // 2:
        return ip_err(f"NF2FF box margin must be in 1..min(nx, ny)/2 for a {nx}x{ny} grid, got {margin}")
    if not fd_pos(dx):
        return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
    if not fd_pos(freq):
        return ip_err(f"NF2FF frequency must be finite and positive, got {rust_display(freq)}")
    kk = 2.0 * math.pi * freq / K[0]
    for name, acc in (("ez", ez), ("hx", hx), ("hy", hy)):
        if nx * ny >= 1 << 64 or acc["n"] < nx * ny:
            return ip_err(f"NF2FF field `{name}` has {acc['n']} samples, need {nx}x{ny}")
    if not math.isfinite(ez["dt"]):
        return ip_err(f"accumulator dt must be finite, got {rust_display(ez['dt'])}")
    harg = 0.5 * ez["omega"] * ez["dt"]
    pattern, angles = nf_core(ez, hx, hy, (P["cos"](harg), P["sin"](harg)), nx, ny, dx, kk, margin, na, P)
    return fu_seq_toks(pattern) + fu_seq_toks(angles)


# ADR 0002 row 18 (M5 part 2d-6): NF2FF at its range edges. The model is the unbounded chain itself, not the port's
# narrowing: every operation of Rust's chain exact and rounded to 53 bits with an unbounded exponent (a ux pair),
# taken as Rust's double wherever that double is the same value (a product or quotient normal, or 0 from a zero
# operand; a finite sum; the root of a normal value; a correctly rounded sine, cosine or hypot of a double, normal or
# 0), so a value turns into a pair only where Rust's would differ, and back where its 53-bit value is a double again.
# The sines and cosines of pairs are fs_sin53's and fs_cos53's, the magnitude exact, the last product rounded once.

def nh_ux(a):
    return ux(a) if isinstance(a, float) else a


def nh_back(r):
    d = ux_double(r)
    return r if d is None else d


def nh_mul(a, b):
    if isinstance(a, float) and isinstance(b, float):
        p = a * b
        if math.isfinite(p) and (abs(p) >= FS_DMIN or (p == 0.0 and (a == 0.0 or b == 0.0))):
            return p
    return nh_back(ux_mul(nh_ux(a), nh_ux(b)))


def nh_div(a, b):
    if isinstance(a, float) and isinstance(b, float):
        q = fdiv(a, b)
        if math.isfinite(q) and (abs(q) >= FS_DMIN or (q == 0.0 and a == 0.0)):
            return q
    return nh_back(ux_div(nh_ux(a), nh_ux(b)))


def nh_add(a, b):
    if isinstance(a, float) and isinstance(b, float):
        s = a + b
        if math.isfinite(s):
            return s
    return nh_back(ux_add(nh_ux(a), nh_ux(b)))


def nh_neg(a):
    return -a if isinstance(a, float) else (-a[0], not a[1])


def nh_sub(a, b):
    return nh_add(a, nh_neg(b))


def nh_sqrt(a):
    if isinstance(a, float) and (a == 0.0 or a >= FS_DMIN):
        return fsqrt(a)
    return nh_back(ux_sqrt(nh_ux(a)))


def nh_trig(name, a):
    if isinstance(a, float):
        return MPFR_P[name](a)
    return nh_back(fs_sin53(a) if name == "sin" else fs_cos53(a))


def nh_hypot(a, b):
    if isinstance(a, float) and isinstance(b, float):
        h = mpfr_ref.cr2("hypot", a, b)
        if math.isfinite(h) and (h == 0.0 or h >= FS_DMIN):
            return h
    x, y = nh_ux(a)[0], nh_ux(b)[0]
    return nh_back((rnd53_sqrt(x * x + y * y), False))


def nh_fin_mul(a, b) -> float:
    """RN(a·b) once into binary64."""
    if isinstance(a, float) and isinstance(b, float):
        return a * b
    return ux_fin(ux_mul(nh_ux(a), nh_ux(b), r=lambda v: v))


def nf_contour(nx, ny, margin):
    """The contour's samples as Rust walks them: (H field key, its two indices, E's index, the side's sign, the weight
    is half) per sample, the sides bottom, top (H_x), left, right (H_y)."""
    x0, x1, y0, y1 = margin, nx - 1 - margin, margin, ny - 1 - margin
    out = []
    for y, sign in ((y0, 1.0), (y1, -1.0)):
        for i, x in enumerate(range(x0, x1 + 1)):
            out.append(("hx", (y - 1) * nx + x, y * nx + x, y * nx + x, sign, i in (0, x1 - x0)))
    for x, sign in ((x0, -1.0), (x1, 1.0)):
        for i, y in enumerate(range(y0, y1 + 1)):
            out.append(("hy", y * nx + x - 1, y * nx + x, y * nx + x, sign, i in (0, y1 - y0)))
    return out


def nf_core18(ez, hx, hy, rot, nx, ny, dx, k, margin, n_angles):
    """`nf2ff_tm_core` with an unbounded exponent (the section comment): rot and k as model values."""
    x0, x1, y0, y1 = margin, nx - 1 - margin, margin, ny - 1 - margin
    xc, yc = 0.5 * float(x0 + x1), 0.5 * float(y0 + y1)
    fl = {"hx": hx, "hy": hy}

    def cmul(a, b):
        return (nh_sub(nh_mul(a[0], b[0]), nh_mul(a[1], b[1])), nh_add(nh_mul(a[0], b[1]), nh_mul(a[1], b[0])))

    half = nh_mul(0.5, dx)
    samples = []
    for key, ia, ib, ie, sign, is_half in nf_contour(nx, ny, margin):
        h = fl[key]
        w = half if is_half else dx
        sw = w if sign > 0 else nh_neg(w)
        ht = (nh_mul(nh_add(h["re"][ia], h["re"][ib]), 0.5), nh_mul(nh_add(h["im"][ia], h["im"][ib]), 0.5))
        j = cmul(ht, rot)
        e = (nh_mul(ez["re"][ie], sw), nh_mul(ez["im"][ie], sw))
        samples.append(((nh_mul(j[0], sw), nh_mul(j[1], sw)), e))
    nh_, nv_ = x1 - x0 + 1, y1 - y0 + 1
    sides = [(nh_mul(float(x0) - xc, dx), nh_mul(float(y0) - yc, dx), 1.0, 0.0, samples[:nh_]),
             (nh_mul(float(x0) - xc, dx), nh_mul(float(y1) - yc, dx), 1.0, 0.0, samples[nh_:2 * nh_]),
             (nh_mul(float(x0) - xc, dx), nh_mul(float(y0) - yc, dx), 0.0, 1.0, samples[2 * nh_:2 * nh_ + nv_]),
             (nh_mul(float(x1) - xc, dx), nh_mul(float(y0) - yc, dx), 0.0, 1.0, samples[2 * nh_ + nv_:])]
    eta0 = math.sqrt(fdiv(MU0_NF, EPS0_NF))
    norm = nh_sqrt(nh_div(k, 8.0 * math.pi))
    kdx = nh_mul(k, dx)
    angles = [2.0 * math.pi * float(i) / float(n_angles) for i in range(n_angles)]
    pattern = []
    zero = (0.0, 0.0)
    for phi in angles:
        sp, cp = MPFR_P["sin"](phi), MPFR_P["cos"](phi)
        nz, lx, ly = zero, zero, zero
        for n_side, (sx, sy, dxd, dyd, smp) in enumerate(sides):
            arg = nh_mul(k, nh_add(nh_mul(sx, cp), nh_mul(sy, sp)))
            r = (nh_trig("cos", arg), nh_trig("sin", arg))
            sarg = nh_mul(kdx, dxd * cp + dyd * sp)
            step = (nh_trig("cos", sarg), nh_trig("sin", sarg))
            for jz, m in smp:
                a = cmul(jz, r)
                nz = (nh_add(nz[0], a[0]), nh_add(nz[1], a[1]))
                a = cmul(m, r)
                if n_side < 2:
                    lx = (nh_add(lx[0], a[0]), nh_add(lx[1], a[1]))
                else:
                    ly = (nh_add(ly[0], a[0]), nh_add(ly[1], a[1]))
                r = cmul(r, step)
        nsp = -sp
        lp = (nh_add(nh_mul(ly[0], cp), nh_mul(lx[0], nsp)), nh_add(nh_mul(ly[1], cp), nh_mul(lx[1], nsp)))
        tot = (nh_add(nh_mul(nz[0], eta0), nh_neg(lp[0])), nh_add(nh_mul(nz[1], eta0), nh_neg(lp[1])))
        pattern.append(nh_fin_mul(norm, nh_hypot(tot[0], tot[1])))
    return pattern, angles


def nf_eval18(toks, K):
    """The port's `nf2ff_2d_phasor` (ADR 0002 rows 17 and 18, M5 parts 2c and 2d-6) on correctly rounded primitives: ω
    to 53 bits with an unbounded exponent from each accumulator's frequency (CwAccumulator::new's omega_s, omega_e),
    the agreement decided exactly on it, the frequency tested on ω/2π to 53 bits, k, ω·dt/2 and its rotation from it,
    and the transform by nf_core18; a non-finite field value on the contour keeps Rust's core, on k and the rotation
    rounded into binary64."""
    P = dict(MPFR_P, hypot=lambda x, y: mpfr_ref.cr2("hypot", x, y))
    ez, k = nf_acc(toks, 0)
    hx, k = nf_acc(toks, k)
    hy, k = nf_acc(toks, k)
    nx, ny, dx = toks[k][1] & FD_U64, toks[k + 1][1] & FD_U64, toks[k + 2][1]
    margin, na = toks[k + 3][1] & FD_U64, toks[k + 4][1] & FD_U64
    w = 2.0 * math.pi

    def w53(acc):
        return ux_mul(ux(w), ux(acc["freq"])) if math.isfinite(acc["freq"]) else None

    def same(a, b):                                 # row 17's: the decimal 10⁻¹² exactly for finite doubles
        if math.isfinite(a) and math.isfinite(b):
            return abs(Fraction(a) - Fraction(b)) * 10 ** 12 <= max(abs(Fraction(a)), abs(Fraction(b)))
        return abs(a - b) <= 1e-12 * rust_max(abs(a), abs(b))

    def same53(p, q):
        x, y = w53(p), w53(q)
        if x is not None and y is not None:
            return abs(x[0] - y[0]) * 10 ** 12 <= max(abs(x[0]), abs(y[0]))
        return same(p["omega"], q["omega"])

    if not (same53(ez, hx) and same53(ez, hy) and same(ez["dt"], hx["dt"]) and same(ez["dt"], hy["dt"])):
        return ip_err("NF2FF phasor accumulators must share frequency and dt")
    freq = ez["omega"] / w
    om = w53(ez)
    f53 = None if om is None else ux_div(om, ux(w))
    if na == 0:
        return ip_err("need at least one observation angle")
    if margin == 0 or margin >= nx // 2 or margin >= ny // 2:
        return ip_err(f"NF2FF box margin must be in 1..min(nx, ny)/2 for a {nx}x{ny} grid, got {margin}")
    if not fd_pos(dx):
        return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
    if f53 is None or not f53[0] > 0:
        return ip_err(f"NF2FF frequency must be finite and positive, got {rust_display(freq)}")
    k53 = ux_div(ux_mul(ux(w), f53), ux(K[0]))
    for name, acc in (("ez", ez), ("hx", hx), ("hy", hy)):
        if nx * ny >= 1 << 64 or acc["n"] < nx * ny:
            return ip_err(f"NF2FF field `{name}` has {acc['n']} samples, need {nx}x{ny}")
    if not math.isfinite(ez["dt"]):
        return ip_err(f"accumulator dt must be finite, got {rust_display(ez['dt'])}")
    harg = ux_mul(ux_mul(om, ux(0.5)), ux(ez["dt"]))
    rc, rs = fs_cos53(harg), fs_sin53(harg)
    fields = []
    for key, ia, ib, ie, _s, _h in nf_contour(nx, ny, margin):
        h = hx if key == "hx" else hy
        fields += [h["re"][ia], h["im"][ia], h["re"][ib], h["im"][ib], ez["re"][ie], ez["im"][ie]]
    if not all(math.isfinite(v) for v in fields):
        pattern, angles = nf_core(ez, hx, hy, (ux_fin(rc), ux_fin(rs)), nx, ny, dx, ux_fin(k53), margin, na, P)
    else:
        pattern, angles = nf_core18(ez, hx, hy, (nh_back(rc), nh_back(rs)), nx, ny, dx, nh_back(k53), margin, na)
    return fu_seq_toks(pattern) + fu_seq_toks(angles)


PART_1D = ("NonUniformGrid::", "CwAccumulator::", "fdtd::fourth_order_derivative", "fdtd::find_eigenmodes",
           "fdtd::nf2ff_2d_phasor")


def fd_injects(fn, ins_raw) -> bool:
    """1 when a row takes an exp or a sine: a pulse; a TF/SF drive; an Fdtd1d `run` with a cell (Rust computes the sine
    even outside the grid) or a Gaussian drive."""
    if fn.startswith("fdtd::"):
        return True
    toks = [parse_tok(x) for x in ins_raw.split(" ")]
    if fn.startswith("TfsfSource::"):
        return any(op[0] == 2 and op[1] > 0 for op in tf_ops(toks[4:]))
    return any(op[0] in (5, 6) and op[1] > 0 and (op[0] == 6 or op[2] is not None) for op in fd_ops(toks[2:]))


def fd_pulse(name, v, P):
    """fdtd.rs's pulses on the primitives P: 0.0 for τ = 0 or NaN."""
    t, t0, tau = v[0], v[1], v[2]
    if tau == 0.0 or math.isnan(tau):
        return 0.0
    arg = fdiv(t - t0, tau)
    if name == "gaussian_pulse":
        return P["exp"]((-arg) * arg)
    if name == "ricker_wavelet":
        a2 = arg * arg
        return (1.0 - 2.0 * a2) * P["exp"](-a2)
    if name == "differentiated_gaussian":
        return fdiv(-2.0 * arg, tau) * P["exp"]((-arg) * arg)
    if name == "modulated_gaussian_pulse":
        return P["exp"]((-arg) * arg) * P["sin"](2.0 * math.pi * v[3] * (t - t0))
    raise ValueError(f"no pulse {name}")


FS_PULSES = ("fdtd::gaussian_pulse", "fdtd::ricker_wavelet", "fdtd::differentiated_gaussian",
             "fdtd::modulated_gaussian_pulse")
FS_DMIN = 2.0 ** -1022
FS_EXP_FAR = Fraction(2) ** 47                      # from it e^x is the port's far stand-in


def fs_normal(x) -> bool:
    return x == 0.0 or (math.isfinite(x) and abs(x) >= FS_DMIN)


def fs_exp53(x):
    """e^x to 53 bits for a 53-bit exact x (a ux pair), as the port's _bj_fs_exp_ux: ("v", s, e) with e^x = s·2^e (kept
    split: past |x| = 2300 a Fraction of 2^e would take trillions of bits), or ("far", negative) for |x| ≥ 2^47."""
    v = x[0]
    if v == 0 or abs(v) < Fraction(2) ** -300:
        return "v", Fraction(1), 0
    if abs(v) >= FS_EXP_FAR:
        return "far", v < 0
    es, ee = mpfr_ref.wide_split("exp", v)
    return "v", Fraction(es), ee


def fs_times(a, g) -> float:
    """RN(a·g) once for a ux pair a and fs_exp53's g: ±0 or ±∞ by the product's sign where its binade lies past ∓1200
    (or g is the far stand-in), without building the power of two."""
    if a[0] == 0:
        return -0.0 if a[1] else 0.0
    neg = a[0] < 0
    if g[0] == "far":
        if g[1]:
            return -0.0 if neg else 0.0
        return -math.inf if neg else math.inf
    _k, gs, ge = g
    lb = binade(a[0]) + ge
    if lb < -1200:
        return -0.0 if neg else 0.0
    if lb > 1200:
        return -math.inf if neg else math.inf
    return rn_frac(a[0] * gs * Fraction(2) ** ge)


def fs_sin53(ph):
    """sin of a 53-bit exact angle to 53 bits, as _bj_vx_sin53: the angle itself below 2^-1022, the double's correctly
    rounded sine in range, MPFR's widest range past DBL_MAX."""
    v = ph[0]
    if v == 0:
        return ph
    if abs(v) < Fraction(FS_DMIN):
        return ph
    if abs(v) < Fraction(2) ** 1024:
        return ux(MPFR_P["sin"](float(v)))
    ss, se = mpfr_ref.wide_split("sin", v)
    s = Fraction(ss) * Fraction(2) ** se
    return s, s < 0


def fs_cos53(ph):
    """cos of a 53-bit exact angle to 53 bits, as _bj_vx_cos53: 1 below 2^-1022 (and at 0), the double's correctly
    rounded cosine in range, MPFR's widest range past DBL_MAX."""
    v = ph[0]
    if v == 0 or abs(v) < Fraction(FS_DMIN):
        return Fraction(1), False
    if abs(v) < Fraction(2) ** 1024:
        return ux(MPFR_P["cos"](float(v)))
    cs, ce = mpfr_ref.wide_split("cos", v)
    c = Fraction(cs) * Fraction(2) ** ce
    return c, c < 0


def fd_pulse_port(name, v):
    """The port's pulses (ADR 0002 row 18, M5 part 2d-1): Rust's chain on correctly rounded primitives, but where an
    intermediate leaves the normal range for finite arguments, the chain with an unbounded exponent, e^x to 53 bits on
    MPFR's widest range (zero past 2^47), the sine past DBL_MAX by MPFR, and the last step rounded once."""
    P = MPFR_P
    rust = fd_pulse(name, v, P)
    t, t0, tau = v[0], v[1], v[2]
    if tau == 0.0 or math.isnan(tau) or not all(math.isfinite(x) for x in v):
        return rust
    d = t - t0
    arg = fdiv(d, tau)
    a_ux = ux_div(ux_sub(ux(t), ux(t0)), ux(tau))
    if name == "gaussian_pulse":
        if not math.isinf(d):                       # its other edges give Rust's value (the port's comment)
            return rust
        x = ux_mul(ux_neg(a_ux), a_ux)
        if x[0] == 0:
            return 1.0
        if abs(x[0]) >= 2048:
            return 0.0
        return P["exp"](float(x[0]))
    if name == "ricker_wavelet":
        a2 = arg * arg
        if all(fs_normal(z) for z in (d, arg, a2, P["exp"](-a2))):
            return rust
        a2u = ux_mul(a_ux, a_ux)
        c = ux_sub(ux(1.0), (2 * a2u[0], a2u[1]))
        return fs_times(c, fs_exp53(ux_neg(a2u)))
    if name == "differentiated_gaussian":
        q = fdiv(-2.0 * arg, tau)
        if all(fs_normal(z) for z in (d, arg, q, P["exp"]((-arg) * arg))):
            return rust
        m = ux_neg((2 * a_ux[0], a_ux[1]))
        qu = ux_div(m, ux(tau))
        return fs_times(qu, fs_exp53(ux_mul(ux_neg(a_ux), a_ux)))
    if name == "modulated_gaussian_pulse":
        wf = 2.0 * math.pi * v[3]
        ph = wf * d
        if all(fs_normal(z) for z in (d, arg, P["exp"]((-arg) * arg), wf, ph)):
            return rust
        g = fs_exp53(ux_mul(ux_neg(a_ux), a_ux))
        phu = ux_mul(ux_mul(ux(2.0 * math.pi), ux(v[3])), ux_sub(ux(t), ux(t0)))
        s = fs_sin53(phu)
        return fs_times(s, g)
    raise ValueError(f"no pulse {name}")


class Tf:
    """fdtd.rs's `TfsfSource`, transcribed from already-validated arguments (its `build`)."""

    def __init__(self, nx, bx, dx, dt, K, port=frozenset()):
        c, eps0, mu0 = K
        self.n, self.bx, self.r18 = nx, bx, "18" in port
        self.ec, self.hc = fdiv(dt, eps0 * dx), fdiv(dt, mu0 * dx)
        if "13" in port:                            # ADR 0002 row 13 (M5 part 2b): rounded once
            self.ec, self.hc = rn_mono([dt], [eps0, dx]), rn_mono([dt], [mu0, dx])
        s = fdiv(c * dt, dx)
        self.abc = fdiv(s - 1.0, s + 1.0)
        if "40" in port:                            # ADR 0002 row 40 (M5 part 2a-1b): rounded once
            F = Fraction
            num, den = F(c) * F(dt) - F(dx), F(c) * F(dt) + F(dx)
            self.abc = 0.0 if num == 0 else rn_frac(num / den)
        self.sc = min(max(bx // 4, 1), nx - 2)
        self.e, self.h = [0.0] * nx, [0.0] * nx

    def copy(self):
        o = Tf.__new__(Tf)
        o.__dict__.update({k: (list(v) if isinstance(v, list) else v) for k, v in self.__dict__.items()})
        return o

    def step(self, v):
        n, e, h = self.n, self.e, self.h
        e_left, e_right = e[1], e[n - 2]
        sc = min(max(self.sc, 1), n - 2)
        if self.r18:                                # ADR 0002 row 18 (M5 part 2d-3): each cell at its range edge
            for i in range(n - 1):
                h[i] = fd_cell18(h[i], self.hc, e[i + 1], e[i])
            e[sc] = e[sc] + v
            for i in range(1, n - 1):
                e[i] = fd_cell18(e[i], self.ec, h[i], h[i - 1])
            e[0] = fd_cell18(e_left, self.abc, e[1], e[0])
            e[n - 1] = fd_cell18(e_right, self.abc, e[n - 2], e[n - 1])
            return
        for i in range(n - 1):
            h[i] = h[i] + self.hc * (e[i + 1] - e[i])
        e[sc] = e[sc] + v
        for i in range(1, n - 1):
            e[i] = e[i] + self.ec * (h[i] - h[i - 1])
        e[0] = e_left + self.abc * (e[1] - e[0])
        e[n - 1] = e_right + self.abc * (e[n - 2] - e[n - 1])

    def incident_e(self):
        return self.e[self.bx] if self.bx < self.n else 0.0

    def incident_h(self):
        return self.h[self.bx - 1] if 0 < self.bx and self.bx - 1 < self.n else 0.0

    def state(self):
        n = self.n
        out = [("i", n), ("i", self.bx), ("i", self.sc), ("f", self.incident_e()), ("f", self.incident_h()),
               ("f", self.ec), ("f", self.hc), ("f", self.abc), ("i", fd_digest(self.e)), ("i", fd_digest(self.h))]
        probes = (0, 1, n // 2, n - 2, n - 1)
        out += [("f", self.e[p]) for p in probes] + [("f", self.h[p]) for p in probes]
        return [(k, v - (1 << 64) if k == "i" and v >= 1 << 63 else v) for k, v in out]


def tf_check(nx, bx, dx, dt, K, exact=False):
    """`TfsfSource::try_new`'s refusal of its arguments, as tokens, or None; exact=True for the port's Courant test
    c·dt ≤ dx·(1 + 10⁻¹²) on the decimal 10⁻¹² (ADR 0002 row 17, M5 part 2c)."""
    c = K[0]
    if nx < 3:
        return [("E", "InsufficientResolution"),
                ("s", f"grid resolution too coarse: {nx} cells for domain size {rust_display(float(nx) * dx)}")]
    if bx == 0 or bx >= nx:
        return ip_err(f"TFSF boundary_x must be in 1..{nx}, got {bx}")
    if not fd_pos(dx):
        return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
    over = fd_pos(dt) and (Fraction(c) * Fraction(dt) * 10 ** 12 > (10 ** 12 + 1) * Fraction(dx) if exact
                            else c * dt > dx * (1.0 + 1e-12))
    if not fd_pos(dt) or over:
        return ip_err(f"dt must be in (0, dx/c] = (0, {rust_display(dx / c)}], got {rust_display(dt)}")
    return None


def tf_sanitize(nx, bx, dx, dt, K):
    """`TfsfSource::new`'s clamping (Rust 1.2.0; the port refuses these inputs instead, ADR 0002 row 3)."""
    c = K[0]
    nx = max(nx, 3)
    bx = min(max(bx, 1), nx - 1)
    pd, pt = fd_pos(dx), fd_pos(dt)
    if pd and pt and c * dt <= dx * (1.0 + 1e-12):
        return nx, bx, dx, dt
    if pd:
        return nx, bx, dx, dx / c
    if pt:
        return nx, bx, c * dt, dt
    return nx, bx, 1.0, 1.0 / c


def tf_ops(toks):
    """A TF/SF script's operations from its input tokens (after the constructor's four)."""
    ops, k = [], 0
    while k < len(toks):
        code = toks[k][1]
        if code == 1:
            ops.append((1, toks[k + 1][1]))
            k += 2
        elif code == 2:
            ops.append((2, toks[k + 1][1] & FD_U64, toks[k + 2][1] & FD_U64, toks[k + 3][1], toks[k + 4][1],
                        toks[k + 5][1]))
            k += 6
        elif code in (3, 4):
            ops.append((code, toks[k + 1][1] & FD_U64))
            k += 2
        else:
            raise ValueError(f"unknown TF/SF opcode {code}")
    return ops


def tf_apply(src, op, P):
    if op[0] == 1:
        src.step(op[1])
    elif op[0] == 2:
        _code, k, s0, dt, t0, tau = op
        for j in range(k):
            v = (float(s0 + j) * dt, t0, tau)
            src.step(fd_pulse_port("gaussian_pulse", v) if src.r18 else fd_pulse("gaussian_pulse", v, P))
    elif op[0] == 3:
        src.bx = op[1]
    else:
        src.sc = op[1]


def validate_fdtd(root: Path, path: Path) -> list:
    """fdtd.rs transcribed (Fd1 and the scripts' replay) on glibc's primitives, against every row."""
    header, _rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    fs = FdScripts(root, GLIBC_P)
    for n, (fn, _cls, ins, outs, _v) in enumerate(sc_lines(path), 1):
        if fn.startswith(("LossyMaterial::", "DrudeMaterial::", "LorentzMaterial::", "DebyeMaterial::",
                          "fdtd::subpixel")):
            want = fm_eval(fn, _v, fs.eps0)
        elif fn.startswith(PART_1D):
            want = fu_eval(fn, ins, GLIBC_P, fs.K, fs.c12)
        elif fn.startswith(("Fdtd1d::", "TfsfSource::", "fdtd::")):
            want = fs.eval(fn, ins)
        else:
            want = None
        if want is None:
            errs.append(f"fdtd row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            errs.append(f"fdtd row {n}: {fn}({ins[:200]}) -> {wire(want)[:300]}, oracle {outs[:300]}")
    return errs


def fdtd_corrections(root: Path, path: Path):
    """The fdtd rows whose state changes when `run`'s sine is correctly rounded (MPFR)."""
    def fixes(_rows):
        out = []
        fs = FdScripts(root, MPFR_P)
        fsp = FdScripts(root, MPFR_P, port=FD_PORT)
        for fn, _cls, ins, outs, _v in sc_lines(path):
            if fn.startswith(("NonUniformGrid::graded", "CwAccumulator::", "fdtd::find_eigenmodes",
                              "fdtd::nf2ff_2d_phasor")):
                want = fu_eval(fn, ins, MPFR_P, fs.K, fs.c12)
                if fn == "NonUniformGrid::graded" and not toks_same(fu_port18(fn, ins, fs.K, fs.c12), want):
                    continue                                # ADR 0002 rows 42 and 18's: fdtd.adr.tsv maps it
                if fn.startswith("CwAccumulator::") and not toks_same(*fu_cw_port(fn, ins)):
                    continue                                # ADR 0002 row 18's: fdtd.adr.tsv maps it
                if fn == "fdtd::find_eigenmodes" and not toks_same(*fu_eigen_port(ins)):
                    continue                                # ADR 0002 row 18's: fdtd.adr.tsv maps it
                if fn == "fdtd::nf2ff_2d_phasor":
                    pw, _w17, pb = fu_nf2ff_port(fn, ins, fs.K, fs.c12)
                    if not toks_same(pw, pb):
                        continue                            # ADR 0002 rows 17 and 18's: fdtd.adr.tsv maps it
                old = wave_toks([parse_tok(x) for x in outs.split(" ")])
                if not toks_same(want, old):
                    out.append((fn, ins, wire(want), f"oracle {outs[:120]}; correctly rounded primitives give "
                                                     f"{wire(want)[:60]}"))
                continue
            if not fn.startswith(("Fdtd1d::", "TfsfSource::", "fdtd::")) or fn.startswith(("fdtd::subpixel",
                                                                                            "fdtd::fourth")):
                continue                                    # + − × ÷ only: no primitive to correct
            if fn == "TfsfSource::new" and fs.tf_eval(fn, ins, True) != fs.tf_eval(fn, ins):
                continue                                    # ADR 0002 row 3's: fdtd.adr.tsv maps it
            want = fs.eval(fn, ins)
            if fn.startswith(("Fdtd1d::", "TfsfSource::")) and not toks_same(fsp.eval(fn, ins), want):
                continue                                    # ADR 0002 rows 13, 17, 18 and 40's: fdtd.adr.tsv maps it
            if fn in FS_PULSES:
                pv = [("f", fd_pulse_port(fn[6:], _v))]
                if not toks_same(pv, [("f", fd_pulse(fn[6:], _v, MPFR_P))]):
                    continue                                # ADR 0002 row 18's: fdtd.adr.tsv maps it
            if not fd_injects(fn, ins):
                continue
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if toks_same(want, old):
                continue
            note = "correctly rounded primitives give" if fn.startswith("fdtd::") else "a correctly rounded exp or sin gives"
            out.append((fn, ins, wire(want), f"oracle {outs[:120]}; {note} {wire(want)[:60]}"))
        return out
    return fixes


# ADR 0002 row 40 (M5 part 2a-1a, the user's answer of 2026-11-15): the media's coefficients rounded once from their
# exact values, each a ratio of sums of products of the inputs and ε₀; an output keeps Rust's chain where an operand
# it reads isn't finite or Rust's formula divides by an exact zero. An exact zero takes IEEE's signs (a one-product
# numerator's factors', a cancelled sum +0, then the denominator's).
FM40 = ("LossyMaterial::update_coefficients", "DrudeMaterial::ade_coefficients", "LorentzMaterial::ade_coefficients",
        "DebyeMaterial::ade_coefficients")


# ADR 0002 row 41 (M5 part 2a-2, the user's answer of 2026-11-15): the subpixel means rounded once from their exact
# values (positive, so never a zero to sign); errors and the perpendicular mean's NaNs as Rust's.
FM41 = ("fdtd::subpixel_permittivity_parallel", "fdtd::subpixel_permittivity_perpendicular",
        "fdtd::subpixel_permittivity_perpendicular_checked")


def fm_port41(fn, v, EPS0):
    """The port's outputs of a subpixel row (row 41), as tokens."""
    out = fm_eval(fn, v, EPS0)
    e1, e2, f = v
    if fn == "fdtd::subpixel_permittivity_parallel":
        if out[0][0] != "f":
            return out
        F = Fraction
        return [("f", rn_frac((1 - F(f)) * F(e1) + F(f) * F(e2)))]
    if not (fd_pos(e1) and fd_pos(e2)) or out[0][0] != "f":
        return out
    ff = 0.0 if math.isnan(f) else (0.0 if f < 0.0 else (1.0 if f > 1.0 else f))
    F = Fraction
    return [("f", rn_frac(F(e1) * F(e2) / ((1 - F(ff)) * F(e2) + F(ff) * F(e1))))]


def fu_graded_port(fn, ins, K, c12):
    """The port's `graded` (ADR 0002 row 42, M5 part 2a-3): on correctly rounded primitives, no cell past d_max and the
    last cell exactly d_max. Returns (the port's tokens, Rust's on those primitives); fu_port18 adds row 18."""
    base = fu_eval(fn, ins, MPFR_P, K, c12)
    if base[0][0] != "v":
        return base, base
    d_min, d_max = parse_tok(ins.split(" ")[1])[1], parse_tok(ins.split(" ")[2])[1]
    up = d_max > d_min
    cells = [min(x, d_max) if up else (d_max if x < d_max else x) for _k, x in base[1:-1]]
    return base[:1] + [("f", x) for x in cells] + [("f", d_max)], base


def fu_port18(fn, ins, K, c12):
    """`graded`, `extents` and the fourth-order derivative as the port computes them (ADR 0002 row 18, M5 part 2d-5:
    their range edges with an unbounded exponent; `graded` with row 42's rule too), on correctly rounded primitives."""
    FU18["on"] = True
    try:
        return fu_eval(fn, ins, MPFR_P, K, c12)
    finally:
        FU18["on"] = False


def fu_eigen_port(ins):
    """The port's `find_eigenmodes` (ADR 0002 row 18, M5 part 2d-4b) on correctly rounded primitives. Returns (the
    port's tokens, Rust's on those primitives)."""
    toks = [parse_tok(x) for x in ins.split(" ")]
    return fu_eigen(toks, MPFR_P, FD_PORT), fu_eigen(toks, MPFR_P)


def fu_cw_port(fn, ins):
    """The port's CW accumulator script (ADR 0002 row 18, M5 part 2d-4a) on correctly rounded primitives. Returns (the
    port's tokens, Rust's on those primitives)."""
    toks = [parse_tok(x) for x in ins.split(" ")]
    return fu_cw(fn, toks, MPFR_P, FD_PORT), fu_cw(fn, toks, MPFR_P)


def fu_courant_port(fn, ins, K, c12):
    """The port's `try_courant_dt` and `courant_dt` (ADR 0002 row 13, M5 part 2b): d/(2√3·c) rounded once, √3 as the
    double. Returns (the port's tokens, Rust's on correctly rounded primitives)."""
    base = fu_eval(fn, ins, MPFR_P, K, c12)
    dx, dy, dz, _k = fu_grid([parse_tok(x) for x in ins.split(" ")])
    if fu_validate(dx, dy, dz) is not None:
        return base, base
    return [("f", rn_mono([fu_min_spacing(dx, dy, dz)], [2.0 * math.sqrt(3.0), K[0]]))], base


def fm_rat(num, den, zneg=None):
    """RN(num/den) for exact rationals, or None for a zero den; an exact zero signed by zneg (None: a cancelled sum,
    +0) xor the den's sign."""
    if den == 0:
        return None
    if num == 0:
        return -0.0 if bool(zneg) ^ (den < 0) else 0.0
    return rn_frac(num / den)


def fm_port(fn, v, EPS0):
    """The port's outputs of a media-coefficient row (row 40), as tokens."""
    out = [x for _k, x in fm_eval(fn, v, EPS0)]
    fin = lambda *xs: all(math.isfinite(x) for x in xs)  # noqa: E731
    neg = lambda x: math.copysign(1.0, x) < 0  # noqa: E731
    E = Fraction(EPS0)
    X = [Fraction(x) if math.isfinite(x) else None for x in v]

    def put(k, ok, val):
        if ok:
            r = val()
            if r is not None:
                out[k] = r
    if fn == "LossyMaterial::update_coefficients":
        a, b, c, d = v
        A, B, C, D = X
        ok = fin(a, b, c) and a != 0
        put(0, ok, lambda: fm_rat(2 * E * A - B * C, 2 * E * A + B * C))
        put(1, ok and fin(d) and d != 0, lambda: fm_rat(2 * C, 2 * E * A * D + B * C * D, neg(c)))
    elif fn == "DrudeMaterial::ade_coefficients":
        a, b, c, d = v
        A, B, C, D = X
        put(0, fin(c, d), lambda: fm_rat(2 - C * D, 2 + C * D))
        put(1, fin(b, c, d), lambda: fm_rat(E * B * B * D, 2 + C * D, neg(d)))
        put(2, fin(a, d), lambda: fm_rat(D, E * A, neg(d)))
    elif fn == "LorentzMaterial::ade_coefficients":
        _a, b, c, d, e = v
        _A, B, C, D, Et = X
        put(0, fin(c, d, e), lambda: fm_rat(4 - 2 * C * C * Et * Et, 2 + D * Et))
        put(1, fin(d, e), lambda: fm_rat(D * Et - 2, 2 + D * Et))
        put(2, fin(b, c, d, e), lambda: fm_rat(2 * E * B * C * C * Et * Et, 2 + D * Et, neg(b)))
    elif fn == "DebyeMaterial::ade_coefficients":
        a, b, c, d = v
        A, B, C, D = X
        ok = fin(c, d) and d != 0
        put(0, ok, lambda: fm_rat(2 * C - D, 2 * C + D))
        put(1, ok and fin(a, b), lambda: fm_rat(E * B * D - E * A * D, 2 * C + D))
    return [("f", x) for x in out]


def fdtd_adr_rows(root: Path, path: Path) -> list:
    """ADR 0002 row 3: each `TfsfSource::new` row whose arguments Rust clamped, mapped to try_new's refusal. Row 40:
    each media-coefficient row whose outputs rounding once changes, and each 1D or TF/SF script whose state the port's
    Mur coefficients change (on correctly rounded primitives, as the port runs)."""
    fs = FdScripts(root, GLIBC_P)
    fsb = FdScripts(root, MPFR_P)
    fs40 = FdScripts(root, MPFR_P, port=frozenset({"40"}))
    fs13 = FdScripts(root, MPFR_P, port=frozenset({"40", "13"}))
    fs17 = FdScripts(root, MPFR_P, port=frozenset({"40", "13", "17"}))
    fsp = FdScripts(root, MPFR_P, port=FD_PORT)
    out = []
    eps0 = golden_consts(root)["field::EPSILON_0"]
    for fn, _cls, ins, outs, v in sc_lines(path):
        if fn in FM40:
            want = fm_port(fn, v, eps0)
            if not toks_same(want, [parse_tok(x) for x in outs.split(" ")]):
                out.append((fn, ins, wire(want), "40", f"oracle {outs}; ADR 0002 row 40: rounded once"))
            continue
        if fn == "fdtd::nf2ff_2d_phasor":
            want, want17, base = fu_nf2ff_port(fn, ins, fs.K, fs.c12)
            if not toks_same(want, base) and not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                note = "row 17: the agreement exact" if toks_same(want, want17) else "row 18: the range edge"
                out.append((fn, ins, wire(want), note[4:6], f"oracle {outs[:120]}; ADR 0002 {note}"))
            continue
        if fn in ("NonUniformGrid::try_courant_dt", "NonUniformGrid::courant_dt"):
            want, base = fu_courant_port(fn, ins, fs.K, fs.c12)
            if not toks_same(want, base) and not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                out.append((fn, ins, wire(want), "13", f"oracle {outs[:120]}; ADR 0002 row 13: rounded once"))
            continue
        if fn == "NonUniformGrid::graded":
            want42, base = fu_graded_port(fn, ins, fs.K, fs.c12)
            want = fu_port18(fn, ins, fs.K, fs.c12)
            if not toks_same(want, base) and not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                if toks_same(want, want42):
                    out.append((fn, ins, wire(want), "42", f"oracle {outs[:120]}; ADR 0002 row 42: the last cell d_max"))
                else:
                    out.append((fn, ins, wire(want), "18", f"oracle {outs[:120]}; ADR 0002 row 18: the range edge"))
            continue
        if fn in ("NonUniformGrid::extents", "fdtd::fourth_order_derivative"):
            want, base = fu_port18(fn, ins, fs.K, fs.c12), fu_eval(fn, ins, MPFR_P, fs.K, fs.c12)
            if not toks_same(want, base) and not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                out.append((fn, ins, wire(want), "18", f"oracle {outs[:120]}; ADR 0002 row 18: the range edge"))
            continue
        if fn.startswith("CwAccumulator::"):
            want, base = fu_cw_port(fn, ins)
            if not toks_same(want, base) and not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                out.append((fn, ins, wire(want), "18", f"oracle {outs[:120]}; ADR 0002 row 18: the range edge"))
            continue
        if fn == "fdtd::find_eigenmodes":
            want, base = fu_eigen_port(ins)
            if not toks_same(want, base) and not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                out.append((fn, ins, wire(want), "18", f"oracle {outs[:120]}; ADR 0002 row 18: the range edge"))
            continue
        if fn in FM41:
            want = fm_port41(fn, v, eps0)
            if not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                out.append((fn, ins, wire(want), "41", f"oracle {outs[:120]}; ADR 0002 row 41: rounded once"))
            continue
        if fn in FS_PULSES:
            want, base = [("f", fd_pulse_port(fn[6:], v))], [("f", fd_pulse(fn[6:], v, MPFR_P))]
            if not toks_same(want, base) and not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
                out.append((fn, ins, wire(want), "18", f"oracle {outs[:120]}; ADR 0002 row 18: the range edge"))
            continue
        if not fn.startswith(("Fdtd1d::", "TfsfSource::")):
            continue
        if fn == "TfsfSource::new":
            toks = [parse_tok(x) for x in ins.split(" ")[:4]]
            bad = tf_check(toks[0][1] & FD_U64, toks[1][1] & FD_U64, toks[2][1], toks[3][1], fs.K)
            if bad is not None:
                out.append((fn, ins, wire(bad), "3", f"oracle {outs[:120]}; ADR 0002 row 3: refused as try_new"))
                continue
        want, base = fsp.eval(fn, ins), fsb.eval(fn, ins)
        if toks_same(want, base) or toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            continue
        if toks_same(want, fs40.eval(fn, ins)):
            out.append((fn, ins, wire(want), "40", f"oracle {outs[:120]}; ADR 0002 row 40: the Mur coefficient"))
        elif toks_same(want, fs13.eval(fn, ins)):
            out.append((fn, ins, wire(want), "13", f"oracle {outs[:120]}; ADR 0002 row 13: the update coefficients "
                                                   "rounded once (and row 40's Mur coefficient)"))
        elif toks_same(want, fs17.eval(fn, ins)):
            out.append((fn, ins, wire(want), "17", f"oracle {outs[:120]}; ADR 0002 row 17: the Courant test exact"))
        else:
            out.append((fn, ins, wire(want), "18", f"oracle {outs[:120]}; ADR 0002 row 18: the range edge"))
    if FD_MUR_SEEN:
        worst = max(FD_MUR_SEEN.values())
        print(f"     fdtd: the 1D Mur coefficient's cancellation-free form (ADR 0002 row 40) on {len(FD_MUR_SEEN)} "
              f"argument sets, within {worst:.2f} ulp of the exact coefficient")
        if worst > FD_MUR_ULPS:
            raise SystemExit(f"fdtd: the 1D Mur coefficient's cancellation-free form is {worst:.2f} ulp off")
    return out


# ── fdtd_2d3d (M6): fdtd.rs's 2D and 3D grids and their CPML ──────────────────────────────────────────────────────
# M6 part 1a: the CPML layer's grading and profiles, transcribed from 1.2.0:src/fdtd.rs in its order of operations
# on IEEE doubles (Python's floats), the powf and exp from the primitives P: glibc's reproduce the oracle, MPFR's give
# the corrected oracle the port matches (`fdtd_2d3d.cr.tsv`).

def fd2_i(x: int):
    """A usize as the golden's signed integer token."""
    return ("i", x - (1 << 64) if x >= 1 << 63 else x)


def cpml_params_err(t, m, sr, km, am):
    """`CpmlParams::validate`: the error tokens, or None."""
    if t == 0:
        return ip_err("CPML thickness must be at least 1 cell")
    if not (m >= 1.0 and math.isfinite(m)):
        return ip_err(f"CPML grading order must be finite and ≥ 1, got {rust_display(m)}")
    if not (sr > 0.0 and math.isfinite(sr)):
        return ip_err(f"CPML sigma_ratio must be finite and > 0, got {rust_display(sr)}")
    if not (km >= 1.0 and math.isfinite(km)):
        return ip_err(f"CPML kappa_max must be finite and ≥ 1, got {rust_display(km)}")
    if not (am >= 0.0 and math.isfinite(am)):
        return ip_err(f"CPML alpha_max must be finite and ≥ 0, got {rust_display(am)}")
    return None


def cpml_layer_toks(t, m, sigma_max, km, am, profiles):
    out = [fd2_i(t), ("f", m), ("f", sigma_max), ("f", km), ("f", am)]
    for prof in profiles:
        out += fu_seq_toks(prof)
    return out


def cpml_with_params(t, m, sr, km, am, dx, dt, P, C, port=frozenset()):
    """`Cpml::with_params` on the primitives P and the constants C: the layer's tokens or the error's."""
    r = cpml_profiles(t, m, sr, km, am, dx, dt, P, C, port)
    if r[0] is not None:
        return r[0]
    _e, sigma_max, node, half = r
    return cpml_layer_toks(t, m, sigma_max, km, am, node + half)


# M6 part 4b (ADR 0002 rows 40 and 18): the port's profile. Under "40" c takes b − 1 as expm1(x) and 1/κ − 1 is
# rounded once from −(κ_max − 1)·g/(1 + (κ_max − 1)·g); under "18" σ_max and every layer run the chain with an
# unbounded exponent (each operation to 53 bits on Fractions, the grade by MPFR at its widest range), the outputs
# rounded once: Rust's chain itself wherever every operation stays normal, so the model needn't detect the edge.

CPML_G_FLOOR = Fraction(1, 1 << 5000)  # a grade below it rounds every output as any smaller one does (port-parity §126)


def cpml_km1(km, g):
    """1/κ − 1 rounded once from −(κ_max − 1)·g/(1 + (κ_max − 1)·g), g the grade as a Fraction; +0 for κ_max = 1 or a
    zero grade (the cancelled sum)."""
    if km == 1.0 or g == 0:
        return 0.0
    d = (Fraction(km) - 1) * g
    return rn_frac(-d / (1 + d))


def cpml_grade53(rho, m):
    """ρ^m to 53 bits with an unbounded exponent (MPFR's widest range) as a Fraction, CPML_G_FLOOR below it."""
    r = mpfr_ref.wide_split("pow", rho, m)
    if isinstance(r, float):
        return Fraction(r) if r > 0 else CPML_G_FLOOR
    if r[1] < -5000:
        return CPML_G_FLOOR
    return Fraction(r[0]) * Fraction(2) ** r[1]


def cpml_exp53(X, P):
    """(b, expm1) for the 53-bit exponent X ≤ 0: b = e^X rounded once into binary64, expm1(X) to 53 bits (a Fraction):
    the correctly rounded functions of the double X where it is normal (expm1 MPFR's, as the port's), MPFR at its widest
    range elsewhere."""
    if X != 0 and Fraction(2) ** -1022 <= abs(X) <= Fraction(sys.float_info.max):
        return P["exp"](float(X)), Fraction(mpfr_ref.expm1(float(X)))
    if X == 0:
        return 1.0, Fraction(0)
    eb = mpfr_ref.wide_split("exp", X)
    b = eb if isinstance(eb, float) else rn_frac(Fraction(eb[0]) * Fraction(2) ** eb[1])
    em = mpfr_ref.wide_split("expm1", X)
    return b, (Fraction(em) if isinstance(em, float) else Fraction(em[0]) * Fraction(2) ** em[1])


def cpml_coeffs(rho, m, km, am, sm, dt, P, eps0, port=frozenset()):
    """`cpml_coefficients`: (b, c, 1/κ − 1) at depth ρ, Rust's chain on the primitives P, or the port's (the section
    comment)."""
    grade = P["pow"](rho, m)
    sigma = sm * grade
    kappa = 1.0 + (km - 1.0) * grade
    alpha = am * (1.0 - rho)
    x = fdiv(-(fdiv(sigma, kappa) + alpha) * dt, eps0)
    b = P["exp"](x)
    denom = kappa * (sigma + kappa * alpha)
    if "40" not in port:
        c = fdiv(sigma * (b - 1.0), denom) if sigma > 0.0 and denom > 0.0 else 0.0
        return b, c, fdiv(1.0, kappa) - 1.0
    if "18" not in port or not math.isfinite(sm):
        c = fdiv(sigma * mpfr_ref.expm1(x), denom) if sigma > 0.0 and denom > 0.0 else 0.0
        return b, c, cpml_km1(km, Fraction(grade))
    g = cpml_grade53(rho, m)
    S = rnd53(Fraction(sm) * g)
    K = rnd53(1 + rnd53(Fraction(km - 1.0) * g))
    A = rnd53(Fraction(am) * Fraction(1.0 - rho))
    X = rnd53(rnd53(-rnd53(rnd53(S / K) + A) * Fraction(dt)) / Fraction(eps0))
    b, EM = cpml_exp53(X, P)
    D = rnd53(K * rnd53(S + rnd53(K * A)))
    c = rn_frac(rnd53(S * EM) / D) if S > 0 and D > 0 else 0.0
    return b, c, cpml_km1(km, g)


def cpml_profiles(t, m, sr, km, am, dx, dt, P, C, port=frozenset()):
    """`Cpml::with_params`' numbers: (None, σ_max, (b, c, 1/κ − 1) at the nodes, at the half nodes), or (the error's
    tokens, None, None, None); the port's under its ADR 0002 rows `port` (the section comment)."""
    e = cpml_params_err(t, m, sr, km, am)
    if e:
        return e, None, None, None
    if not (dx > 0.0 and math.isfinite(dx)):
        return ip_err(f"CPML dx must be finite and positive, got {rust_display(dx)}"), None, None, None
    if not (dt > 0.0 and math.isfinite(dt)):
        return ip_err(f"CPML dt must be finite and positive, got {rust_display(dt)}"), None, None, None
    eta0 = C["field::MU_0"] * C["field::SPEED_OF_LIGHT"]
    eps0 = C["field::EPSILON_0"]
    sigma_max = fdiv(sr * 0.8 * (m + 1.0), eta0 * dx)
    if "18" in port:                                # its chain with an unbounded exponent, rounded once
        sigma_max = rn_frac(rnd53(rnd53(Fraction(sr) * Fraction(0.8)) * Fraction(m + 1.0))
                            / rnd53(Fraction(eta0) * Fraction(dx)))
    if t * 8 > (1 << 63) - 1:                      # try_reserve_exact's capacity overflow
        if "9" in port:                            # the port's Allocation (ADR 0002 row 9, 2.0.1)
            return alloc_err(f"{t} grid values"), None, None, None
        return ip_err(f"cannot allocate {t} grid values"), None, None, None
    tf = float(t)
    node, half = ([], [], []), ([], [], [])
    for off, prof in ((0.0, node), (0.5, half)):
        for l in range(t):
            rho = fdiv((tf - float(l)) - off, tf)
            b, c, km1 = cpml_coeffs(rho, m, km, am, sigma_max, dt, P, eps0, port)
            prof[0].append(b)
            prof[1].append(c)
            prof[2].append(km1)
    vals = [sigma_max] + [x for prof in (node, half) for v in prof for x in v]
    if not all(math.isfinite(x) for x in vals):
        return (ip_err(f"CPML coefficients are not finite for dx = {rust_display(dx)}, dt = {rust_display(dt)}"),
                None, None, None)
    return None, sigma_max, node, half


def cpml_new(t, dx, dt, P, C, port=frozenset()):
    """`Cpml::new`: the classic grading's layer, or the inert one of invalid input. Under ADR 0002 row 3 (2.0.1) the
    port refuses that input with `with_params`'s error instead."""
    r = cpml_with_params(t, 3.0, 1.0, 1.0, 0.0, dx, dt, P, C, port)
    if r[0][0] == "E" and "3" not in port:
        return cpml_layer_toks(t, 3.0, 0.0, 1.0, 0.0, [[]] * 6)
    return r


def fd2_eval(fn, ins_raw, P, C, port=frozenset()):
    """fdtd_2d3d's functions on the primitives P (the port's under its ADR 0002 rows `port`): a row's outputs, or
    None."""
    toks = [parse_tok(x) for x in ins_raw.split(" ")] if ins_raw != "-" else []
    v = [b for _k, b in toks]
    if fn == "CpmlParams::new":
        return [fd2_i(v[0] & FD_U64), ("f", 3.0), ("f", 1.0), ("f", 1.0), ("f", 0.0)]
    if fn == "Cpml::with_params":
        return cpml_with_params(v[0] & FD_U64, v[1], v[2], v[3], v[4], v[5], v[6], P, C, port)
    if fn == "Cpml::new":
        return cpml_new(v[0] & FD_U64, v[1], v[2], P, C, port)
    if fn == "Cpml::attach":
        t, nx, ny = v[0] & FD_U64, v[3] & FD_U64, v[4] & FD_U64
        if "3" in port:                             # the port's layer is BjCpml_new's: refused, or the one Rust built
            r = cpml_with_params(t, 3.0, 1.0, 1.0, 0.0, v[1], v[2], P, C, port)
            if r[0][0] == "E":
                return r
        t2, sx, sy = 2 * t, 2 * t * nx, 2 * t * ny
        if t2 > FD_U64 or sx > FD_U64 or sy > FD_U64 or sx * 8 > (1 << 63) - 1 or sy * 8 > (1 << 63) - 1:
            return [("i", 0)] * 6
        return [fd2_i(nx), fd2_i(ny), ("i", sx), ("i", sx), ("i", sy), ("i", sy)]
    return None


# M6 part 1b-1: `Fdtd2d` without its CPML, transcribed in Rust's order of operations on Python's doubles (each
# row's cells are independent within a phase, so a list comprehension per row is Rust's arithmetic), `run`'s sine from
# the primitives P.
#
# M6 part 4a: the grids (Fd2, Fd3, GpuFdtd2d's Fd2) take the port's ADR 0002 rows as a set, as Fd1: "13" rounds dt, the
# update coefficients and `time()` past 2^53 once, "40" rounds the lossy C_a and C_b once from their exact rationals
# (`fm_port`'s `LossyMaterial` model: Rust's `e_update_coefficients` is that chain). M6 part 4b: the CPML profile they
# attach is the port's too ("40" and "18", `cpml_profiles`).

FD2_PORT = frozenset({"40", "13", "18", "3", "9"})    # the port's ADR 0002 rows in the 2D and 3D models (and the CPML's)


def fd23_setup(sim, dx, root2, port):
    """The grid's dt, C_b and C_h (Rust's, or rounded once under row 13); root2 is Rust's 2√2 or 2√3 as a double."""
    c, eps0, mu0 = sim.K
    sim.port, sim.r13, sim.r40 = port, "13" in port, "40" in port
    sim.dt = rn_mono([dx], [root2, c]) if sim.r13 else fdiv(dx, root2 * c)
    return sim.coeff(eps0, 1.0), sim.coeff(mu0, 1.0)


def fd23_coeff(sim, k0, m):
    """dt/(k₀·dx·m): Rust's (dt/(k₀·dx))/m, or rounded once (row 13) where dt and dx are finite and dx ≠ 0."""
    if sim.r13 and math.isfinite(sim.dt) and math.isfinite(sim.dx) and sim.dx != 0.0:
        return rn_mono([sim.dt], [k0, sim.dx, m])
    return fdiv(fdiv(sim.dt, k0 * sim.dx), m)


def fd23_time(sim):
    """step·dt: Rust's `step as f64 * dt`, or rounded once past 2^53 (row 13) for a finite dt."""
    if sim.r13 and sim.step > 1 << 53 and math.isfinite(sim.dt):
        return rn_frac(Fraction(sim.step) * Fraction(sim.dt))
    return float(sim.step) * sim.dt


def fd23_e_coefficients(sim, eps_r, sigma):
    """`e_update_coefficients`: Rust's chain, the lossy pair rounded once under row 40, the lossless C_b under 13."""
    _c, eps0, _mu0 = sim.K
    if sigma > 0.0:
        if sim.r40:
            ca, cb = fm_port("LossyMaterial::update_coefficients", [eps_r, sigma, sim.dt, sim.dx], eps0)
            return ca[1], cb[1]
        eps = eps_r * eps0
        hl = fdiv(sigma * sim.dt, 2.0 * eps)
        return fdiv(1.0 - hl, 1.0 + hl), fdiv(fdiv(sim.dt, eps * sim.dx), 1.0 + hl)
    return 1.0, sim.coeff(eps0, eps_r)


FS_DMIN2 = 2.2250738585072014e-308


def fd_diff18(d, k, a, b, sub):
    """d ± k·(a − b) as the port's 2D row kernel updates a cell (ADR 0002 row 18, M6 part 4c): Rust's chain wherever its
    product is normal, or 0 from an exact zero (k = 0 or a = b), else the chain on Fractions with an unbounded exponent,
    a − b and the product to 53 bits and the sum rounded once; Rust's chain for a non-finite operand."""
    p = k * (a - b)
    r = d - p if sub else d + p
    if not (math.isfinite(d) and math.isfinite(k) and math.isfinite(a) and math.isfinite(b)):
        return r
    if math.isfinite(p) and (abs(p) >= FS_DMIN2 or (p == 0.0 and (k == 0.0 or a == b))):
        return r
    P = ux_mul(ux(k), ux_sub(ux(a), ux(b)))
    return ux_fin(ux_sub(ux(d), P, r=lambda v: v) if sub else ux_add(ux(d), P, r=lambda v: v))


def fd_curl18(d, k, a1, a0, b1, b0, sub):
    """d ± k·((a1 − a0) − (b1 − b0)) as the port's 2D curl kernel updates a cell (row 18, M6 part 4c): Rust's chain
    wherever its product is normal, or 0 from an exact zero (k = 0 or a zero inner difference, which is then 0
    exactly), else the chain on Fractions, every difference and the product to 53 bits, the sum rounded once."""
    w = (a1 - a0) - (b1 - b0)
    p = k * w
    r = d - p if sub else d + p
    if not all(math.isfinite(x) for x in (d, k, a1, a0, b1, b0)):
        return r
    if math.isfinite(p) and (abs(p) >= FS_DMIN2 or (p == 0.0 and (k == 0.0 or w == 0.0))):
        return r
    W = ux_sub(ux_sub(ux(a1), ux(a0)), ux_sub(ux(b1), ux(b0)))
    P = ux_mul(ux(k), W)
    return ux_fin(ux_sub(ux(d), P, r=lambda v: v) if sub else ux_add(ux(d), P, r=lambda v: v))



def fd_ok18(p, x, y):
    """A product the per-cell rule keeps as Rust's: finite and at least 2^-1022, or 0 from a zero factor."""
    return math.isfinite(p) and (abs(p) >= FS_DMIN2 or (p == 0.0 and (x == 0.0 or y == 0.0)))


def fd_cpml18(f, k, up, dn, p, b, c, km1, sign, sub, r18=True):
    """One CPML cell, Rust's `*psi = b * *psi + c * d; *f += sign * kk * (km1 * d + *psi)` (`-=` for sub), as (f, Ψ).
    With r18 each statement takes the per-cell rule (ADR 0002 row 18, M6 part 4e): Rust's chain wherever d and the sum
    km1·d + Ψ are finite and every product normal or 0 from a zero factor, else the statement on Fractions with an
    unbounded exponent, each operation to 53 bits and its last rounded once; Rust's for a non-finite operand."""
    d = up - dn
    pv = b * p + c * d
    if r18 and all(math.isfinite(v) for v in (b, p, c, up, dn)):
        if not (math.isfinite(d) and fd_ok18(b * p, b, p) and fd_ok18(c * d, c, d)):
            D = ux_sub(ux(up), ux(dn))
            pv = ux_fin(ux_add(ux_mul(ux(b), ux(p)), ux_mul(ux(c), D), r=lambda v: v))
    sk = sign * k
    q = km1 * d
    u = q + pv
    p3 = sk * u
    r = f - p3 if sub else f + p3
    if r18 and all(math.isfinite(v) for v in (f, sk, km1, up, dn, pv)):
        if not (math.isfinite(d) and fd_ok18(q, km1, d) and math.isfinite(u) and fd_ok18(p3, sk, u)):
            D = ux_sub(ux(up), ux(dn))
            P = ux_mul(ux(sk), ux_add(ux_mul(ux(km1), D), ux(pv)))
            r = ux_fin(ux_sub(ux(f), P, r=lambda v: v) if sub else ux_add(ux(f), P, r=lambda v: v))
    return r, pv

class Fd2:
    """An `Fdtd2d`: nx × ny, fields row-major (index y·nx + x)."""

    def __init__(self, nx, ny, dx, mode, K, port=frozenset()):
        self.nx, self.ny, self.dx, self.mode, self.K = nx, ny, dx, mode, K
        n = nx * ny
        ce, ch = fd23_setup(self, dx, 2.0 * math.sqrt(2.0), port)
        self.step = 0
        self.fz, self.fx, self.fy = [0.0] * n, [0.0] * n, [0.0] * n
        self.ce, self.ch = [ce] * n, [ch] * n
        self.eps, self.mu = [1.0] * n, [1.0] * n
        self.ca, self.cond = [], []
        self.cpml = None                                   # (t, node profiles, half profiles, Ψ: fx_y, fz_y, fy_x, fz_x)

    def copy(self):
        o = Fd2.__new__(Fd2)
        o.__dict__ = {k: (list(v) if isinstance(v, list) else v) for k, v in self.__dict__.items()}
        if self.cpml is not None:
            t, node, half, psi = self.cpml
            o.cpml = (t, node, half, [list(p) for p in psi])
        return o

    def enable_cpml(self, t, m, sr, km, am, P, C):
        """`try_enable_cpml_with`: None, or the error's tokens (the boundaries unchanged)."""
        nx, ny = self.nx, self.ny
        need = 2 * t + 3
        if t == 0 or need > FD_U64 or need > min(nx, ny):
            return ip_err(f"CPML thickness {t} is invalid for a {nx}×{ny} grid (need thickness ≥ 1 and "
                          f"2·thickness + 3 ≤ min(nx, ny))")
        e, _sm, node, half = cpml_profiles(t, m, sr, km, am, self.dx, self.dt, P, C, self.port)
        if e is not None:
            return e
        self.cpml = (t, node, half, [[0.0] * (2 * t * nx), [0.0] * (2 * t * nx), [0.0] * (2 * t * ny),
                                     [0.0] * (2 * t * ny)])
        return None

    def cpml_fx(self, k, sign):
        """`correct_fx`: f_x's y-strip terms."""
        r18 = "18" in self.port                        # ADR 0002 row 18 (M6 part 4e): each statement on the rule
        t, _node, (b, c, km1), (pfx, _pfz, _pfy, _pzx) = self.cpml
        nx, ny, fx, fz = self.nx, self.ny, self.fx, self.fz
        for side in (0, 1):
            for l in range(t):
                y = l if side == 0 else ny - 2 - l
                r0, p0 = y * nx, (side * t + l) * nx
                for x in range(nx):
                    i = r0 + x
                    fx[i], pfx[p0 + x] = fd_cpml18(fx[i], k[i], fz[i + nx], fz[i], pfx[p0 + x], b[l], c[l], km1[l],
                                                   sign, False, r18)

    def cpml_fy(self, k, sign):
        """`correct_fy`: f_y's x-strip terms."""
        r18 = "18" in self.port                        # ADR 0002 row 18 (M6 part 4e): each statement on the rule
        t, _node, (b, c, km1), (_pfx, _pfz, pfy, _pzx) = self.cpml
        nx, ny, fy, fz = self.nx, self.ny, self.fy, self.fz
        for y in range(ny):
            r, pr = y * nx, y * 2 * t
            for l in range(t):
                for sl, x in ((l, l), (t + l, nx - 2 - l)):
                    i = r + x
                    fy[i], pfy[pr + sl] = fd_cpml18(fy[i], k[i], fz[i + 1], fz[i], pfy[pr + sl], b[l], c[l], km1[l],
                                                    sign, False, r18)

    def cpml_fz(self, k, sign):
        """`correct_fz`: f_z's x-strip terms, then its y-strip terms."""
        r18 = "18" in self.port                        # ADR 0002 row 18 (M6 part 4e): each statement on the rule
        t, (b, c, km1), _half, (_pfx, pfz, _pfy, pzx) = self.cpml
        nx, ny, fz, fx, fy = self.nx, self.ny, self.fz, self.fx, self.fy
        for y in range(1, ny - 1):
            r, pr = y * nx, y * 2 * t
            for l in range(1, t):
                for sl, x in ((l, l), (t + l, nx - 1 - l)):
                    i = r + x
                    fz[i], pzx[pr + sl] = fd_cpml18(fz[i], k[i], fy[i], fy[i - 1], pzx[pr + sl], b[l], c[l], km1[l],
                                                    sign, False, r18)
        for side in (0, 1):
            for l in range(1, t):
                y = l if side == 0 else ny - 1 - l
                r0, p0 = y * nx, (side * t + l) * nx
                for x in range(1, nx - 1):
                    i = r0 + x
                    fz[i], pfz[p0 + x] = fd_cpml18(fz[i], k[i], fx[i], fx[i - nx], pfz[p0 + x], b[l], c[l], km1[l],
                                                   sign, True, r18)

    coeff = fd23_coeff
    e_coefficients = fd23_e_coefficients
    time = fd23_time

    def region(self, x0, y0, x1, y1):
        for axis, lo, hi, n in (("x", x0, x1, self.nx), ("y", y0, y1, self.ny)):
            if lo >= n or hi < lo:
                return ip_err(f"region {axis} range {lo}..{hi} is invalid for a grid of {n} cells")
        return None

    def apply(self, x0, y0, x1, y1, eps_r=None, mu_r=None, sigma=None):
        n, nx = self.nx * self.ny, self.nx
        if sigma is not None and sigma > 0.0 and not self.ca:
            self.ca, self.cond = [1.0] * n, [0.0] * n
        hm = self.coeff(self.K[2], mu_r) if mu_r is not None else None
        for y in range(y0, min(y1, self.ny)):
            for x in range(x0, min(x1, self.nx)):
                i = y * nx + x
                if mu_r is not None:
                    self.mu[i] = mu_r
                    self.ch[i] = hm
                if eps_r is None and sigma is None:
                    continue
                if eps_r is not None:
                    self.eps[i] = eps_r
                if sigma is not None and self.cond:
                    self.cond[i] = sigma
                ca, cb = self.e_coefficients(self.eps[i], self.cond[i] if self.cond else 0.0)
                self.ce[i] = cb
                if self.ca:
                    self.ca[i] = ca

    def add_source(self, x, y, v):
        if x < self.nx and y < self.ny:
            self.fz[y * self.nx + x] += v

    def step_once(self):
        nx, ny = self.nx, self.ny
        fz, fx, fy, ce, ch = self.fz, self.fx, self.fy, self.ce, self.ch
        tm = self.mode == 0
        if not tm and self.ca:
            self.fx = fx = [v * a for v, a in zip(fx, self.ca)]
            self.fy = fy = [v * a for v, a in zip(fy, self.ca)]
        kx = ch if tm else ce
        r18 = "18" in self.port                        # ADR 0002 row 18 (M6 part 4c): each cell at its range edge
        for y in range(ny - 1):
            r = y * nx
            seg = list(zip(fx[r:r + nx], kx[r:r + nx], fz[r + nx:r + 2 * nx], fz[r:r + nx]))
            if r18:
                fx[r:r + nx] = [fd_diff18(h, k, a, b, tm) for h, k, a, b in seg]
            elif tm:
                fx[r:r + nx] = [h - k * (a - b) for h, k, a, b in seg]
            else:
                fx[r:r + nx] = [h + k * (a - b) for h, k, a, b in seg]
        for y in range(ny):
            r = y * nx
            seg = zip(fy[r:r + nx - 1], kx[r:r + nx - 1], fz[r + 1:r + nx], fz[r:r + nx - 1])
            if r18:
                fy[r:r + nx - 1] = [fd_diff18(h, k, a, b, not tm) for h, k, a, b in seg]
            elif tm:
                fy[r:r + nx - 1] = [h + k * (a - b) for h, k, a, b in seg]
            else:
                fy[r:r + nx - 1] = [h - k * (a - b) for h, k, a, b in seg]
        if self.cpml is not None:
            self.cpml_fx(kx, -1.0 if tm else 1.0)
            self.cpml_fy(kx, 1.0 if tm else -1.0)
        if tm and self.ca:
            self.fz = fz = [v * a for v, a in zip(fz, self.ca)]
        kz = ce if tm else ch
        for y in range(1, ny - 1):
            r = y * nx
            seg = zip(fz[r + 1:r + nx - 1], kz[r + 1:r + nx - 1], fy[r + 1:r + nx], fy[r:r + nx - 1], fx[r + 1:r + nx],
                      fx[r - nx + 1:r - 1])
            if r18:
                fz[r + 1:r + nx - 1] = [fd_curl18(d, k, a1, a0, b1, b0, not tm) for d, k, a1, a0, b1, b0 in seg]
            elif tm:
                fz[r + 1:r + nx - 1] = [d + k * ((a1 - a0) - (b1 - b0)) for d, k, a1, a0, b1, b0 in seg]
            else:
                fz[r + 1:r + nx - 1] = [d - k * ((a1 - a0) - (b1 - b0)) for d, k, a1, a0, b1, b0 in seg]
        if self.cpml is not None:
            self.cpml_fz(kz, 1.0 if tm else -1.0)
        n = nx * ny
        for x in range(nx):
            fz[x] = 0.0
            fz[n - nx + x] = 0.0
        for y in range(ny):
            fz[y * nx] = 0.0
            fz[y * nx + nx - 1] = 0.0
        self.step += 1

    def energy(self):
        """`total_energy`; under row 18 (M6 part 4f) Rust's chain wherever every product kept the normal range (or is 0
        from a zero factor) and every sum is normal or 0, dx² included, else (finite fields, media and dx) the whole
        sum on Fractions with an unbounded exponent, each operation to 53 bits and the product with dx² rounded once."""
        _c, eps0, mu0 = self.K
        zm, zc, xym, xyc = (self.eps, eps0, self.mu, mu0) if self.mode == 0 else (self.mu, mu0, self.eps, eps0)
        r18 = "18" in self.port
        e, ok = 0.0, True
        for z, x, y, mz, mxy in zip(self.fz, self.fx, self.fy, zm, xym):
            a = 0.5 * mz
            b = a * zc
            c = b * z
            d = c * z
            e1 = e + d
            xx, yy = x * x, y * y
            s = xx + yy
            a2 = 0.5 * mxy
            b2 = a2 * xyc
            c2 = b2 * s
            e = e1 + c2
            if r18 and ok:
                ok = (fd_prod_ok(a, 0.5, mz) and fd_prod_ok(b, a, zc) and fd_prod_ok(c, b, z) and fd_prod_ok(d, c, z)
                      and fd_prod_ok(xx, x, x) and fd_prod_ok(yy, y, y) and fs_normal(s) and fd_prod_ok(a2, 0.5, mxy)
                      and fd_prod_ok(b2, a2, xyc) and fd_prod_ok(c2, b2, s) and fs_normal(e1) and fs_normal(e))
        dx = self.dx
        area = dx * dx
        en = e * area
        if r18 and not (ok and fd_prod_ok(area, dx, dx)) and all(
                math.isfinite(v) for v in self.fz + self.fx + self.fy + self.eps + self.mu + [dx]):
            E = (Fraction(0), False)
            for z, x, y, mz, mxy in zip(self.fz, self.fx, self.fy, zm, xym):
                E = ux_add(E, ux_mul(ux_mul(ux_mul(ux_mul(ux(0.5), ux(mz)), ux(zc)), ux(z)), ux(z)))
                s = ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y)))
                E = ux_add(E, ux_mul(ux_mul(ux_mul(ux(0.5), ux(mxy)), ux(xyc)), s))
            en = ux_fin(ux_mul(E, ux_mul(ux(dx), ux(dx)), r=lambda q: q))
        return en

    def state(self):
        nx, ny = self.nx, self.ny
        out = [("i", self.step), ("f", self.dt), ("f", self.time()), ("f", self.energy())]
        for v in (self.fz, self.fx, self.fy, self.eps, self.mu, self.ce, self.ch):
            out.append(("i", fd_digest(v)))
        for v in (self.ca, self.cond):
            out += [("i", len(v)), ("i", fd_digest(v))]
        for x, y in ((nx // 2, ny // 2), (1, 1), (nx - 2, ny - 2), (0, ny // 2), (nx // 2, 1)):
            k = y * nx + x
            out += [("f", self.fz[k]), ("f", self.fx[k]), ("f", self.fy[k])]
        if self.cpml is not None:
            out.append(("i", self.cpml[0]))
            out += [("i", fd_digest(p)) for p in self.cpml[3]]
        return out


def fd2_ops(toks):
    """A 2D script's operations: (opcode, arguments) per operation, `run`'s source None or (x, y)."""
    ops, k = [], 0
    while k < len(toks):
        code = toks[k][1]
        if code in (1, 2, 3):
            ops.append((code, [toks[k + j][1] for j in range(1, 6)]))
            k += 6
        elif code == 4:
            ops.append((code, [toks[k + j][1] for j in range(1, 8)]))
            k += 8
        elif code == 5:
            ops.append((code, [toks[k + 1][1], toks[k + 2][1], toks[k + 3][1]]))
            k += 4
        elif code == 6:
            ops.append((code, [toks[k + 1][1]]))
            k += 2
        elif code == 7:
            if toks[k + 2][0] == "i":
                src, at = (toks[k + 2][1] & FD_U64, toks[k + 3][1] & FD_U64), k + 4
            else:
                src, at = None, k + 3
            ops.append((code, [toks[k + 1][1], src, toks[at][1], toks[at + 1][1]]))
            k = at + 2
        elif code == 8:
            ops.append((code, [toks[k + 1][1], toks[k + 2][1]]))
            k += 3
        elif code in (9, 11):
            ops.append((code, [toks[k + 1][1] & FD_U64]))
            k += 2
        elif code == 10:
            ops.append((code, [toks[k + 1][1] & FD_U64] + [toks[k + j][1] for j in range(2, 6)]))
            k += 6
        elif code == 12:
            ops.append((code, []))
            k += 1
        else:
            raise ValueError(f"unknown 2D opcode {code}")
    return ops


class Fd2Scripts:
    """Replays fdtd_2d3d.tsv's 2D scripts on primitives P; a row whose inputs extend the previous row's continues from
    that row's grid (the frames of one scenario)."""

    def __init__(self, root: Path, P, port=frozenset()):
        c = golden_consts(root)
        self.C = c
        self.K = (c["field::SPEED_OF_LIGHT"], c["field::EPSILON_0"], c["field::MU_0"])
        self.P = P
        self.port = port
        self.prev, self.sim, self.errs = None, None, []

    def eval(self, ins_raw):
        raw = ins_raw.split(" ")
        toks = [parse_tok(x) for x in raw]
        nx, ny, dx, mode = toks[0][1] & FD_U64, toks[1][1] & FD_U64, toks[2][1], toks[3][1]
        if nx < 3 or ny < 3:
            m = min(nx, ny)
            return [("E", "InsufficientResolution"),
                    ("s", f"grid resolution too coarse: {m} cells for domain size {rust_display(float(m) * dx)}")]
        if not fd_pos(dx):
            return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
        if nx * ny > FD_U64:
            return ip_err(f"grid [{nx}, {ny}] is too large")
        if nx * ny * 8 > (1 << 63) - 1:
            if "9" in self.port:
                return alloc_err(f"{nx * ny} grid values")
            return ip_err(f"cannot allocate {nx * ny} grid values")
        ops = fd2_ops(toks[4:])
        if self.prev is not None and raw[:len(self.prev)] == self.prev and self.sim is not None:
            sim, errs, done = self.sim.copy(), list(self.errs), len(fd2_ops([parse_tok(x) for x in self.prev[4:]]))
        else:
            sim, errs, done = Fd2(nx, ny, dx, mode, self.K, self.port), [], 0
        for code, a in ops[done:]:
            e = None
            if code in (1, 2, 3, 4):
                v = a[4]
                if code == 1 and not fd_pos(v):
                    e = [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(v)} (must be > 0)")]
                elif code == 2 and not fd_pos(v):
                    e = [("E", "InvalidPermeability"), ("s", f"invalid permeability: {rust_display(v)} (must be > 0)")]
                elif code == 3 and not (v >= 0.0 and math.isfinite(v)):
                    e = ip_err(f"conductivity must be finite and ≥ 0 S/m, got {rust_display(v)}")
                elif code == 4:
                    em, mm, sm = a[4], a[5], a[6]
                    if not fd_pos(em):
                        e = [("E", "InvalidPermittivity"),
                             ("s", f"invalid permittivity: {rust_display(em)} (must be > 0)")]
                    elif not fd_pos(mm):
                        e = [("E", "InvalidPermeability"),
                             ("s", f"invalid permeability: {rust_display(mm)} (must be > 0)")]
                    elif not (sm >= 0.0 and math.isfinite(sm)):
                        e = ip_err(f"conductivity must be finite and ≥ 0 S/m, got {rust_display(sm)}")
                x0, y0, x1, y1 = (q & FD_U64 for q in a[:4])
                if e is None:
                    e = sim.region(x0, y0, x1, y1)
                if e is None:
                    if code == 1:
                        sim.apply(x0, y0, x1, y1, eps_r=v)
                    elif code == 2:
                        sim.apply(x0, y0, x1, y1, mu_r=v)
                    elif code == 3:
                        sim.apply(x0, y0, x1, y1, sigma=v)
                    else:
                        sim.apply(x0, y0, x1, y1, eps_r=a[4], mu_r=a[5], sigma=a[6])
            elif code == 5:
                sim.add_source(a[0] & FD_U64, a[1] & FD_U64, a[2])
            elif code == 6:
                for _ in range(a[0] & FD_U64):
                    sim.step_once()
            elif code == 7:
                steps, src, fr, am = a[0] & FD_U64, a[1], a[2], a[3]
                for _ in range(steps):
                    if src is not None:
                        v = fd_source18(sim.step, sim.dt, fr, am, self.P, "18" in self.port)   # Rust's t, not time()
                        sim.add_source(src[0], src[1], v)
                    sim.step_once()
            elif code == 8:
                which, v = a[0], a[1]
                n = nx * ny
                if which == 0:
                    sim.fz = [v] * n
                elif which == 1:
                    sim.fx = [v] * n
                else:
                    sim.fy = [v] * n
            elif code in (9, 11):
                e = sim.enable_cpml(a[0], 3.0, 1.0, 1.0, 0.0, self.P, self.C)
                if code == 11:
                    e = None
            elif code == 10:
                e = sim.enable_cpml(a[0], a[1], a[2], a[3], a[4], self.P, self.C)
            elif code == 12:
                sim.cpml = None
            if e is not None:
                errs += e
        self.prev, self.sim, self.errs = raw, sim, errs
        return errs + sim.state()


# M6 part 2a: `Fdtd3d` without its CPML (2b: with it), transcribed in Rust's order of operations on Python's doubles (each row's
# cells are independent within a phase, so a list comprehension per row is Rust's arithmetic), `run`'s sine from the
# primitives P.

class Fd3:
    """An `Fdtd3d`: nx × ny × nz, fields z-major (index z·nx·ny + y·nx + x). M6 part 2b: its CPML, `cpml` = (t, node
    profiles, half profiles, the twelve Ψ slabs by name), `correct_slabs`, `correct_h` and `correct_e` transcribed from
    1.2.0:src/fdtd.rs."""

    FIELDS = ("ex", "ey", "ez", "hx", "hy", "hz")
    # Cpml3d's Ψ slabs in its declaration order (the state's), and the axis each is normal to.
    SLABS = (("hx_y", 1), ("hx_z", 2), ("hy_x", 0), ("hy_z", 2), ("hz_x", 0), ("hz_y", 1), ("ex_y", 1), ("ex_z", 2),
             ("ey_x", 0), ("ey_z", 2), ("ez_x", 0), ("ez_y", 1))

    def __init__(self, nx, ny, nz, dx, K, port=frozenset()):
        self.nx, self.ny, self.nz, self.dx, self.K = nx, ny, nz, dx, K
        n = nx * ny * nz
        ce, ch = fd23_setup(self, dx, 2.0 * math.sqrt(3.0), port)
        self.step = 0
        for name in Fd3.FIELDS:
            setattr(self, name, [0.0] * n)
        self.ce, self.ch = [ce] * n, [ch] * n
        self.eps, self.mu = [1.0] * n, [1.0] * n
        self.ca, self.cond = [], []
        self.cpml = None

    def copy(self):
        o = Fd3.__new__(Fd3)
        o.__dict__ = {k: (list(v) if isinstance(v, list) else v) for k, v in self.__dict__.items()}
        if self.cpml is not None:
            t, node, half, psi = self.cpml
            o.cpml = (t, node, half, {k: list(v) for k, v in psi.items()})
        return o

    def enable_cpml(self, t, m, sr, km, am, P, C):
        """`try_enable_cpml_with`: None, or the error's tokens (the boundaries unchanged)."""
        nx, ny, nz = self.nx, self.ny, self.nz
        need = 2 * t + 3
        if t == 0 or need > FD_U64 or need > min(nx, ny, nz):
            return ip_err(f"CPML thickness {t} is invalid for a {nx}×{ny}×{nz} grid (need thickness ≥ 1 and "
                          f"2·thickness + 3 ≤ min(nx, ny, nz))")
        e, _sm, node, half = cpml_profiles(t, m, sr, km, am, self.dx, self.dt, P, C, self.port)
        if e is not None:
            return e
        lens = (2 * t * ny * nz, 2 * t * nx * nz, 2 * t * nx * ny)
        if max(lens) > FD_U64:
            return ip_err(f"CPML slabs for a [{nx}, {ny}, {nz}] grid are too large")
        if lens[1] * 8 > (1 << 63) - 1:
            if "9" in self.port:
                return alloc_err(f"{lens[1]} grid values")
            return ip_err(f"cannot allocate {lens[1]} grid values")
        self.cpml = (t, node, half, {name: [0.0] * lens[axis] for name, axis in Fd3.SLABS})
        return None

    def slabs(self, axis, half, psi, f, src, k, ranges, sign):
        """`Cpml::correct_slabs::<axis, half>`: one derivative term over both face slabs normal to the axis."""
        r18 = "18" in self.port                        # ADR 0002 row 18 (M6 part 4e): each statement on the rule
        t, node, halfp, _psi = self.cpml
        b, c, km1 = halfp if half else node
        nx, ny = self.nx, self.ny
        nxy = nx * ny
        n = (nx, ny, self.nz)[axis]
        stride = (1, nx, nxy)[axis]
        l0, off = (0, 2) if half else (1, 1)
        pd0 = 2 * t if axis == 0 else nx
        pd1 = 2 * t if axis == 1 else ny
        for side in (0, 1):
            r = [list(q) for q in ranges]
            r[axis] = [l0, t] if side == 0 else [n + 1 - off - t, n + 1 - off - l0]
            for z in range(*r[2]):
                for y in range(*r[1]):
                    row = z * nxy + y * nx
                    if axis == 0:
                        prow = (z * pd1 + y) * pd0 + side * t
                        for x in range(*r[0]):
                            lay = x if side == 0 else n - off - x
                            i = row + x
                            up, dn = (src[i + 1], src[i]) if half else (src[i], src[i - 1])
                            f[i], psi[prow + lay] = fd_cpml18(f[i], k[i], up, dn, psi[prow + lay], b[lay], c[lay],
                                                              km1[lay], sign, False, r18)
                    else:
                        u = y if axis == 1 else z
                        lay = u if side == 0 else n - off - u
                        sl = side * t + lay
                        py, pz = (sl, z) if axis == 1 else (y, sl)
                        prow = (pz * pd1 + py) * pd0
                        up, down = (row + stride, row) if half else (row, row - stride)
                        bl, cl, kl = b[lay], c[lay], km1[lay]
                        for x in range(*r[0]):
                            f[row + x], psi[prow + x] = fd_cpml18(f[row + x], k[row + x], src[up + x], src[down + x],
                                                                  psi[prow + x], bl, cl, kl, sign, False, r18)

    def correct_h(self):
        """`Cpml3d::correct_h`, after the main H loops."""
        nx, ny, nz, psi = self.nx, self.ny, self.nz, self.cpml[3]
        ex, ey, ez, ch = self.ex, self.ey, self.ez, self.ch
        r = ((0, nx), (0, ny - 1), (0, nz - 1))
        self.slabs(2, True, psi["hx_z"], self.hx, ey, ch, r, 1.0)
        self.slabs(1, True, psi["hx_y"], self.hx, ez, ch, r, -1.0)
        r = ((0, nx - 1), (0, ny), (0, nz - 1))
        self.slabs(0, True, psi["hy_x"], self.hy, ez, ch, r, 1.0)
        self.slabs(2, True, psi["hy_z"], self.hy, ex, ch, r, -1.0)
        r = ((0, nx - 1), (0, ny - 1), (0, nz))
        self.slabs(1, True, psi["hz_y"], self.hz, ex, ch, r, 1.0)
        self.slabs(0, True, psi["hz_x"], self.hz, ey, ch, r, -1.0)

    def correct_e(self):
        """`Cpml3d::correct_e`, after the main E loops and before the PEC walls."""
        nx, ny, nz, psi = self.nx, self.ny, self.nz, self.cpml[3]
        hx, hy, hz, ce = self.hx, self.hy, self.hz, self.ce
        r = ((0, nx), (1, ny - 1), (1, nz - 1))
        self.slabs(1, False, psi["ex_y"], self.ex, hz, ce, r, 1.0)
        self.slabs(2, False, psi["ex_z"], self.ex, hy, ce, r, -1.0)
        r = ((1, nx - 1), (0, ny), (1, nz - 1))
        self.slabs(2, False, psi["ey_z"], self.ey, hx, ce, r, 1.0)
        self.slabs(0, False, psi["ey_x"], self.ey, hz, ce, r, -1.0)
        r = ((1, nx - 1), (1, ny - 1), (0, nz))
        self.slabs(0, False, psi["ez_x"], self.ez, hy, ce, r, 1.0)
        self.slabs(1, False, psi["ez_y"], self.ez, hx, ce, r, -1.0)

    coeff = fd23_coeff
    e_coefficients = fd23_e_coefficients
    time = fd23_time

    def region(self, c):
        for axis, lo, hi, n in (("x", c[0], c[3], self.nx), ("y", c[1], c[4], self.ny), ("z", c[2], c[5], self.nz)):
            if lo >= n or hi < lo:
                return ip_err(f"region {axis} range {lo}..{hi} is invalid for a grid of {n} cells")
        return None

    def apply(self, c, eps_r=None, mu_r=None, sigma=None):
        nx, nxy = self.nx, self.nx * self.ny
        n = nxy * self.nz
        if sigma is not None and sigma > 0.0 and not self.ca:
            self.ca, self.cond = [1.0] * n, [0.0] * n
        hm = self.coeff(self.K[2], mu_r) if mu_r is not None else None
        for z in range(c[2], min(c[5], self.nz)):
            for y in range(c[1], min(c[4], self.ny)):
                for x in range(c[0], min(c[3], self.nx)):
                    i = z * nxy + y * nx + x
                    if mu_r is not None:
                        self.mu[i] = mu_r
                        self.ch[i] = hm
                    if eps_r is None and sigma is None:
                        continue
                    if eps_r is not None:
                        self.eps[i] = eps_r
                    if sigma is not None and self.cond:
                        self.cond[i] = sigma
                    ca, cb = self.e_coefficients(self.eps[i], self.cond[i] if self.cond else 0.0)
                    self.ce[i] = cb
                    if self.ca:
                        self.ca[i] = ca

    def add_source(self, x, y, z, v):
        if x < self.nx and y < self.ny and z < self.nz:
            self.ez[z * self.nx * self.ny + y * self.nx + x] += v

    @staticmethod
    def curl(d, k, a1, a0, b1, b0):
        """`d += k·((a1 − a0) − (b1 − b0))` over the rows' common length."""
        return [v + q * ((p1 - p0) - (r1 - r0)) for v, q, p1, p0, r1, r0 in zip(d, k, a1, a0, b1, b0)]

    @staticmethod
    def curl18(d, k, a1, a0, b1, b0):
        """`curl` with each cell at its range edge on the port's rule (ADR 0002 row 18, M6 part 4d): fd_curl18."""
        return [fd_curl18(v, q, p1, p0, r1, r0, False) for v, q, p1, p0, r1, r0 in zip(d, k, a1, a0, b1, b0)]

    def step_once(self):
        nx, ny, nz = self.nx, self.ny, self.nz
        nxy = nx * ny
        ex, ey, ez, hx, hy, hz, ce, ch = self.ex, self.ey, self.ez, self.hx, self.hy, self.hz, self.ce, self.ch
        cu = Fd3.curl18 if "18" in self.port else Fd3.curl
        for z in range(nz - 1):
            for y in range(ny - 1):
                r = z * nxy + y * nx
                e = r + nx
                hx[r:e] = cu(hx[r:e], ch[r:e], ey[r + nxy:e + nxy], ey[r:e], ez[r + nx:e + nx], ez[r:e])
        for z in range(nz - 1):
            for y in range(ny):
                r = z * nxy + y * nx
                e = r + nx - 1
                hy[r:e] = cu(hy[r:e], ch[r:e], ez[r + 1:e + 1], ez[r:e], ex[r + nxy:e + nxy], ex[r:e])
        for z in range(nz):
            for y in range(ny - 1):
                r = z * nxy + y * nx
                e = r + nx - 1
                hz[r:e] = cu(hz[r:e], ch[r:e], ex[r + nx:e + nx], ex[r:e], ey[r + 1:e + 1], ey[r:e])
        if self.cpml is not None:
            self.correct_h()
        if self.ca:
            self.ex = ex = [v * a for v, a in zip(ex, self.ca)]
            self.ey = ey = [v * a for v, a in zip(ey, self.ca)]
            self.ez = ez = [v * a for v, a in zip(ez, self.ca)]
        for z in range(1, nz - 1):
            for y in range(1, ny - 1):
                r = z * nxy + y * nx
                e = r + nx
                ex[r:e] = cu(ex[r:e], ce[r:e], hz[r:e], hz[r - nx:e - nx], hy[r:e], hy[r - nxy:e - nxy])
        for z in range(1, nz - 1):
            for y in range(ny):
                r = z * nxy + y * nx + 1
                e = r + nx - 2
                ey[r:e] = cu(ey[r:e], ce[r:e], hx[r:e], hx[r - nxy:e - nxy], hz[r:e], hz[r - 1:e - 1])
        for z in range(nz):
            for y in range(1, ny - 1):
                r = z * nxy + y * nx + 1
                e = r + nx - 2
                ez[r:e] = cu(ez[r:e], ce[r:e], hy[r:e], hy[r - 1:e - 1], hx[r:e], hx[r - nx:e - nx])
        if self.cpml is not None:
            self.correct_e()
        for z in range(nz):
            for y in range(ny):
                i0 = z * nxy + y * nx
                for f in (ey, ez):
                    f[i0] = 0.0
                    f[i0 + nx - 1] = 0.0
            for x in range(nx):
                i0, i1 = z * nxy + x, z * nxy + (ny - 1) * nx + x
                for f in (ex, ez):
                    f[i0] = 0.0
                    f[i1] = 0.0
        last = (nz - 1) * nxy
        for f in (ex, ey):
            f[0:nxy] = [0.0] * nxy
            f[last:last + nxy] = [0.0] * nxy
        self.step += 1

    def energy(self):
        """`total_energy`; under row 18 (M6 part 4f) the 2D grid's rule (Fd2.energy), dx² and dx³ included."""
        _c, eps0, mu0 = self.K
        r18 = "18" in self.port
        e, ok = 0.0, True
        cells = list(zip(self.ex, self.ey, self.ez, self.hx, self.hy, self.hz, self.eps, self.mu))
        for ax, ay, az, px, py, pz, ep, m in cells:
            q1, q2, q3 = ax * ax, ay * ay, az * az
            s1 = q1 + q2
            e_sq = s1 + q3
            p1, p2, p3 = px * px, py * py, pz * pz
            t1 = p1 + p2
            h_sq = t1 + p3
            a1 = 0.5 * ep
            a2 = a1 * eps0
            A = a2 * e_sq
            b1 = 0.5 * m
            b2 = b1 * mu0
            B = b2 * h_sq
            term = A + B
            e = e + term
            if r18 and ok:
                ok = (fd_prod_ok(q1, ax, ax) and fd_prod_ok(q2, ay, ay) and fd_prod_ok(q3, az, az) and fs_normal(s1)
                      and fs_normal(e_sq) and fd_prod_ok(p1, px, px) and fd_prod_ok(p2, py, py)
                      and fd_prod_ok(p3, pz, pz) and fs_normal(t1) and fs_normal(h_sq) and fd_prod_ok(a1, 0.5, ep)
                      and fd_prod_ok(a2, a1, eps0) and fd_prod_ok(A, a2, e_sq) and fd_prod_ok(b1, 0.5, m)
                      and fd_prod_ok(b2, b1, mu0) and fd_prod_ok(B, b2, h_sq) and fs_normal(term) and fs_normal(e))
        dx = self.dx
        dx2 = dx * dx
        vol = dx2 * dx
        en = e * vol
        if r18 and not (ok and fd_prod_ok(dx2, dx, dx) and fd_prod_ok(vol, dx2, dx)) and all(
                math.isfinite(v) for c in cells for v in c) and math.isfinite(dx):
            E = (Fraction(0), False)
            for ax, ay, az, px, py, pz, ep, m in cells:
                es = ux_add(ux_add(ux_mul(ux(ax), ux(ax)), ux_mul(ux(ay), ux(ay))), ux_mul(ux(az), ux(az)))
                hs = ux_add(ux_add(ux_mul(ux(px), ux(px)), ux_mul(ux(py), ux(py))), ux_mul(ux(pz), ux(pz)))
                A = ux_mul(ux_mul(ux_mul(ux(0.5), ux(ep)), ux(eps0)), es)
                B = ux_mul(ux_mul(ux_mul(ux(0.5), ux(m)), ux(mu0)), hs)
                E = ux_add(E, ux_add(A, B))
            V = ux_mul(ux_mul(ux(dx), ux(dx)), ux(dx))
            en = ux_fin(ux_mul(E, V, r=lambda q: q))
        return en

    def state(self):
        nx, ny, nz = self.nx, self.ny, self.nz
        out = [("i", self.step), ("f", self.dt), ("f", self.time()), ("f", self.energy())]
        fields = [getattr(self, name) for name in Fd3.FIELDS]
        for v in fields + [self.eps, self.mu, self.ce, self.ch]:
            out.append(("i", fd_digest(v)))
        for v in (self.ca, self.cond):
            out += [("i", len(v)), ("i", fd_digest(v))]
        for x, y, z in ((nx // 2, ny // 2, nz // 2), (1, 1, 1), (nx - 2, ny - 2, nz - 2), (0, ny // 2, nz // 2),
                        (nx // 2, 0, nz // 2), (nx // 2, ny // 2, 0)):
            k = z * nx * ny + y * nx + x
            out += [("f", f[k]) for f in fields]
        if self.cpml is not None:
            out.append(("i", self.cpml[0]))
            out += [("i", fd_digest(self.cpml[3][name])) for name, _axis in Fd3.SLABS]
        return out


def fd3_ops(toks):
    """A 3D script's operations: (opcode, arguments) per operation, `run`'s source None or (x, y, z)."""
    ops, k = [], 0
    while k < len(toks):
        code = toks[k][1]
        if code in (1, 2, 3):
            ops.append((code, [toks[k + j][1] for j in range(1, 8)]))
            k += 8
        elif code == 4:
            ops.append((code, [toks[k + j][1] for j in range(1, 10)]))
            k += 10
        elif code == 5:
            ops.append((code, [toks[k + j][1] for j in range(1, 5)]))
            k += 5
        elif code == 6:
            ops.append((code, [toks[k + 1][1]]))
            k += 2
        elif code == 7:
            if toks[k + 2][0] == "i":
                src, at = tuple(toks[k + j][1] & FD_U64 for j in (2, 3, 4)), k + 5
            else:
                src, at = None, k + 3
            ops.append((code, [toks[k + 1][1], src, toks[at][1], toks[at + 1][1]]))
            k = at + 2
        elif code == 8:
            ops.append((code, [toks[k + 1][1], toks[k + 2][1]]))
            k += 3
        elif code == 9:
            ops.append((code, [toks[k + 1][1] & FD_U64]))
            k += 2
        elif code == 10:
            ops.append((code, [toks[k + 1][1] & FD_U64] + [toks[k + j][1] for j in range(2, 6)]))
            k += 6
        elif code == 12:
            ops.append((code, []))
            k += 1
        else:
            raise ValueError(f"unknown 3D opcode {code}")
    return ops


class Fd3Scripts:
    """Replays fdtd_2d3d.tsv's 3D scripts on primitives P; a row whose inputs extend the previous row's continues from
    that row's grid (the frames of one scenario)."""

    def __init__(self, root: Path, P, port=frozenset()):
        c = golden_consts(root)
        self.C = c
        self.K = (c["field::SPEED_OF_LIGHT"], c["field::EPSILON_0"], c["field::MU_0"])
        self.P = P
        self.port = port
        self.prev, self.sim, self.errs = None, None, []

    def eval(self, ins_raw):
        raw = ins_raw.split(" ")
        toks = [parse_tok(x) for x in raw]
        nx, ny, nz, dx = toks[0][1] & FD_U64, toks[1][1] & FD_U64, toks[2][1] & FD_U64, toks[3][1]
        if nx < 3 or ny < 3 or nz < 3:
            m = min(nx, ny, nz)
            return [("E", "InsufficientResolution"),
                    ("s", f"grid resolution too coarse: {m} cells for domain size {rust_display(float(m) * dx)}")]
        if not fd_pos(dx):
            return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
        n = nx * ny * nz
        if n > FD_U64:
            return ip_err(f"grid [{nx}, {ny}, {nz}] is too large")
        if n * 8 > (1 << 63) - 1:
            if "9" in self.port:
                return alloc_err(f"{n} grid values")
            return ip_err(f"cannot allocate {n} grid values")
        ops = fd3_ops(toks[4:])
        if self.prev is not None and raw[:len(self.prev)] == self.prev and self.sim is not None:
            sim, errs, done = self.sim.copy(), list(self.errs), len(fd3_ops([parse_tok(x) for x in self.prev[4:]]))
        else:
            sim, errs, done = Fd3(nx, ny, nz, dx, self.K, self.port), [], 0
        for code, a in ops[done:]:
            e = None
            if code in (1, 2, 3, 4):
                v = a[6]
                if code == 1 and not fd_pos(v):
                    e = [("E", "InvalidPermittivity"), ("s", f"invalid permittivity: {rust_display(v)} (must be > 0)")]
                elif code == 2 and not fd_pos(v):
                    e = [("E", "InvalidPermeability"), ("s", f"invalid permeability: {rust_display(v)} (must be > 0)")]
                elif code == 3 and not (v >= 0.0 and math.isfinite(v)):
                    e = ip_err(f"conductivity must be finite and ≥ 0 S/m, got {rust_display(v)}")
                elif code == 4:
                    em, mm, sm = a[6], a[7], a[8]
                    if not fd_pos(em):
                        e = [("E", "InvalidPermittivity"),
                             ("s", f"invalid permittivity: {rust_display(em)} (must be > 0)")]
                    elif not fd_pos(mm):
                        e = [("E", "InvalidPermeability"),
                             ("s", f"invalid permeability: {rust_display(mm)} (must be > 0)")]
                    elif not (sm >= 0.0 and math.isfinite(sm)):
                        e = ip_err(f"conductivity must be finite and ≥ 0 S/m, got {rust_display(sm)}")
                c = [q & FD_U64 for q in a[:6]]
                if e is None:
                    e = sim.region(c)
                if e is None:
                    if code == 1:
                        sim.apply(c, eps_r=v)
                    elif code == 2:
                        sim.apply(c, mu_r=v)
                    elif code == 3:
                        sim.apply(c, sigma=v)
                    else:
                        sim.apply(c, eps_r=a[6], mu_r=a[7], sigma=a[8])
            elif code == 5:
                sim.add_source(a[0] & FD_U64, a[1] & FD_U64, a[2] & FD_U64, a[3])
            elif code == 6:
                for _ in range(a[0] & FD_U64):
                    sim.step_once()
            elif code == 7:
                steps, src, fr, am = a[0] & FD_U64, a[1], a[2], a[3]
                for _ in range(steps):
                    if src is not None:
                        v = fd_source18(sim.step, sim.dt, fr, am, self.P, "18" in self.port)   # Rust's t, not time()
                        sim.add_source(src[0], src[1], src[2], v)
                    sim.step_once()
            elif code == 8:
                setattr(sim, Fd3.FIELDS[a[0]], [a[1]] * n)
            elif code == 9:
                e = sim.enable_cpml(a[0], 3.0, 1.0, 1.0, 0.0, self.P, self.C)
            elif code == 10:
                e = sim.enable_cpml(a[0], a[1], a[2], a[3], a[4], self.P, self.C)
            elif code == 12:
                sim.cpml = None
            if e is not None:
                errs += e
        self.prev, self.sim, self.errs = raw, sim, errs
        return errs + sim.state()


# M6 Part 3: compute.rs's `GpuFdtd2d` on `CpuBackend` (its physics `Fdtd2d`'s TM update in the same order, so `Fd2`'s
# model), and the CPU backend's kernels, transfers and add_to_element on given buffer lengths, transcribed from
# 1.2.0:src/compute.rs.

class Gpu2Scripts:
    """Replays the `GpuFdtd2d::script` rows: `i:<nx> i:<ny> f:<dx>`, then add_source (5), step_once (6) and run (7) as
    the 2D scripts' opcodes; the state is step, dt, time, the digests of E_z, H_x, H_y, C_e and C_h, and E_z, H_x, H_y
    at the 2D probes."""

    def __init__(self, root: Path, P, port=frozenset()):
        c = golden_consts(root)
        self.K = (c["field::SPEED_OF_LIGHT"], c["field::EPSILON_0"], c["field::MU_0"])
        self.P = P
        self.port = port
        self.prev, self.sim = None, None

    def eval(self, ins_raw):
        raw = ins_raw.split(" ")
        toks = [parse_tok(x) for x in raw]
        nx, ny, dx = toks[0][1] & FD_U64, toks[1][1] & FD_U64, toks[2][1]
        if nx < 3 or ny < 3:
            m = min(nx, ny)
            return [("E", "InsufficientResolution"),
                    ("s", f"grid resolution too coarse: {m} cells for domain size {rust_display(float(m) * dx)}")]
        if not fd_pos(dx):
            return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
        if nx * ny > FD_U64:
            return ip_err(f"grid {nx}x{ny} is too large")
        ops = fd2_ops(toks[3:])
        if self.prev is not None and raw[:len(self.prev)] == self.prev and self.sim is not None:
            sim, done = self.sim.copy(), len(fd2_ops([parse_tok(x) for x in self.prev[3:]]))
        else:
            sim, done = Fd2(nx, ny, dx, 0, self.K, self.port), 0
        for code, a in ops[done:]:
            if code == 5:
                sim.add_source(a[0] & FD_U64, a[1] & FD_U64, a[2])
            elif code == 6:
                for _ in range(a[0] & FD_U64):
                    sim.step_once()
            elif code == 7:
                steps, src, fr, am = a[0] & FD_U64, a[1], a[2], a[3]
                for _ in range(steps):
                    if src is not None:
                        v = fd_source18(sim.step, sim.dt, fr, am, self.P, "18" in self.port)   # Rust's t, not time()
                        sim.add_source(src[0], src[1], v)
                    sim.step_once()
            else:
                raise ValueError(f"GpuFdtd2d script: opcode {code}")
        self.prev, self.sim = raw, sim
        out = [("i", sim.step), ("f", sim.dt), ("f", sim.time())]
        for v in (sim.fz, sim.fx, sim.fy, sim.ce, sim.ch):
            out.append(("i", fd_digest(v)))
        for x, y in ((nx // 2, ny // 2), (1, 1), (nx - 2, ny - 2), (0, ny // 2), (nx // 2, 1)):
            k = y * nx + x
            out += [("f", sim.fz[k]), ("f", sim.fx[k]), ("f", sim.fy[k])]
        return out


def cpu_fill(j, n, seed):
    """Buffer j's n values: seed·((7i + 3j) mod 11) − 1, exact operations on the doubles."""
    return [seed * float((7 * i + 3 * j) % 11) - 1.0 for i in range(n)]


def cpu_kernel(v, port=frozenset()):
    """A `CpuBackend::kernel` row's outputs (emit.py's comment): the operation's error, or each buffer's digest after;
    the port's under "18" (M6 part 4c: the 2D grid's per-cell rule, `fd_diff18` and `fd_curl18`)."""
    r18 = "18" in port
    op, nx, ny, arg, seed = v[0], v[1] & FD_U64, v[2] & FD_U64, v[3] & FD_U64, v[8]
    lens = [q & FD_U64 for q in v[4:8]]
    bufs = [cpu_fill(j, lens[j], seed) for j in range(4)]

    def grid(k):
        n = nx * ny
        if n > FD_U64 or n == 0:
            return ip_err(f"invalid grid dimensions {nx}x{ny}")
        for ln in lens[:k]:
            if ln != n:
                return ip_err(f"buffer length {ln} does not match grid {nx}x{ny} = {n}")
        return None
    if op == 1:
        if arg > 1:
            return ip_err(f"axis must be 0 or 1, got {arg}")
        e = grid(3)
        if e:
            return e
        h, ef, c = bufs[0], bufs[1], bufs[2]
        if arg == 0:
            for y in range(ny - 1):
                for x in range(nx):
                    i = y * nx + x
                    if r18:
                        h[i] = fd_diff18(h[i], c[i], ef[i + nx], ef[i], True)
                    else:
                        h[i] -= c[i] * (ef[i + nx] - ef[i])
        else:
            for y in range(ny):
                for x in range(nx - 1):
                    i = y * nx + x
                    if r18:
                        h[i] = fd_diff18(h[i], c[i], ef[i + 1], ef[i], False)
                    else:
                        h[i] += c[i] * (ef[i + 1] - ef[i])
    elif op == 2:
        e = grid(4)
        if e:
            return e
        ef, hx, hy, c = bufs
        for y in range(1, max(ny - 1, 0)):
            for x in range(1, max(nx - 1, 0)):
                i = y * nx + x
                if r18:
                    ef[i] = fd_curl18(ef[i], c[i], hy[i], hy[i - 1], hx[i], hx[i - nx], False)
                else:
                    ef[i] += c[i] * ((hy[i] - hy[i - 1]) - (hx[i] - hx[i - nx]))
    elif op == 3:
        e = grid(1)
        if e:
            return e
        f = bufs[0]
        for x in range(nx):
            f[x] = 0.0
            f[(ny - 1) * nx + x] = 0.0
        for y in range(ny):
            f[y * nx] = 0.0
            f[y * nx + nx - 1] = 0.0
    elif op in (4, 5):
        if lens[0] != lens[1]:
            return ip_err(f"host slice length {lens[1]} does not match buffer length {lens[0]}")
        if op == 4:
            bufs[1] = list(bufs[0])
        else:
            bufs[0] = list(bufs[1])
    elif op == 6:                                       # CpuBackend's own: in place, the scratch unused
        if arg >= lens[0]:
            return ip_err(f"element index {arg} out of range for buffer of {lens[0]}")
        bufs[0][arg] += seed
    elif op == 7:                                       # the trait's default: read, modify, write through the scratch
        if lens[1] != lens[0]:
            return ip_err(f"host slice length {lens[1]} does not match buffer length {lens[0]}")
        bufs[1] = list(bufs[0])
        if arg >= lens[1]:
            return ip_err(f"element index {arg} out of range for buffer of {lens[1]}")
        bufs[1][arg] += seed
        bufs[0] = list(bufs[1])
    else:
        raise ValueError(f"CpuBackend::kernel: op {op}")
    return [("i", fd_digest(b)) for b in bufs]


# M6 part 1c: `nf2ff_2d` on a replayed snapshot. Rust's: `nf_core` with the rotation (1, 0) and k = 2π·f/c on the
# primitives P. The port's (ADR 0002 row 18, M5 part 2d-6's core): k to 53 bits, the core by `nf_core18` (the unbounded
# chain itself), Rust's core on k rounded where a contour field isn't finite.

def fd2_nf2ff(scripts, ins_raw, P, port=False):
    """An `fdtd::nf2ff_2d` row's outputs: its snapshot replayed by `scripts` (an Fd2Scripts), then the transform."""
    raw = ins_raw.split(" ")
    toks = [parse_tok(x) for x in raw[:3]]
    margin, na, freq = toks[0][1] & FD_U64, toks[1][1] & FD_U64, toks[2][1]
    scripts.eval(" ".join(raw[3:]))
    sim = scripts.sim
    if sim.mode != 0:
        return ip_err("NF2FF requires a TM-mode simulation, got Te")
    nx, ny, dx = sim.nx, sim.ny, sim.dx
    if na == 0:
        return ip_err("need at least one observation angle")
    if margin == 0 or margin >= nx // 2 or margin >= ny // 2:
        return ip_err(f"NF2FF box margin must be in 1..min(nx, ny)/2 for a {nx}x{ny} grid, got {margin}")
    if not fd_pos(dx):
        return ip_err(f"dx must be finite and positive, got {rust_display(dx)}")
    if not fd_pos(freq):
        return ip_err(f"NF2FF frequency must be finite and positive, got {rust_display(freq)}")
    n = nx * ny
    zero = [0.0] * n
    ez, hx, hy = {"re": sim.fz, "im": zero}, {"re": sim.fx, "im": zero}, {"re": sim.fy, "im": zero}
    c = scripts.K[0]
    if not port:
        pattern, angles = nf_core(ez, hx, hy, (1.0, 0.0), nx, ny, dx, 2.0 * math.pi * freq / c, margin, na, P)
        return fu_seq_toks(pattern) + fu_seq_toks(angles)
    k53 = ux_div(ux_mul(ux(2.0 * math.pi), ux(freq)), ux(c))
    fields = []
    for key, ia, ib, ie, _s, _h in nf_contour(nx, ny, margin):
        h = hx if key == "hx" else hy
        fields += [h["re"][ia], h["re"][ib], ez["re"][ie]]
    if not all(math.isfinite(v) for v in fields):
        pattern, angles = nf_core(ez, hx, hy, (1.0, 0.0), nx, ny, dx, ux_fin(k53), margin, na, P)
    else:
        pattern, angles = nf_core18(ez, hx, hy, (1.0, 0.0), nx, ny, dx, nh_back(k53), margin, na)
    return fu_seq_toks(pattern) + fu_seq_toks(angles)


FD23_SCRIPTS = ("Fdtd2d::script", "Fdtd3d::script", "GpuFdtd2d::script")
_FD23_RUNS = {}


def fd23_runs(root: Path, path: Path, port):
    """The script, `nf2ff_2d` and CPML layer rows replayed on MPFR's primitives with the port's ADR 0002 rows `port`, by
    row index: a script's or a layer's outputs, an nf2ff row's (Rust's core, the port's core) on that grid's snapshot.
    Cached, so the mappings and the corrections share each replay."""
    key = (str(path), port)
    if key not in _FD23_RUNS:
        sc = {"Fdtd2d::script": Fd2Scripts(root, MPFR_P, port), "Fdtd3d::script": Fd3Scripts(root, MPFR_P, port),
              "GpuFdtd2d::script": Gpu2Scripts(root, MPFR_P, port)}
        f2n = Fd2Scripts(root, MPFR_P, port)
        P = dict(MPFR_P, hypot=lambda x, y: mpfr_ref.cr2("hypot", x, y))
        C = golden_consts(root)
        res = {}
        for n, (fn, _cls, ins, _outs, _v) in enumerate(sc_lines(path)):
            if fn in sc:
                res[n] = sc[fn].eval(ins)
            elif fn == "fdtd::nf2ff_2d":
                res[n] = (fd2_nf2ff(f2n, ins, P), fd2_nf2ff(f2n, ins, P, port=True))
            elif fn in ("Cpml::with_params", "Cpml::new", "Cpml::attach"):
                res[n] = fd2_eval(fn, ins, MPFR_P, C, port)
            elif fn == "CpuBackend::kernel":
                res[n] = cpu_kernel([parse_tok(x)[1] for x in ins.split(" ")], port)
        _FD23_RUNS[key] = res
    return _FD23_RUNS[key]


def fdtd_2d3d_adr_rows(root: Path, path: Path) -> list:
    """ADR 0002 rows 40 and 13 (M6 part 4a): each 2D, 3D and GpuFdtd2d script whose state the coefficients rounded once
    change; row 40 and 18 (M6 part 4b): each CPML layer row the profile's cancellation-free forms or range edges
    change. Each named by the first set of the port's rows that accounts for its whole change (row 40, then 13, else
    18). Row 18:
    each `nf2ff_2d` row whose outputs the core's range edges change (M5 part 2d-6). All on correctly rounded primitives,
    the port's model against Rust's chain; a row whose port value is the oracle's needs no mapping."""
    out = []
    rust, port = fd23_runs(root, path, frozenset()), fd23_runs(root, path, FD2_PORT)
    subs = [("9", fd23_runs(root, path, frozenset({"9"}))), ("3", fd23_runs(root, path, frozenset({"3", "9"}))),
            ("40", fd23_runs(root, path, frozenset({"40"}))), ("13", fd23_runs(root, path, frozenset({"40", "13"})))]
    notes = {"9": "Allocation, as the 1D grid's (2.0.1)", "3": "refused as with_params (2.0.1)",
             "40": "the coefficients rounded once", "13": "rounded once", "18": "the range edge"}
    for n, (fn, _cls, ins, outs, _v) in enumerate(sc_lines(path)):
        if n not in port:
            continue
        if fn == "fdtd::nf2ff_2d":
            want, have, cands = port[n][1], rust[n][0], [(k, r[n][0]) for k, r in subs]
        else:
            want, have, cands = port[n], rust[n], [(k, r[n]) for k, r in subs]
        if toks_same(want, have) or toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            continue
        row = next((k for k, v in cands if toks_same(v, want)), "18")
        out.append((fn, ins, wire(want), row, f"oracle {outs[:120]}; ADR 0002 row {row}: {notes[row]}"))
    return out


def validate_fdtd_2d3d(root: Path, path: Path) -> list:
    header, _rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    C = golden_consts(root)
    f2, f2n, f3 = Fd2Scripts(root, GLIBC_P), Fd2Scripts(root, GLIBC_P), Fd3Scripts(root, GLIBC_P)
    g2 = Gpu2Scripts(root, GLIBC_P)
    PG = dict(GLIBC_P, hypot=LIBM.hypot)
    for n, (fn, _cls, ins, outs, _v) in enumerate(sc_lines(path), 1):
        if fn == "Fdtd2d::script":
            want = f2.eval(ins)
        elif fn == "Fdtd3d::script":
            want = f3.eval(ins)
        elif fn == "GpuFdtd2d::script":
            want = g2.eval(ins)
        elif fn == "CpuBackend::kernel":
            want = cpu_kernel([parse_tok(x)[1] for x in ins.split(" ")])
        elif fn == "fdtd::nf2ff_2d":
            want = fd2_nf2ff(f2n, ins, PG)
        else:
            want = fd2_eval(fn, ins, GLIBC_P, C)
        if want is None:
            errs.append(f"fdtd_2d3d row {n}: no transcription for {fn}")
            continue
        if not toks_same(want, wave_toks([parse_tok(x) for x in outs.split(" ")])):
            errs.append(f"fdtd_2d3d row {n}: {fn}({ins[:200]}) -> {wire(want)[:300]}, oracle {outs[:300]}")
    return errs


def fdtd_2d3d_corrections(root: Path, path: Path):
    """The fdtd_2d3d rows whose outputs change on correctly rounded primitives (MPFR's powf, exp and sin)."""
    def fixes(_rows):
        out = []
        C = golden_consts(root)
        rust, port = fd23_runs(root, path, frozenset()), fd23_runs(root, path, FD2_PORT)
        for n, (fn, cls, ins, outs, _v) in enumerate(sc_lines(path)):
            if n in rust:
                want, mine = (rust[n][0], port[n][1]) if fn == "fdtd::nf2ff_2d" else (rust[n], port[n])
                if not toks_same(mine, want):
                    continue                                # an ADR 0002 row's: fdtd_2d3d.adr.tsv maps it
                old = wave_toks([parse_tok(x) for x in outs.split(" ")])
                what = "powf and exp" if fn.startswith("Cpml::") else "primitives"
                if not toks_same(want, old):            # run's sine, the CPML profiles' powf and exp, NF2FF's
                    out.append((fn, ins, wire(want), f"oracle {outs[:120]}; correctly rounded {what} give "
                                                     f"{wire(want)[:60]}"))
                continue
            if cls != "C":
                continue
            want = fd2_eval(fn, ins, MPFR_P, C)
            old = wave_toks([parse_tok(x) for x in outs.split(" ")])
            if not toks_same(want, old):
                out.append((fn, ins, wire(want), f"oracle {outs[:120]}; correctly rounded powf and exp give "
                                                 f"{wire(want)[:60]}"))
        return out
    return fixes


# ── bridge: 1.2.0:src/bridge.rs (M7 part 1a) ───────────────────────────────────────────────────────────────────────

# bridge.rs's private constants, each as Rust 1.2.0's source spells it (`git show 1.2.0:src/bridge.rs`, lines 74-130).
BRIDGE_LITERALS = (
    ("BK7_B1", "1.039_612_12", "wavelength_to_refractive_index_bk7's b1"),
    ("BK7_B2", "0.231_792_344", "its b2"),
    ("BK7_B3", "1.010_469_45", "its b3"),
    ("BK7_C1", "0.006_000_698_67", "its c1 (µm²)"),
    ("BK7_C2", "0.020_017_914_4", "its c2 (µm²)"),
    ("BK7_C3", "103.560_653", "its c3 (µm²)"),
    ("NM_TO_UM", "1e-3", "its nm-to-µm factor, a product (`wavelength_nm * 1e-3`)"),
    ("EPSILON_0", "8.854_187_812_8e-12", "the intensity's EPSILON_0 (F/m)"),
    ("C", "299_792_458.0", "its C (m/s)"),
    ("HC_EV_NM", "1_239.841_984_332_002_5", "the emission wavelength's hc (eV·nm)"),
    ("E", "1.602_176_634e-19", "nuclear_charge_potential's e (C)"),
)


def rust_float_literal(text: str) -> float:
    """A Rust f64 literal's value: its digits with `_` dropped, correctly rounded (Rust's parse and Python's agree)."""
    return float(text.replace("_", ""))


def bridge_consts() -> dict:
    """bridge.rs's private constants by name; K = 1.0 / (4.0 * PI * 8.854_187_812_8e-12) folded as Rust's const
    evaluation folds it, IEEE operations in that order."""
    c = {name: rust_float_literal(text) for name, text, _what in BRIDGE_LITERALS}
    c["K"] = 1.0 / (4.0 * math.pi * rust_float_literal("8.854_187_812_8e-12"))
    return c


def render_bridge_data() -> str:
    c = bridge_consts()
    lines = [
        "# bridge_data.cyr — bridge.rs's private constants (src/bridge.cyr). Generated by",
        "# scripts/oracle/validate.py (python3 -I -B scripts/oracle/validate.py . --write) from Rust 1.2.0's",
        "# literals, each parsed as Rust parses it (correctly rounded), and K folded as Rust's const evaluation",
        "# folds it (IEEE operations in its order); do not edit.",
        "",
        "# The doubles, as bit patterns in typed f64 globals.",
    ]
    for name, text, what in BRIDGE_LITERALS:
        lines.append(f"var _BJ_BRIDGE_{name}: f64 = 0x{f_to_bits(c[name]):016X};  # {text}: {what}")
    lines.append(f"var _BJ_BRIDGE_K: f64 = 0x{f_to_bits(c['K']):016X};  # 1.0 / (4.0 * PI * 8.854_187_812_8e-12): "
                 "nuclear_charge_potential's K")
    return "\n".join(lines + [""])


def check_bridge_data(root: Path) -> list:
    path = root / "src/bridge_data.cyr"
    text = render_bridge_data()
    if WRITE:
        if not path.exists() or path.read_text() != text:
            path.write_text(text)
            print("wrote src/bridge_data.cyr")
        return []
    if not path.exists() or path.read_text() != text:
        return ["src/bridge_data.cyr: differs from its rendering (regenerate with --write)"]
    print("ok   src/bridge_data.cyr: bridge.rs's private constants")
    return []


def bridge_mono(num, den=()):
    """RN(Π num / Π den) of finite doubles, rounded once from the exact value (kimiya's monomials, ADR 0002 row 13): a
    zero takes the xor of the factors' signs, as IEEE's chain gives it; ±∞ past DBL_MAX."""
    neg = sum(math.copysign(1.0, x) < 0 for x in list(num) + list(den)) % 2 == 1
    q = Fraction(1)
    for x in num:
        q *= Fraction(x)
    for x in den:
        q /= Fraction(x)
    if q == 0:
        return -0.0 if neg else 0.0
    return rn_frac(q)


def bridge_finite(*xs) -> bool:
    return all(math.isfinite(x) for x in xs)


def bridge_bk7_ux(lam):
    """bk7's n² on an unbounded exponent (row 18): Rust's chain with every operation to 53 bits, rounded once."""
    c = bridge_consts()
    l2 = ux_mul(ux_mul(ux(lam), ux(c["NM_TO_UM"])), ux_mul(ux(lam), ux(c["NM_TO_UM"])))
    n2 = ux(1.0)
    for b, cc in (("BK7_B1", "BK7_C1"), ("BK7_B2", "BK7_C2"), ("BK7_B3", "BK7_C3")):
        n2 = ux_add(n2, ux_div(ux_mul(ux(c[b]), l2), ux_sub(l2, ux(c[cc]))))
    return ux_fin(n2)


def bridge_normal(x: float) -> bool:
    """src/crmath_kx.cyr's _bj_k_ux_normal: |x| in [2^-1021, DBL_MAX], where an IEEE result is its 53-bit rounding."""
    return math.isfinite(x) and abs(x) >= 2.0 ** -1021


def bridge_eval(fn, v):
    """The port's bridge (M7 part 2a): bridge_rust_eval's chains, but every function that is one product or quotient of
    its inputs and constants rounded once for finite inputs (row 13), the heating rate's sentinel on the exact product
    ρ·c_p, the strain's clamp on the exact |B| against B_sat, and the Sellmeier index rerun on an unbounded exponent
    where an intermediate leaves the normal range (row 18)."""
    c = bridge_consts()
    if fn == "bridge::joule_heating_power_density" and bridge_finite(*v):
        return [("f", bridge_mono([v[0], v[0], v[1]]))]
    if fn == "bridge::em_energy_to_heating_rate" and bridge_finite(v[1], v[2]):
        p, rho, cp = v
        if not ((rho > 0 and cp > 0) or (rho < 0 and cp < 0)):
            return [("f", 0.0)]
        if not math.isfinite(p):
            return [("f", p)]
        return [("f", bridge_mono([p], [rho, cp]))]
    if fn == "bridge::wavelength_to_refractive_index_bk7" and math.isfinite(v[0]) and v[0] > 0:
        lam = v[0]
        um = lam * c["NM_TO_UM"]
        l2 = um * um
        chain = [um, l2]                                # the products; λ² − C is then exact, its quotient normal
        n2 = 1.0
        for b, cc in (("BK7_B1", "BK7_C1"), ("BK7_B2", "BK7_C2"), ("BK7_B3", "BK7_C3")):
            t = c[b] * l2
            d = l2 - c[cc]
            q = fdiv(t, d)
            chain.append(t)
            n2 = n2 + q
        if not all(bridge_normal(x) for x in chain):
            n2 = bridge_bk7_ux(lam)
        return [("f", math.sqrt(n2) if n2 > 0.0 else 1.0)]
    if fn == "bridge::e_field_to_optical_intensity" and bridge_finite(v[0]):
        return [("f", bridge_mono([0.5, c["EPSILON_0"], c["C"], v[0], v[0]]))]
    if fn == "bridge::nuclear_charge_potential":
        z, r = v
        if not (math.isnan(r) or r <= 0.0) and math.isfinite(r):
            return [("f", bridge_mono([c["K"], float(z), c["E"]], [r]))]
    if fn == "bridge::magnetic_flux_to_magnetostrictive_strain":
        b, ls, sat = v
        if not (math.isnan(sat) or sat <= 0.0) and bridge_finite(b, ls, sat):
            if abs(b) >= sat:
                return [("f", 1.5 * ls)]
            return [("f", bridge_mono([1.5, ls, b, b], [sat, sat]))]
    return bridge_rust_eval(fn, v)


def bridge_rust_eval(fn, v):
    """bridge.rs's functions transcribed in their order of operations (class A: + − × ÷, sqrt and a clamp), with
    their sentinels: a row's output tokens, or None where nothing transcribes fn. The port's for non-finite inputs; the
    rows it differs from the port on are row 13's and row 18's (M7 part 2a)."""
    c = bridge_consts()
    if fn == "bridge::joule_heating_power_density":
        return [("f", v[0] * v[0] * v[1])]
    if fn == "bridge::em_energy_to_heating_rate":
        denom = v[1] * v[2]
        return [("f", fdiv(v[0], denom) if denom > 0.0 else 0.0)]
    if fn == "bridge::wavelength_to_refractive_index_bk7":
        lam = v[0]
        if math.isnan(lam) or lam <= 0.0:
            return [("f", 1.0)]
        l2 = (lam * c["NM_TO_UM"]) * (lam * c["NM_TO_UM"])
        n2 = 1.0 + fdiv(c["BK7_B1"] * l2, l2 - c["BK7_C1"])
        n2 = n2 + fdiv(c["BK7_B2"] * l2, l2 - c["BK7_C2"])
        n2 = n2 + fdiv(c["BK7_B3"] * l2, l2 - c["BK7_C3"])
        return [("f", math.sqrt(n2) if n2 > 0.0 else 1.0)]
    if fn == "bridge::e_field_to_optical_intensity":
        return [("f", 0.5 * c["EPSILON_0"] * c["C"] * v[0] * v[0])]
    if fn == "bridge::energy_level_to_wavelength_nm":
        e = v[0]
        return [("f", 0.0 if math.isnan(e) or e <= 0.0 else fdiv(c["HC_EV_NM"], e))]
    if fn == "bridge::nuclear_charge_potential":
        z, r = v[0], v[1]
        if math.isnan(r) or r <= 0.0:
            return [("f", 0.0)]
        return [("f", fdiv(c["K"] * float(z) * c["E"], r))]
    if fn == "bridge::e_field_to_piezo_stress":
        return [("f", v[0] * v[1])]
    if fn == "bridge::magnetic_flux_to_magnetostrictive_strain":
        b, ls, sat = v
        if math.isnan(sat) or sat <= 0.0:
            return [("f", 0.0)]
        ratio = fdiv(b, sat)
        if ratio < -1.0:
            ratio = -1.0
        if ratio > 1.0:
            ratio = 1.0
        return [("f", 1.5 * ls * ratio * ratio)]
    return None


def validate_bridge(path: Path) -> list:
    """bridge.rs transcribed (bridge_eval), every row class A."""
    header, rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    differ = {}
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        v = [b for _k, b in ins]
        want = bridge_eval(fn, v)
        if want is None:
            errs.append(f"bridge row {n}: no transcription for {fn}")
            continue
        rust = bridge_rust_eval(fn, v)
        if not toks_same(want, rust):
            key = "18" if fn.endswith("bk7") else "13"
            differ[key] = differ.get(key, 0) + 1
        rows_agree(fn, v, outs, want, "bridge", n, errs)
    if differ:
        print("     bridge: rows Rust's chain gives otherwise: " +
              ", ".join(f"row {k} {differ[k]}" for k in sorted(differ)) + " (M7 part 2a)")
    return errs

# ── soorat: 1.2.0:src/integration/soorat.rs (M7 part 1b-1) ────────────────────────────────────────────────────────────

FLT_MAX_FRAC = (Fraction(2) - Fraction(1, 1 << 23)) * Fraction(2) ** 127


def f32_round(x: float) -> float:
    """Rust's `x as f32` widened back to f64: the nearest binary32, ties to even, ±∞ past its range, the subnormals
    down to 2^-149 (exact rational arithmetic, not the host's conversion); ±0, ±∞ and NaN as they are."""
    if math.isnan(x) or math.isinf(x) or x == 0.0:
        return x
    f = abs(Fraction(x))
    _m, e = math.frexp(abs(x))
    unit = Fraction(2) ** max(e - 24, -149)
    q = f / unit
    n = q.numerator // q.denominator
    rem = q - n
    if rem > Fraction(1, 2) or (rem == Fraction(1, 2) and n % 2 == 1):
        n += 1
    v = n * unit
    if v > FLT_MAX_FRAC:
        return math.copysign(math.inf, x)
    return math.copysign(float(v), x)


def so_fill(seed: float, i: int, k: int) -> float:
    """The harness's deterministic field k of cell i (soorat.tsv's grids): ±seed·(i + 1 + k), the sign alternating with
    k (exact IEEE products)."""
    v = seed * float(i + 1 + k)
    return v if k % 2 == 0 else -v


def so_lower(t: str) -> str:
    """`str::to_ascii_lowercase`: A–Z only."""
    return "".join(chr(ord(c) + 32) if "A" <= c <= "Z" else c for c in t)


SO_RUST_MAG = False                                     # True: Rust's √(x² + y² + z²), for validate_soorat's count


def so_magnitude(x: float, y: float, z: float) -> float:
    """BjFieldVector::magnitude, as VectorFieldSample's collect takes it (M7 part 2b, ADR 0002 row 18): Rust's
    √(x² + y² + z²) while the sum lies in [2^-900, DBL_MAX], every part is 0 or a part is not finite
    (src/crmath_vx.cyr's guard); otherwise the squares and sums to 53 bits with an unbounded exponent, the root rounded
    once."""
    s = x * x + y * y + z * z
    if SO_RUST_MAG or (2.0 ** -900 <= s <= sys.float_info.max) or (x == 0 and y == 0 and z == 0) or not all(
            math.isfinite(c) for c in (x, y, z)):
        return math.sqrt(s) if not math.isnan(s) else math.nan
    return ux_fin_sqrt(ux_add(ux_add(ux_mul(ux(x), ux(x)), ux_mul(ux(y), ux(y))), ux_mul(ux(z), ux(z))))


def soorat_eval(root: Path, fn, toks):
    """soorat.rs's constructors transcribed: a row's output tokens, or None where nothing transcribes fn. Grids are
    filled by so_fill; a slice's values are reported as their count, digest and end values."""
    v = [b for _k, b in toks]
    if fn in ("FieldSlice2D::from_fdtd_2d", "FieldSlice2D::try_from_fdtd_2d"):
        nx, ny, dx, mode, step, seed, comp = v
        n = nx * ny
        name = so_lower(rf_trim(comp))
        mname = "Te" if mode == 1 else "Tm"
        table = {"fx": 0, "fy": 1, "fz": 2}
        table.update({"ex": 0, "ey": 1, "hz": 2} if mode == 1 else {"hx": 0, "hy": 1, "ez": 2})
        axis = table.get(name)
        if axis is None:
            if fn.startswith("FieldSlice2D::try"):
                return ip_err(f"unknown 2D FDTD component {rf_debug_str(root, comp)} for {mname} mode")
            axis = 2
        k = {0: 1, 1: 2, 2: 0}[axis]           # fx is field 1, fy field 2, fz field 0
        vals = [so_fill(seed, i, k) for i in range(n)]
        return [("i", n), ("i", fd_digest(vals)), ("f", vals[0]), ("f", vals[-1]), ("i", nx), ("i", ny), ("f", 0.0),
                ("f", 0.0), ("f", dx), ("s", f"{mname}_{'xyz'[axis]}"), ("i", step)]
    if fn in ("FieldSlice3D::from_fdtd_3d", "FieldSlice3D::try_from_fdtd_3d"):
        nx, ny, nz, dx, step, seed, comp = v
        n = nx * ny * nz
        names = ["ex", "ey", "ez", "hx", "hy", "hz"]
        name = so_lower(rf_trim(comp))
        if name not in names:
            if fn.startswith("FieldSlice3D::try"):
                return ip_err(f"unknown 3D FDTD component {rf_debug_str(root, comp)} (expected one of "
                              f'["ex", "ey", "ez", "hx", "hy", "hz"])')
            name = "ez"
        k = names.index(name)
        vals = [so_fill(seed, i, k) for i in range(n)]
        return [("i", n), ("i", fd_digest(vals)), ("f", vals[0]), ("f", vals[-1]), ("i", nx), ("i", ny), ("i", nz),
                ("f", 0.0), ("f", 0.0), ("f", 0.0), ("f", dx), ("s", name), ("i", step)]
    if fn == "ChargeVisualization::from_point_charges":
        n = v[0]
        out = [("i", n)]
        for j in range(n):
            q, x, y, z = v[1 + 4 * j: 5 + 4 * j]
            out += [("f", f32_round(x)), ("f", f32_round(y)), ("f", f32_round(z)), ("f", f32_round(q)),
                    ("f", f32_round(abs(q)))]
        return out
    if fn == "RadiationPattern::from_nf2ff":
        n = v[0]
        angles, pattern = v[1:1 + n], v[1 + n:1 + 2 * n]
        g = 0.0
        for x in pattern:
            g = ieee_max(g, x)                     # row 47 (M7 part 2b)
        return [("i", n)] + [("f", a) for a in angles] + [("i", n)] + [("f", p) for p in pattern] + [("f", g)]
    if fn in ("VectorFieldSample::from_components", "VectorFieldSample::try_from_components"):
        at = 0
        arrs = []
        for _ in range(3):
            m = v[at]
            arrs.append(v[at + 1:at + 1 + m])
            at += 1 + m
        nx, ny, nz = (q & FD_U64 for q in v[at:at + 3])
        origin = v[at + 3:at + 6]
        spacing = v[at + 6]
        lens = [len(a) for a in arrs]
        if fn.startswith("VectorFieldSample::try"):
            expected = nx * ny
            if expected > FD_U64 or expected * nz > FD_U64:
                return ip_err(f"grid dimensions [{nx}, {ny}, {nz}] overflow usize")
            expected *= nz
            if any(m != expected for m in lens):
                return ip_err(f"component lengths ({lens[0]}, {lens[1]}, {lens[2]}) must all equal nx·ny·nz = "
                              f"{expected}")
            if not (math.isfinite(spacing) and spacing > 0.0):
                return ip_err(f"grid spacing must be finite and positive, got {rust_display(spacing)}")
            if not all(math.isfinite(o) for o in origin):
                return ip_err(f"grid origin must be finite, got {debug3(origin)}")
            count = expected
        else:
            count = min(lens)
        mx = 0.0
        out = [("i", count)]
        for i in range(count):
            x, y, z = arrs[0][i], arrs[1][i], arrs[2][i]
            mag = so_magnitude(x, y, z)
            if mag > mx:
                mx = mag
            out += [("f", x), ("f", y), ("f", z)]
        return out + [("i", nx), ("i", ny), ("i", nz)] + [("f", o) for o in origin] + [("f", spacing), ("f", mx)]
    return None


# ── soorat's JSON (M7 part 1b-2): serde's derive on the eight structs, through the json model above ─────────────────

JSON_FIELDS.update({
    "FieldSlice2D": [("values", ("vec", "f64")), ("dimensions", ("arr", 2, "usize")), ("origin", ("arr", 2, "f64")),
                     ("spacing", "f64"), ("component", "string"), ("step", "usize")],
    "FieldSlice3D": [("values", ("vec", "f64")), ("dimensions", ("arr", 3, "usize")), ("origin", ("arr", 3, "f64")),
                     ("spacing", "f64"), ("component", "string"), ("step", "usize")],
    "FieldLine": [("points", ("vec", ("arr", 3, "f64"))), ("magnitudes", ("vec", "f64"))],
    "FieldLineVisualization": [("lines", ("vec", "FieldLine"))],
    "ChargePoint": [("position", ("arr", 3, "f32")), ("charge", "f32"), ("magnitude", "f32")],
    "ChargeVisualization": [("charges", ("vec", "ChargePoint"))],
    "RadiationPattern": [("angles", ("vec", "f64")), ("pattern", ("vec", "f64")), ("max_gain", "f64")],
    "VectorFieldSample": [("vectors", ("vec", ("arr", 3, "f64"))), ("dimensions", ("arr", 3, "usize")),
                          ("origin", ("arr", 3, "f64")), ("spacing", "f64"), ("max_magnitude", "f64")],
})
SOORAT_JSON = ("FieldSlice2D", "FieldSlice3D", "FieldLine", "FieldLineVisualization", "ChargePoint",
               "ChargeVisualization", "RadiationPattern", "VectorFieldSample")


def serde_json_str(t: str) -> str:
    """serde_json's text of a string: `"` and `\\` after a backslash, U+0000..U+001F as \\b \\t \\n \\f \\r or \\u00xx
    (lowercase hex), every other character as it is (U+007F too), in quotes."""
    short = {8: "\\b", 9: "\\t", 10: "\\n", 12: "\\f", 13: "\\r"}
    out = ['"']
    for c in t:
        o = ord(c)
        if c in '"\\':
            out.append("\\" + c)
        elif o < 0x20:
            out.append(short.get(o, f"\\u{o:04x}"))
        else:
            out.append(c)
    return "".join(out) + '"'


def f32_from_frac(q: Fraction, neg: bool) -> float:
    """The rational ±q (q ≥ 0) rounded once to the nearest binary32, ties to even, as a float (±∞ past f32's range,
    ±0 below its least subnormal's half)."""
    if q == 0:
        return -0.0 if neg else 0.0
    e = q.numerator.bit_length() - q.denominator.bit_length()
    if Fraction(2) ** e > q:
        e -= 1
    unit = Fraction(2) ** max(e - 23, -149)
    r = q / unit
    n = r.numerator // r.denominator
    rem = r - n
    if rem > Fraction(1, 2) or (rem == Fraction(1, 2) and n % 2 == 1):
        n += 1
    v = n * unit
    x = math.inf if v > FLT_MAX_FRAC else float(v)
    return -x if neg else x


def f32_shortest(x: float) -> str:
    """The shortest decimal (digits and exponent, `ddde±k`) that reads back to the f32 x (> 0, finite) under IEEE's
    round-half-even, the closest to x among them, a tie to the even last digit: zmij's f32 digits (serde_json 1.0.154),
    by search over the rounding interval in exact rationals."""
    fx = Fraction(x)
    e = fx.numerator.bit_length() - fx.denominator.bit_length()
    if Fraction(2) ** e > fx:
        e -= 1
    q = max(e - 23, -149)
    m = fx / Fraction(2) ** q
    ulp = Fraction(2) ** q
    lo = fx - (ulp / 4 if m == 1 << 23 and q > -149 else ulp / 2)
    hi = fx + ulp / 2
    closed = m % 2 == 0
    k = len(str(fx.numerator // fx.denominator)) if fx >= 1 else 0
    while Fraction(10) ** k <= fx:
        k += 1
    while Fraction(10) ** (k - 1) > fx:
        k -= 1
    for n in range(1, 12):
        unit = Fraction(10) ** (k - n)
        c0 = (fx / unit).numerator // (fx / unit).denominator
        best = None
        for c in (c0, c0 + 1):
            v = c * unit
            if (lo < v < hi) or (closed and (v == lo or v == hi)):
                if best is None or abs(v - fx) < abs(best * unit - fx) or (
                        abs(v - fx) == abs(best * unit - fx) and c % 2 == 0):
                    best = c
        if best is not None:
            ex = k - n
            while best % 10 == 0:
                best, ex = best // 10, ex + 1
            return f"{best}e{ex}"
    raise ValueError(f"no shortest digits for {x!r}")


def f32_serde_text(x: float) -> str:
    """serde_json's text of the f32 x (zmij 1.0.23's notation): positional while the decimal exponent is in −6..=12,
    with ".0" on an integer; otherwise d.ddde±x; `null` for NaN and ±∞."""
    if not math.isfinite(x):
        return "null"
    if x == 0.0:
        return "-0.0" if math.copysign(1.0, x) < 0 else "0.0"
    c, _, e = f32_shortest(abs(x)).partition("e")
    k = int(e) + len(c)                               # x = 0.c × 10^k
    if -6 <= k - 1 <= 12:
        if k <= 0:
            t = "0." + "0" * -k + c
        elif k >= len(c):
            t = c + "0" * (k - len(c)) + ".0"
        else:
            t = c[:k] + "." + c[k:]
    else:
        t = c[0] + ("." + c[1:] if len(c) > 1 else "") + ("e+" if k - 1 >= 0 else "e-") + str(abs(k - 1))
    return ("-" if x < 0 else "") + t


def f32_json_value(x: float):
    """serde_json's f32 text for x (an f32's value) as the oracle tokenizer reads it: the f64 parse of its shortest
    digits, or `null` for NaN and ±∞."""
    if not math.isfinite(x):
        return "null"
    if x == 0.0:
        return x
    v = float(f32_shortest(abs(x)))
    return -v if x < 0 else v


def json_num_frac(text: str):
    """A JSON number's exact value as (|value|, negative), or None for a magnitude far outside f32's range either way
    (its decimal exponent past ±400, which no exact arithmetic needs)."""
    neg = text.startswith("-")
    body = text[1:] if neg else text
    mant, _, ex = body.replace("E", "e").partition("e")
    ip, _, fp = mant.partition(".")
    digits = (ip + fp).lstrip("0")
    exp = int(ex) if ex else 0
    if not digits:
        return Fraction(0), neg
    lead = len(ip.lstrip("0")) if ip.lstrip("0") else -(len(fp) - len(fp.lstrip("0")))
    if lead + exp > 400 or lead + exp < -400:
        return None
    return Fraction(int(ip + fp)) * Fraction(10) ** (exp - len(fp)), neg


def json_f32(v) -> float:
    """An f32 field (ADR 0002 row 45): a number rounded once to the nearest f32, ties to even, as serde_json's
    float_roundtrip reads it; refused as out of range where that overflows (or the number's f64 does)."""
    if not (isinstance(v, tuple) and v[0] == "num"):
        raise JsonRefused("invalid type, expected f32")
    json_f64(v)                                     # refused where the f64 overflows, as serde_json's parse is
    got = json_num_frac(v[1])
    if got is None:
        neg = v[1].startswith("-")
        x = math.inf if not re.search(r"[eE]-", v[1]) else 0.0
        x = -x if neg else x
    else:
        x = f32_from_frac(*got)
    if math.isinf(x):
        raise JsonRefused("number out of range", True)
    return x


def json_f32_serde(text: str) -> float:
    """bijli's build of serde_json reading an f32 (no float_roundtrip): the f64, here correctly rounded (ADR 0002 row
    11), then `as f32`: rounded twice, and ±∞ where the f32 overflows."""
    x = json_f64(("num", text))
    return f32_round(x)


def soorat_json_tokens(vals) -> list:
    """A reading's values as row tokens."""
    out = []
    for x in vals:
        if isinstance(x, JsonStr):
            out.append(("s", str(x)))
        elif isinstance(x, JsonUsize):
            out.append(("i", x - (1 << 64) if x >= 1 << 63 else int(x)))
        elif isinstance(x, (JsonCount, JsonBool, JsonEnum)):
            out.append(("i", int(x)))
        else:
            out.append(("f", x))
    return out


def soorat_json_eval(fn, toks):
    """A soorat JSON row's expected outputs: a writer's tokens (json_writer_tokens), or a reader's values, or
    E:Deserialize where the port refuses the document (serde's refusals, ADR 0002 row 12's flags, row 36's counts past
    2^63 − 1, row 45's f32 overflow)."""
    kind = fn.split("::")[1]
    if fn.endswith("::to_string"):
        return json_writer_tokens(kind, [b for _k, b in toks])
    doc = toks[0][1]
    try:
        tree = json_tree(doc)
        vals = json_read(kind, tree)
        if json_unchecked(tree):
            raise JsonRefused("ADR 0002 row 12")
    except JsonRefused:
        return [("E", "Deserialize")]
    if any(isinstance(x, JsonUsize) and x >= 1 << 63 for x in vals):
        return [("E", "Deserialize")]
    return soorat_json_tokens(vals)


def soorat_json_serde_differs(fn, toks) -> bool:
    """1 for a reader row of f32 fields whose reading by bijli's build of serde_json (rounded twice, ±∞ kept: ADR 0002
    row 45) differs from the port's."""
    if not fn.startswith("json::Charge") or not fn.endswith("::from_str"):
        return False
    global json_f32
    port = soorat_json_eval(fn, toks)
    keep = json_f32
    try:
        json_f32 = lambda v: json_f32_serde(v[1]) if isinstance(v, tuple) and v[0] == "num" else keep(v)  # noqa: E731
        serde = soorat_json_eval(fn, toks)
    finally:
        json_f32 = keep
    return not toks_same(port, serde)


def validate_soorat(root: Path, path: Path) -> list:
    """soorat.rs's constructors transcribed (soorat_eval), every row class A."""
    header, rows = read_tsv(path)
    errs = check_platform(header)
    if errs:
        return errs
    serde = edge = 0
    for n, (fn, _cls, ins, outs) in enumerate(rows, 1):
        toks = [(k, tok_text(b) if k == "s" else b) for k, b in ins]
        if fn.startswith("json::"):
            want = soorat_json_eval(fn, toks)
            serde += soorat_json_serde_differs(fn, toks)
        else:
            want = soorat_eval(root, fn, toks)
            if fn.startswith("VectorFieldSample::"):
                global SO_RUST_MAG
                SO_RUST_MAG = True
                rust = soorat_eval(root, fn, toks)
                SO_RUST_MAG = False
                edge += not toks_same(want, rust)
        if want is None:
            errs.append(f"soorat row {n}: no transcription for {fn}")
            continue
        rows_agree(fn, [b for _k, b in toks], outs, want, "soorat", n, errs)
    if serde:
        print(f"     soorat: {serde} f32 readings serde_json's double rounding gives otherwise (ADR 0002 row 45)")
    if edge:
        print(f"     soorat: {edge} vector samples Rust's magnitudes give otherwise (ADR 0002 row 18, M7 part 2b)")
    return errs

def main() -> int:
    root = Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve()
    golden = root / "tests/golden"
    checks = {
        "beam": validate_beam,
        "bridge": validate_bridge,
        "charge": lambda p: validate_charge(root, p),
        "circuit": validate_circuit,
        "complex": validate_complex,
        "constants": lambda p: validate_constants(root, p),
        "error": validate_error,
        "fdtd": lambda p: validate_fdtd(root, p),
        "fdtd_2d3d": lambda p: validate_fdtd_2d3d(root, p),
        "field": lambda p: validate_field(root, p),
        "fmtf": validate_fmtf,
        "json": validate_json,
        "math": validate_math,
        "material": lambda p: validate_material(root, p),
        "maxwell": lambda p: validate_maxwell(root, p),
        "polarization": validate_polarization,
        "relativity": lambda p: validate_relativity(root, p),
        "rf": validate_rf,
        "scattering": validate_scattering,
        "soorat": lambda p: validate_soorat(root, p),
        "wave": lambda p: validate_wave(root, p),
    }
    listed = [l for l in (golden / "modules.txt").read_text().splitlines() if l and not l.startswith("#")]
    errs, total = [], 0
    for mod in listed:
        if mod.endswith(".cr"):
            continue
        path = golden / f"{mod}.tsv"
        if mod not in checks:
            errs.append(f"{mod}: no validator (add one when the module lands)")
            continue
        _h, rows = read_tsv(path)
        e = checks[mod](path)
        total += len(rows)
        print(f"{'ok ' if not e else 'BAD'}  {mod}: {len(rows)} rows" + (f", {len(e)} disagreements" if e else ""))
        errs.extend(e)
    errs += check_corrections(root, "math", golden / "math.tsv")
    errs += check_corrections(root, "complex", golden / "complex.tsv", complex_corrections)
    errs += check_corrections(root, "field", golden / "field.tsv", field_corrections(root))
    errs += check_corrections(root, "json", golden / "json.tsv", json_corrections, "Python's float",
                              "the document read with every number correctly rounded; note: the oracle's outputs, "
                              "then why they differ")
    errs += check_corrections(root, "wave", golden / "wave.tsv", wave_corrections(root, golden / "wave.tsv"))
    errs += check_corrections(root, "circuit", golden / "circuit.tsv", circuit_corrections(golden / "circuit.tsv"))
    errs += check_corrections(root, "relativity", golden / "relativity.tsv",
                              relativity_corrections(root, golden / "relativity.tsv"))
    errs += check_corrections(root, "polarization", golden / "polarization.tsv",
                              polarization_corrections(golden / "polarization.tsv"))
    errs += check_corrections(root, "scattering", golden / "scattering.tsv",
                              scattering_corrections(golden / "scattering.tsv"))
    errs += check_corrections(root, "beam", golden / "beam.tsv", beam_corrections(golden / "beam.tsv"))
    errs += check_corrections(root, "rf", golden / "rf.tsv", rf_corrections(golden / "rf.tsv"))
    errs += check_corrections(root, "fdtd", golden / "fdtd.tsv", fdtd_corrections(root, golden / "fdtd.tsv"))
    errs += check_corrections(root, "fdtd_2d3d", golden / "fdtd_2d3d.tsv",
                              fdtd_2d3d_corrections(root, golden / "fdtd_2d3d.tsv"))
    for mod in ("beam", "charge", "circuit", "complex", "fdtd", "fdtd_2d3d", "field", "json", "material", "math",
                "maxwell", "polarization", "relativity", "rf", "scattering", "wave"):
        errs += check_adr(root, mod, golden / f"{mod}.tsv")
    errs += cx_rows(golden / "complex.tsv")[1]
    errs += fv_rows(root, "field", golden / "field.tsv")[1] + fv_rows(root, "charge", golden / "charge.tsv")[1]
    errs += check_tables(root)
    errs += check_mie_data(root)
    errs += check_frozen_sources(root)
    errs += check_wave_data(root)
    errs += check_bridge_data(root)
    for e in errs[:40]:
        print("  " + e)
    if len(errs) > 40:
        print(f"  … {len(errs) - 40} more")
    print(f"validate: {total} rows, {len(errs)} problems")
    return 0 if not errs else 1


if __name__ == "__main__":
    sys.exit(main())
