"""The tables of src/crmath.cyr (correctly rounded sinh and cosh, and the 364-bit fixed point) and src/crmath_ux.cyr
(impetus ADR 0011; bijli ADR 0001).

π and ln 2 are computed here in exact integer arithmetic (Machin's formula; 2·atanh(1/3)), and
`validate.py` checks them against MPFR. From them:
- π/2 and ln 2 as the slow path's 14-limb fixed point: limb 0 the integer part, limbs 1 … 13 the
  fraction, 28 bits each, truncated;
- phase 2's doubles: 1/ln 2 rounded to nearest; ln 2 as hi + mid + lo with hi cut to 42
  significant bits, so k·hi is exact for |k| < 2^11; each later part the nearest double to what is left;
- phase 1's: 64/ln 2; ln 2/64 as hi (36 bits) + lo; 1/3! … 1/7!; the table 2^(j/64) (j < 64, hi + lo, by an exact
  integer 64th root);
- `render_ux`'s: 2/π in 28-bit chunks for the Payne–Hanek reduction (chunk n is bits 28n + 1 … 28n + 28 after the
  binary point), and 1/ln 10.

`render()` gives src/crmath_data.cyr's text. `python3 -I scripts/oracle/validate.py . --write`
writes the file; without `--write` validate.py checks it is current. The tables of exp, sin, cos, tan, pow and atan2
left with those functions, which are the stdlib's.
"""
from fractions import Fraction
import struct

LIMB = 28
LIMBS = 14            # the slow path's fixed point: limb 0 integer, 13 fraction limbs (364 bits)
PREC = 2048           # bits of π and ln 2 computed
GUARD = 64


def _atan_inv(n, bits):
    """atan(1/n) · 2^bits, truncated at every term (error below the number of terms)."""
    one = 1 << bits
    x = one // n
    n2 = n * n
    total = x
    k = 1
    sign = -1
    while x:
        x //= n2
        total += sign * (x // (2 * k + 1))
        sign = -sign
        k += 1
    return total


def pi_bits(n=PREC):
    """floor(π · 2^n), by Machin's formula π = 16·atan(1/5) − 4·atan(1/239) with GUARD extra bits."""
    b = n + GUARD
    v = 16 * _atan_inv(5, b) - 4 * _atan_inv(239, b)
    return v >> GUARD


def ln2_bits(n=PREC):
    """floor(ln 2 · 2^n), by ln 2 = 2·atanh(1/3) = 2·Σ 1/((2k + 1)·3^(2k + 1))."""
    b = n + GUARD
    one = 1 << b
    x = one // 3
    total = x
    k = 1
    while x:
        x //= 9
        total += x // (2 * k + 1)
        k += 1
    return (2 * total) >> GUARD


def ln10_bits(n=PREC):
    """floor(ln 10 · 2^n), by ln 10 = 3·ln 2 + ln(5/4) = 6·atanh(1/3) + 2·atanh(1/9), each series truncated at every
    term with GUARD extra bits (M4 part 2d-4b)."""
    b = n + GUARD

    def atanh_inv(m):
        x = (1 << b) // m
        total = x
        k = 1
        while x:
            x //= m * m
            total += x // (2 * k + 1)
            k += 1
        return total
    return (6 * atanh_inv(3) + 2 * atanh_inv(9)) >> GUARD


def _double_bits(q):
    """The bits of the double nearest the rational q (Python's float(Fraction) is correctly rounded)."""
    return struct.unpack("<Q", struct.pack("<d", float(q)))[0]


def _cut(q, sig):
    """q (positive) truncated to `sig` significant bits, as an exact rational."""
    e = q.numerator.bit_length() - q.denominator.bit_length()
    while Fraction(2) ** e > q:
        e -= 1
    while Fraction(2) ** (e + 1) <= q:
        e += 1
    scale = Fraction(2) ** (sig - 1 - e)
    return Fraction(int(q * scale)) / scale


EXP2_N = 64          # phase 1 of exp: 2^(j/64), j = 0 … 63


def _iroot(n, k):
    """floor(n^(1/k)) for a positive integer n (Newton's method on integers)."""
    x = 1 << (n.bit_length() // k + 1)
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            break
        x = y
    while x ** k > n:
        x -= 1
    while (x + 1) ** k <= n:
        x += 1
    return x


def exp2_frac(j, bits=256):
    """2^(j/64) to `bits` fraction bits, truncated, as an exact rational."""
    return Fraction(_iroot(1 << (j + EXP2_N * bits), EXP2_N), 1 << bits)


def _hi_lo(q):
    """q as hi + lo: the double nearest q, and the double nearest the remainder."""
    hi = Fraction(float(q))
    return _double_bits(hi), _double_bits(q - hi)


def tables():
    """Every table value, as a dict."""
    pi = Fraction(pi_bits(), 1 << PREC)
    ln2 = Fraction(ln2_bits(), 1 << PREC)
    t = {}

    def limbs(c):
        v = int(c * (1 << (LIMB * (LIMBS - 1))))
        return [(v >> (LIMB * (LIMBS - 1 - j))) & ((1 << LIMB) - 1) for j in range(LIMBS)]

    t["pio2"] = limbs(pi / 2)
    t["ln2"] = limbs(ln2)
    t["INVLN2"] = _double_bits(1 / ln2)
    hi = _cut(ln2, 42)
    mid = Fraction(float(ln2 - hi))
    lo = Fraction(float(ln2 - hi - mid))
    t["LN2_HI"], t["LN2_MID"], t["LN2_LO"] = _double_bits(hi), _double_bits(mid), _double_bits(lo)
    # Phase 1 of exp: n = round(x·64/ln 2), r = x − n·(ln 2/64) with hi cut to 36 bits (n·hi exact
    # for |n| < 2^17), the table 2^(j/64) as hi + lo, and 1/k! for the polynomial.
    l64 = ln2 / EXP2_N
    t["INV_L64"] = _double_bits(EXP2_N / ln2)
    l64_hi = _cut(l64, 36)
    t["L64_HI"], t["L64_LO"] = _double_bits(l64_hi), _double_bits(l64 - l64_hi)
    t["exp2"] = [_hi_lo(exp2_frac(j)) for j in range(EXP2_N)]
    fact = 1
    for k in range(1, 8):
        fact *= k
        t[f"F{k}"] = _double_bits(Fraction(1, fact))
    return t


DOUBLES = [
    ("INVLN2", "1/ln 2, nearest"),
    ("LN2_HI", "ln 2 cut to 42 significant bits"),
    ("LN2_MID", "ln 2 − hi, nearest"),
    ("LN2_LO", "ln 2 − hi − mid, nearest"),
    ("INV_L64", "64/ln 2, nearest"),
    ("L64_HI", "ln 2/64 cut to 36 significant bits"),
    ("L64_LO", "ln 2/64 − hi, nearest"),
    ("F3", "1/3!, nearest"),
    ("F4", "1/4!, nearest"),
    ("F5", "1/5!, nearest"),
    ("F6", "1/6!, nearest"),
    ("F7", "1/7!, nearest"),
]


def table_text(name, words, per_line, width, what):
    """An initialized i64 table: its comment (wrapped at 120 columns), then `var name: i64[n] = { … };`, per_line
    words a line."""
    lines, cur = [], "#"
    for word in what.split(" "):
        if len(cur) + 1 + len(word) > 120:
            lines.append(cur)
            cur = "#"
        cur += " " + word
    lines += [cur, f"var {name}: i64[{len(words)}] = {{"]
    for i in range(0, len(words), per_line):
        row = ", ".join(f"0x{w:0{width}X}" for w in words[i:i + per_line])
        lines.append(f"    {row}" + ("," if i + per_line < len(words) else ""))
    lines.append("};")
    return lines


def render():
    """The text of src/crmath_data.cyr."""
    t = tables()
    out = [
        "# crmath_data.cyr — the tables of src/crmath.cyr (impetus ADR 0011). Generated by scripts/oracle/crtables.py",
        "# (python3 -I scripts/oracle/validate.py . --write) from π and ln 2 computed exactly in integer",
        "# arithmetic and checked against MPFR; do not edit.",
        "#",
        "# Every table is initialized data, read with load64 at a byte offset: there before any call, on every thread.",
        "",
        "# The fast paths' doubles, as bit patterns in typed f64 globals.",
    ]
    for name, what in DOUBLES:
        out.append(f"var _BJ_CR_{name}: f64 = 0x{t[name]:016X};  # {what}")
    out.append("")
    out += table_text("_bj_cr_pio2", t["pio2"], 7, 7,
                      f"π/2 in the slow path's fixed point: {LIMBS} limbs of {LIMB} bits, limb 0 the integer part.")
    out += table_text("_bj_cr_ln2", t["ln2"], 7, 7, f"ln 2 likewise, {LIMBS} limbs.")
    out += table_text("_bj_cr_exp2t", [w for row in t["exp2"] for w in row], 4, 16,
                      f"Phase 1 of exp: 2^(j/64) as hi, lo for j = 0 … {EXP2_N - 1} (16 bytes a row).")
    out.append("")
    return "\n".join(out)


# ── bijli's own: 2/π for src/crmath_ux.cyr's reduction past DBL_MAX (M1 parts 5c-2, 5d-3; M3 part 2d-3c) ──────────
# A 53-bit angle with an unbounded exponent reaches 2^2050 in the Green's function's k·R (k ≤ DBL_MAX, R < 2^1026) and
# 2^4199 in the Hermite–Gaussian field's phase (k ≤ 2^1076.7 times (x² + y²) ≤ 2^2049 times z/(z² + z_R²) ≤ 2^1074).
# Payne–Hanek reduction of an angle below 2^4454 reads 2/π chunks up to index 173: 176 chunks of 28 bits (4,928 bits),
# from π to 5,100 bits.
UX_TWO_OVER_PI_CHUNKS = 176
UX_PREC = 5100
# 1/ln 10 in the slow path's fixed point (M4 part 2d-4b): _bj_ux_log10 multiplies an unbounded ln by it.
UX_LN10_PREC = 1024


def render_ux():
    """The text of src/crmath_ux_data.cyr: 2/π in UX_TWO_OVER_PI_CHUNKS chunks of LIMB bits."""
    pi = Fraction(pi_bits(UX_PREC), 1 << UX_PREC)
    frac_bits = LIMB * UX_TWO_OVER_PI_CHUNKS
    w = int((2 / pi) * (1 << frac_bits))
    chunks = [(w >> (frac_bits - LIMB * (n + 1))) & ((1 << LIMB) - 1) for n in range(UX_TWO_OVER_PI_CHUNKS)]
    out = [
        "# crmath_ux_data.cyr — 2/π for src/crmath_ux.cyr's Payne–Hanek reduction of a 53-bit angle past DBL_MAX (bijli,",
        "# M1 parts 5c-2 and 5d-3, M3 part 2d-3c), and 1/ln 10 for its log10 (M4 part 2d-4b). Generated by",
        "# scripts/oracle/crtables.py's render_ux (validate.py --write) from π and ln 10 computed exactly and checked",
        "# against MPFR; do not edit.",
        "",
        f"# 2/π in {UX_TWO_OVER_PI_CHUNKS} chunks of {LIMB} bits: chunk n is bits 28n + 1 … 28n + 28 after the binary point.",
        "# An initialized array (M3 part 2d-3c): filled by a store64 per chunk, as it was, each statement cost a test",
        "# binary 64 bytes of static data, 11,264 for this table, past the compiler's 128 KiB advisory.",
        f"var _bj_ux_2opi: i64[{UX_TWO_OVER_PI_CHUNKS}] = {{",
    ]
    for n in range(0, len(chunks), 8):
        row = ", ".join(f"0x{v:07X}" for v in chunks[n:n + 8])
        out.append(f"    {row}" + ("," if n + 8 < len(chunks) else ""))
    iv = (1 << (LIMB * (LIMBS - 1) + UX_LN10_PREC)) // ln10_bits(UX_LN10_PREC)
    limbs = [(iv >> (LIMB * (LIMBS - 1 - j))) & ((1 << LIMB) - 1) for j in range(LIMBS)]
    out += ["};", "",
            "# 1/ln 10 in the slow path's fixed point, 14 limbs of 28 bits (limb 0 the integer part), truncated: for",
            f"# _bj_ux_log10 (M4 part 2d-4b), from ln 10 to {UX_LN10_PREC} bits.",
            f"var _bj_ux_ivln10: i64[{LIMBS}] = {{",
            "    " + ", ".join(f"0x{v:07X}" for v in limbs[:7]) + ",",
            "    " + ", ".join(f"0x{v:07X}" for v in limbs[7:]),
            "};", ""]
    return "\n".join(out)

