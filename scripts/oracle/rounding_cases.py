"""tests/rounding_data.cyr: hard-to-round arguments of the correctly rounded functions bijli computes on (ganita's,
through src/mathx.cyr), each with its result from MPFR (mpfr_ref.py), for tests/crmath.tcyr and tests/crmath_bijli.tcyr.

cr_verify.py compares each function with MPFR on 100,000 arguments or more where MPFR is at hand; this table lets every
`cyrius test` hold the hardest ones, on its own target, without MPFR. The arguments:
- published hard cases: exp's and ln's (Lefevre-Muller), arctangent's, and pow's (Hubrecht, Jeannerod and Zimmermann,
  "Towards a correctly-rounded and fast power function in binary64 arithmetic", ARITH 2023);
- the hardest six of 4,000,000 seeded arguments a function (MPFR at 200 bits): each exact value lies between 2^-19 and
  2^-28 ulp from the midpoint of two doubles, so about 72 to 81 bits decide it;
- the last arguments either side of a function's thresholds, and pow's exact ties.

validate.py writes the table (--write) and checks it.
"""
import mpfr_ref


def _h(*xs):
    return [float.fromhex(x) for x in xs]


def _edge(x):
    """x and its neighbours."""
    b = mpfr_ref.bits(x)
    return [mpfr_ref.from_bits(b - 1), x, mpfr_ref.from_bits(b + 1)]


def _signed(xs):
    return xs + [-x for x in xs]


_EXP = _h("-0x1.ed318efb627eap-27", "-0x1.4000000000032p-46", "-0x1.0000000000001p-51", "0x1.fffffffffffffp-53",
          "0x1.fffffffffff80p-46", "0x1.1ffffffffffafp-45", "0x1.83d4bcdebb3f4p+2")
_EXPM1 = _h("-0x1.22a692ceb7c9cp+5", "0x1.56cf7b2acd204p+7", "0x1.8feef0a2d68b8p+8", "-0x1.f30e5765d0affp-5",
            "0x1.0df84364090d5p+0", "0x1.fc8cb29546bf8p+6")

ONE = [  # (table, name, MPFR's name, arguments)
    ("_T_RN_EXP", "exp", "exp",
     _signed(_EXP) + _h("0x1.221e79110f07ep-9", "0x1.56cf7b2acd204p+7", "-0x1.36ba325e0022dp+9",
                        "-0x1.2df7133cab5f4p+9", "0x1.fc8cb29546bf8p+6", "0x1.8feef0a2d68b8p+8")
     + _edge(709.782712893384) + _edge(-745.1332191019411)),
    ("_T_RN_EXPM1", "exp_m1", "expm1", _signed(_EXP) + _EXPM1 + _edge(709.782712893384) + _edge(-37.42994775023704)),
    ("_T_RN_LN", "ln", "log",
     _h("0x1.ea71d85cee020p-509", "0x1.9476e304cd7c7p-384", "0x1.26e9c4d327960p-232", "0x1.613955dc802f8p-35",
        "0x1.62a88613629b6p+678", "0x1.7654e9455d690p+0", "0x1.57993593f1e2cp-621", "0x1.7757236f22cbdp-358",
        "0x1.dd47dc6a37d84p+768", "0x1.b92ca942e1169p+1", "0x1.b75c9bae63ac2p-2")
     + _edge(1.0) + [5e-324, 1.7976931348623157e308]),
    ("_T_RN_LOG10", "log10", "log10",
     _h("0x1.6bae45b9392b4p+94", "0x1.113661488816bp+1", "0x1.95c30d60270b2p-1", "0x1.687685efb03eep+637",
        "0x1.c6be10a7e3efap-73", "0x1.901c76e5caa20p+1") + _edge(1.0) + _edge(1e15) + [5e-324, 1.7976931348623157e308]),
    ("_T_RN_SIN", "sin", "sin",
     _signed(_h("0x1.00d9baab2ee48p+19", "0x1.e73ea645b138cp+10", "0x1.29fb4caac5f16p+6", "0x1.45433dd2f2d15p+1",
                "0x1.95f5d0ebfed6cp-4", "0x1.048318008e9aap+14"))),
    ("_T_RN_COS", "cos", "cos",
     _signed(_h("0x1.9edc941d802f7p+3", "0x1.ed15d10293b2bp+13", "0x1.fb9ab3820da4p+17", "0x1.30f963606f62ep+20",
                "0x1.a45ef66f5497fp+12", "0x1.6116e3815214ap-5"))),
    ("_T_RN_TAN", "tan", "tan",
     _signed(_h("0x1.fd25ce9f06948p+190", "0x1.a4e866718e53ap+10", "0x1.ad85d98420c62p-3", "0x1.69b3757b670cep+3",
                "0x1.1b3c9ca2c5d11p+630", "0x1.e093c9abeee66p+210"))),
    ("_T_RN_ASIN", "asin", "asin",
     _signed(_h("0x1.3a2ca034124d4p-2", "0x1.b231119bf0efp-1", "0x1.d3d44f071cdf2p-10", "0x1.06325963e21ep-4",
                "0x1.03ca6087de856p-1", "0x1.bce7e665df5a2p-1", "0x1.fffffffffffffp-1"))),
    ("_T_RN_ACOS", "acos", "acos",
     _h("0x1.b3d674d090864p-2", "-0x1.aaa99be8c41b2p-2", "0x1.1b0efcac14be6p-1", "-0x1.c1fe305cd1624p-2",
        "-0x1.589822fce0346p-1", "-0x1.00a6d8b854207p-4", "0x1.fffffffffffffp-1", "-0x1.fffffffffffffp-1")),
    ("_T_RN_ATAN", "atan", "atan",
     _signed(_h("0x1.e000000000546p-21", "0x1.22e8d75e2bc7fp-11", "0x1.a933fe176b375p-3", "0x1.7ba49f739829fp-1",
                "0x1.06b8e2c3cc000p+52", "0x1.23f5b64085dd8p+7", "0x1.8cc9d1d637329p-12", "0x1.8f900c6b30f99p+8",
                "0x1.f818d04c14284p-10", "0x1.4f4f8592d6bb3p+6", "0x1.796375b7e0e23p+7"))),
]

TWO = [  # (table, name, MPFR's name, argument pairs)
    ("_T_RN_ATAN2", "atan2(x, y)", "atan2",
     [tuple(_h(*p)) for p in (
         ("-0x1.fb621df3dfac6p+3", "0x1.14a89f3c8185ep-1"), ("0x1.eed06e9846b4p+0", "0x1.4a363295b1bc5p+3"),
         ("-0x1.abea1e5cc77f5p+2", "-0x1.485611802038bp-1"), ("-0x1.fcd8fb4d79ec1p-3", "0x1.5668a7ff78b76p+1"),
         ("0x1.242cb60766cddp-2", "-0x1.7055e4f6668c9p-1"), ("0x1.54ed02a784f71p+1", "-0x1.b0697bdcf9596p-2"))]),
    ("_T_RN_POW", "x^y", "pow",
     [tuple(_h(*p)) for p in (
         ("0x1.0fbcd29b56829p-1", "0x1.57347b643eac2p-1"), ("0x1.30b3e414e3d3bp-1", "0x1.a6c0a38da8066p-1"),
         ("0x1.470574d68e0afp+1", "0x1.02e0706205c0ep+1"), ("0x1.f80b060553772p-1", "0x1.99cp+13"),
         ("0x1.524ebae943097p+1", "0x1.ep-2"),
         ("0x1.baf2169ee4d8p+2", "-0x1.cd115ba63c19p+0"), ("0x1.1ea6d26c43e74p+2", "-0x1.524bf94dc9708p+1"),
         ("0x1.9304c853e192p+1", "-0x1.07babd3ec280ap+4"), ("0x1.af72ac7ffe8d2p+1", "0x1.b5c29485ec4f8p+2"),
         ("0x1.567023c919857p+2", "0x1.256a012ee0ad2p+3"), ("0x1.e7bcc9b46821fp+2", "-0x1.53cb9372d6ac8p+1"))] + [(25.0, 11.5), (0.5, 1075.0)]),
]


def _w(x):
    return f"0x{mpfr_ref.bits(x):016X}"


def render() -> str:
    """The text of tests/rounding_data.cyr."""
    out = ["# rounding_data.cyr — hard-to-round arguments and their correctly rounded results, for tests/crmath.tcyr",
           "# and tests/crmath_bijli.tcyr.",
           "#",
           "# GENERATED from MPFR by scripts/oracle/rounding_cases.py. Regenerate:",
           "# python3 -I -B scripts/oracle/validate.py . --write", ""]
    for table, name, fn, xs in ONE:
        out += [f"# {name}: (x, result).", f"const {table}_N = {len(xs)};", f"var {table}: i64[{2 * len(xs)}] = {{"]
        rows = [f"    {_w(x)}, {_w(mpfr_ref.cr(fn, x))}" for x in xs]
        out += [r + "," for r in rows[:-1]] + [rows[-1], "};", ""]
    for table, name, fn, ps in TWO:
        out += [f"# {name}: (x, y, result).", f"const {table}_N = {len(ps)};", f"var {table}: i64[{3 * len(ps)}] = {{"]
        rows = [f"    {_w(x)}, {_w(y)}, {_w(mpfr_ref.cr2(fn, x, y))}" for x, y in ps]
        out += [r + "," for r in rows[:-1]] + [rows[-1], "};", ""]
    return "\n".join(out[:-1]) + "\n"
