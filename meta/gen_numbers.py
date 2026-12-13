"""Code generators for statically memoised integer and rational nodes."""

from collections import namedtuple
from math import gcd

from codegen_task import NodeRegistry, write_if_changed

PREMEMOISED_INT_MAX = 1024
PREMEMOISED_INT_MIN = -PREMEMOISED_INT_MAX

PREMEMOISED_RAT_MAP_MAX = 32
assert 0 <= PREMEMOISED_RAT_MAP_MAX <= min(PREMEMOISED_INT_MAX, -PREMEMOISED_INT_MIN)

PREMEMOISED_INT_CPP_FN = "Integer::getStaticMemoised"
PREMEMOISED_RAT_CPP_ARRAY = "staticMemoisedRationals"
PREMEMOISED_RAT_CPP_FN = "Rational::getStaticMemoised"


def generate_integers(registry: NodeRegistry) -> None:
    """Generate statically memoised integer range and table."""
    lines = []
    for i in range(PREMEMOISED_INT_MIN, PREMEMOISED_INT_MAX + 1):
        sign_fn = "Positive" if i >= 0 else "Negative"
        index = registry.claim(f'{PREMEMOISED_INT_CPP_FN}{sign_fn}({abs(i)}).metadata')
        node_type = (
            "TypeIntNativePos" if i > 0
            else "TypeIntNativeNeg" if i < 0
            else "TypeZero"
        )
        lines.append(f"    NativeIntegerNode({index}, {abs(i)}, {node_type}),\n")

    write_if_changed(
        "int_max.inc",
        f"/// The largest integer which is statically memoised, inclusive\n    {PREMEMOISED_INT_MAX}",
    )
    write_if_changed(
        "int_min.inc",
        f"/// The most negative integer magnitude which is statically memoised, inclusive\n    {-PREMEMOISED_INT_MIN}",
    )
    write_if_changed("integer_data.inc", ''.join(lines) + "\n")


def generate_rationals(registry: NodeRegistry) -> None:
    """Generate statically memoised reduced rationals and lookup map."""
    Rational = namedtuple('Rational', 'num den')

    def reduced_rational(num: int, den: int) -> Rational:
        if den < 0:
            num, den = -num, -den
        g = gcd(num, den)
        return Rational(num // g, den // g)

    end = PREMEMOISED_RAT_MAP_MAX + 1
    reduced = {
        r
        for num in range(1, end)
        for den in range(2, end)
        if (r := reduced_rational(num, den)).den > 1
    }

    pos_list = sorted(reduced)
    neg_list = [Rational(-r.num, r.den) for r in reversed(pos_list)]
    rationals_list = [*neg_list, *pos_list]
    indices = {r: idx for idx, r in enumerate(rationals_list)}

    predef_lines = ["/// A list of all unique statically memoised rational numbers\n"]
    for r in rationals_list:
        node_type = "TypeRatNativePos" if r.num > 0 else "TypeRatNativeNeg"
        sign_fn = "Positive" if r.num > 0 else "Negative"
        index = registry.claim(f'{PREMEMOISED_RAT_CPP_FN}{sign_fn}({abs(r.num)}, {r.den})')
        predef_lines.append(f"    NativeRationalNode({index}, {abs(r.num)}, {r.den}, {node_type}),\n")

    def lookup_expr(num: int, den: int) -> str:
        if den == 0:
            return "nullptr"
        r = reduced_rational(num, den)
        if r.num == 0 or r.den == 1:
            sign_fn = "Positive" if r.num * r.den >= 0 else "Negative"
            return f"&{PREMEMOISED_INT_CPP_FN}{sign_fn}({abs(r.num)}).metadata"
        return f"&{PREMEMOISED_RAT_CPP_ARRAY}[{indices[r]}].metadata"

    map_lines = ["/// A map from (num, den) => address of canonical statically memoised number.\n"]
    for num in range(-PREMEMOISED_RAT_MAP_MAX, 1):
        for den in reversed(range(0, end)):
            if num == 0 and den == 0:
                break
            map_lines.append(f"    /* -{abs(num)}/{den} */ {lookup_expr(num, den)},\n")
    for num in range(0, end):
        for den in range(0, end):
            map_lines.append(f"    /* {num}/{den} */ {lookup_expr(num, den)},\n")
    map_lines.append('\n')

    write_if_changed(
        "rational_max_term.inc",
        "/// The maximum magnitude of a statically memoised fraction term (numerator or denominator).\n"
        "/// This range is inclusive. Numbers with terms outside this range must be dynamically memoised.\n"
        f"    {PREMEMOISED_RAT_MAP_MAX}",
    )
    write_if_changed(
        "rational_count.inc",
        f"/// Total number of statically memoised rational numbers\n    {len(rationals_list)}\n",
    )
    write_if_changed("rational_data.inc", ''.join(predef_lines))
    write_if_changed("rational_map.inc", ''.join(map_lines))
