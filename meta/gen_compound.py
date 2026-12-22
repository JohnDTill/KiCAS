"""Code generator for statically memoised compound (binary & n-ary) nodes."""

from codegen_task import NodeRegistry, write_if_changed

_HALF = "Rational::getStaticMemoisedPositive(1, 2)"
_NEG_ONE = "Integer::getStaticMemoisedNegative(1).metadata"

# (name, node_type, lhs_expr, rhs_expr)
STATIC_BINARY_NODES: list[tuple[str, str, str, str]] = [
    ("SQRT_1_2", "TypeScalarPower", _HALF, _HALF),
    ("SQRT_3_4", "TypeScalarPower", "Rational::getStaticMemoisedPositive(3, 4)", _HALF),
    ("SQRT_5_16", "TypeScalarPower", "Rational::getStaticMemoisedPositive(5, 16)", _HALF),
    ("SQRT_3_8", "TypeScalarPower", "Rational::getStaticMemoisedPositive(3, 8)", _HALF),
    ("SQRT_1_8", "TypeScalarPower", "Rational::getStaticMemoisedPositive(1, 8)", _HALF),
    ("SQRT_3", "TypeScalarPower", "Integer::getStaticMemoisedPositive(3).metadata", _HALF),
    ("SQRT_1_3", "TypeScalarPower", "Rational::getStaticMemoisedPositive(1, 3)", _HALF),
]

# (name, node_type, arg0_expr, arg1_expr)
STATIC_NARY_UNORDERED_NODES: list[tuple[str, str, str, str]] = [
    # Exact angles (rational multiples of π)
    ("PI_OVER_2", "TypeScalarMul", _HALF, "PI"),
    ("NEG_PI_OVER_2", "TypeScalarMul", "Rational::getStaticMemoisedNegative(1, 2)", "PI"),
    ("PI_OVER_3", "TypeScalarMul", "Rational::getStaticMemoisedPositive(1, 3)", "PI"),
    ("PI_OVER_4", "TypeScalarMul", "Rational::getStaticMemoisedPositive(1, 4)", "PI"),
    ("PI_OVER_5", "TypeScalarMul", "Rational::getStaticMemoisedPositive(1, 5)", "PI"),
    ("TWO_PI_OVER_5", "TypeScalarMul", "Rational::getStaticMemoisedPositive(2, 5)", "PI"),
    ("PI_OVER_6", "TypeScalarMul", "Rational::getStaticMemoisedPositive(1, 6)", "PI"),
    ("PI_OVER_12", "TypeScalarMul", "Rational::getStaticMemoisedPositive(1, 12)", "PI"),
    ("FIVE_PI_OVER_12", "TypeScalarMul", "Rational::getStaticMemoisedPositive(5, 12)", "PI"),
    # Negated exact radicals
    ("NEG_SQRT_1_2", "TypeScalarMul", _NEG_ONE, "SQRT_1_2.metadata"),
    ("NEG_SQRT_3_4", "TypeScalarMul", _NEG_ONE, "SQRT_3_4.metadata"),
    ("NEG_SQRT_5_16", "TypeScalarMul", _NEG_ONE, "SQRT_5_16.metadata"),
    ("NEG_SQRT_3_8", "TypeScalarMul", _NEG_ONE, "SQRT_3_8.metadata"),
    ("NEG_SQRT_1_8", "TypeScalarMul", _NEG_ONE, "SQRT_1_8.metadata"),
    # Exact unnested cosine sums / differences (cos(π/5), cos(2π/5), cos(π/12), cos(5π/12) and negations)
    ("COS_PI_OVER_5", "TypeScalarAdd", "Rational::getStaticMemoisedPositive(1, 4)", "SQRT_5_16.metadata"),
    ("NEG_COS_PI_OVER_5", "TypeScalarAdd", "Rational::getStaticMemoisedNegative(1, 4)", "NEG_SQRT_5_16.metadata"),
    ("COS_TWO_PI_OVER_5", "TypeScalarAdd", "Rational::getStaticMemoisedNegative(1, 4)", "SQRT_5_16.metadata"),
    ("NEG_COS_TWO_PI_OVER_5", "TypeScalarAdd", "Rational::getStaticMemoisedPositive(1, 4)", "NEG_SQRT_5_16.metadata"),
    ("COS_PI_OVER_12", "TypeScalarAdd", "SQRT_3_8.metadata", "SQRT_1_8.metadata"),
    ("NEG_COS_PI_OVER_12", "TypeScalarAdd", "NEG_SQRT_3_8.metadata", "NEG_SQRT_1_8.metadata"),
    ("COS_FIVE_PI_OVER_12", "TypeScalarAdd", "SQRT_3_8.metadata", "NEG_SQRT_1_8.metadata"),
    ("NEG_COS_FIVE_PI_OVER_12", "TypeScalarAdd", "NEG_SQRT_3_8.metadata", "SQRT_1_8.metadata"),
]


def generate_compound(registry: NodeRegistry) -> None:
    """Generate constexpr declarations and registries for static binary and n-ary nodes."""
    binary_decls = ["/// Statically memoised binary nodes\n"]
    binary_ptrs = []
    for name, node_type, lhs, rhs in STATIC_BINARY_NODES:
        index = registry.claim(f"{name}.metadata")
        binary_decls.append(
            f"inline constexpr BinaryNode {name} = BinaryNode::constexprConstruct<{node_type}>(\n"
            f"    {index}, {lhs}, {rhs});\n"
        )
        binary_ptrs.append(f"    &{name},")

    binary_decls.append(
        f"\ninline constexpr std::array<const BinaryNode*, {len(STATIC_BINARY_NODES)}> kStaticBinaryNodes = {{\n"
        + "\n".join(binary_ptrs)
        + "\n};\n"
    )
    write_if_changed("static_binary_decl.inc", "".join(binary_decls))

    nary_decls = ["/// Statically memoised unordered n-ary nodes\n"]
    nary_ptrs = []
    for name, node_type, arg0, arg1 in STATIC_NARY_UNORDERED_NODES:
        index = registry.claim(f"{name}.metadata")
        nary_decls.append(
            f"inline constexpr StaticNaryNode<2> {name} = StaticNaryNode<2>::constexprConstruct<{node_type}>(\n"
            f"    {index}, {arg0}, {arg1});\n"
        )
        nary_ptrs.append(f"    &{name},")

    nary_decls.append(
        f"\ninline constexpr std::array<const StaticNaryNode<2>*, {len(STATIC_NARY_UNORDERED_NODES)}> kStaticNaryUnorderedNodes = {{\n"
        + "\n".join(nary_ptrs)
        + "\n};\n"
    )
    write_if_changed("static_nary_decl.inc", "".join(nary_decls))
