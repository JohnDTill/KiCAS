"""Code generators for constant, unary, binary, and n-ary node types."""

from collections import namedtuple
import csv
import itertools
from pathlib import Path

from codegen_task import NodeRegistry, write_if_changed

NODE_TYPES_FILE = Path(__file__).resolve().parent / "node_types.csv"


def load_node_types(csv_filepath: Path = NODE_TYPES_FILE):
    """Parse a CSV file with headers into a list of named tuples."""
    with open(csv_filepath, encoding="utf-8") as csv_file:
        reader = csv.reader(csv_file)
        headers = [header.replace(' ', '_') for header in next(reader)]
        Entry = namedtuple("Entry", (' '.join(headers)).lower())
        return [Entry(*row) for row in reader]


def _format_types(type_names: list[str]) -> str:
    if not type_names:
        return ""
    return ',\n'.join(type_names) + ','


def _format_cases(type_names: list[str]) -> str:
    if not type_names:
        return ""
    return 'case ' + ':\ncase '.join(type_names) + ':\n    return true;'


def _filter_by_arity(node_types, arity: str):
    nodes = [n for n in node_types if n.arity == arity]
    if arity in ("Binary", "N-ary"):
        for n in nodes:
            if n.commutative not in ('Y', 'N'):
                raise ValueError(
                    f"Invalid commutative value '{n.commutative}' for {arity} node '{n.name}'; expected 'Y' or 'N'"
                )
    all_types = [f"Type{n.name}" for n in nodes]
    comm = [f"Type{n.name}" for n in nodes if n.commutative == 'Y']
    noncomm = [f"Type{n.name}" for n in nodes if n.commutative == 'N']
    return all_types, comm, noncomm


def generate_constants(node_types, registry: NodeRegistry, source: Path = NODE_TYPES_FILE) -> None:
    """Generate enum entries and constexpr declarations for constant nodes."""
    constants = [n.name for n in node_types if n.arity == "Constant"]
    constant_types = [f"TypeLiteral{c}" for c in constants]
    constant_nodes = '\n'.join(
        f"inline constexpr Metadata {name}({registry.claim(name)}, {ctype});"
        for name, ctype in zip((c.upper() for c in constants), constant_types)
    )

    write_if_changed(
        "constants_types.inc",
        f"/// Enumeration of types for constant nodes\n{_format_types(constant_types)}",
        inputs=(source,),
    )
    write_if_changed(
        "constants_decl.inc",
        f"/// Declarations for constant nodes\n{constant_nodes}",
        inputs=(source,),
    )


def generate_unary(node_types, source: Path = NODE_TYPES_FILE) -> None:
    """Generate enum entries, switch cases, and template instantiations for unary nodes."""
    all_types, _, _ = _filter_by_arity(node_types, "Unary")
    methods = [
        ("createUnary", "(const Metadata& child, NodePool& pool)"),
        ("memoiseUnary", "(const Metadata& child, NodePool& pool)"),
        ("memoiseUnaryNodeFromSamePoolNoCopy", "(const UnaryNode& node, NodePool& pool)"),
    ]
    instantiations = '\n'.join(
        f"template const UnaryNode& Unary::{method}<{node}>{sig};"
        for node, (method, sig) in itertools.product(all_types, methods)
    )

    write_if_changed("unary_types.inc", _format_types(all_types), inputs=(source,))
    write_if_changed("unary_cases.inc", _format_cases(all_types), inputs=(source,))
    write_if_changed("unary_instantiations.inc", instantiations, inputs=(source,))


def generate_binary(node_types, source: Path = NODE_TYPES_FILE) -> None:
    """Generate enum entries, switch cases, and template instantiations for binary nodes."""
    all_types, comm, noncomm = _filter_by_arity(node_types, "Binary")
    methods = [
        ("createBinary", "(const Metadata& lhs, const Metadata& rhs, NodePool& pool)"),
        ("memoiseBinary", "(const Metadata& lhs, const Metadata& rhs, NodePool& pool)"),
        ("memoiseBinaryNodeFromSamePoolNoCopy", "(const BinaryNode& node, NodePool& pool)"),
    ]
    instantiations = '\n'.join(
        f"template const BinaryNode& Binary::{method}<{node}>{sig};"
        for node, (method, sig) in itertools.product(all_types, methods)
    )

    write_if_changed("binary_types.inc", _format_types(all_types), inputs=(source,))
    write_if_changed("binary_cases.inc", _format_cases(all_types), inputs=(source,))
    write_if_changed("binary_cases_commutative.inc", _format_cases(comm), inputs=(source,))
    write_if_changed("binary_cases_noncommutative.inc", _format_cases(noncomm), inputs=(source,))
    write_if_changed("binary_instantiations.inc", instantiations, inputs=(source,))


def generate_nary(node_types, source: Path = NODE_TYPES_FILE) -> None:
    """Generate enum entries, switch cases, and template instantiations for n-ary nodes."""
    all_types, comm, noncomm = _filter_by_arity(node_types, "N-ary")
    methods = [
        ("memoiseNary", "(std::span<const Metadata* const> kids, NodePool& pool)"),
        ("memoiseNaryNodeFromSamePoolNoCopy", "(const NaryNode& node, NodePool& pool)"),
    ]

    lines = [
        f"template const NaryNode& Nary::createNary<{node}>(std::span<const Metadata* const> kids, NodePool& pool);"
        for node in all_types
    ]
    for method, sig in methods:
        for node in all_types:
            order = "Ordered" if node in noncomm else "Unordered"
            lines.append(f"template const NaryNode& Nary::{method}{order}<{node}>{sig};")

    lines.append("")
    lines.append("#ifdef SUPPORT_NONUNIQUE_UNSORTED")
    for method, sig in methods:
        for node in comm:
            lines.append(f"template const NaryNode& Nary::{method}UnorderedNonunique<{node}>{sig};")
    lines.append("#endif  // #ifdef SUPPORT_NONUNIQUE_UNSORTED\n")

    write_if_changed("nary_types.inc", _format_types(all_types), inputs=(source,))
    write_if_changed("nary_cases.inc", _format_cases(all_types), inputs=(source,))
    write_if_changed("nary_cases_commutative.inc", _format_cases(comm), inputs=(source,))
    write_if_changed("nary_cases_noncommutative.inc", _format_cases(noncomm), inputs=(source,))
    write_if_changed("nary_instantiations.inc", '\n'.join(lines), inputs=(source,))
