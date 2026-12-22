"""Generate nodes statically to bypass dynamic memoisation of common values."""

from codegen_task import NodeRegistry, write_if_changed
from gen_compound import generate_compound
from gen_numbers import generate_integers, generate_rationals
from gen_operators import (
    generate_binary,
    generate_constants,
    generate_nary,
    generate_unary,
    load_node_types,
)


def main() -> None:
    node_types = load_node_types()
    registry = NodeRegistry()

    generate_constants(node_types, registry)
    generate_integers(registry)
    generate_rationals(registry)
    generate_compound(registry)
    generate_unary(node_types)
    generate_binary(node_types)
    generate_nary(node_types)

    write_if_changed(
        "cnt_static_memoised.inc",
        f"/// The total number of statically memoised nodes\n    {registry.count}",
    )
    write_if_changed(
        "static_memoised_nodes.inc",
        f"/// List of all statically memoised nodes in order of index\n{registry.render_list()}",
    )


if __name__ == "__main__":
    main()
