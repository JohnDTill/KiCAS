"""Common helpers for generating C++ .inc files in src/generated/."""

import inspect
import logging
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)

META_DIR = Path(__file__).resolve().parent
OUT_DIR = META_DIR.parent / "src" / "generated"
PREFIX = "ki_cas_constexpr_memoised_node_codegen_"


class NodeRegistry:
    """Tracks statically memoised nodes and assigns sequential indices."""

    def __init__(self) -> None:
        self.nodes: list[str] = []

    def claim(self, node_expr: str) -> int:
        index = len(self.nodes)
        self.nodes.append(node_expr)
        return index

    @property
    def count(self) -> int:
        return len(self.nodes)

    def render_list(self) -> str:
        return '\n'.join(f'    &{node},' for node in self.nodes)


def _format_header(script_name: str, inputs: tuple[Path, ...]) -> str:
    header = (
        "// CODEGEN FILE\n"
        "\n"
        "/*\n"
        "    This file is automatically written during the build process.\n"
        "\n"
        f"       Generation Script: {script_name}\n"
    )
    if len(inputs) == 1:
        header += f"           Scanned Input: {inputs[0].name}\n"
    elif len(inputs) > 1:
        header += "           Scanned Inputs:\n"
        for input_file in inputs:
            header += f"               {input_file.name}\n"
    header += "*/\n\n"
    return header


def write_if_changed(suffix: str, content: str, *, inputs: tuple[Path, ...] = ()) -> None:
    """Write a generated .inc file only if its contents have changed."""
    caller_file = Path(inspect.currentframe().f_back.f_code.co_filename).name
    path = OUT_DIR / f"{PREFIX}{suffix}"
    full = _format_header(caller_file, inputs) + content
    if path.exists() and path.read_text(encoding="utf-8") == full:
        return
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(full, encoding="utf-8")
    logging.info("Wrote %s", path)
