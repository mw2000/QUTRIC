"""The one style limit that ruff cannot check."""

import ast
from pathlib import Path

ROOT = Path(__file__).parents[1]
FOLDERS = ["benchmarks", "experiments", "fuzz", "papers", "python", "simulations", "tests"]
FUNCTION_LINES_MAX = 70


def test_every_function_fits_on_a_screen():
    paths = [path for folder in FOLDERS for path in sorted((ROOT / folder).rglob("*.py"))]
    assert len(paths) > 40, "the folders have moved"
    too_long = [
        f"{path.relative_to(ROOT)}:{node.lineno} {node.name}"
        for path in paths
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
        if isinstance(node, ast.FunctionDef)
        if node.end_lineno - node.lineno + 1 > FUNCTION_LINES_MAX
    ]
    assert too_long == []
