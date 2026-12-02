"""Static structural and syntax check for the published coursework notebook.

This check does not download GEO data, run Scanpy, or reproduce the figures.
"""
from __future__ import annotations

import ast
import json
from pathlib import Path

NOTEBOOK = Path(__file__).resolve().parents[1] / "notebooks" / "gene_expression_analysis.ipynb"


def main() -> None:
    notebook = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    assert notebook.get("nbformat") == 4, "Expected Jupyter notebook format 4"
    cells = notebook.get("cells")
    assert isinstance(cells, list) and cells, "Notebook has no cells"
    code_count = 0
    for index, cell in enumerate(cells):
        assert cell.get("cell_type") in {"code", "markdown", "raw"}, f"Bad cell {index}"
        source = cell.get("source", "")
        assert isinstance(source, (list, str)), f"Bad source in cell {index}"
        source_text = "".join(source) if isinstance(source, list) else source
        if cell["cell_type"] != "code":
            continue
        code_count += 1
        assert cell.get("outputs", []) == [], f"Unexpected outputs in cell {index}"
        assert cell.get("execution_count") is None, f"Execution count in cell {index}"
        # IPython-only pip commands and shell escapes are deliberately ignored
        # for this Python syntax check; the original Colab execution is not tested.
        python_only = "\n".join(
            line if not line.lstrip().startswith(("%", "!")) else "# IPython command"
            for line in source_text.splitlines()
        )
        try:
            ast.parse(python_only, filename=f"cell_{index}.py")
        except SyntaxError as exc:
            raise AssertionError(f"Python syntax error in cell {index}: {exc}") from exc
    assert code_count >= 10, "Unexpectedly few code cells"
    print(f"Notebook structure and Python syntax verified: {len(cells)} cells, {code_count} code cells.")
    print("Note: scientific analysis and data downloads were not executed.")


if __name__ == "__main__":
    main()
