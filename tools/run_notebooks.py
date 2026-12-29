"""Run every notebook in notebooks/ by executing its code cells in order.

Needs only the standard library plus what the notebooks import (NumPy, SciPy).
Every check in the notebooks is an assert, so a notebook that runs to the end has passed.
Usage: python tools/run_notebooks.py
"""
import json, pathlib, sys, traceback

root = pathlib.Path(__file__).resolve().parent.parent
failed = []
for nb_path in sorted((root / "notebooks").glob("*.ipynb")):
    nb = json.loads(nb_path.read_text(encoding="utf-8"))
    ns = {"__name__": "__main__"}
    try:
        for cell in nb["cells"]:
            if cell["cell_type"] == "code":
                src = "".join(cell["source"])
                exec(compile(src, f"{nb_path.name}", "exec"), ns)
        print(f"passed  {nb_path.name}")
    except Exception:
        failed.append(nb_path.name)
        print(f"FAILED  {nb_path.name}")
        traceback.print_exc()
sys.exit(1 if failed else 0)
