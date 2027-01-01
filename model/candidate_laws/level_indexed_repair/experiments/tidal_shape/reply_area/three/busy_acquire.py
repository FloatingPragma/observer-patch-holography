"""Vary the number of workers between the grant and the observed entrance."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    extensions = run_path(str(HERE / "moved_acquire.py"))["EXTENSIONS"]
    run_path(str(HERE / "acquire.py"))["main"](
        "busy.json.gz", extensions, budgets=[9000, 24000, 63000, 160000]
    )
