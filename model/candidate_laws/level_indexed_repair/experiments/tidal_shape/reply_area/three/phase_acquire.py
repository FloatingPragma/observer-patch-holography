"""Collect the fourteen initial credits on the original opposite-side feeder."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
if __name__ == "__main__":
    extensions = run_path(str(HERE / "moved_acquire.py"))["EXTENSIONS"]
    run_path(str(HERE / "acquire.py"))["main"]("phase.json.gz", extensions, phases=True)
