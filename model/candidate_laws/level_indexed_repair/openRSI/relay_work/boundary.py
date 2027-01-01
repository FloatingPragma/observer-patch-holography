"""Buy at the first usable threshold and where the fixed observation window ends."""

from pathlib import Path
from runpy import run_path

M = (3, 4, 5, 6, 7, 95, 96, 97, 98, 99, 100, 101)


if __name__ == "__main__":
    source = run_path(str(Path(__file__).resolve().with_name("source.py")))
    source["collect"](M, "boundary.json.gz")
