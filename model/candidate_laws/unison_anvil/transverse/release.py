"""Run the independent comparison in PLAN.md."""

from pathlib import Path
import sys
from .law import run

BOOK = ((1, 132192), (1, 133192), (2, 132193))

if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), BOOK, control=True)
