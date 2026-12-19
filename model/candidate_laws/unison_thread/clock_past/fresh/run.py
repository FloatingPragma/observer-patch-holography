"""Generate one registered ordinary sphere with both complete legal replays."""

from pathlib import Path
import sys
from ...passage import settle

HERE = Path(__file__).parent
BOOK = ([(3, 1663001)], HERE / "PLAN.md")
KEY = "L3-1663001"


if __name__ == "__main__":
    settle.generate(Path(sys.argv[1]), Path(sys.argv[2]), BOOK)
