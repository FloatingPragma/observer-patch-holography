"""Only the incoming path changes. See MOVE.md."""

from pathlib import Path
from runpy import run_path

EXTENSIONS = {2: [60, 51, 54, 53], 202: [42, 65, 92, 127]}

if __name__ == "__main__":
    run_path(str(Path(__file__).with_name("acquire.py")))["main"](
        "moved.json.gz", EXTENSIONS
    )
