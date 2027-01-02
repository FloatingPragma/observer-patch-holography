"""Read the same ordinal contacts after releasing a second unit at each cut."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "3d252de1f9bb780e085ac704349aafc3f09392ff3fa567dde8f904fcbc8cf508"

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    assert sha256((HERE / "later_plan.md").read_bytes()).hexdigest() == PLAN
    raw = run_path(str(HERE / "phases.py"))["acquire"](True, 10)
    target = HERE / "later.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
