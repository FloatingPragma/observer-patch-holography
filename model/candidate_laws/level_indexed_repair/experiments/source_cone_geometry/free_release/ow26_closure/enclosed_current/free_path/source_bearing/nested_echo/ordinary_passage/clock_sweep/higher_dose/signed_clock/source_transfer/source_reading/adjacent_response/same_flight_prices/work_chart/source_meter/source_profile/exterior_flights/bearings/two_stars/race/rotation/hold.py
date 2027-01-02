"""Change only the first setup purchase of the two-donor forecast."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "ee7b34a29cec613a6cd4c568e9077a96abd9eb287117959d7f911a452bf9866f"

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    assert (
        sha256(
            (HERE / "PREDICT.md").read_bytes() + (HERE / "fixed.py").read_bytes()
        ).hexdigest()
        == PLAN
    )
    raw = run_path(str(HERE / "double.py"))["acquire"](166)
    path = HERE / "hold.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Both traversals", sha256(raw).hexdigest())
