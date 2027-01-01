"""Check longer releases with the same charts and a single larger deposit."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
STREAM = (
    HERE.parents[3]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream"
)
ACQ = run_path(str(STREAM / "acquire.py"))
if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Optional --record creates an archive once."
        )
    rows = [
        ACQ["acquire"](level, p, 1_760_000) for level in (2, 202) for p in (False, True)
    ]
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "long.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
