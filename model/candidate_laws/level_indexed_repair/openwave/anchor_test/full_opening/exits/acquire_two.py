"""Use the same ordinary acquisition with two fixed listeners and one probe."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
import json
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_remote.py"))
PLAN = "73679b07d0fb50eb31d1647586d1b800027a029e2b753712ed129a8795ee750c"


def capture(seed):
    return A["record"](seed, probes=(26,), listeners=(12, 13, 16, 17))


def main():
    assert sha256((HERE / "TWO_PLAN.md").read_bytes()).hexdigest() == PLAN
    with ProcessPoolExecutor(max_workers=4) as pool:
        data = list(pool.map(capture, range(384, 2432), chunksize=8))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "two.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, compresslevel=4, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest(), len(raw))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    main()
