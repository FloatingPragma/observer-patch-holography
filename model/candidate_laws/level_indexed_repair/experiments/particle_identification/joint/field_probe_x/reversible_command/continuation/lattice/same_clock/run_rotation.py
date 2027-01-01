"""Three physical drives on each mount, changing only the selected donors."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RUN = run_path(str(HERE / "run_later.py"))


def sequence():
    opening = ["ZN", "NZ", "NZ", "ZN"]
    biased = [x + y for x, y in product("WPZZ", repeat=2)]
    paired = [w for pair in product(RUN["WORDS"], repeat=2) for w in pair]
    return opening + biased + paired


def acquire():
    archive = {}
    for name, leaves in (("original", "WPZ"), ("forward", "PZW"), ("reverse", "ZWP")):
        print(name, flush=True)
        rotation = str.maketrans("WPZ", leaves)
        archive[name] = json.loads(
            RUN["pack"]([w.translate(rotation) for w in sequence()])
        )
    return json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a missing archive.")
    path = HERE / "rotation.json.gz"
    raw = acquire()
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
