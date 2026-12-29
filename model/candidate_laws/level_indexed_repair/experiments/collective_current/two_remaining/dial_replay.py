"""Replay the archived dial sample and acquire two independent bounded openings."""

import gzip
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
CONTACT = HERE.parent / "flight_clocks/contact_clocks"
FILE = HERE / "dial.json.gz"


def replay():
    sys.path.insert(0, str(CONTACT))
    capture = run_path(str(CONTACT / "acquire.py"))
    archived = [capture["capture"](options, True) for options in capture["transfer"]()]
    assert capture["encode"](archived) == gzip.decompress((CONTACT / "pointer-books.json.gz").read_bytes())
    original = archived[-1]["settings"]
    fresh = [capture["capture"](dict(original, seed=s), True) for s in (7482, 7483)]
    return capture["encode"](fresh)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options to verify both archives.")
    raw = replay()
    print(sha256(raw).hexdigest())
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
