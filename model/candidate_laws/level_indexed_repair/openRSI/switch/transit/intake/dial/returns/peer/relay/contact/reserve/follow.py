"""Repeat the reserve measurements at 69 and 96 on S, D and P."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def acquire():
    setup = run_path(str(HERE / "acquire.py"))
    base = setup["EXTRA"]["orders"](setup["ROW"]["start"])
    subset = run_path(str(HERE.parent / "seventeen.py"))["NAMES"]
    plans = {
        "S": base,
        "D": {k: v + ((None, 33, 1),) for k, v in base.items()},
        "P": {k: base[k] + ((None, 54, 1), (None, 75, 1)) for k in subset},
    }
    ordinary = {}
    orders = {}
    for panel, filename in (("S", "extra"), ("D", "double"), ("P", "seventeen")):
        original = json.loads(
            decompress((HERE.parent / (filename + ".json.gz")).read_bytes())
        )
        assert original.keys() == plans[panel].keys()
        for label, branch in plans[panel].items():
            tag = panel + "/" + label
            orders[tag] = branch
            ordinary[tag] = original[label][0]

    def run(reverse):
        return setup["capture"](reverse, orders=orders, reference=ordinary)

    rows = run(False)
    assert run(True) == rows
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "follow.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(rows), len(raw), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    acquire()
