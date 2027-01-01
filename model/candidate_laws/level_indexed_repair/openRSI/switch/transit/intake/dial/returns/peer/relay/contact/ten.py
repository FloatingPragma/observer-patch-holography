"""Test the local time assignments on ten and eleven buyers with three pairs of neighbours."""

from gzip import GzipFile, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PAIRS = ((77, 106), (96, 168), (135, 215))
LOADS = ((),) + tuple(q for i, j in PAIRS for q in ((i,), (j,), (i, j)))


def menu(size):
    assert size in (10, 11)
    fixed = (0, 5, 12, 14, 25, 29, 31) + ((46,) if size == 11 else ())
    return {
        ("-".join(map(str, load)) or "plain") + "/" + "-".join(map(str, extra)): (
            (46, 14, 1),
            *((None, u, 1) for u in sorted(fixed + extra + load)),
        )
        for load in LOADS
        for extra in combinations((27, 44, 50, 71), 3)
    }


def collect(size):
    s = run_path(str(HERE.parents[1] / "acquire.py"))
    native = s["NATIVE"]
    for row in native["SOURCE"].values():
        for i, j in PAIRS:
            for u in (i, j):
                assert row["collar"]["grants"].setdefault(str(u), 0) == 0
    rows = {}
    plans = menu(size)
    for rev in (False, True):
        for tag in "ABC":
            label = s["SOURCE"][tag]
            batch = native["record"](
                rev, False, readers=(170, 131), transfers=plans, arms=(label,)
            )[label]
            assert batch.keys() == plans.keys()
            for name, r in batch.items():
                assert rows.setdefault(tag + "/" + name, r) == r
            print(rev, tag, len(rows), flush=True)
    assert len(rows) == 120
    data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("ten.json.gz" if size == 10 else "eleven.json.gz")
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(data)
    assert decompress(path.read_bytes()) == data
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    collect(11)
    collect(10)
