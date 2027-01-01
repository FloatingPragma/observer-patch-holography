"""Vary four neighbours independently on F base. Keep the grant at 54."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SITES = (44, 71, 98, 131)


def menu(start):
    base = run_path(str(HERE.parent / "extra.py"))["orders"](start)["base"]
    return {
        "".join(map(str, levels)): base
        + ((None, 54, 1),)
        + tuple((None, u, n) for u, n in zip(SITES, levels, strict=True) if n)
        for levels in product(range(3), repeat=4)
    }


def acquire():
    setup = run_path(str(HERE.parents[2] / "acquire.py"))
    n = setup["NATIVE"]
    arm = setup["SOURCE"]["A"]
    source = n["SOURCE"][arm]
    plans = menu(source["start"])
    for changes in plans.values():
        for _, u, _ in changes:
            source["collar"]["grants"].setdefault(str(u), 0)
    for reverse in (False, True):
        batch = n["record"](
            reverse, False, readers=(96, 69), transfers=plans, arms=(arm,)
        )[arm]
        assert batch.keys() == plans.keys()
        if not reverse:
            result = batch
        else:
            assert batch == result
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "neighbours.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(batch), len(raw), sha256(raw).hexdigest())

    probe = run_path(str(HERE / "acquire.py"))["capture"]
    rows = probe(False, orders=plans, reference=result)
    assert probe(True, orders=plans, reference=result) == rows
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "interventions.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(rows), len(raw), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    acquire()
