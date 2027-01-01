"""Reproduce a closed purchase at each worker, on separately cleared copies."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))


def measure(n, priority, reverse):
    opening, ids = A["setup"](n, priority, "work", seed=1492)
    bank = A["Settlement"](opening).advance(reverse=reverse)
    assert bank.settled and all(bank.stock[i] == 1 for i in ids)
    base = [bank.words(i).tobytes() for i in ids]
    purchases = []
    for j in range(13):
        k = 108990 if j < 12 else 108989
        funds = {ids[j if j < 12 else 7]: k}
        child = A["reserve"](bank, funds)
        A["advance_reserved"](child, funds, reverse=reverse)
        assert (
            child.settled
            and not child.remaining
            and child.stock[opening.sink] == k + 12
        )
        readings = []
        for i, word in zip(ids, base, strict=True):
            t = child.words(i).tobytes()
            assert t.startswith(word) and child.stock[i] == 1
            readings.append(t[len(word) :].hex())
        purchases.append(readings)
    return dict(
        level=n,
        priority=priority,
        sites=ids,
        first=opening.hand[ids].tolist(),
        primer=[w.hex() for w in base],
        purchases=purchases,
    )


def check(record):
    results = []
    for n in (2, 202):
        for p in (False, True):
            t = measure(n, p, False)
            assert t == measure(n, p, True)
            print(n, p, len(t["purchases"]), "matching purchases", flush=True)
            results.append(t)
    data = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "survey.json.gz"
    if record:
        with path.open("xb") as f:
            f.write(compress(data, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    check(bool(sys.argv[1:]))
