"""Repeat a six-grant interrogation before or after releasing the captured unit."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
A = run_path(str(PARENT / "acquire.py"))
R = A["R"]
CHECK = run_path(str(PARENT / "read.py"))
K, PROBE, UNITS = 1574, 1924, 6


def changes(b, previous):
    stop = b.credit + b.debit
    return {
        str(u): b.words(u)[previous[u] :].tobytes().hex()
        for u in np.flatnonzero(stop != previous)
    }


def inquire(bank, earlier, donor, delay):
    b = R["reserve"](bank, [donor] + [PROBE] * UNITS)
    n = earlier["through"]
    R["advance_reserved"](b, [donor], limit=n)
    assert b.progress[0] % 2 == 0 and A["station"](b) == earlier["cut"]
    assert np.flatnonzero(b.stock[:-1] > 1).tolist() == [K]
    assert b.stock[K] == 2 and b.credit[K] == 2320
    at = b.credit + b.debit
    prefix = changes(b, bank.credit + bank.debit)
    assert sum(len(raw) for raw in prefix.values()) == 4 * n
    for u, raw in prefix.items():
        assert earlier["books"][u][3].startswith(raw)
    # All payments after this cut use ordinary alternating service. Holding
    # a captured unit in custody is an intervention on a separate copy.
    R["advance_reserved"](b, [PROBE] * UNITS, limit=0)
    events = {}
    if delay:
        b.stock[K] -= 1
        view = R["View"](*(getattr(b, field).ctypes.data for field in R["FIELDS"]))
        assert (
            R["native"]().advance(
                ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], False, -1
            )
            == 0
        )
        assert b.settled and np.array_equal(b.stock[:-1], bank.stock[:-1])
        assert b.stock[-1] == bank.stock[-1] + UNITS
        events["paused"] = changes(b, at)
        events["next_lane"] = int(b.progress[0] % 2)
        at = b.credit + b.debit
        b.stock[K] += 1
        b.progress[1] = 0
    b.advance()
    assert b.settled and np.array_equal(b.stock[:-1], bank.stock[:-1])
    assert b.stock[-1] == bank.stock[-1] + UNITS + 1
    assert np.array_equal(b.sent, b.expected[2])
    events["released"] = changes(b, at)
    events["end"] = A["station"](b)
    return events


def main():
    bank = R["Settlement"](R["prepare"](5, placement=1, seed=87491, stock=4)).advance()
    assert bank.settled and bank.debit.sum() == 83561081
    assert np.all(bank.mask[:-1][bank.a.active[:-1]] == 31)
    _, old = CHECK["load"]("triples")
    data = {}
    for u in sum(CHECK["TRIPLES"].values(), []):
        data[u] = {
            mode: inquire(bank, old[u], u, mode == "later") for mode in ("now", "later")
        }
        print(u, data[u]["now"]["released"][str(K)], flush=True)
    records = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(records, mtime=0))
    assert gzip.decompress(path.read_bytes()) == records


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
