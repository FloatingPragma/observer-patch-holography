"""Compare serial launches and a legal batched count, then read the two distinguishing shots."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
BASE = LAB["BASE"]
BLOCK = 2**20


def count_prefix(d, source, stop, kernel):
    target = 30 - source
    n = len(d["sites"]) + 1
    residents = np.zeros(n, dtype=np.int32)
    strip = range(target) if source < target else range(target + 1, 31)
    residents[list(strip) + [d["sides"][source][0]]] = 1
    near = np.array(
        [[v if v is not None else n - 1 for v in row[0]] for row in d["chart"]]
        + [[n - 1] * 3],
        dtype=np.int32,
    )
    hands = np.array(d["hands"] + [0], dtype=np.int32)
    # For the batched count collapse exterior collectors into one absorber.
    # The other absorber is the target itself. Neither kind ever issues.
    collapsed = near.copy()
    for u in np.flatnonzero(residents):
        for k, v in enumerate(near[u]):
            if not residents[v] and v != target:
                collapsed[u, k] = n - 1
    load = residents.copy()
    load[source] += stop
    ending = hands.copy()
    totals = np.zeros((n, 3), dtype=np.int64)
    assert (
        BASE["native"]().settle(
            n,
            collapsed.ctypes.data,
            load.ctypes.data,
            ending.ctypes.data,
            target,
            totals.ctypes.data,
        )
        == 0
    )
    assert load[target] == 2255 and load[n - 1] == stop - 2255
    serial = np.zeros_like(totals)
    stops = np.empty(BLOCK, dtype=np.uint8)
    first, twelfth = hands.copy(), hands.copy()
    count = 0
    for begin in range(0, stop, BLOCK):
        size = min(BLOCK, stop - begin)
        hits = kernel(
            n,
            size,
            near.ctypes.data,
            residents.ctypes.data,
            hands.ctypes.data,
            source,
            target,
            stops.ctypes.data,
            serial.ctypes.data,
            first.ctypes.data,
            twelfth.ctypes.data,
        )
        assert hits >= 0 and hits == np.count_nonzero(stops[:size] == target)
        count += hits
    assert count == load[target] and np.array_equal(serial, totals)
    assert np.array_equal(hands, ending)
    return residents, hands, count, totals


def run(level, source, expected, kernel):
    d = LAB["FORECAST"]["books"](level)
    target = 30 - source
    mesh = BASE["prepare"](level, placement=1)
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    resident, hand, count, totals = count_prefix(d, source, expected - 2, kernel)
    sites = np.array(d["sites"])
    lookup = {int(u): i for i, u in enumerate(sites)}
    stock, opening = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    stock[sites] = resident[:-1]
    stock[sites[source]] += 1
    opening[sites] = hand[:-1]
    readings = []
    for ordinal in (expected - 1, expected):
        b = BASE["Settlement"](replace(mesh, stock=stock, hand=opening)).advance()
        entries = np.flatnonzero(b.credit + b.debit)
        tape = [(lookup[int(u)], b.words(u).tobytes().hex()) for u in entries]
        hit = int(b.credit[sites[target]])
        payment = LAB["bill"](b, int(sites[target]), 2 - hit)
        readings.append(dict(ordinal=ordinal, book=tape, bill=payment))
        opening = b.hand
    return dict(
        before=count, totals=totals.tolist(), hands=hand.tolist(), readings=readings
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a new archive.")
    with TemporaryDirectory() as tmp:
        kernel = LAB["counter"](tmp)
        data = {}
        for level, source, expected in ((3, 9, 198971824), (202, 21, 198979773)):
            data[str(level)] = run(level, source, expected, kernel)
            print(
                "Serial and batched full-prefix counts agree at level",
                level,
                flush=True,
            )
    raw = json.dumps(data, sort_keys=True, indent=2) + "\n"
    dest = HERE / "late.json"
    if sys.argv[1:]:
        with dest.open("x") as f:
            f.write(raw)
    assert json.loads(raw) == json.loads(dest.read_text())
