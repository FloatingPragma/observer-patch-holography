"""Two matching paid turns while one fixed deposit waits, then ordinary release."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
INQ = run_path(str(HERE / "acquire.py"))
R, A, CHECK, K, PROBE, UNITS = (
    INQ[x] for x in ("R", "A", "CHECK", "K", "PROBE", "UNITS")
)
from engine import totals  # noqa: E402


def control(bank, source, earlier, moves):
    funds = [PROBE] * UNITS
    b = R["reserve"](bank, [source, *[u for u, _ in moves], *funds])
    R["advance_reserved"](b, [source], limit=earlier["through"])
    assert A["station"](b) == earlier["cut"] and b.progress[0] % 2 == 0
    prefix = INQ["changes"](b, bank.credit + bank.debit)
    assert sum(len(raw) for raw in prefix.values()) == 4 * earlier["through"]
    assert all(earlier["books"][u][3].startswith(raw) for u, raw in prefix.items())
    view = R["View"](*(getattr(b, field).ctypes.data for field in R["FIELDS"]))
    held = b.stock[:-1].copy()
    assert np.flatnonzero(held > 1).tolist() == [K] and held[K] == 2
    trace = []
    for u, v in moves:
        assert not set(map(str, (u, v))) & earlier["books"].keys()
        assert b.stock[u] == 1 == b.stock[v]
        assert b.near[u, b.hand[u]] == v
        before = b.credit + b.debit
        R["advance_reserved"](b, [u], limit=0)
        command = np.array([u], dtype=np.int32)
        assert (
            R["native"]().mounted(
                ctypes.byref(view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                command.ctypes.data,
                1,
            )
            == 0
        )
        assert b.stock[u] == 1 and b.stock[v] == 2
        trace.append(
            dict(
                u=u,
                v=v,
                issue=int(b.debit[u]),
                receipt=int(b.credit[v]),
                words=INQ["changes"](b, before),
            )
        )
        b.stock[v] -= 1
        b.stock[-1] += 1
        assert np.array_equal(held, b.stock[:-1]) and A["station"](b) == earlier["cut"]
    # Retirement changes the forecast relative to unrestricted service of
    # both control grants. Check the legally cleared totals from here.
    R["advance_reserved"](b, funds, limit=0)
    assert not b.remaining and b.progress[0] % 2 == 0
    start = b.credit + b.debit
    before = b.sent.copy()
    expected = totals(replace(b.a, stock=b.stock, hand=b.hand))
    assert (
        R["native"]().advance(
            ctypes.byref(view), b.a.sink, b.a.bea, b.front.shape[1], False, -1
        )
        == 0
    )
    assert b.settled and b.stock[-1] == bank.stock[-1] + len(moves) + UNITS + 1
    for known, result in zip(expected, (b.stock, b.hand, b.sent - before), strict=True):
        assert np.array_equal(known, result)
    return dict(controls=trace, released=INQ["changes"](b, start), end=A["station"](b))


def main():
    bank = R["Settlement"](R["prepare"](5, placement=1, seed=87491, stock=4)).advance()
    assert bank.settled and bank.debit.sum() == 83561081
    assert np.all(bank.mask[:-1][bank.a.active[:-1]] == 31)
    _, old = CHECK["load"]("triples")
    data = {}
    for u, v in ((2019, 2040), (1991, 1988), (1975, 1972)):
        data[u] = control(bank, 1838, old[1838], ((294, 289), (u, v)))
        print(u, data[u]["released"][str(K)], flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "guide.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
