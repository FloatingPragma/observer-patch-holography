"""Choose a seven-input block from the fourth worker's latest payee.

The capture and sale operations reproduce the parent instrument. This
acquisition records two orders with and without a paid feedback turn.
"""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "acquire.py"))
PREP, P, V, A, B, C, STRIP, SOURCES, MENU = (
    prior[k] for k in ("PREP", "P", "V", "A", "B", "C", "STRIP", "SOURCES", "MENU")
)
# Zero-based inlet numbers. Every block has the same cost.
BLOCKS = {
    0: (0, 0, 1, 2, 3, 4, 4),
    36: (0, 0, 0, 0, 1, 2, 3),
    48: (0, 0, 0, 2, 2, 2, 3),
    72: (0, 0, 0, 1, 1, 2, 4),
}
TURN = {32674325: 0, 32674423: 36, 32674429: 72}


def collect(width, reverse):
    base, ids, _ = PREP["FLIGHTS"]["apparatus"](width, reverse, None)
    from engine import FIELDS, View, native

    archive = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )
    cards = archive[str(int(reverse))]
    assert not base.mask.any()
    assert base.stock.sum() == np.count_nonzero(base.stock) == 29
    assert set(STRIP).isdisjoint(SOURCES)
    for j, u in enumerate(STRIP):
        assert set(P.chart(u)).intersection(STRIP) == set(
            STRIP[max(j - 1, 0) : j] + STRIP[j + 1 : j + 2]
        )
    for j, u in enumerate(SOURCES):
        assert set(P.chart(u)).intersection(STRIP) == {STRIP[j]}

    def replay(name, loading, adaptive, order):
        card = cards[name]
        size = 184
        b = P.reserve(base, {ids[u]: size for u in (V, A, B, *STRIP, *SOURCES)})
        view = View(*(getattr(b, f).ctypes.data for f in FIELDS))

        def apply(codes):
            arr = np.array(codes, dtype=np.int32)
            assert (
                native().mounted(
                    ctypes.byref(view),
                    b.a.sink,
                    b.a.bea,
                    b.front.shape[1],
                    arr.ctypes.data,
                    len(arr),
                )
                == 0
            )

        def grant(u, n=1):
            apply([-ids[u] - 1, n])

        latest = {}

        def issue(u):
            apply([ids[u]])
            debit = int(b.words(ids[u])[-1])
            v = P.chart(u)[debit % 8]
            credit = int(b.words(ids[v])[-1])
            assert debit < 3 and 3 <= credit < 6
            assert b.a.priority[ids[v], credit - 3] == ids[u]
            latest[u] = v
            return [u, v, int(b.debit[ids[u]]), int(b.credit[ids[v]]), debit, credit]

        def park(v):
            assert b.stock[ids[v]] >= 1
            b.stock[ids[v]] -= 1

        grant(V, card["grants"].count(V))
        for u, v, debit, credit, keep in card["sales"]:
            grant(u)
            assert issue(u)[:4] == [u, v, debit, credit]
            if not keep:
                park(v)
        incoming = [issue(V) for _ in range(3)]
        assert [t[:4] for t in incoming] == card["release"]
        assert incoming[-1][0:4] == [V, C, 3, 1] and b.stock[ids[C]] == 2
        park(C)
        # Set each opening from its own last paid door. Withdraw each
        # enrollment payout at arrival before any other registered action.
        enrollment = []
        for u in STRIP:
            if b.stock[ids[u]] == 0:
                grant(u)
            assert b.stock[ids[u]] == 1
            outside = next(v for v in P.chart(u) if v not in STRIP)
            for _ in range(3):
                grant(u)
                t = issue(u)
                park(t[1])
                enrollment.append(t)
                if t[1] == outside:
                    break
            assert t[1] == outside
        assert all(b.stock[ids[u]] == 1 for u in STRIP)

        def settle(u):
            payments = []
            while u in STRIP:
                t = issue(u)
                payments.append(t)
                u = t[1]
            # The receiver outside the apparatus keeps its terminal payout.
            return payments

        # Restore the same outward cycle after every true input. All three
        # issues are funded, so each delivered pulse costs three purchases.
        emitter_setup = []
        for target, payer in zip(STRIP, SOURCES, strict=True):
            if b.stock[ids[payer]] == 0:
                grant(payer)
            doors = P.chart(payer)
            previous = doors[(doors.index(target) - 1) % 3]
            for _ in range(3):
                grant(payer)
                t = issue(payer)
                park(t[1])
                emitter_setup.append(t)
                if t[1] == previous:
                    break
            assert t[1] == previous

        def inject(j):
            target, payer = STRIP[j], SOURCES[j]
            entries = []
            for i in range(3):
                grant(payer)
                t = issue(payer)
                entries.append(t)
                if i:
                    assert t[1] not in STRIP
                    park(t[1])
                else:
                    assert t[1] == target
            return entries

        result = dict(
            incoming=incoming,
            enrollment=enrollment,
            emitter_setup=emitter_setup,
            pulses=[],
        )

        def sale(j):
            result["pulses"].append([inject(j), settle(STRIP[j])])

        if loading == "caught":
            b.stock[ids[C]] += 1
            result["pulses"].append([[], settle(C)])
        elif loading == "replacement":
            sale(0)
        else:
            assert loading == "parked"
        for step in order:
            if step == "H":
                shift = 72
            elif adaptive:
                shift = TURN[latest[32674418]]
            else:
                shift = 48
            for j in BLOCKS[shift]:
                sale(j)
            assert all(b.stock[ids[u]] == 1 for u in STRIP)
        return result

    return {
        f"{name}/{loading}/{mode}/{order}": replay(
            name, loading, mode == "feedback", order
        )
        for name in MENU
        for loading in ("parked", "caught", "replacement")
        for mode in ("fixed", "feedback")
        for order in ("TTHT", "HTTT")
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    assert __debug__
    result = {}
    for reverse in (False, True):
        first = collect(4, reverse)
        assert first == collect(7, reverse)
        result[int(reverse)] = first
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 144 orders matched at both widths.")
