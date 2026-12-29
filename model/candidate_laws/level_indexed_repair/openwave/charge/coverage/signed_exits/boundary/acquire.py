"""Observe free clearances, held boundaries and the odd return on one 202 postflight."""

import gzip
import json
import sys
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
chart = run_path(str(HERE / "chart.py"))
LAW, G, ring, menu, initial = (
    chart[k] for k in ("LAW", "G", "ring", "menu", "initial")
)
sys.path.insert(0, str(LAW / "observer_trials"))
sys.path.insert(0, str(LAW))
from reacquire import field_and_flight, reserve, advance_reserved as admit  # noqa: E402
from current_mount import measured_edges  # noqa: E402

mounted = run_path(str(LAW / "openwave/charge_profile/nested/acquire.py"))["mounted"]


def mark(b):
    return b.debit + b.credit


def tapes(b, start):
    return {
        int(u): b.words(u)[start[u] :].tobytes().hex()
        for u in np.flatnonzero(mark(b) > start)
    }


def counts(b, base):
    return b.sent - base.sent


def stage(base, funds, reverse):
    """Stop at the boundary. Only the current surplus can buy a task on each lane."""
    bank = reserve(base, funds)
    admit(bank, funds, limit=0)
    start = mark(base)
    # With two units in flight choose the smallest or largest ready payer.
    ready = set(funds)
    if reverse:
        choose = max
    else:
        choose = min
    guard = set(ring)
    while ready:
        u = choose(ready)
        dest = int(bank.near[u, bank.hand[u]])
        assert mounted(bank, u) == 0
        if bank.stock[u] == 1:
            ready.remove(u)
        if dest not in guard:
            ready.add(dest)
    stopped = mark(bank)
    held = tapes(bank, start)
    prices = {}
    # The rim has no internal contacts. Each payer can be tested to refusal
    # before allowing any newly credited register to issue.
    for u in ring:
        n = 0
        while True:
            code = mounted(bank, u)
            if code:
                assert code == 8
                break
            n += 1
        prices[u] = n
    tested = mark(bank)
    price = tapes(bank, stopped)
    bank.advance(reverse=reverse)
    assert bank.settled
    return [held, prices, price, tapes(bank, tested)], counts(bank, base)


def first_payment(base, u):
    v = int(base.near[u, base.hand[u]])
    # Test in two preparations. One payment vs funding its payee directly.
    result = []
    for routed in (True, False):
        payer = u if routed else v
        b = reserve(base, [payer, u])
        admit(b, [payer], limit=0)
        if routed:
            assert mounted(b, u) == 0
        at = mark(b)
        prep = tapes(b, mark(base))
        receiver = reserve(b, [])
        assert mounted(b, u) == 8
        admit(b, [u], limit=0)
        assert mounted(b, u) == 0 and mounted(b, u) == 8
        assert mounted(receiver, v) == 0 and mounted(receiver, v) == 8
        result.append([prep, tapes(b, at), tapes(receiver, at)])
    return v, result


def acquire():
    base = field_and_flight()
    ids, edges, _, _, _, _, previous = chart["prior"]["calibration"]()
    assert base.fingerprint() == previous["parent"]["postflight"]
    assert measured_edges(base.a, base) == (ids, edges, previous["coverage"])
    # Establish every starting price and clock from the completed prior books.
    for u in ids:
        sides = base.words(u) & 7
        assert int((sides >= 3).sum()) == int(base.credit[u])
        assert int(sides[sides < 3][-1] + 1) % 3 == int(base.hand[u])
    rows = []
    for funds in menu:
        ordinary = reserve(base, funds)
        admit(ordinary, funds)
        assert ordinary.settled
        trial = []
        for rev in (False, True):
            records, total = stage(base, funds, rev)
            assert np.array_equal(total, counts(ordinary, base))
            trial.append(records)
        rows.append([funds, tapes(ordinary, mark(base)), trial])
    # One more grant at 0 on each successive clearance until 1 hears it.
    bank = reserve(base, {0: 243})
    control = []
    for _ in range(243):
        start = mark(bank)
        admit(bank, [0])
        assert bank.settled
        control.append(tapes(bank, start))
        if bank.credit[1] != base.credit[1]:
            break
    assert bank.credit[1] > base.credit[1]
    return dict(
        parent=previous["parent"]["postflight"],
        start={
            u: [int(base.credit[u]), int(base.hand[u]), base.priority[u].tolist()]
            for u in G
        },
        trials=rows,
        odd=control,
        first=[first_payment(base, u) for u in initial],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "48 free programs, 96 held rims, first payment probes and odd return reproduced."
    )
