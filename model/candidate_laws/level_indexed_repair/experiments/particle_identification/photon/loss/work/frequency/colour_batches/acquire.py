"""Calibrate work purchased after deposits from each natural-flight receiver inlet."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
GATE = run_path(
    str(
        PI
        / "propagation/ordinary_front/single_issue/unprepared/concurrent_clock/search.py"
    )
)
RECEIVER = 3432
DONORS = (3249, 3251)
DOSES = (0, 2, 3, 4, 5)


def capture():
    parent, path, names = GATE["specimen"]()
    assert path[:2] == [1459, 1582]
    parent.advance(limit=1)
    assert (parent.credit[1582], parent.debit[1582], parent.stock[1582]) == (
        803,
        805,
        2,
    )
    sites = {1582, RECEIVER, *DONORS}
    for u in (*DONORS, RECEIVER):
        sites.update(map(int, parent.near[u]))
    assert parent.a.sink not in sites
    opening = {}
    for u in sorted(sites):
        opening[u] = dict(
            address=names[u],
            hand=int(parent.hand[u]),
            stock=int(parent.stock[u]),
            issue=int(parent.debit[u]),
            credit=int(parent.credit[u]),
            doors=parent.near[u].tolist(),
            priority=parent.priority[u].tolist(),
        )
    operations = GATE["CONT"]
    # Reserving journal capacity does not admit funds. Science and readout
    # use only the particular recorded grants below.
    template = operations["reserve"](
        parent, {DONORS[0]: 15, DONORS[1]: 15, RECEIVER: 5}
    )
    pay = GATE["BASE"]["pay"]
    base = parent.credit + parent.debit

    def suffix(bank, start):
        end = bank.credit + bank.debit
        touched = np.flatnonzero(end != start)
        assert set(map(int, touched)) <= sites
        return {
            int(u): bank.words(u)[start[u] : end[u]].tobytes().hex() for u in touched
        }

    rows = {}
    for u in (*DONORS, RECEIVER):
        for n in DOSES:
            bank = deepcopy(template)
            grant = n if u == RECEIVER else 3 * n
            operations["admit"](bank, {u: grant}, limit=0)
            if u != RECEIVER:
                for _ in range(grant):
                    assert pay(bank, u) is not None
                assert pay(bank, u) is None
            delivery = suffix(bank, base)
            start = bank.credit + bank.debit
            first = [pay(bank, RECEIVER) is not None for _ in range(2)]
            limited = suffix(bank, start)
            start = bank.credit + bank.debit
            while pay(bank, RECEIVER) is not None:
                pass
            rows[f"{u}/{n}"] = dict(
                grant=grant,
                delivery=delivery,
                firstOffers=first,
                limited=limited,
                remainder=suffix(bank, start),
                closedByRefusal=True,
            )
    return dict(opening=opening, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    path = HERE / "books.json.gz"
    payload = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as dest:
            dest.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload
    print("All 15 inlet, local grant and dark calibrations match the native books.")
