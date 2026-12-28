"""Compare a fixed query with and without the onward flight, then add one grant."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = HERE.parent / "isolated_receiver"
rig = runpy.run_path(str(LAB / "acquire.py"))
physical = rig["physical"]
X, W, OPEN, CLOSE, INPUTS = (rig[k] for k in ("X", "W", "OPEN", "CLOSE", "INPUTS"))
QUERY = [32670725] * 3 + [32670721] * 2


def read(bank, ids, roster):
    sites = {j: u for u, j in ids.items()}
    books = {}
    assert bank.stock[bank.a.sink] == 0
    for j in np.flatnonzero(bank.credit + bank.debit):
        u = sites[j]
        doors = physical.chart(u)
        incoming = tuple(sites[v] for v in bank.priority[j] if v >= 0)
        assert set(incoming) == {v for v in doors if not physical.drain(v // 2)}
        assert tuple(int(v) for v in bank.near[j]) == tuple(
            bank.a.sink if physical.drain(v // 2) else ids[v] for v in doors
        )
        assert roster.setdefault(u, (doors, incoming)) == (doors, incoming)
        books[u] = bank.words(j).tobytes().hex()
    return books


def after(before, current):
    assert all(current[u].startswith(w) for u, w in before.items())
    return {
        u: w[len(before.get(u, "")) :]
        for u, w in current.items()
        if w != before.get(u, "")
    }


def run(width, grants_for_probe):
    baseline = json.loads(gzip.decompress((LAB / "books.json.gz").read_bytes()))
    cases, roster = {}, {}
    for vacant, arm in product(range(2), repeat=2):
        common = {}
        for i, source in enumerate(INPUTS):
            parent, ids, parked, holes = rig["apparatus"](width, source, arm, "silent")
            ref = baseline["cases"][f"{i}/{arm}/silent/prompt"]
            assert parked == ref["parked"] and holes == ref["spareVacancies"]
            x = ids[X]
            if vacant:
                stock = parent.a.stock.copy()
                assert stock[x] == 1
                stock[x] = 0
                parent = physical.Settlement(replace(parent.a, stock=stock)).advance()
            grants = [ids[OPEN], ids[CLOSE[0]]] + [ids[source]] * 3
            flight = physical.reserve(parent, grants)
            physical.advance_reserved(flight, grants, limit=0)
            while not flight.credit[x]:
                assert not flight.settled
                flight.advance(limit=1)
            assert (flight.credit[x], flight.debit[x], flight.stock[x]) == (
                1,
                0,
                2 - vacant,
            )
            cut = read(flight, ids, roster)
            # This comparison establishes the induction premises. No trial
            # label is decoded from a working register or a service phase.
            assert ids == common.setdefault("ids", ids)
            for name in ("near", "priority", "stock", "hand", "mask", "progress"):
                a = getattr(flight, name)
                assert np.array_equal(a, common.setdefault(name, a.copy()))
            flight.advance()
            first = read(flight, ids, roster)
            if not vacant:
                assert {str(k): w for k, w in first.items()} == ref["books"]
            dose = [ids[u] for u in grants_for_probe]
            probe = physical.reserve(flight, dose)
            physical.advance_reserved(probe, dose)
            final = read(probe, ids, roster)
            for u in (rig["Y"], OPEN, *CLOSE):
                journal = list(probe.journal(ids[u]))
                assert journal == common.setdefault(u, journal)
            new_rows = {}
            for u in (X, *set(grants_for_probe)):
                old = list(flight.journal(ids[u]))
                rows = list(probe.journal(ids[u]))
                assert rows[: len(old)] == old
                new_rows[u] = rows[len(old) :]
            cases[f"{vacant}/{arm}/{i}"] = dict(
                cut=cut,
                flight=after(cut, first),
                query=after(first, final),
                tickets=new_rows,
            )
    return dict(roster=roster, cases=cases, grants=grants_for_probe)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions and an optional --record.")
    for name, grants in (("books", QUERY), ("extra", QUERY + [32670723])):
        data = run(3, grants)
        assert data == run(6, grants)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"{name}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(f"{name}: 12 continuations matched on both collars.")
