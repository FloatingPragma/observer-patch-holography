"""Send an independently metered T pulse at U's second receipt."""

import argparse
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
previous = runpy.run_path(str(HERE.parent / "acquire.py"))
prior, chart, physical = (previous[k] for k in ("prior", "chart", "physical"))
from engine import FIELDS, View, native  # noqa: E402
from trial import prices  # noqa: E402


def run(width, on_clear=None, reverse_priority_at=None):
    groups = list(prior["guides"]())
    rosters = [{}, {}]
    cases = {}
    for order, roster in enumerate(rosters):
        mesh, ids, _ = prior["assemble"](width, order, False)
        if reverse_priority_at is not None:
            priority = mesh.priority.copy()
            row = priority[ids[reverse_priority_at]]
            payers = row[row >= 0]
            row[: len(payers)] = payers[::-1]
            mesh = replace(mesh, priority=priority)
        names = {j: v for v, j in ids.items()}

        def changes(bank, old):
            entries = {}
            for j in np.flatnonzero(bank.credit + bank.debit != old):
                v = names[int(j)]
                doors = chart(v)
                sources = tuple(names[int(h)] for h in bank.priority[j] if h >= 0)
                assert set(sources) == {h for h in doors if not physical.drain(h // 2)}
                assert roster.setdefault(v, (doors, sources)) == (doors, sources)
                entries[v] = bank.words(j)[int(old[j]) :].tobytes().hex()
            return entries

        def step(bank):
            old = bank.credit + bank.debit
            bank.advance(limit=1)
            return changes(bank, old)

        for i, group in enumerate(groups):
            s, u, t, b, w, z, p, r, y, end = group
            (x,) = set(chart(u)) - {s, t}
            for orientation, first in (("U", u), ("B", b)):
                hand = np.zeros_like(mesh.hand)
                for v, d in [
                    (s, u),
                    (u, s),
                    (t, first),
                    (b, t),
                    (w, end),
                    (z, p),
                    (p, r),
                    (r, y),
                    (y, b),
                    (x, u),
                ]:
                    hand[ids[v]] = (chart(v).index(d) + int(v == s) - int(v == x)) % 3
                for rest in (0, 1):
                    stock = np.zeros_like(mesh.stock)
                    for v in (u, b, w, z, p, r, y):
                        stock[ids[v]] = 1
                    stock[ids[s]] = rest
                    cold = physical.Settlement(
                        replace(mesh, stock=stock, hand=hand)
                    ).advance()
                    common = [ids[s]] * 3 + [ids[x]] * 3
                    base = physical.reserve(cold, common)
                    physical.advance_reserved(base, common, limit=0)
                    prefix = []
                    while base.credit[ids[u]] < 2:
                        assert not base.settled
                        events = step(base)
                        if events:
                            prefix.append(events)
                    assert base.credit[ids[u]] == 2
                    assert base.credit[ids[t]] == base.debit[ids[t]] == 0
                    before = prices(base, ids, [u, t], roster, through_cost=True)
                    arms = {}
                    for count in (0, 1, 4):
                        grants = [ids[t]] * (count + 1) if count else []
                        bank = physical.reserve(base, grants)
                        old = bank.credit + bank.debit
                        if count:
                            physical.advance_reserved(bank, grants, limit=0)
                            script = np.full(count, ids[t], dtype=np.int32)
                            view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
                            assert (
                                native().mounted(
                                    ctypes.byref(view),
                                    bank.a.sink,
                                    bank.a.bea,
                                    bank.front.shape[1],
                                    script.ctypes.data,
                                    len(script),
                                )
                                == 0
                            )
                        launch = changes(bank, old)
                        flight = []
                        while not bank.settled:
                            events = step(bank)
                            if events:
                                flight.append(events)
                        arms[str(count)] = dict(launch=launch, flight=flight)
                        if on_clear is not None:
                            on_clear(
                                f"{i}/{order}/{rest}/{orientation}/{count}",
                                bank,
                                ids,
                                group,
                                roster,
                            )
                    cases[f"{i}/{order}/{rest}/{orientation}"] = dict(
                        prefix=prefix, before=before, arms=arms
                    )
    return dict(guides=groups, rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"{len(data['cases']) * 3} pulse trials, both physical collars match.")
