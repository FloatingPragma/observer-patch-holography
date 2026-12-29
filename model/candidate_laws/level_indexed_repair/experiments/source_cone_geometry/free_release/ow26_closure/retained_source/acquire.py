"""Mount a paid three-place resident source beside the archived corner flight."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
FLIGHTS = LAW / "experiments/particle_identification/families/pairs"
RIG = run_path(str(FLIGHTS / "flights.py"))


def run(width):
    # Loading the original ring apparatus installs its reference-law module path.
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc, ring = RIG["opening"](0, 1, width)
    launches = [2 * x for x in ring]
    hubs = [x + 2 for x in launches[:2]]
    targets = [list(RIG["chart"](u)) for u in hubs]
    enrolled = targets[0] + targets[1]
    for group in targets:
        assert len(set(group)) == 3
    assert len(set(enrolled + hubs)) == 8
    for h in enrolled + hubs:
        assert mesh.stock[loc(h)] == 0 and mesh.active[loc(h)]
    # Start on the cleared earlier experiment, then load both hub standards.
    virgin = Settlement(mesh).advance()
    priming = [loc(h) for h in hubs]
    original = reserve(virgin, priming)
    advance_reserved(original, priming)
    assert original.settled and not original.debit.any() and not original.credit.any()
    rosters = {}

    def books(bank):
        out = {}
        for slot in np.flatnonzero(bank.credit + bank.debit):
            h = 2 * mesh.names[slot // 2] + int(slot % 2)
            if str(h) not in rosters:
                peers = [2 * mesh.names[j // 2] + int(j % 2) for j in mesh.priority[slot] if j >= 0]
                rosters[str(h)] = dict(doors=list(RIG["chart"](h)), incoming=peers)
            out[str(h)] = bank.words(slot).tobytes().hex()
        return out

    def suffix(before, bank):
        now = books(bank)
        assert all(now[h].startswith(w) for h, w in before.items())
        return {h: w[len(before.get(h, "")):] for h, w in now.items() if w != before.get(h, "")}

    def prices(bank):
        readings = {}
        for h in enrolled:
            index = loc(h)
            trial = reserve(bank, [index, index])
            before = books(trial)
            for cost in (1, 2):
                advance_reserved(trial, [index], limit=0)
                while not trial.settled and int(trial.debit[index]) == int(bank.debit[index]):
                    trial.advance(limit=1)
                delta = suffix(before, trial)
                if delta:
                    assert len(delta) == 2 and all(len(w) == 2 for w in delta.values())
                    readings[str(h)] = [cost, delta]
                    break
            else:
                raise AssertionError("A catcher failed to make a paid issue.")
        return readings

    rows = {}
    for method, place in (("blank", 0), ("paid", 0), ("paid", 1), ("direct", 0), ("direct", 1)):
        where = [] if method == "blank" else ([hubs[place]] * 3 if method == "paid" else targets[place])
        grants = [loc(h) for h in where]
        base = reserve(original, grants)
        advance_reserved(base, grants)
        assert base.settled and np.array_equal(base.hand, original.hand)
        expected_stock = original.stock.copy()
        if method != "blank":
            for h in targets[place]:
                expected_stock[loc(h)] += 1
        assert np.array_equal(base.stock, expected_stock)
        baseline = books(base)
        captures = {}
        for tag, funding in [("idle", [])] + [(str(i), [loc(h)]) for i, h in enumerate(launches)]:
            live = reserve(base, funding)
            advance_reserved(live, funding)
            assert live.settled
            captures[tag] = dict(flight=suffix(baseline, live), prices=prices(live))
            if tag == "0":
                captures[tag]["local"] = {str(h): list(live.journal(loc(h))) for h in (0, 7)}
        rows[f"{method}/{place}"] = dict(source=baseline, cases=captures)
    return dict(launches=launches, hubs=hubs, targets=targets, rosters=rosters, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive.")
    data = dict(collars={str(w): run(w) for w in (1, 2)},
                plan=sha256((HERE / "PLAN.md").read_bytes()).hexdigest())
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Replayed both collars, 60 ordinary flights/idle copies and 360 affirmative local pricings.")
