"""Run the ring and an independent exterior challenge on the archived weighed source."""

from dataclasses import replace
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent
RIG = run_path(str(SOURCE / "acquire.py"))["RIG"]


def run(width, lamps=None):
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc, ring = RIG["opening"](0, 1, width)
    old = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))[
        "collars"
    ]["2"]
    starts = [2 * h for h in ring]
    homes = old["targets"][0]
    y = RIG["chart"](12)[0]
    assert RIG["chart"](15)[:2] == (10, 12)
    assert len(set([*homes, 2, 10, 12, 15, y])) == 8
    assert all(mesh.active[loc(u)] and mesh.stock[loc(u)] == 0 for u in (10, 12, 15, y))
    if lamps is not None:
        mask = mesh.mask.copy()
        mask[loc(15)] = lamps & 1
        mask[loc(0)] = lamps & 2
        mesh = replace(mesh, mask=mask)
    rosters = {}

    def admit(parent, grants):
        indices = [loc(h) for h in grants]
        child = reserve(parent, indices)
        advance_reserved(child, indices)
        assert child.settled
        return child

    def fresh(prior, end):
        delta = end.credit + end.debit - prior.credit - prior.debit
        out = {}
        for k in np.flatnonzero(delta):
            u = 2 * mesh.names[k // 2] + int(k % 2)
            n = int(prior.credit[k] + prior.debit[k])
            out[str(u)] = end.words(k)[n:].tobytes().hex()
            if str(u) not in rosters:
                actual_in = [
                    2 * mesh.names[h // 2] + int(h % 2)
                    for h in mesh.priority[k]
                    if h >= 0
                ]
                rosters[str(u)] = dict(doors=list(RIG["chart"](u)), incoming=actual_in)
        assert int((end.debit - prior.debit).sum()) == int(
            (end.credit - prior.credit).sum()
        )
        return out

    def price(parent, h):
        k = loc(h)
        cp = reserve(parent, [k, k])
        for count in (1, 2):
            advance_reserved(cp, [k], limit=0)
            while not cp.settled and cp.debit[k] == parent.debit[k]:
                cp.advance(limit=1)
            if cp.debit[k] > parent.debit[k]:
                pair = fresh(parent, cp)
                assert len(pair) == 2 and all(len(w) == 2 for w in pair.values())
                return [count, pair]
        raise AssertionError("No purchased task")

    home = admit(Settlement(mesh).advance(), old["hubs"])
    sources = {
        "paid": [2] * 3,
        "blank": [],
        "direct": homes,
        "pair": [7, 25],
        "third": [homes[2]],
        "rotated": [old["hubs"][1]] * 3,
    }
    outside = [15] * 3
    cases = {
        "joint": [[0, *outside]],
        "ring": [[0]],
        "outside": [outside],
        "idle": [[]],
        "ring-first": [[0], outside],
        "outside-first": [outside, [0]],
        "substitute": [[12, *outside]],
        **{f"sector-{i}": [[starts[i], *outside]] for i in range(1, 5)},
    }
    if lamps is not None:
        sources = {"paid": sources["paid"], "blank": []}
        cases = {k: cases[k] for k in ("joint", "ring-first", "outside-first")}
    rows = {}
    receiver_journals = {}
    for key, grants in sources.items():
        prepared = admit(home, grants)
        prep = fresh(home, prepared)
        if key in ("paid", "blank", "rotated") and lamps is None:
            ref = {"paid": "paid/0", "blank": "blank/0", "rotated": "paid/1"}[key]
            assert prep == old["rows"][ref]["source"]
        shots = {}
        for mode, stages in cases.items():
            end = prepared
            panels = []
            for stage in stages:
                next_end = admit(end, stage)
                panels.append(fresh(end, next_end))
                end = next_end
            info = dict(stages=panels)
            if lamps is None:
                info["prices"] = {str(h): price(end, h) for h in [*homes, y]}
            shots[mode] = info
            if lamps is None and (key, mode) in {
                ("paid", "joint"),
                ("blank", "substitute"),
                ("pair", "joint"),
            }:
                receiver_journals[key] = list(end.journal(loc(y)))
            if key == "paid" and mode == "joint":
                primary = end
            if key == "blank" and mode == "joint":
                no_source = end
        rows[key] = dict(preparation=prep, shots=shots)
    result = dict(y=y, starts=starts, homes=homes, rows=rows, rosters=rosters)
    if lamps is None:
        assert (
            receiver_journals["paid"]
            == receiver_journals["pair"]
            == receiver_journals["blank"]
        )
        checks = []
        for n in range(4):
            for subset in combinations(homes, n):
                end = admit(no_source, subset)
                matches = all(
                    np.array_equal(getattr(end, k), getattr(primary, k))
                    for k in ("stock", "hand", "mask")
                )
                assert matches == (n == 3)
                if matches:
                    assert end.progress[0] % 2 == primary.progress[0] % 2
                checks.append(
                    dict(
                        subset=list(subset),
                        restored=matches,
                        suffix=fresh(no_source, end),
                    )
                )
        result["bids"] = checks
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    data = {}
    for width in (3, 4):
        data[str(width)] = {
            "primary": run(width),
            "lamps": {str(i): run(width, i) for i in range(4)},
        }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Replayed both collars, the unmarked source, all four lamp settings and all restoration bids."
    )
