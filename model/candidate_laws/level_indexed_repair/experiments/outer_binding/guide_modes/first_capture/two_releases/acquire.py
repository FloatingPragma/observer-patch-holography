"""Settle two units together and in both orders; bid at their actual catchers."""

from collections import Counter
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "read.py"))
base = run_path(str(HERE.parents[1] / "acquire.py"))
sales = run_path(str(HERE.parents[2] / "local_work/acquire.py"))


def buy(bank, u):
    branch = base["reserve"](bank, {u: 2})
    cut = branch.credit + branch.debit
    for grants in range(3):
        status = sales["mounted"](branch, [u])
        if status == 0:
            return [grants, sales["words"](branch, cut)]
        assert status == 8 and grants < 2
        base["advance_reserved"](branch, [u], limit=0)
    raise AssertionError("No witnessed sale.")


def acquire(level):
    data = proof["single"]["source_data"](level)
    sites, mesh = data["sites"], base["prepare"](level, placement=1)
    workers = {sites[i] for i in proof["single"]["working"](data, 6)}
    exits = {int(v) for u in workers for v in mesh.near[u]} - workers
    adjacent = {int(v) for u in exits for v in mesh.near[u]}
    assert all(u != mesh.sink and mesh.active[u] for u in workers | exits | adjacent)
    roster = workers | exits | adjacent
    stock = np.zeros_like(mesh.stock)
    stock[list(workers)] = 1
    controls = {}
    for label, (bound, (a, b, first_catch)) in proof["maximum"](data).items():
        hand = np.zeros_like(mesh.hand)
        # The second path uses the doors left by the first.
        for u, k in (b.initial | a.initial).items():
            hand[sites[u]] = k
        launches = [sites[a.start], sites[b.start]]
        openings = (("same", hand),)
        if label == "all":
            outward = hand.copy()
            switch, door = next(
                (sites[u], k)
                for u in a.initial
                for k, v in enumerate(mesh.near[sites[u]])
                if int(v) not in workers and k != hand[sites[u]]
            )
            outward[switch] = door
            openings += (("turned", outward),)
        for mounting, h in openings:
            reference = base["Settlement"](
                replace(mesh, stock=stock.copy(), mask=np.zeros_like(mesh.mask), hand=h)
            ).advance()
            assert reference.settled and not np.any(reference.debit)
            orders = {}
            for order, groups in (
                ("together", [launches]),
                ("12", [[u] for u in launches]),
                ("21", [[u] for u in reversed(launches)]),
            ):
                bank = base["reserve"](reference, Counter(launches))
                cuts = []
                for batch in groups:
                    base["advance_reserved"](bank, batch)
                    cuts.append(sales["words"](bank))
                assert bank.settled and all(bank.stock[u] == 1 for u in workers)
                terminal = sorted(
                    int(v) for v in np.flatnonzero(bank.stock) if v not in workers
                )
                assert len(terminal) == 2 and set(terminal) <= roster
                prices = {}
                for u in terminal:
                    prices[str(u)] = [buy(reference, u), buy(bank, u)]
                    for _, additions in prices[str(u)]:
                        roster.update(map(int, additions))
                orders[order] = {"cuts": cuts, "prices": prices}
            controls[f"{label}/{mounting}"] = {
                "launches": launches,
                "first_catch": sites[first_catch],
                "doors": {str(u): int(h[u]) for u in roster if h[u]},
                "orders": orders,
            }
    chart = {
        str(u): [list(map(int, mesh.near[u])), list(map(int, mesh.priority[u]))]
        for u in sorted(roster)
    }
    return {"chart": chart, "cases": controls}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record requires a new archive.")
    path = HERE / "books.json.gz"
    books = {str(level): acquire(level) for level in (3, 202)}
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(
                gzip.compress(json.dumps(books, sort_keys=True).encode(), mtime=0)
            )
    else:
        assert books == json.loads(gzip.decompress(path.read_bytes()))
    print(
        "Both guides, all simultaneous and staggered flights, and their local bids verified."
    )
