"""Acquire paired catcher-priority readings on Level 202 with one passive closer."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
design = run_path(str(HERE / "geometry.py"))
physics = run_path(str(HERE.parents[2] / "energy/recoil/sphere.py"))
SOURCE, CATCH = 1940, 160


def acquire(width, common_holdings=True):
    comparison, turns, closing = design["find"]()
    work = {u for r in [comparison, closing, *design["base"].values()] for u in r}
    work.update(f for _, f in (*turns, *design["SCIENCE_TURNS"]))
    residents = set(work) - {SOURCE, CATCH}
    for _ in range(width):
        work |= {v for u in work for v in physics["chart"](u)}
    mesh = physics["native_map"](work)
    local = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    phys = {i: u for u, i in local.items()}
    mesh.priority[:] = np.sort(np.where(mesh.near == mesh.sink, -1, mesh.near), axis=1)[
        :, ::-1
    ]
    ascending = mesh.priority.copy()
    ascending[local[CATCH]] = np.sort(ascending[local[CATCH]])
    results = {}
    for target, science, science_turns, choice in design["experiments"]():
        for setting in range(1 << len(turns)):
            route = design["expand"](comparison, turns, setting)
            stocks = np.zeros_like(mesh.stock)
            hands = np.zeros_like(mesh.hand)
            for path in (closing, science, comparison):
                for u, v in zip(path[1:-1], path[2:]):
                    assert not stocks[local[u]]
                    stocks[local[u]] = 1
                    hands[local[u]] = physics["chart"](u).index(v)
            for spurs, mask in ((turns, setting), (science_turns, choice)):
                for j, (u, f) in enumerate(spurs):
                    assert not stocks[local[f]]
                    stocks[local[f]] = 1
                    previous = physics["chart"](u).index(f)
                    assert hands[local[u]] == (previous + 1) % 3
                    advance = int(not (mask >> j & 1))
                    hands[local[u]] = (previous + advance) % 3
                    hands[local[f]] = (physics["chart"](f).index(u) + advance) % 3
            stocks[local[SOURCE]] = 4
            hands[local[SOURCE]] = physics["chart"](SOURCE).index(closing[1])
            hands[local[CATCH]] = physics["chart"](CATCH).index(comparison[-2])
            conditions = ["open"]
            if target == "s2.1":
                conditions += ["no-science", "no-ref", "neither"]
            # Hold every unused science rail and guide spur occupied too.
            # All twenty target programs consequently have the same funding.
            if common_holdings:
                for u in residents:
                    stocks[local[u]] = 1
                assert int(stocks.sum()) == len(residents) + 4
            for block in conditions:
                prepared = stocks.copy()
                if block in ("no-science", "neither"):
                    prepared[local[science[1]]] = 0
                if block in ("no-ref", "neither"):
                    prepared[local[route[1]]] = 0
                for reverse in (False, True):
                    opening = replace(
                        mesh,
                        stock=prepared,
                        hand=hands,
                        priority=mesh.priority if reverse else ascending,
                        mask=np.zeros_like(mesh.mask),
                    )
                    bank = physics["Settlement"](opening).advance()
                    assert bank.settled and bank.stock[mesh.sink] == 0
                    pages = {}
                    for i in np.flatnonzero(bank.credit + bank.debit):
                        u = phys[int(i)]
                        raw = bank.words(int(i)).tobytes()
                        for k in raw:
                            if k < 3:
                                assert mesh.near[i, k] == local[physics["chart"](u)[k]]
                        pages[str(u)] = raw.hex()
                    results[design["key"](target, setting, block, reverse)] = pages
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--sparse"], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    common_holdings = sys.argv[1:] != ["--sparse"]
    data = acquire(1, common_holdings)
    assert data == acquire(2, common_holdings)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"]:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Both collars agree for", len(data), "trials.")
