"""Verify each paid step, donor and clock inventories, and independent task prices."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
upstream = runpy.run_path(
    str(HERE.parents[1] / "matter/signed/repeated_incidence/check.py")
)
assay, meter, read_books, signed = (
    upstream[k] for k in ("assay", "meter", "read_books", "signed")
)
PLUS, ZERO, D, N = 32676884, 32676874, 32676891, 32676894
C, A, V, H, GAP, B = 32676893, 32676882, 32674317, 32674328, 32674307, 32676868
G, W, LATE = 32676889, 32676876, 32676887
ROUTE = [D, N, C, A, V, H, GAP, B, C, B, GAP, H, V, A, C, N, G]


def price(attempts, roster, payer, target, expected):
    assert len(attempts) == expected + 1
    for cost, attempt in enumerate(attempts):
        _, tickets = read_books(attempt["books"], roster)
        if cost == expected:
            assert attempt["status"] == 0 and tickets == {(payer, target, 0): 1}
        else:
            assert attempt == {"status": 8, "books": {}} and not tickets


def check(panel, support, reporters):
    gap, roster, cases = panel["gap"], panel["roster"], panel["cases"]
    q, offsets = meter(roster, support, reporters)
    assert len(q) == 36 and len(offsets) == 85
    assert [signed(q.get(z, 0)) for z in (PLUS, ZERO, D, C, G, GAP)] == [
        1,
        0,
        0,
        0,
        0,
        0,
    ]
    ref = assay(cases["blank"]["assays"]["0"], roster, offsets)
    local_inventories = {}
    for name, source in (
        ("plus", PLUS),
        ("zero", ZERO),
        ("merge", D),
        ("gate", G),
        ("blank", None),
    ):
        arm = cases[name]
        assert arm["grants"] == ([] if source is None else [source])
        path = [source] if source is not None else []
        if source in (PLUS, ZERO, D):
            path = ([] if source == D else [source]) + ROUTE
            if gap:
                path = path[: path.index(GAP) + 1]
        assert len(arm["frames"]) == max(0, len(path) - 1)
        required = {max(0, len(path) - 1)} | {
            i for i, v in enumerate(path) if i and v in (C, D)
        }
        assert required == set(map(int, arm["assays"]))
        stock = Counter(arm["grants"])
        inventory = Counter({v: n * q.get(v, 0) for v, n in stock.items()})
        site_issues = Counter()
        door = {}
        credit = []
        for index in range(len(arm["frames"]) + 1):
            if index:
                u, v = path[index - 1 : index + 1]
                local, paid = read_books(arm["frames"][index - 1], roster)
                assert paid == {(u, v, 0): 1} and local[v] == [("in", u, 0)]
                assert stock == {u: 1}
                stock = Counter({v: 1})
                inventory[u] -= q.get(v, 0)
                inventory[v] += q.get(v, 0)
                sides = roster[str(u)][0]
                if u in door:
                    assert sides[(door[u] + 1) % 3] == v
                door[u] = sides.index(v)
                site_issues[u] += 1
                if v == C:
                    credit.append((index, u))
            if index in required:
                side = assay(arm["assays"][str(index)], roster, offsets)
                measured = {
                    v: signed(side[v] - ref[v] + q.get(v, 0) * stock[v]) for v in ref
                }
                assert not any(q.get(v, 0) for v in stock if stock[v])
                assert all(measured[v] == signed(inventory[v]) for v in ref)
                assert all(not signed(n) or v in ref for v, n in inventory.items())
                assert signed(sum(measured.values())) == int(name == "plus")
                local_inventories[name, index] = measured
        if source in (PLUS, ZERO, D):
            shift = int(source == D)
            expected = (
                [(3 - shift, N)]
                if gap
                else [(3 - shift, N), (9 - shift, B), (15 - shift, A)]
            )
            assert credit == expected
            assert [local_inventories[name, i][C] for i, _ in credit] == (
                [0] if gap else [0, -1, -1]
            )
            assert local_inventories[name, len(path) - 1][C] == (-1 if gap else 0)
            assert site_issues[A] == (1 if gap else 2)
        else:
            assert not credit
        success = source == G or (source in (PLUS, ZERO, D) and not gap)
        price(arm["task"], roster, G, W, 1 if success else 2)
        price(arm["late"], roster, A, [V, C, LATE][site_issues[A]], 1)

    # Compare complete native words on each shared step, allowing only the
    # initial ticket from a different donor. The direct D launch omits it.
    plus, zero, merge = (cases[k]["frames"] for k in ("plus", "zero", "merge"))
    assert plus[1:] == zero[1:] == merge
    for key in cases["plus"]["assays"]:
        i = int(key)
        one, none = (local_inventories[k, i] for k in ("plus", "zero"))
        assert {v: signed(one[v] - none[v]) for v in one if one[v] != none[v]} == {
            PLUS: 1
        }
    assert cases["plus"]["task"] == cases["zero"]["task"] == cases["merge"]["task"]
    assert cases["plus"]["late"] == cases["zero"]["late"] == cases["merge"]["late"]


if __name__ == "__main__":
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    assert [(p["priority"], p["gap"]) for p in data["panels"]] == [
        (0, False),
        (0, True),
        (1, False),
        (1, True),
    ]
    for panel in data["panels"]:
        check(panel, data["support"], data["reporters"])
    print(
        "20 releases and controls. Signs +1/0; clock receipts 3,9,15; terminal cost 1 vs blank 2."
    )
    print(
        "Two opposite six-contact laps. Full source contrast stays at 32676884 at all five assayed cuts."
    )
