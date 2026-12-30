"""Read the paired tickets and independently price every local inventory change."""

from collections import Counter
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TILE = run_path(str(HERE / "profiles.py"))
PAY = run_path(str(HERE.parents[1] / "check.py"))
contacts = TILE["contacts"]
hole = TILE["hole"]
Z = (0, 0)
HUBS = {
    119336151: (1, 0),
    119319345: (2, 0),
    119309461: (0, 1),
    119309535: (0, 2),
    119333483: (2, 2),
    119333391: (1, 1),
    119336063: (1, 2),
    119294465: (2, 1),
}
CONTROL = 119334421


def audit(fixture, mode, row, roster, q):
    s, u, t, v = fixture
    assert len(set(fixture)) == 4 and t in contacts(u) and v in contacts(t)
    qs, qt = q.get(s, Z), q.get(t, Z)
    assert not q.get(u) and not q.get(v)
    assert row["grants"] == ([] if mode == "blank" else [s])
    path = {"blank": (), "catch": (s, u, t), "sell": (s, u, t, v)}[mode]
    traffic, credits = Counter(), Counter()
    cold = PAY["panel"](row["cold"], roster, traffic, credits)
    stock = {s: 1, u: 1, t: int(mode == "sell"), v: 0}
    assert {x: n for x, (n, h) in cold.items()} == stock
    for a, b in zip(fixture, fixture[1:]):
        assert contacts(a)[cold[a][1]] == b
    if path:
        stock[s] += 1

    def read(data, step):
        paid = PAY["panel"](data, roster, traffic, credits)
        assert {x: n for x, (n, h) in paid.items()} == stock
        observed = {}
        for a, (n, h) in paid.items():
            # The receiver determines its door and stock on disposable copies.
            # Firing from the original hand advances its contribution by q_a-q_b.
            old, start = cold[a]
            fired = a in path[:step]
            assert h == (start + int(fired)) % 3
            own = q.get(a, Z)
            recipient = q.get(contacts(a)[start], Z)
            observed[a] = tuple(
                ((n - old) * k + int(fired) * (k - r)) % 3
                for k, r in zip(own, recipient, strict=True)
            )
        assert {a for a, n in stock.items() if n > 1} == set(
            path[step : step + 1] if step + 1 < len(path) else ()
        )
        assert observed[s] == (qs if path else Z)
        assert observed[u] == (tuple(-k % 3 for k in qt) if step >= 2 else Z)
        assert observed[t] == (qt if step >= 2 else Z)
        assert observed[v] == Z

    read(row["admission"], 0)
    for step, ((a, b), cut) in enumerate(
        zip(zip(path, path[1:]), row["cuts"], strict=True), 1
    ):
        slot = roster[str(b)][1].index(a) + 3
        assert cut["entries"] == {
            str(a): bytes([contacts(a).index(b)]).hex(),
            str(b): bytes([slot]).hex(),
        }
        assert stock[a] == 2
        stock[a] -= 1
        stock[b] += 1
        credits[b] += 1
        traffic[a, b] += 1
        read(cut["panel"], step)


def main():
    q = TILE["profiles"]()
    assert set(HUBS.values()) == set(product(range(3), repeat=2)) - {Z}
    for u, pair in HUBS.items():
        assert [q[v] for v in contacts(u)] == [pair] * 3
    assert [q.get(v, Z) for v in contacts(CONTROL)] == [Z, (2, 0), (1, 0)]
    expected = Counter(
        (s, u, t, mode)
        for u in (*HUBS, CONTROL)
        for s, t in permutations(contacts(u), 2)
        for mode in ("blank", "catch", "sell")
    )
    archive = PAY["book"](HERE / "books.json.gz")
    assert len(archive) == 2
    for reverse, data in enumerate(archive):
        roster = data["roster"]
        for name, (targets, payers) in roster.items():
            u = int(name)
            assert not hole(u // 2) and tuple(targets) == contacts(u)
            assert payers == sorted(
                (v for v in targets if not hole(v // 2)), reverse=bool(reverse)
            )
        seen = Counter()
        for fixture, mode, row in data["cases"]:
            audit(fixture, mode, row, roster, q)
            seen[(*fixture[:3], mode)] += 1
        assert seen == expected
    print(
        "Both priorities: 96 two-contact transfers and 96 sales at uniform junctions."
    )
    print(
        "Mixed sign control: 24 active trials. 108 blanks. Prices match both ledgers."
    )


if __name__ == "__main__":
    assert __debug__
    main()
