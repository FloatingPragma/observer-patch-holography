"""Read the paid outer bracket and signed science panels without a simulator."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE / "read.py"))
LAB = run_path(str(HERE.parent / "read.py"))
load, Books = LOCAL["load"], LOCAL["Books"]
price = LAB["PRIOR"]["PRICES"]


def compare():
    src = load(HERE / "outer-books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    ring, rim = old["ring"], old["rim"]
    sites = ring + rim
    q = dict(zip(sites, LAB["effective_meter"](sites), strict=True))
    roster = src["roster"]
    assert set(src["rows"]) == {
        f"{i}/{r}/{n}" for i in (0, 3) for r in ("return", "divert") for n in (0, 1)
    }
    for i in (0, 3):
        a, b, tip = ring[i : i + 3]
        pilot = rim[i + 1]
        driver = roster[str(pilot)][0][0]
        s = q[a]
        for route in ("return", "divert"):
            rowname = f"return/{i}" if route == "return" else f"turn{i + 2}/{i}"
            reference = old["cases"][rowname]
            prev = Books(old["roster"])
            originals = [prev.take(step["entries"]) for step in reference["cuts"]]
            original = price(reference["cold"], old["roster"], Counter(), Counter())
            for n in (0, 1):
                row = src["rows"][f"{i}/{route}/{n}"]
                books = Books(roster)
                first, m1 = [books.take(raw) for raw in row["opening"]]
                assert books.events[first] == [driver, pilot, 0, 1]
                assert books.events[m1] == [pilot, b, 1, 1]

                def prices(raw):
                    return price(raw, roster, books.sent, books.credit)

                base = prices(row["baseline"])
                assert set(base) == set(sites)
                assert {u for u in sites if original[u] != base[u]} == {pilot}
                assert original[pilot] == (0, 0) and base[pilot] == (1, 0)
                # Each station has the original guidance. All six ring stations
                # have regained the original priced stock before the release.
                offset = Counter()
                turns = Counter()

                def observe(raw, expected, cash):
                    after = prices(raw)
                    assert set(after) == set(sites)
                    signed, payable = {}, {}
                    for u, (h, door) in after.items():
                        h0, door0 = base[u]
                        assert door == (door0 + turns[u]) % 3
                        val = q[u] * (h - h0) + offset[u]
                        if val:
                            signed[u] = val
                        if h > 1:
                            payable[u] = h - 1
                    assert signed == expected and payable == cash

                observe(row["admission"], {a: s} if n else {}, {a: 1} if n else {})
                assert len(row["cuts"]) == 3 * n
                tickets = []
                for j, step in enumerate(row["cuts"]):
                    t = books.take(step["entries"])
                    assert t == originals[j]
                    u, v = books.events[t][:2]
                    assert (u, v) == tuple(prev.events[t][:2])
                    turns[u] += 1
                    offset[u] += q[u] - q[v]
                    signed = {v: s}
                    if route == "divert" and j == 2:
                        signed = {u: -2 * s, v: 3 * s}
                    observe(
                        step["panel"],
                        signed,
                        {} if route == "divert" and j == 2 else {v: 1},
                    )
                    tickets.append(t)
                clock = [books.take(raw) for raw in row["closing"]]
                assert all(books.events[t][0] == driver for t in clock[:3])
                assert sum(books.events[t][1] == pilot for t in clock[:3]) == 1
                assert all(books.events[t][0] == pilot for t in clock[3:])
                m2 = clock[-1]
                assert (
                    books.events[m2][:3] == [pilot, b, 2]
                    and m1[:2] == m2[:2]
                    and [m1[2], m2[2]] == [1, 2]
                )
                if n:
                    A, B, C = tickets
                    assert books.events[A] == [a, b, 0, 2] and books.events[B] == [
                        b,
                        tip,
                        2,
                        1,
                    ]
                    order = [(m1, "in"), (A, "in"), (B, "out"), (m2, "in")]
                    assert all(x in books.past[y] for x, y in zip(order, order[1:]))
                    assert not any(
                        (A, "in") in books.past[x] for x in books.past[B, "out"]
                    )
                    assert books.events[C][1] == (
                        b if route == "return" else rim[i + 2]
                    )
                    print(
                        f"{s} via {b}, {route}: first three ordinary tickets and signed prices match. Pilot marks at middle credits 1 and {books.events[m2][3]}; first science receipt and issue at credit 2."
                    )
                else:
                    assert books.events[m2] == [pilot, b, 2, 2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
