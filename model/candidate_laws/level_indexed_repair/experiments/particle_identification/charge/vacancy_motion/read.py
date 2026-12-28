"""Check actual holes and the independently priced single deficit on every paid cut."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
decode = runpy.run_path(str(PI / "joint/recurring_charge/read.py"))["read_books"]


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def panel(raw, sites, roster, opening, turns, holdings):
    prices = {}
    for u, attempts in zip(sites, raw, strict=True):
        cost = len(attempts) - 1
        assert cost == max(0, 2 - holdings.get(u, 1))
        v = roster[str(u)][0][(opening[u] + turns[u]) % 3]
        assert attempts[:-1] == [{"status": 8, "books": {}}] * cost
        assert attempts[-1]["status"] == 0
        _, paid = decode(attempts[-1]["books"], roster)
        assert paid == {(u, v, 0): 1}
        prices[u] = cost
    return prices


def main():
    data = load(HERE / "books.json.gz")
    base = load(PI / "joint/pair_line/ring/books.json.gz")
    ring, rim = base["ring"], base["rim"]
    a, i, b, k, c, v = ring
    d, sp = rim[5], rim[1]
    sites = (*ring, d, sp)
    donors = rim[::2]
    paths = ((donors[0], a, i, b), (donors[1], b, k, c), (donors[2], c, v, d))
    axes = dict(zip((*ring, *donors), (*ring[1:], d, a, b, c), strict=True))
    assert len(data) == 8
    for priority, roster in enumerate(base["rosters"]):
        opening = Counter({u: roster[str(u)][0].index(w) for u, w in axes.items()})
        for mode in ("regular", "balanced", "omit", "prefill"):
            states = []
            for missing, row in enumerate(data[f"{priority}/{mode}"]):
                holes = {c, d}
                if mode != "prefill":
                    holes.add(b)
                if missing:
                    holes.add(a)
                elif mode == "balanced":
                    holes.add(sp)
                assert row["holes"] == sorted(holes)
                stock = dict.fromkeys(holes, 0)
                turns, credits = Counter(), Counter()

                def price(raw):
                    return panel(raw, sites, roster, opening, turns, stock)

                def snapshot():
                    return {u: n - 1 for u, n in stock.items() if n != 1}

                price(row["opening"])
                settled = [snapshot()]
                stages = []
                credit_at_donor = []
                for ix, (phase, path) in enumerate(zip(row["phases"], paths)):
                    donor = phase["donor"]
                    skipped = mode == "omit" and ix == 1
                    assert donor == (None if skipped else path[0])
                    route = path
                    if missing or mode == "omit" and ix == 2:
                        route = route[:2]
                    elif mode == "prefill":
                        route = (*route, k, c)
                    if skipped:
                        route = ()
                    if donor is not None:
                        stock[donor] = stock.get(donor, 1) + 1
                    points = []
                    edges = zip(route, route[1:])
                    for cut, (u, w) in zip(phase["cuts"], edges, strict=True):
                        _, paid = decode(cut["frame"], roster)
                        assert paid == {(u, w, 0): 1}
                        assert stock.get(u, 1) >= 2
                        prior_empty = {s for s, n in stock.items() if n == 0}
                        stock[u] -= 1
                        stock[w] = stock.get(w, 1) + 1
                        assert (
                            stock[u] >= 1
                            and {s for s, n in stock.items() if not n} <= prior_empty
                        )
                        assert w == roster[str(u)][0][(opening[u] + turns[u]) % 3]
                        turns[u] += 1
                        credits[w] += 1
                        if u == donor:
                            credit_at_donor.append(credits[w])
                        points.append((snapshot(), price(cut["prices"])))
                    price(phase["prices"])
                    assert all(n <= 1 for n in stock.values())
                    settled.append(snapshot())
                    stages.append(points)
                assert len(stages) == (1 if mode == "prefill" else 3)
                if mode in ("regular", "balanced"):
                    assert credit_at_donor == ([1, 1, 1] if missing else [1, 2, 2])
                states.append((settled, stages))
            (full, full_stages), (short, short_stages) = states

            def difference(f, s):
                return {
                    u: s.get(u, 0) - f.get(u, 0)
                    for u in s.keys() | f.keys()
                    if s.get(u, 0) != f.get(u, 0)
                }

            expected = (
                (a, c)
                if mode == "prefill"
                else (a, b, b, b)
                if mode == "omit"
                else (a, b, c, d)
            )
            offset = {sp: 1} if mode == "balanced" else {}
            assert [difference(f, s) for f, s in zip(full, short, strict=True)] == [
                {u: -1, **offset} for u in expected
            ]
            for ix, (fs, ss) in enumerate(zip(full_stages, short_stages, strict=True)):
                if not fs or mode == "omit" and ix == 2:
                    continue
                assert len(ss) == 1
                short_stock, short_price = ss[0]
                checkpoints = {0: (a, i, b), 1: (b, k, c), 2: (c, v, d)}[ix]
                if mode == "prefill":
                    checkpoints = (a, i, b, k, c)
                for (full_stock, full_price), at in zip(fs, checkpoints, strict=True):
                    assert difference(full_stock, short_stock) == {at: -1, **offset}
                    assert short_price[at] == full_price[at] + 1
                    assert (short_price[at] == 2) == (at == checkpoints[-1])
    print("At successive clearances the one-unit priced deficit is at A, B, C, D.")
    print(
        "No individual history creates a vacancy. Skipping B holds it there; prefilling B skips it."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
