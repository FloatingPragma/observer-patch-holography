"""What makes the first reports and the independent pilot counts transferable?"""

from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "pilots.py"))


def load():
    raw = lzma.decompress((HERE / "robust.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == "416bf3b6abc6b6057775b78a5118b50c6573c310e7874b8bf6e3a4c6a7b76d50"
    chart, trials = json.loads(raw)
    return {int(h): row for h, row in chart.items()}, trials


def enclose(chart, start, pins, stock=None):
    """Enclose the first four payments at both readers without choosing free doors."""
    fixed = {8: start, **pins}
    population = {3: 13, 5: 13, 23: 13}
    if stock is not None:
        population.update(stock)
    active = {}
    for h in chart:
        hands = [chart[h].index(fixed[h])] if h in fixed else range(3)
        active[h] = {(population.get(h, 1), k, {3: 1, 8: 16}.get(h, 0)) for k in hands}
    arrivals = {0: [], 10: []}
    for half in range(8):
        incoming = {}
        for h in sorted(active):
            if h % 2 != half % 2:
                continue
            new = set()
            triples = set()
            for n, k, mark in active[h]:
                issues = min(3, max(0, n - 1))
                triples.add(tuple(mark if (j - k) % 3 < issues else None for j in range(3)))
                new.add((n - issues, (k + issues) % 3, mark))
            active[h] = new
            for j, v in enumerate(chart[h]):
                if v in chart:
                    incoming.setdefault(v, {})[h] = {row[j] for row in triples}
        for v, offers in incoming.items():
            updates = set()
            for bundle in product(*offers.values()):
                delta = mask = 0
                for m in bundle:
                    if m is not None:
                        delta += 1
                        mask |= m
                updates.add((delta, mask))
            active[v] = {(n + delta, k, mark | mask)
                         for n, k, mark in active[v] for delta, mask in updates}
            if v in arrivals:
                arrivals[v].append(offers)
    return arrivals


def valid(arrivals, d, unique=True):
    for h, pilot in ((0, 5), (10, 23)):
        waves = arrivals[h]
        for j in range(d + 1):
            if waves[j][3] != {1 if j < d else 17} or None in waves[j][pilot]:
                return False
            if (unique or j < d) and any((m or 0) & 16 for u in waves[j] if u != 3 for m in waves[j][u]):
                return False
            if j == 0 and any((m or 0) & 1 for u in waves[j] if u != 3 for m in waves[j][u]):
                return False
    return True


def local(chart):
    """Only stations within seven payments can act on either first-four intake."""
    assert len(chart) == 6426
    keep = {0, 10}
    for _ in range(7):
        keep |= {v for h in keep for v in chart[h] if v in chart}
    assert len(keep) == 125
    for h in keep:
        assert len(set(chart[h])) == 3
        assert all(h in chart[v] and h % 2 != v % 2 for v in chart[h])
    assert chart[8] == [19, 21, 3]
    assert set(chart[0]) == {3, 5, 7} and set(chart[10]) == {3, 23, 25}
    return {h: chart[h] for h in keep}


def first_news(entries):
    return next(v for sent, v, mark in entries if not sent and mark & 16)


def check():
    chart, trials = load()
    inner = local(chart)
    assert len(trials) == 20
    for n, start in enumerate(LAB["STARTS"], 1):
        # The other 6422 starting directions are free. The first copies are unique.
        assert valid(enclose(inner, start, {19: 34, 21: 8, 38: 61}), n)
        for door, first in product((38, 86, 88), (3, 23)):
            books, _ = trials[f"{start}/{door}/{first}/8"]
            sites = LAB["match"](books)
            assert all(books[str(h)][1] == chart[h] for h in sites)
            for h, pilot in LAB["CLOCK"].items():
                assert LAB["count"](books[str(h)], pilot)[:2] == (n, n)
    old = LAB["load"]()["31001/19/both"][0]
    assert first_news(LAB["match"](old)[10]) == 3
    for first in (3, 23):
        books, _ = trials[f"19/38/{first}/36"]
        sites = LAB["match"](books)
        assert [first_news(sites[h]) for h in (21, 38, 23, 10)] == [8, 21, 38, first]
        assert LAB["count"](books["0"], 5)[0] == 3
        value = LAB["count"](books["10"], 23)
        assert value == ((3, 3, 7) if first == 3 else None)
    print("Ordinary reader loses first copy via 23. Turning 21 covers all three starts.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
