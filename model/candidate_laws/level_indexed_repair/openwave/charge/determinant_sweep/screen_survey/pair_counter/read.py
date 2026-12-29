"""Verify the counting windows and compare each pair with its two single launches."""

from collections import Counter, defaultdict
import gzip
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
base = run_path(str(HERE.parent / "based_read.py"))


def inspect(level):
    with gzip.open(HERE / f"level{level}.json.gz", "rt") as f:
        data = json.load(f)
    charts = {int(u): pair for u, pair in data["charts"].items()}
    survey = base["S"]["layout"]["Survey"](level, data["drain"])
    routes = [r for _, r in survey.based() if r]
    sink = 2 * len(survey.faces)
    enrolled = {}
    for index, (route, shots) in enumerate(zip(routes, data["rows"], strict=True)):
        clocks, last = [], []
        aim = {}
        for u, v in pairwise(route + route[:1]):
            for k in (0, 1):
                aim[2 * u + k] = charts[2 * u + k][0].index(2 * v + 1 - k)
        for lane in (0, 1):
            head = 2 * route[1] + 1 - lane
            tail = 2 * route[-1] + 1 - lane
            (clock,) = set(charts[lane][0]) - {head, tail}
            clocks.append(clock)
            last.append(tail)
        results = {}
        prefixes = {}
        for name, book in shots.items():
            tapes = base["bilateral"](book, charts, sink)
            assert all(x < 6 for tape in tapes.values() for x in tape)  # all unmarked
            words = defaultdict(list)
            next_side = aim.copy()

            def pay(u, v):
                k = next_side.get(u, 0)
                assert charts[u][0][k] == v
                words[u].append(k)
                next_side[u] = (k + 1) % 3
                if v != sink:
                    words[v].append(3 + charts[v][1].index(u))

            origins = {
                "only0": (0,),
                "only1": (1,),
                "both": (0, 1),
                "blocked": (0, 1),
            }.get(name, ())
            for step, (home, dest) in enumerate(pairwise(route + route[:1])):
                for origin in origins:
                    if step and name == "blocked" and origin == 0:
                        continue
                    lane = origin ^ (step % 2)
                    pay(2 * home + lane, 2 * dest + 1 - lane)
            prefixes[name] = {u: tuple(w) for u, w in words.items()}
            if name in ("two0", "two1"):
                payer = last[int(name[-1])]
                for _ in range(6):
                    pay(payer, charts[payer][0][next_side[payer]])
            for clock in clocks * 3:
                pay(clock, charts[clock][0][next_side.get(clock, 0)])
            assert {u: bytes(w) for u, w in words.items()} == tapes
            count = []
            for lane in (0, 1):
                incoming = [charts[lane][1][b - 3] for b in tapes[lane] if b >= 3]
                assert incoming[-1] == clocks[lane] and set(incoming[:-1]) <= {
                    last[lane]
                }
                count.append(len(incoming) - 1)
            results[name] = tuple(count)

        assert results["both"] == (1, 1) and results["empty"] == (0, 0)
        assert results["two0"] == (2, 0) and results["two1"] == (0, 2)
        p = len(route) % 2
        assert results["only0"] == (1 - p, p)
        assert results["only1"] == results["blocked"] == (p, 1 - p)
        # Distinct intermediate registers carry the complete single-launch records.
        a, b, both = [prefixes[k] for k in ("only0", "only1", "both")]
        assert (a.keys() & b.keys()) <= {0, 1}
        for u in a.keys() | b.keys():
            if u >= 2:
                assert both[u] == (a[u] if u in a else b[u])
            else:
                assert Counter(both[u]) == Counter(a.get(u, ())) + Counter(b.get(u, ()))
        enrolled.setdefault(p, (index, len(route), results))
    assert enrolled.keys() == {0, 1}
    even, odd = enrolled[0], enrolled[1]
    for arm in ("only0", "only1"):
        assert tuple(a + b for a, b in zip(even[2][arm], odd[2][arm])) == (1, 1)
    return len(routes), sum(len(r) % 2 for r in routes), even[:2], odd[:2]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        print(level, "contours, switches, held even and odd examples:", inspect(level))
