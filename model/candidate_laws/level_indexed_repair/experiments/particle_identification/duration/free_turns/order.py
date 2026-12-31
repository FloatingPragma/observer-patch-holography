"""Forecast later cross-observer order from a six-letter calibration prefix."""

from itertools import chain, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "sources.py"))["LAB"]
M = run_path(str(LAB / "transfer.py"))
FREE, C = M["FREE"], M["CLOCK"]
F, BASE = C["FLIGHT"], C["GRAVITY"]
R = run_path(str(HERE / "read.py"))


def calibrate(prefix, k=3):
    """Keep the last k occurrences of each receiver in chronological order."""
    last = sorted(i for side in "AB"
                  for i in [j for j, s in enumerate(prefix) if side == s][-k:])
    assert len(last) == 2*k
    return "".join(prefix[i] for i in last)


def earlier(pattern, a, b):
    """One-based local ordinals since calibration. Future tapes are unavailable."""
    k = len(pattern)//2
    assert min(a, b) > 0 and k == pattern.count("A") == pattern.count("B") > 0

    def position(side, j):
        lap, i = divmod(j-1, k)
        return lap, [q for q, x in enumerate(pattern) if x == side][i]

    return position("A", a) < position("B", b)


def score(cases, k):
    tests = active = usable = errors = flights = 0
    forecasts, conflict = {}, None
    for name, path, a, b in cases:
        flights += 1
        word = "".join("A" if u == a else "B" for u in path[1:] if u in (a, b))
        places = [[i for i, t in enumerate(word) if t == s] for s in "AB"]
        if min(map(len, places)) < k:
            continue
        usable += 1
        cut = 1 + max(side[k-1] for side in places)
        prefix = word[:cut]
        pattern = calibrate(prefix, k)
        remaining = [[p for p in side if p >= cut] for side in places]
        if all(remaining):
            active += 1
        for i, x in enumerate(remaining[0], 1):
            for j, y in enumerate(remaining[1], 1):
                guess = earlier(pattern, i, j)
                tests += 1
                errors += guess != (x < y)
                if k == 3:
                    assert guess == (x < y), (name, pattern, i, j)
                key = (prefix, i, j)
                first, outcome = forecasts.setdefault(key, (name, x < y))
                if conflict is None and outcome != (x < y):
                    conflict = key, first, name
    return (flights, usable, active, tests, errors), conflict


def regions():
    old = F["load"](BASE / "books.json.gz")
    newer = F["load"](LAB / "holdout.json.gz")
    fresh = R["load"]("sources.json.gz", "750797be79e3882323c6cd1c4d3b7d7e4efddbf069b8f288bc613513099763b9")
    _, _, roster, sink, _ = F["P"]["PRIOR"]["input_opening"]()
    twins = F["load"](BASE.parents[2] / "turnaround/interval_clocks/books.json.gz")
    for extra in (F["load"](BASE.parent / "books.json.gz")["enrolled"],
                  old["roster"], newer["roster"], fresh["roster"], twins["enrolled"]):
        for u, chart in extra.items():
            assert roster.setdefault(int(u), chart) == chart
    route = F["BASE"]["P"]["FREE_READ"]["recorded_route"]
    yield "original", [(f"{key}/{b}", route(int(b), t, roster, sink)[0], 5, 7)
                       for key, row in old["flights"].items() for b, t in row.items()]
    for maximum, source in ((6, newer), (8, fresh)):
        assert set(source["cases"]) == {",".join(map(str, z)) for z in product(range(maximum+1), repeat=3)
                                        if max(z) == maximum}
        cuts = source["starting_pages"]
        cases = []
        for key, row in source["cases"].items():
            amounts = list(map(int, key.split(",")))
            assert row["admissions"] == [[u, cuts[str(u)], v] for u, v in zip((5, 12, 25), amounts) if v]
            assert set(row["buyers"]) == {"7", "52"}
            for b, buyer in row["buyers"].items():
                origin = cuts[b]+len(bytes.fromhex(row["paid"].get(b, "")))
                assert buyer["admission"] == [int(b), origin, 1]
                walk = route(int(b), buyer["paid"], roster, sink)[0]
                cases.append((f"{key}/{b}", walk, 5, 7))
        yield f"max{maximum}", cases
        if maximum == 8:
            yield "fresh 0/16", [(key, path, 0, 16) for key, path, _, _ in cases]
    yield "gravity", [(i, route(7, t["flight"], roster, sink)[0], 0, 16)
                      for i, t in enumerate(twins["trials"])]


def other():
    for level, frame in FREE["load"](LAB.parent / "spheres.json.gz").items():
        sink = frame["sink"]
        chart = {u: (frame["near"][u], frame["priority"][u])
                 for u, s in enumerate(frame["opening"][:-1]) if s}
        cases = []
        for n in chart:
            path = M["sphere_route"](n, frame["trials"][f"{n}/1"], chart, sink)
            cases.extend(((n, v), path, n, v) for v in chart[n][0] if v in chart)
        yield "level"+level, cases
    panel = FREE["load"](HERE / "edge.json.gz")["0"]
    chart = {int(h): row for h, row in panel["chart"].items()}
    words = FREE["load"](HERE / "bond.json.gz")["0"]["runs"]["flight/0/9"]["books"]
    yield "capture", [("B", R["follow"](chart, words, R["N"]), R["N"], R["K"])]


def main():
    # Episodes, usable prefixes, scored episodes, cross-orders,
    # and misses with the shorter two- and one-receipt rules.
    expected = {
        "original": (436, 32, 16, 56, 47, 92),
        "max6": (254, 35, 19, 99, 40, 70),
        "max8": (434, 39, 10, 53, 37, 82),
        "fresh 0/16": (434, 28, 9, 55, 30, 70),
        "gravity": (2, 2, 2, 14, 7, 7),
        "level0": (108, 72, 60, 276, 158, 257),
        "level1": (468, 439, 311, 3001, 946, 1300),
        "capture": (1, 1, 1, 484, 20, 24),
    }
    for key, rows in chain(regions(), other()):
        three, _ = score(rows, 3)
        two, conflict = score(rows, 2)
        one, _ = score(rows, 1)
        assert three[-1] == 0
        assert (*three[:4], two[-1], one[-1]) == expected.pop(key)
        if key == "gravity":
            assert ["".join("A" if u == a else "B" for u in path[1:] if u in (a, b))
                    for _, path, a, b in rows] == ["ABBAAABBBAAABB", "BBABBBAAABB"]
        if key == "max8":
            assert conflict == (("ABBA", 1, 1), "1,8,7/7", "3,8,4/7")
        print(key, three, two, one)
    assert not expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
