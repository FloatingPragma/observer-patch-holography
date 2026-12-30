"""Apply the registered neighbouring-clock comparison to the microscopic releases."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "read.py"))
FREE = run_path(str(HERE.parent / "read.py"))
SCALE = Fraction(6, 5)


def sphere_route(start, archive, chart, sink):
    """One available unit links a local issue to the next local receipt."""
    pages = {int(u): bytes.fromhex(s) for u, s in archive["books"].items()}
    used = Counter()
    path = [start]
    while path[-1] != sink:
        u = path[-1]
        out = pages[u][used[u]] % 8
        assert out < 3
        used[u] += 1
        v = chart[u][0][out]
        if v != sink:
            inc = pages[v][used[v]] % 8
            assert 3 <= inc < 6 and chart[v][1][inc - 3] == u
            used[v] += 1
        path.append(v)
    assert dict(used) == {u: len(s) for u, s in pages.items()}
    return path


def compare(chart, path, a, b):
    marks = [[i for i, v in enumerate(path[1:], 1) if v == u][:4] for u in (a, b)]
    if min(map(len, marks)) < 4:
        return None
    advances = [
        CLOCK["group_clock"](path, cut, CLOCK["neighbours"](chart, u, 2))
        for cut, u in zip(marks, (a, b), strict=True)
    ]
    bounds = CLOCK["feasible"](*advances, *marks)
    # Check each fixed scale directly against every required cross-observer order.
    for k in (Fraction(1), SCALE):
        lower, upper = [], []
        for i, x in zip(marks[0], accumulate(advances[0], initial=0), strict=True):
            for j, y in zip(marks[1], accumulate(advances[1], initial=0), strict=True):
                (lower if i < j else upper).append(x - k * y)
        valid = all(v > 0 for part in advances for v in part) and (
            not lower or not upper or max(lower) < min(upper)
        )
        assert valid == CLOCK["fits"](bounds, k)
    return marks, advances, bounds


def report(label, values):
    bounds = [v[2] for v in values.values()]
    result = (
        len(bounds),
        sum(CLOCK["fits"](r, 1) for r in bounds),
        sum(CLOCK["fits"](r, SCALE) for r in bounds),
        sum(r is not None for r in bounds),
        CLOCK["joined"](bounds) if bounds else None,
    )
    print(label, "eligible, equal, 6/5, any, common", result)
    return result


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    load = FREE["load"]
    spheres = load(HERE.parent / "spheres.json.gz")
    all_cases = {}
    counts = {}
    for lvl, sphere in spheres.items():
        sink = sphere["sink"]
        chart = {
            u: (sphere["near"][u], sphere["priority"][u])
            for u, n in enumerate(sphere["opening"][:-1])
            if n
        }
        cases = {}
        for n in chart:
            trial = sphere["trials"][f"{n}/1"]
            assert trial["end_sink"] == sphere["opening"][sink] + 1
            walk = sphere_route(n, trial, chart, sink)
            for v in chart[n][0]:
                if v not in chart:
                    continue
                found = compare(chart, walk, n, v)
                if found is not None:
                    cases[lvl, n, v] = found
        counts[lvl] = report("Level " + lvl, cases)
        all_cases.update(cases)
    total = report("Complete spheres", all_cases)
    print("Level 1 at 37 and 100", all_cases["1", 37, 100])
    bad = next(
        ((k, v) for k, v in all_cases.items() if not CLOCK["fits"](v[2], SCALE)), None
    )
    print("First incompatible case in the registered enumeration", bad)
    # Use both collars, service orders and intake priorities in the genuine release.
    archive = load(HERE.parent / "books.json.gz")
    previous = load(HERE.parents[1] / "books.json.gz")
    original_result = []
    for k, cases in archive.items():
        chart = {int(u): d for u, d in previous[k]["chart"].items()}
        walk = FREE["flight"](chart, cases["flight/both"])
        found = compare(chart, walk, FREE["N"], FREE["K"])
        original_result.append(found)
    assert len(original_result) == 8 and all(
        v == original_result[0] for v in original_result
    )
    print("Genuine B at N and K", original_result[0])
    assert counts == {"0": (61, 27, 42, 50, None), "1": (319, 167, 193, 268, None)}
    assert total == (380, 194, 235, 318, None)
    assert all_cases["1", 37, 100][2] == (Fraction(6, 7), Fraction(1))
    assert original_result[0][2] == (Fraction(2, 5), Fraction(5, 2))
    return counts, total, all_cases, original_result[0]


if __name__ == "__main__":
    main()
