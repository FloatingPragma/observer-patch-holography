"""Check the exact cadence and flight ranges using all signed dependencies."""

from bisect import bisect_left
from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
VERTICES = (
    (F(1, 2), F(0)),
    (F(5, 8), F(0)),
    (F(5, 8), F(3, 8)),
    (F(3, 5), F(3, 5)),
    (F(1, 2), F(1, 2)),
)
INTERIOR = F(17, 32), F(1, 4)


def chart_at(order, path, marks, s, d, strict, period=F(1)):
    """Return a full dating or None. All clock origins and launch dates are free."""
    # Each anchored event is an origin variable plus a known date on that chart.
    groups = len(marks) + int(bool(path))
    fixed = {
        n: (g, k * (period if g == 0 and len(marks) == 2 else F(1)))
        for g, clock in enumerate(marks)
        for k, n in enumerate(clock, 1)
    }
    for i, (u, v) in enumerate(path):
        fixed[u] = len(marks), i * s
        fixed[v] = len(marks), i * s + d
    sequence = tuple(TopologicalSorter(order).static_order())
    # With non-strict inequalities this tests the closure of the finite system.
    # A small rational positive slack is sufficient for our explicit interior point.
    eps = F(1, 4096 * len(order)) if strict else F(0)
    sources = {}
    bounds = {}
    for n in sequence:
        prior = {}
        for p in order[n]:
            for origin, value in sources[p].items():
                if origin not in prior or prior[origin] < value + eps:
                    prior[origin] = value + eps
        if n in fixed:
            group, date = fixed[n]
            for origin, value in prior.items():
                delta = value - date
                key = origin, group
                if key not in bounds or delta > bounds[key]:
                    bounds[key] = delta
            sources[n] = {group: date}
        else:
            sources[n] = prior

    offsets = [F(0)] * groups
    for _ in range(groups):
        changed = False
        for (i, j), weight in bounds.items():
            if offsets[j] < offsets[i] + weight:
                offsets[j] = offsets[i] + weight
                changed = True
        if not changed:
            break
    if any(offsets[j] < offsets[i] + w for (i, j), w in bounds.items()):
        return None
    dates = {}
    earliest = min(offsets[g] + d for g, d in fixed.values()) - 1
    for n in sequence:
        low = max((dates[p] + eps for p in order[n]), default=earliest)
        if n in fixed:
            g, rel = fixed[n]
            dates[n] = offsets[g] + rel
            assert low <= dates[n]
        else:
            dates[n] = low
    assert all(dates[v] - dates[u] == d for u, v in path)
    assert all(dates[z[0]] - dates[y[0]] == s for y, z in zip(path, path[1:]))
    return dates


def check(row, chart, station, start, expected, launch):
    _, tickets, order = LAB["OPT"]["books"](row["prior"], row["words"], chart)
    retired = {u for u in tickets if u[0] in station.values()}
    path = LAB["OPT"]["ordinary"](start, tickets, retired)
    assert list(expected) == [start] + [v[0] for _, v in path]
    assert set(tickets) == retired | {u for u, _ in path}
    marks = [
        sorted(v for u, v in tickets.items() if u[0] == payer and v[0] == h)
        for h, payer in station.items()
    ]
    assert all(len(clock) == 14 for clock in marks)
    if len(marks) == 1 and len(path) in (2, 8):
        source = marks[0]
        gate = source[launch - 1]
        issue, returned = path[0][0], path[-1][1]
        assert gate < issue < source[launch]
        gap = 4 if len(path) == 8 else 1
        assert source[launch - 1 + gap] < returned < source[launch + gap]
        assert (returned < source[launch - 1 + 3]) == (len(path) == 2)
    if len(marks) == 2 and len(path) in (4, 10):
        source = marks[1]
        received, issued, returned = path[0][1], path[1][0], path[-2][1]
        assert received[0] == issued[0] == returned[0] == source[0][0]
        trigger = bisect_left(source, received)
        gate = source[trigger]
        assert received < gate < issued and issued < returned
        lower = bisect_left(source, returned) - (trigger + 1)
        assert lower == (4 if len(path) == 10 else 1)
        assert (returned < source[trigger + 3]) == (len(path) == 4)
    if len(marks) == 2 and len(path) == 10:
        emitter, source = marks
        for clock, left, right, gap in (
            (source, path[0][1], path[-2][1], 5),
            (source, path[1][0], path[-1][0], 4),
            (emitter, path[0][0], path[-1][1], 5),
        ):
            assert left[0] == right[0] == clock[0][0]
            assert left not in clock and right not in clock
            first, last = (bisect_left(clock, v) for v in (left, right))
            assert 0 < first < last < len(clock) and last - first == gap
        for s, d, period in (
            (F(49, 100), F(1, 5), F(1)),
            (F(63, 100), F(1, 5), F(1)),
            (F(11, 20), F(1, 5), F(4, 5)),
            (F(11, 20), F(1, 5), F(7, 5)),
        ):
            assert chart_at(order, path, marks, s, d, False, period) is None
    for s, d in VERTICES:
        if chart_at(order, path, marks, s, d, False) is None:
            raise AssertionError(f"Excluded corner {(s, d)} for {len(path)} transfers")
    for s in (F(1, 2), F(5, 8)):
        for d in (F(0), s):
            for divisor in (4, 6):
                period = (9 * s + d) / divisor
                assert chart_at(order, path, marks, s, d, False, period) is not None, (
                    s,
                    d,
                    period,
                )
    assert chart_at(order, path, marks, *INTERIOR, True) is not None


def main():
    checks = 0
    for remote, archive in ((False, "books.json.gz"), (True, "remote.json.gz")):
        boxes = LAB["load"](HERE.parent / archive)
        assert boxes["14"]["trials"] == boxes["18"]["trials"]
        for box in boxes.values():
            c, r = box["ring"][:2]
            for mode, group in box["trials"].items():
                route = box["ring"] if mode == "ring" else [c, r, c]
                for name, row in (group["books"] if remote else group).items():
                    labels = name.split("/")
                    arm = labels[-1]
                    if remote:
                        e = group["emitter"]
                        stations = dict(zip((e, c), group["clocks"], strict=True))
                        expected = (
                            [e, *route, e]
                            if arm == "occupied"
                            else [e]
                            if arm == "withheld"
                            else [e, c]
                        )
                    else:
                        e = c
                        stations = {c: int(labels[0])}
                        expected = route if arm == "occupied" else [c]
                    check(row, box["roster"], stations, e, expected, int(labels[-2]))
                    checks += 1
    assert checks == 80
    print(
        "All 80 books admit the eight closure vertices, the equal-period section, and the strict interior."
    )
    print(
        "The ten-contact records reject both cadence controls and both clock-ratio controls."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
