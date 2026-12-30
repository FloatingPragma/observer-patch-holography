"""Extend the eight-readings comparison to complete receiver notebooks."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "transfer.py"))
C, FREE, K = M["CLOCK"], M["FREE"], M["SCALE"]


def fixed(marks, phases, k):
    # Keep the strict bounds on the relative origin as new events arrive.
    events = sorted(
        (t, site, i, value)
        for site in (0, 1)
        for i, (t, value) in enumerate(
            zip(marks[site], accumulate(phases[site], initial=0), strict=True), 1
        )
    )
    lo, hi = None, None
    last = {}
    for t, s, i, value in events:
        if 1 - s in last:
            if s == 0:
                edge = value - k * last[1]
                hi = edge if hi is None else min(hi, edge)
            else:
                edge = last[0] - k * value
                lo = edge if lo is None else max(lo, edge)
        if lo is not None and hi is not None and lo >= hi:
            return False, (t, s, i, lo, hi)
        last[s] = value
    return True, None


def assess(chart, path, a, b):
    marks = [[t for t, home in enumerate(path[1:], 1) if home == u] for u in (a, b)]
    if min(map(len, marks)) < 4:
        return None
    phases = [
        C["group_clock"](path, m, C["neighbours"](chart, u, 2))
        for u, m in zip((a, b), marks, strict=True)
    ]
    assert all(n > 0 for group in phases for n in group)
    early_marks = [m[:4] for m in marks]
    early_phases = [p[:3] for p in phases]
    early = fixed(early_marks, early_phases, K)[0]
    eq = fixed(marks, phases, 1)[0]
    held, why = fixed(marks, phases, K)
    assert not held or early
    bounds = C["feasible"](*phases, *marks)
    assert C["fits"](bounds, K) == held and C["fits"](bounds, 1) == eq
    return tuple(map(len, marks)), early, eq, held, why, bounds


def summary(series):
    out = Counter()
    bounds = []
    for value in series:
        if value is None:
            continue
        lengths, early, equal, held, _, interval = value
        bounds.append(interval)
        extra = sum(lengths) > 8
        out.update(
            dict(
                flights=1,
                extra=int(extra),
                initial=int(early),
                equal=int(equal),
                held=int(held),
                extra_initial=int(extra and early),
                extra_held=int(extra and held),
            )
        )
    return dict(
        out,
        any_scale=sum(v is not None for v in bounds),
        common_interval=C["joined"](bounds),
    )


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    flight = C["FLIGHT"]
    load = flight["load"]
    base = C["GRAVITY"]
    old = load(base / "books.json.gz")
    newer = load(HERE / "holdout.json.gz")
    _, _, roster, sink, _ = flight["P"]["PRIOR"]["input_opening"]()
    for extra in (
        load(base.parent / "books.json.gz")["enrolled"],
        old["roster"],
        newer["roster"],
    ):
        for u, entry in extra.items():
            assert int(u) not in roster or entry == roster[int(u)]
            roster[int(u)] = entry
    route = flight["BASE"]["P"]["FREE_READ"]["recorded_route"]
    for name, shots in [
        (
            "regional",
            [
                (key, int(b), t)
                for key, row in old["flights"].items()
                for b, t in row.items()
            ],
        ),
        (
            "new regional",
            [
                (key, int(b), t["paid"])
                for key, row in newer["cases"].items()
                for b, t in row["buyers"].items()
            ],
        ),
    ]:
        cases = {
            (key, b): result
            for key, b, t in shots
            if (result := assess(roster, route(b, t, roster, sink)[0], 5, 7))
            is not None
        }
        totals = summary(cases.values())
        print(name, totals)
        if name == "regional":
            assert (totals["initial"], totals["held"], totals["common_interval"]) == (
                22,
                20,
                None,
            )
        else:
            assert (totals["initial"], totals["held"], totals["common_interval"]) == (
                25,
                19,
                (Fraction(27, 28), Fraction(1)),
            )
            for side, edge in enumerate((Fraction(27, 28), Fraction(1))):
                print(
                    "New full-flight limiting case",
                    next(
                        (k, v[0], v[-1])
                        for k, v in cases.items()
                        if v[-1][side] == edge
                    ),
                )
    groups = {}
    for lvl, sphere in FREE["load"](HERE.parent / "spheres.json.gz").items():
        sink = sphere["sink"]
        chart = {
            u: (sphere["near"][u], sphere["priority"][u])
            for u, n in enumerate(sphere["opening"][:-1])
            if n
        }
        values = {}
        for n in chart:
            walk = M["sphere_route"](n, sphere["trials"][f"{n}/1"], chart, sink)
            for v in chart[n][0]:
                if v in chart:
                    value = assess(chart, walk, n, v)
                    if value is not None:
                        values[n, v] = value
        groups[lvl] = values
        print("Level", lvl, summary(values.values()))
    print("37 and 100", groups["1"][37, 100])
    witness = next(
        (
            (level, key, v)
            for level, rows in groups.items()
            for key, v in rows.items()
            if v[1] and not v[3]
        ),
        None,
    )
    print("Initially passing and then rejected", witness)
    archive = FREE["load"](HERE.parent / "books.json.gz")
    previous = FREE["load"](HERE.parents[1] / "books.json.gz")
    cases = []
    for k, row in archive.items():
        chart = {int(u): r for u, r in previous[k]["chart"].items()}
        path = FREE["flight"](chart, row["flight/both"])
        cases.append(assess(chart, path, FREE["N"], FREE["K"]))
    assert len(cases) == 8 and all(v == cases[0] for v in cases)
    print("Genuine B", cases[0])


if __name__ == "__main__":
    main()
