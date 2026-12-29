"""Verify both held signs and a uniform large-dose sign by integer arithmetic."""

from collections import deque
from fractions import Fraction as F
from math import floor, ceil
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
load = OLD["load"]


def ground(graph, stations, roster):
    names, near, barrier, k = (graph[s] for s in ("names", "near", "barrier", "scale"))
    n = len(names)
    ids = {h: i for i, h in enumerate(names)}
    assert len(ids) == len(near) == len(barrier) == n and min(barrier) > 0
    assert all(len(row) == 3 and all(0 <= j <= n for j in row) for row in near)
    assert all(
        near[j].count(i) == near[i].count(j)
        for i, row in enumerate(near)
        for j in row
        if j != n
    )
    for text, r in roster.items():
        i = ids[int(text)]
        assert [names[j] if j < n else None for j in near[i]] == r["doors"]
    reached = {i for i, row in enumerate(near) if n in row}
    todo = deque(reached)
    while todo:
        for j in near[todo.popleft()]:
            if j != n and j not in reached:
                reached.add(j)
                todo.append(j)
    assert len(reached) == n

    def lap(v):
        a = [*v, 0]
        return [3 * a[i] - sum(a[j] for j in row) for i, row in enumerate(near)]

    assert min(lap(barrier)) >= 1 and k > 0
    boxes = {}
    for h in stations:
        raw = graph["columns"][str(h)]
        rhs = [k * int(i == ids[h]) for i in range(n)]
        assert len(raw) == n
        error = max(abs(v - e) for v, e in zip(lap(raw), rhs, strict=True))
        lo = [v - error * b for v, b in zip(raw, barrier, strict=True)]
        hi = [v + error * b for v, b in zip(raw, barrier, strict=True)]
        assert all(a <= b <= c for a, b, c in zip(lap(lo), rhs, lap(hi), strict=True))
        boxes[h] = (lo + [0], hi + [0])

    def dipole(high, low):
        left, right = boxes[high], boxes[low]
        return (
            [a - b for a, b in zip(left[0], right[1], strict=True)],
            [a - b for a, b in zip(left[1], right[0], strict=True)],
        )

    def bound(phi):
        lo, hi = phi
        # A terminal vacancy can have filled. Each local stock change is 0 or 1.
        vacancy = max(sum(max(0, p) for p in hi), sum(max(0, -p) for p in lo))
        # Clearance from a settled cut: complete turns cancel in every potential.
        rem = 0
        for nbr in near:
            extremes = []
            for i, j in enumerate(nbr):
                u, v = nbr[(i + 1) % 3], nbr[(i + 2) % 3]
                extremes.extend((2 * hi[j] - lo[u] - lo[v], hi[u] + hi[v] - 2 * lo[j]))
            rem += max(extremes)
        return F(3 * vacancy + rem, 3 * k)

    c = stations[-1]
    results = []
    for x, y in zip(stations[:2], stations[1:3], strict=True):
        # Donor y is observed with y−C, x with C−x, and C with x−y.
        terms = ((y, dipole(y, c)), (x, dipole(c, x)), (c, dipole(x, y)))
        low = sum(F(phi[0][ids[j]], k) for j, phi in terms)
        high = sum(F(phi[1][ids[j]], k) for j, phi in terms)
        error = sum(bound(phi) for _, phi in terms)
        assert 0 < low <= high and high - low < F(1, 10**7)
        sufficient = int(error // low) + 1
        assert sufficient * low > error
        results.append((low, high, error, sufficient))
    return results


def main():
    data = load(HERE / "books.json.gz")
    previous = load(HERE.parent / "books.json.gz")
    rows = {
        ("14", "C3"): (F(7, 96), F(1, 288)),
        ("14", "blank"): (F(29, 384), F(1, 288)),
        ("18", "C3"): (F(5, 64), F(7, 1152)),
        ("18", "blank"): (F(31, 384), F(5, 1152)),
    }
    expected = {
        "14": ((F("0.07824053"), F("0.07824056")), (F("0.00373675"), F("0.00373679"))),
        "18": ((F("0.08317745"), F("0.08317749")), (F("0.00504998"), F("0.00505002"))),
    }
    maximum = 0
    assert set(data) == set(expected)
    for width, row in data.items():
        stations = row["stations"]
        chart = row["roster"]
        c = stations[-1]
        assert stations[:3] == [20, 115, 124] and c == previous["sources"][1]
        bounds = ground(row["graph"], stations, chart)
        for i, (lo, hi, err, dose) in enumerate(bounds):
            assert expected[width][i][0] < lo <= hi < expected[width][i][1]
            maximum = max(maximum, dose)
            print(
                f"Collar {width}, leg {i + 1}: limiting ΔD in [{floor(lo * 10**10) / 10**10:.10f},{ceil(hi * 10**10) / 10**10:.10f}]; numerator error ≤{ceil(err * 10**5) / 10**5:.5f}; sufficient N={dose}."
            )
        assert set(row["rows"]) == {"C3", "blank"}
        for arm, frames in row["rows"].items():
            assert len(frames) == 3
            ref = None
            for i, frame in enumerate(frames):
                parent = previous["rows"][arm + "/0/20"][i]
                assert frame["leg"] == parent["leg"]
                if i:
                    ((u, v, tag),) = OLD["flight"](
                        stations[i - 1], dict(words=frame["leg"], loss=0), chart, []
                    )
                    assert (u, v) == (stations[i - 1], stations[i]) and tag & 16
                assert all(
                    frame["blank"][h] == parent["survey"]["blank"][h]
                    and frame["local"][h] == parent["survey"]["local"][h]
                    for h in frame["local"]
                )
                observed = OLD["calibration"](
                    dict(
                        local=frame["local"],
                        blank=frame["blank"],
                        columns={"384": frame["columns"]},
                    ),
                    stations,
                    chart,
                )[384]
                assert ref is None or observed == ref
                ref = observed
            vals = tuple(ref[h, c] for h in stations[:3])
            delta = tuple(z - a for a, z in zip(vals, vals[1:]))
            assert delta == rows[width, arm]
            print(
                f"  {arm} held N=384: squared ranges {', '.join(map(str, vals))}, signed changes {delta[0]}, {delta[1]}."
            )
        for N in (24, 96):
            for arm in ("C3", "blank"):
                f = previous["rows"][arm + "/0/20"][0]["survey"]
                d = OLD["calibration"](f, previous["members"], previous["roster"])[N]
                vals = [d[v, c] for v in stations[:3]]
                print(
                    f"  {arm} N={N}, changes {vals[1] - vals[0]}, {vals[2] - vals[1]}."
                )
    assert maximum == 24939
    print(
        f"N ≥ {maximum} suffices for both collars, both legs and any stable source work configuration on each enrolled graph."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
