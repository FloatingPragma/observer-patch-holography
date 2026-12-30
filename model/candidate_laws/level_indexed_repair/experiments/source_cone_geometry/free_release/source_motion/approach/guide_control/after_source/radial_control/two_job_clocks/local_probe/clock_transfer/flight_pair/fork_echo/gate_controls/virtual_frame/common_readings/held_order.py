"""Check two spatial charts and transfer a work calibration to the held sixth buyer."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
GEOMETRY = READ["GEOMETRY"]
A = GEOMETRY["A"]


def squared(t, b, c, z):
    u, v, w = t
    return A * (u * u + v * v + w * w) + 2 * (b * u * v + c * u * w + z * v * w)


def compatible(measured, predicted, error):
    return (1 - error) ** 2 * predicted <= measured <= (1 + error) ** 2 * predicted


def exceeds(upper, lower, error):
    """Strict order survives uncertainties relative to the predicted LENGTH."""
    return upper * (1 - error) ** 2 > lower * (1 + error) ** 2


def main():
    rows, edges = READ["collect"]()
    (homes,) = {tuple(row["homes"]) for row in rows}
    y, f, o, p, k = homes
    frame = GEOMETRY["REALIZE"](edges, homes[:4])
    (w,) = (h for h in frame if h % 10**6 == 788049)
    assert (frame[y], frame[f], frame[o], frame[p], frame[k], frame[w]) == (
        (0, 0, 0),
        (1, 0, 0),
        (0, 1, 0),
        (0, 0, 1),
        (0, 1, -1),
        (1, -1, 0),
    )
    assert len(frame) == 26 and len(edges) == 28

    def offset(u, v):
        return tuple(m - n for m, n in zip(frame[u], frame[v], strict=True))

    def shell(u, v):
        return squared(offset(u, v), Q(1, 6), Q(1, 6), Q(1, 6))

    originals = defaultdict(list)
    previous = {}
    count = 0
    for row in rows:
        for dose, table in row["ranges"].items():
            for i, j in combinations(homes, 2):
                originals[shell(i, j)].append(table[i, j])
            x, h = table[f, o], table[f, p]
            b, c = A - x / 2, A - h / 2
            for r, lo, hi in (
                (1, Q(24, 100), Q(26, 100)),
                (Q(9, 4), Q(8, 100), Q(10, 100)),
            ):
                z = A - Q(r) / 2
                assert lo < GEOMETRY["det"](b, c, z) < hi
                assert b * b < A * A and squared(offset(o, p), b, c, z) == r
                assert (
                    squared(offset(f, o), b, c, z) == x
                    and squared(offset(f, p), b, c, z) == h
                )
                assert all(squared(offset(i, j), b, c, z) == A for i, j in edges)
            count += 1
            if row["gate"] == 21:
                key = (
                    row["guide"],
                    str(2 - row["price"]),
                    row["funding"],
                    row["flight"],
                )
                previous["/".join(key), dose] = table
    assert count == 128
    # Use only the original five buyers for these four constants.
    fit = {s: (min(values) + max(values)) / 2 for s, values in originals.items()}
    assert fit == {
        A: Q(191, 288),
        1: Q(191, 192),
        Q(5, 3): Q(35, 32),
        Q(8, 3): Q(235, 192),
    }
    assert all(
        compatible(m, fit[s], Q(1, 100)) for s, ms in originals.items() for m in ms
    )
    assert list(sorted(fit.values())) == [fit[s] for s in sorted(fit)]
    read = READ["load"]
    vf = READ["FRAME"]
    archive = read(vf / "held/six-21.json.gz")
    roster = read(vf.parents[2] / "books.json.gz")["14"]["roster"]
    closer = wider = held = 0
    extrapolation = []
    worst = 0.0
    for key, case in archive.items():
        assert case["members"] == [*homes, w]
        tables = READ["RULER"]["B"]["calibrate"](case, case["members"], roster)
        for dose, table in tables.items():
            old = previous[key, dose]
            assert all(old[i, j] == table[i, j] for i, j in combinations(homes, 2))
            x, h = table[f, o], table[f, p]
            near, far = Q(1), Q(9, 4)
            # At 2.5% the inequalities qWP>qWF, qWK>qWP survive.
            # In the geometry qWP=A+x+h-r, qWF=A, qWK=2x-h+2r.
            assert exceeds(table[w, p], table[w, f], Q(1, 40))
            assert exceeds(table[w, k], table[w, p], Q(1, 40))
            assert (A + 2 * h - x) / 3 < near < x + h < far
            wider += 1
            # At 1% both qWP>qWY=x and qWK>qWO=A+2x survive.
            assert exceeds(table[w, p], table[w, y], Q(1, 100))
            assert exceeds(table[w, k], table[w, o], Q(1, 100))
            assert (A + h) / 2 < near < A + h < far
            closer += 1
            # A sign read on W's own two purchases can exclude a chart.
            # Cross-check each symbolic formula directly on both charts.
            for r in (near, far):
                b, c, z = A - x / 2, A - h / 2, A - r / 2
                assert [squared(offset(w, i), b, c, z) for i in homes] == [
                    x,
                    A,
                    A + 2 * x,
                    A + x + h - r,
                    2 * x - h + 2 * r,
                ]
            for i in homes:
                s = shell(w, i)
                if s in fit:
                    measured = table[w, i]
                    assert compatible(measured, fit[s], Q(1, 100))
                    worst = max(worst, abs(sqrt(measured / fit[s]) - 1))
                    held += 1
                else:
                    assert i == k and s == 3 > max(fit)
                    extrapolation.append(table[w, k])
    assert wider == closer == len(extrapolation) == 64 and held == 256
    assert (min(extrapolation), max(extrapolation)) == (Q(41, 32), Q(377, 288))
    after = (max(extrapolation) + min(extrapolation)) / 2
    assert after == Q(373, 288) > max(fit.values())
    assert all(compatible(m, after, Q(1, 100)) for m in extrapolation)
    print(
        "Two strictly 3D charts on each of 128 tables: OP²=1 or 9/4, both calibrated baselines fixed."
    )
    print(
        "64/64 held sixth-buyer surveys give the 2.5% and 1% conditional order bounds."
    )
    print(
        "Four earlier shell responses predict 256 held lengths; largest error",
        f"{100 * worst:.4f}%.",
    )
    print(
        "Fifth shell WK²=3 had no earlier purchase. Its held squared work range is 41/32 to 377/288."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
