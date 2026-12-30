"""Test one physical implication of a central force against the measured trajectory."""

from fractions import Fraction as F
from itertools import combinations, permutations
from math import asin, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
load = R["load"]


def multiply(x, y):
    corners = [a * b for a in x for b in y]
    return min(corners), max(corners)


def gram(ds, origin, tips, error):
    def bounds(u, v):
        return ds[u, v] * (1 - error) ** 2, ds[u, v] * (1 + error) ** 2

    def entry(u, v):
        a, b, c = bounds(origin, u), bounds(origin, v), bounds(u, v)
        return a if u == v else ((a[0] + b[0] - c[1]) / 2, (a[1] + b[1] - c[0]) / 2)

    mat = [[entry(u, v) for v in tips] for u in tips]
    low = high = F(0)
    for seq in permutations(range(len(tips))):
        sign = (-1) ** sum(a > b for a, b in combinations(seq, 2))
        term = (F(sign), F(sign))
        for i, j in enumerate(seq):
            term = multiply(term, mat[i][j])
        low += term[0]
        high += term[1]
    return low, high


def check(level, dose):
    source = load(HERE.parents[2] / "late.json.gz")[str(level)]
    original = load(HERE.parent / "books.json.gz")[str(level)]
    archived = load(HERE / f"level-{level}.json.gz")
    controls = load(HERE / f"control-{level}.json.gz")
    chart = {int(h): row for h, row in source["chart"].items()}
    target, decoy, sink = source["target"], source["standardSources"][2], source["sink"]
    signs, excluded, robust, rank4 = [], [], [], []
    for key, samples in controls.items():
        for h, case in samples.items():
            old = original["control"] if key == "primed" else original["records"][key]
            q = int(h)
            path, _ = R["LAB"]["flight"](old[h]["words"], q, chart, sink)
            a, b, c = q, path[0][2], path[1][2]
            assert sink not in (a, b, c)
            sites = sorted({a, b, c, target, decoy})
            assert case["sites"] == sites
            (cut,) = case["cuts"]
            assert cut["prefix"] == archived[key][h]["cuts"][1]["prefix"]
            smaller = archived[key][h]
            ds = R["table"](cut, sites, chart, sink, dose)
            old_ds = R["table"](smaller["cuts"][1], smaller["sites"], chart, sink, dose)
            assert all(ds[p] == v for p, v in old_ds.items())
            assert target != decoy and b not in (target, decoy)
            for centre in (target, decoy):
                projected = [ds[b, centre] + ds[b, n] - ds[centre, n] for n in (a, c)]
                assert all(v > 0 for v in projected)
            signs.append((key, q))
            if len({a, b, c, target}) < 4:
                continue
            det = gram(ds, b, [a, c, target], F(0))[0]
            area = gram(ds, b, [a, c], F(0))[0]
            assert det > 0 and area > 0
            excluded.append((key, q))
            lower = gram(ds, b, [a, c, target], F(1, 100))[0]
            if lower > 0:
                robust.append((key, q))
            # No three-dimensional flat embedding of the five distinct landmarks
            # can have four independent displacement vectors at one origin.
            if len(sites) == 5:
                flat = gram(ds, b, [a, c, target, decoy], F(0))[0]
                assert flat > 0
                rank4.append((key, q))
            print(
                level,
                dose,
                key,
                h,
                "height",
                round(sqrt(float(det / area)), 5),
                "angle",
                round(degrees(asin(sqrt(float(det / (area * ds[b, target]))))), 2),
                "1% positive determinant",
                lower > 0,
            )
    print(
        level,
        dose,
        "dual inward",
        len(signs),
        "outside plane",
        len(excluded),
        "robust",
        len(robust),
        "joint rank four",
        len(rank4),
    )
    assert set(robust) == set(excluded) == set(rank4)
    assert (len(signs), len(excluded)) == ((4, 3) if level == 1 else (18, 7))
    return signs, excluded, robust, rank4


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        for dose in (48, 96):
            check(level, dose)
