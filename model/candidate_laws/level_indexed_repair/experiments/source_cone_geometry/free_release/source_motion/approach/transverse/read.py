"""Read exact transverse source components and a comparison on the vacant flight plane."""

from fractions import Fraction as F
from itertools import permutations
from math import asin, degrees, prod, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
RAY = BASE["RAY"]
load = BASE["M"]["load"]


def det(matrix):
    size = len(matrix)
    return sum(
        (-1) ** sum(p[i] > p[j] for i in range(size) for j in range(i + 1, size))
        * prod(matrix[i][p[i]] for i in range(size))
        for p in permutations(range(size))
    )


def diagram(ds, c, p, y, f, o):
    # Chords start at Y. The sign of the incoming chord does not affect the
    # orthogonal projection, only its line matters.
    def dot(i, j):
        return (ds[y, i] + ds[y, j] - ds[i, j]) / 2

    def gram(vertices):
        return det([[dot(a, b) for b in vertices] for a in vertices])

    def perp(i, j):
        return dot(i, j) - dot(i, p) * dot(p, j) / dot(p, p)

    assert len({c, p, y, f, o}) == 5
    assert dot(p, p) > 0 and gram((p, c)) > 0
    for site in (f, o):
        assert gram((p, c, site)) > 0
    assert gram((p, o)) > 0 and gram((p, o, f)) > 0
    # This diagnostic decides whether both alternatives plus C fit jointly in 3D.
    complete = gram((p, c, o, f))
    assert complete > 0
    projections = (perp(c, f), perp(c, o))

    # Signed squared direction cosines give an exact rational comparison.
    def cosine2(z):
        u = perp(c, z)
        return u * abs(u) / (perp(c, c) * dot(z, z))

    angles = (cosine2(f), cosine2(o))
    assert all(-1 < q < 1 for q in angles)
    # The held formed direction's component normal to the *vacant* incoming/outgoing plane.
    height2 = gram((p, o, f)) / gram((p, o))
    normal2 = height2 / dot(f, f)
    assert F(94, 100) ** 2 < normal2 < 1 and height2 > F(768, 1000) ** 2
    # Normalizing each transverse exit and subtracting defines a second, retrospective axis.
    azimuth = perp(o, f)
    azcos2 = azimuth * abs(azimuth) / (perp(o, o) * perp(f, f))
    assert 0 < azcos2 < F(211, 1000) ** 2
    return projections, angles, normal2, height2, azcos2


def extract(box, supplement):
    chart = box["roster"]
    c = box["sources"][1]
    results = {}
    for h in box["trials"]["C3"]["continuation"]:
        routes = {}
        ds_by_dose = {}
        for arm, trial in box["trials"].items():
            row = trial["continuation"][h]
            survey = row["survey"]
            assert row["bids"] == trial["opening_bids"] and set(
                map(str, box["sources"])
            ).isdisjoint(row["cut"])
            route = routes[arm] = RAY["path"](int(h), row["cut"], chart)
            members = box["members"][:]
            local = survey["local"].copy()
            columns = {n: cols.copy() for n, cols in survey["columns"].items()}
            if route[-3] == 12:
                assert 12 not in members
                plus = supplement[arm][h]
                for j, meter in plus["local"].items():
                    assert local.setdefault(j, meter) == meter
                members.append(12)
                for n, cols in columns.items():
                    new = plus["columns"][n]
                    RAY["certify_column"](new, chart)
                    cols["12"] = new

            def watched(words):
                return {j: words.get(j, "") for j in local}

            priced = {
                "local": local,
                "blank": watched(survey["zero"]),
                "columns": {
                    n: {j: watched(words) for j, words in cols.items()}
                    for n, cols in columns.items()
                },
            }
            for n, ds in RAY["CAL"](priced, members, chart).items():
                assert ds == ds_by_dose.setdefault(n, ds)
        assert (
            routes["blank"] == routes["direct"]
            and routes["C3"][:-1] == routes["blank"][:-1]
        )
        p, y, f = routes["C3"][-3:]
        o = routes["blank"][-1]
        for n, ds in ds_by_dose.items():
            results[int(h) % 10**6, n] = diagram(ds, c, p, y, f, o)
    return results


def signed_sqrt(q):
    return sqrt(abs(q)) * (1 if q >= 0 else -1)


def main():
    new = load(HERE / "books.json.gz")
    for filename in ("books", "held"):
        original = load(HERE.parent / f"{filename}.json.gz")
        for width, box in original.items():
            results = extract(box, new[width])
            for (h, n), result in results.items():
                projections, angles, normal2, height2, azcos2 = result
                assert all(value > 0 for value in projections)
                assert (angles[0] > angles[1]) == (h == 788132)
                a, b = map(signed_sqrt, angles)
                print(
                    width,
                    n,
                    h,
                    "C-perp products",
                    *projections,
                    "unit components",
                    f"{a:+.6f}",
                    f"{b:+.6f}",
                    "difference",
                    f"{a - b:+.6f}",
                    "normal height/direction",
                    f"{sqrt(height2):.6f}",
                    f"{sqrt(normal2):.6f}",
                    "out of plane deg",
                    f"{degrees(asin(sqrt(normal2))):.4f}",
                    "transverse exit directions cosine",
                    f"{signed_sqrt(azcos2):.6f}",
                )
            assert all(results[8, n] == results[15, n] for h, n in results if h == 8)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
