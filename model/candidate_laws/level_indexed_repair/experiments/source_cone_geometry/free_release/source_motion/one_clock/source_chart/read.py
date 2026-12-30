"""Read the common paid range matrix and certify the flat-chart error threshold."""

from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MOUNT = run_path(str(HERE.parent / "read.py"))
WORK = MOUNT["BASE"]["WORK"]
RAY = MOUNT["RAY"]
load = MOUNT["load"]


def surveys():
    panels = {}
    for name in ("books", "held"):
        original = load(HERE.parent / (name + ".json.gz"))
        added = load(HERE / (name + ".json.gz"))
        for width, panel in original.items():
            extra = added[width]
            chart = panel["roster"] | extra["roster"]
            gross = {}
            for arm, trial in panel["trials"].items():
                for key, shot in trial["continuation"].items():
                    s = shot["survey"]
                    new = extra["trials"][arm][key]
                    c, x, y, o, f = shot["members"]
                    more = [
                        h for h in chart[str(c)]["doors"] if h not in shot["members"]
                    ]
                    assert new["neighbours"] == more
                    homes = [y, x, o, f, c, *more]
                    watched = {
                        str(h) for a in homes for h in [a, *chart[str(a)]["doors"]]
                    }
                    opening = s["local"] | new["local"]
                    meters = {h: opening[h] for h in watched}

                    def strip(book):
                        return {h: book.get(h, "") for h in meters}

                    first = WORK(trial["formation"]) + WORK(shot["cut"])

                    def certify(label, col):
                        book = col["book"]
                        MOUNT["check_retirements"](shot, col, opening, chart)
                        total = first + WORK(book)
                        assert gross.setdefault((key, label), total) == total
                        return RAY["certify_column"](book, chart)

                    assert certify("zero", s["zero"]) == 0
                    for dose, baseline in s["columns"].items():
                        more_cols = new["columns"][dose]
                        assert set(map(int, more_cols)) == set(more)
                        cols = baseline | more_cols
                        lost = [certify((dose, h), cols[str(h)]) for h in homes]
                        prices = {
                            "local": meters,
                            "blank": strip(s["zero"]["book"]),
                            "columns": {
                                dose: {h: strip(col["book"]) for h, col in cols.items()}
                            },
                        }
                        n = int(dose)
                        d = RAY["CAL"](prices, homes, chart)[n]
                        edges = tuple(d[a, b] for a, b in combinations(homes, 2))
                        k = (int(width), x % 1000000, n)
                        full = (tuple(homes), edges, tuple(lost))
                        assert panels.setdefault(k, full) == full
    return panels


def gram(edges, n):
    pairs = dict(zip(combinations(range(n), 2), edges, strict=True))

    def s(a, b):
        return 0 if a == b else pairs[min(a, b), max(a, b)]

    return [[s(0, i) + s(0, j) - s(i, j) for j in range(1, n)] for i in range(1, n)]


def positive(a):
    # Sylvester's leading minors, fraction-free elimination.
    m = [row.copy() for row in a]
    previous = 1
    for i in range(len(m)):
        p = m[i][i]
        if p <= 0:
            return False
        for j in range(i + 1, len(m)):
            for k in range(i + 1, len(m)):
                m[j][k] = (p * m[j][k] - m[j][i] * m[i][k]) // previous
        previous = p
    return True


def tolerance(edges, n):
    # edges are the ten or more exact integer squared-length numerators.
    # One nonpositive corner suffices: the segment from the nominal Gram to it
    # has a first singular positive-semidefinite matrix, realizable in n-2 dimensions.
    assert positive(gram(edges, n))

    def all_positive(bps):
        factors = ((10000 - bps) ** 2, (10000 + bps) ** 2)
        for signs in product(factors, repeat=len(edges)):
            d = [x * c for x, c in zip(edges, signs, strict=True)]
            if not positive(gram(d, n)):
                return False
        return True

    lo, hi = 0, 5000
    assert not all_positive(hi)
    while hi - lo > 1:
        m = (lo + hi) // 2
        if all_positive(m):
            lo = m
        else:
            hi = m
    return lo, hi


def selected(edges, n, sites):
    return [
        v
        for (a, b), v in zip(combinations(range(n), 2), edges, strict=True)
        if a in sites and b in sites
    ]


def first_five(edges, n):
    return [
        d for (a, b), d in zip(combinations(range(n), 2), edges, strict=True) if b < 5
    ]


def coordinate_error(points, squared):
    # Rational coordinates, in millionths of one work length. Upper endpoint is
    # the smallest whole basis-point tolerance containing all measured lengths.
    def fits(bps):
        for (a, b), measured in zip(combinations(points, 2), squared, strict=True):
            actual = F(sum((x - y) ** 2 for x, y in zip(a, b, strict=True)), 10**12)
            if (
                not (10000 - bps) ** 2 * measured
                <= 10**8 * actual
                <= (10000 + bps) ** 2 * measured
            ):
                return False
        return True

    lo, hi = 0, 2000
    assert not fits(lo) and fits(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if fits(mid):
            hi = mid
        else:
            lo = mid
    return hi


def main():
    coordinates = json.loads((HERE / "coordinates.json").read_text())
    for (width, x, n), (homes, edges, lost) in surveys().items():
        numerators = [int(e * (3 * n)) for e in edges]
        assert all(F(v, 3 * n) == e for v, e in zip(numerators, edges, strict=True))
        assert positive(gram(numerators, len(homes)))
        print(
            "Full three-dimensional coordinate witness within basis points",
            coordinate_error(coordinates[str(x)], edges),
        )
        assert width != 18 or not any(lost)
        low, high = tolerance(first_five(numerators, len(homes)), 5)
        subset = selected(numerators, len(homes), (1, 2, 3, 5, 6))
        limit = tolerance(subset, 5)
        assert limit[0] >= 1000
        print("Five-site held subset X,O,F,N1,N2 needs", limit, "basis points")
        print(
            width,
            x,
            n,
            "stations",
            len(homes),
            "rim",
            lost,
            "five stations first flat 3D tolerance in basis points",
            low,
            high,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
