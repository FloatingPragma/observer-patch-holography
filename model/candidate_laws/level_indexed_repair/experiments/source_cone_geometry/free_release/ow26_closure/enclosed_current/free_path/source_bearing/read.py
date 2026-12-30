"""Check both signed bearings on the five registered native ruler comparisons."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FORK = run_path(str(HERE / "forks.py"))
WORK = run_path(str(HERE.parent / "work_range/read.py"))


def positive_definite(matrix):
    while matrix:
        pivot = matrix[0][0]
        if pivot <= 0:
            return False
        matrix = [
            [
                matrix[i][k] - matrix[i][0] * matrix[0][k] / pivot
                for k in range(1, len(matrix))
            ]
            for i in range(1, len(matrix))
        ]
    return True


def gram_gap(dot, names, gap):
    return positive_definite(
        [[dot(x, y) - gap * (1 + int(x == y)) for y in names] for x in names]
    )


def bearings(price, sources, points):
    s, t = sources
    a, j, u, v = points

    def dot(x, y):
        return (price(j, x) + price(j, y) - price(x, y)) / 2

    names = sorted({s, t, a, u, v} - {j})
    assert positive_definite([[dot(x, y) for y in names] for x in names])
    # For a zero-sum five-point contrast with four free coefficients,
    # its full squared norm has matrix I + 11ᵀ. A lower Gram bound of .22
    # excludes any flat 3D chart with all squared distances within .11.
    gap = Fraction(22, 100)
    for four in combinations(names, 4):
        if gram_gap(dot, four, gap):
            break
    else:
        raise AssertionError("No certified four-dimensional gap through this origin")

    # All three measured probe positions in a fixed central-force orbit would
    # lie in a plane with its source. The four-point gap survives .16 squared
    # work lengths of error in each of their six separations.
    for source, dest in ((s, u), (t, v)):
        three = (source, a, dest)
        radial_gap = Fraction(24, 100)
        assert gram_gap(dot, three, radial_gap)
        aa, ad, dd = dot(a, a), dot(a, dest), dot(dest, dest)
        sa, sd = dot(source, a), dot(source, dest)
        determinant = aa * dd - ad**2
        assert determinant > 0
        height_squared = (
            dot(source, source)
            - (dd * sa**2 - 2 * ad * sa * sd + aa * sd**2) / determinant
        )
        assert Fraction(791, 1000) ** 2 < height_squared < Fraction(1107, 1000) ** 2

    leg = price(a, j)
    along = (dot(a, s) - dot(a, t)) / leg
    return tuple(dot(dest, s) - dot(dest, t) - along * dot(dest, a) for dest in (u, v))


def compare():
    forks, _, panels = FORK["first_forks"]()
    needs = FORK["purchases"]()
    data = FORK["load"](HERE / "bids.json.gz")
    assert data.keys() == needs.keys()
    measured = {}
    purchases = 0
    for key, arms in needs.items():
        row = data[key]
        panel = panels[key.split("/")[0]]
        assert row["sink"] == panel["sink"] and row["ruler"].keys() == arms.keys()
        doors, _ = FORK["ROUTES"]["doors_and_depth"](panel)
        assert all(doors[int(u)] == bond[0] for u, bond in row["roster"].items())
        for arm, stations in arms.items():
            records = row["ruler"][arm]
            assert set(map(int, records)) == stations
            measured[key, arm] = {
                u: WORK["debit_totals"](row, records[str(u)], u, FORK["BUDGET"])
                for u in stations
            }
            purchases += len(records)
    successes = 0
    for case, (points, forecast) in FORK["CASES"].items():
        key, q, buyer, s, t = case
        assert forks[case] == points
        for arm in ("blank", f"{s}/{q}", f"{t}/{q}"):
            paid = measured[key, arm]

            def price(a, b):
                return Fraction(
                    paid[a][a] + paid[b][b] - paid[a][b] - paid[b][a],
                    3 * FORK["BUDGET"],
                )

            if case == ("202/1477", 96, 9, 0, 5):
                # On the source-5 release all four named sites are actual
                # visits. The probe never reaches 5; this check uses only
                # inter-probe ranges, so the proposed force centre is free.
                def dot_from_9(a, b):
                    return (price(9, a) + price(9, b) - price(a, b)) / 2

                assert gram_gap(dot_from_9, (18, 35, 7), Fraction(24, 100))
            x, y = bearings(price, (s, t), points)
            signed = tuple((z > 0) - (z < 0) for z in (x, y))
            successes += sum(
                got == want for got, want in zip(signed, forecast, strict=True)
            )
            print(
                key,
                q,
                buyer,
                (s, t),
                arm,
                tuple(round(float(z), 6) for z in (x, y)),
                signed,
            )
    print(purchases, "independent purchases;", successes, "of 30 held signs agreed.")
    assert purchases == 71 and successes == 30
    return purchases, successes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
