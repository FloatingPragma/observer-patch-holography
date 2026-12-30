"""Cancel arbitrary source and receiver gains before comparing an inverse-power profile."""

from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
LAB = R["LAB"]


def cross(data, q, s, y, z):
    return data[q, y] * data[s, z] / (data[q, z] * data[s, y])


def square(buys, q, y, dose):
    def paid(a, b):
        return sum(R["counts"](buys[str(a)], b)[:3])

    result = Q(paid(q, q) + paid(y, y) - paid(q, y) - paid(y, q), 3 * dose)
    assert result > 0
    return result


def check(level):
    row, chart, sites = LAB["panel"](level)
    _, _, q, s, y, z, _ = sites
    cal = LAB["load"](HERE.parent / "columns.json.gz")[str(level)]
    co = {a: R["certificate"](chart, row["sink"], a, cal[str(a)]) for a in (q, s, y, z)}

    def weight(a, b):
        u, scale, _, _ = co[a]
        return Q(u[b], scale)

    gains = {(a, b): weight(b, a) for a in (q, s) for b in (y, z)}
    lengths2 = {
        (a, b): (weight(a, a) + weight(b, b) - 2 * gains[a, b]) / 3 for a, b in gains
    }
    prediction = cross(gains, q, s, y, z)
    geometry2 = 1 / cross(lengths2, q, s, y, z)
    measured, corrected, rulers = {}, {}, {}
    start = R["DOORS"](row["survey"][0], chart, row["sink"])
    books = LAB["load"](HERE / "profile.json.gz")[str(level)]
    assert len(books) == 2
    buyers = set()
    for key, case in books.items():
        buyer, a = map(int, key.split("/"))
        buyers.add(buyer)
        assert a in (q, s) and buyer not in sites
        full, held = (R["DOORS"](book, chart, row["sink"]) for book in case["surveys"])
        catches = len(case["triggers"])
        assert catches == sum(R["counts"](case["held"], a)[3:])
        u, _, increments, _ = co[a]
        assert catches * u[a] == 768 * u[buyer] + R["remainder"](
            increments, start, held
        )
        for b in (y, z):
            paid, parked, repaid = (
                R["counts"](case[t], b) for t in ("full", "held", "refund")
            )
            assert tuple(f - k for f, k in zip(paid, parked, strict=True)) == repaid
            measured[a, b] = Q(sum(repaid[3:]))
            correction = R["remainder"](co[b][2], held, full)
            centre = 768 * Q(u[buyer], u[a]) * gains[a, b]
            allowance = Q(co[b][3], co[b][1]) + Q(co[a][3], u[a]) * gains[a, b]
            assert abs(measured[a, b] - centre) <= allowance
            corrected[a, b] = (measured[a, b] - Q(correction, co[b][1])) / catches
            assert corrected[a, b] == gains[a, b] and measured[a, b] > 0
            for arm, purchases in case["purchases"].items():
                for dose, table in purchases.items():
                    rulers.setdefault((arm, int(dose)), {})[a, b] = square(
                        table, a, b, int(dose)
                    )
    assert len(buyers) == 1 and set(rulers) == {
        (a, n) for a in ("vacant", "occupied") for n in (96, 192)
    }
    raw = cross(measured, q, s, y, z)
    earlier = LAB["load"](HERE / "held.json.gz")[str(level)]
    for pump in sites[:2]:
        deficit = {}
        for storage, observer in gains:
            case = earlier[f"{pump}/{storage}"]
            deficit[storage, observer] = Q(
                sum(R["counts"](case["refund"], observer)[3:])
            )
        assert cross(deficit, q, s, y, z) > 1
    assert cross(corrected, q, s, y, z) == prediction
    ratios = {pair: 1 / cross(ds, q, s, y, z) for pair, ds in rulers.items()}
    print(
        level,
        "held emitter",
        buyers,
        "response cross-ratio raw, corrected",
        float(raw),
        float(prediction),
        "inverse-distance cross-ratio limit",
        sqrt(float(geometry2)),
        "actual work rulers",
        [(k, round(sqrt(float(v)), 6)) for k, v in ratios.items()],
    )
    if level == 2:
        # Each individual reading may independently vary up or down.
        # Four factors in the cross-ratio give two in its numerator and two in its denominator.
        print("raw count deficits", measured)
        assert measured == {
            (276, 440): 343,
            (276, 78): 174,
            (266, 440): 831,
            (266, 78): 493,
        }
        assert raw > 1 > geometry2 and all(v < 1 for v in ratios.values())
        count_error = Q(3, 100)
        length_error = Q(4, 1000)
        assert raw * ((1 - count_error) / (1 + count_error)) ** 2 > 1
        assert all(
            v * ((1 + length_error) / (1 - length_error)) ** 4 < 1
            for v in ratios.values()
        )
        for error in (Q(1, 1000), Q(5, 1000)):
            factor = (1 + error) / (1 - error)
            print(
                "ratio order survives independent distance errors",
                float(error),
                {k: v * factor**4 < 1 for k, v in ratios.items()},
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for level in (1, 2):
        check(level)
