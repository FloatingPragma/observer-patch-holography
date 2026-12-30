"""Bound a velocity change along the source direction from three priced positions."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COMMON = run_path(str(HERE.parent / "read.py"))
CLOCK = run_path(str(HERE / "return_clock.py"))
METER = COMMON["METER"]


def root_bounds(value):
    s = 10**12
    lo = F(isqrt(value.numerator * s * s // value.denominator), s)
    hi = lo + F(1, s)
    assert lo**2 <= value < hi**2
    return lo, hi


def prove(rx, ry, rz, xy, yz):
    # Squared ranges. Dot products with C-Y use only the two measured triangles.
    a = ry + xy - rx
    b = ry + yz - rz
    assert a > 0 and b > 0 and ry > 0
    for r, leg, opp in ((rx, xy, a), (rz, yz, b)):
        assert r > 0 and leg > 0 and opp**2 < 4 * ry * leg
    # Twice the sharp numerator is already incorporated in a and b.
    root_a, root_b, root_y = (root_bounds(v) for v in (a, b, ry))
    return (root_a[0] + root_b[0]) ** 2 / root_y[1], (
        root_a[1] + root_b[1]
    ) ** 2 / root_y[0]


def main():
    # Read the common funded chart and the causal report independently.
    xx, zz, rx, ry, rz = COMMON["main"]()
    assert (ry + xx - rx, ry + zz - rz) == (F(154, 288), F(253, 288))
    # COMMON also certifies XZ² = 285/288. Check that all six purchased lengths
    # on this flight fit one nondegenerate Euclidean tetrahedron based at Y.
    xz = F(285, 288)
    cx, cz, xz_dot = (ry + xx - rx) / 2, (ry + zz - rz) / 2, (xx + zz - xz) / 2
    det = ry * (xx * zz - xz_dot**2) - cx * (cx * zz - xz_dot * cz)
    det += cz * (cx * xz_dot - xx * cz)
    assert ry > 0 and ry * xx > cx**2 and det == F(4269461, 11943936)
    data = CLOCK["load"](HERE / "books.json.gz")
    assert data["14"]["flights"] == data["18"]["flights"]
    box = data["18"]
    CLOCK["check"](box)
    ((h, shot),) = [(h, s) for h, s in box["flights"]["C3"].items() if int(h) != 12]

    def span(case, mode):
        start, stop, first, tag, mark, _ = CLOCK["bracket"](
            case, mode, box["roster"], box["sources"]
        )
        assert first is not None and mark is not None
        return stop - start, mark

    S, counts = span(shot, "report")
    assert S == 2 and counts == (True, True)
    qlo, qhi = prove(rx, ry, rz, xx, zz)
    assert F(636821, 10**6) < qlo / S**2 < qhi / S**2 < F(636822, 10**6)
    print(
        "Common chart: signed projection numerators -154 and +253. Report bound:",
        float(qlo / S**2),
        "work lengths per X turn squared.",
    )
    N, counts = span(shot, "extended")
    assert N == 9 and counts == (True, True)
    print("Extended unassisted science return:", float(qlo / N**2))
    held = run_path(str(METER["LEGS"] / "witness/motor_observers/read.py"))
    assert held["compare_two_outward_pulses"]()
    print("If outward YZ time is at most outward YX time:", float(qlo))
    old = METER["GET"](METER["HERE"] / "books.json.gz")["18"]
    ref = METER["GET"](METER["HERE"].parent / "books.json.gz")["18"]
    for arm, flights in box["flights"].items():
        for h, case in flights.items():
            members = ref["trials"][arm]["continuation"][h]["stations"]
            c, x, y, _, _ = members
            z = case["stations"][2]
            frame = old["prices"][arm][h]["2"]
            assert case["cut"] == frame["prefix"] and case["cut_bids"] == frame["bids"]
            ds = METER["LIVE"]["METER"]["calibration"](
                METER["price"](frame, members, old["roster"]), members, old["roster"]
            )[96]
            lo, _ = prove(ds[c, x], ds[c, y], ds[c, z], ds[x, y], ds[y, z])
            t, source = span(case, "report")
            print(
                x % 10**6,
                arm,
                "own mounted chart, projected divided difference >",
                int(1e6 * lo / t**2) / 1e6,
                "bid and source-silence control at bounding mark",
                source,
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
