"""Which release readings remain free after a finite stationary shell survey?"""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import comb
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def polynomial(coefficients, x):
    return sum(c * x**i for i, c in enumerate(coefficients))


def derivative(c):
    return [i * a for i, a in enumerate(c) if i]


def controls():
    # H = x²(1-x²)^4/2 on [-1,1], zero outside. Its derivative supplies
    # a signed bump with zero integral on each side of the observed shell.
    primitive = [Q(0)] * 11
    for j in range(5):
        primitive[2 * j + 2] = Q((-1) ** j * comb(4, j), 2)
    bump = derivative(primitive)
    assert all(polynomial(primitive, x) == 0 for x in (-1, 0, 1))
    for terms in (bump, derivative(bump), derivative(derivative(bump))):
        assert all(polynomial(terms, x) == 0 for x in (-1, 1))
    assert polynomial(bump, 0) == 0 and polynomial(derivative(bump), 0) == 1
    radii = [Q(2), Q(3), Q(5)]
    width = Q(1, 8)
    trials = {
        "noFall": [Q(0)] * 3,
        "inverseSquare": [1 / r**2 for r in radii],
        "constantInward": [Q(1, 4)] * 3,
        "outward": [-1 / r**2 for r in radii],
    }
    rows = {}
    for name, slopes in trials.items():
        assert radii[0] > width and all(
            outer - inner > 2 * width for inner, outer in zip(radii, radii[1:])
        )
        # |x(1-x²)^3(1-5x²)| <= 4 throughout support.
        assert all(4 * width * abs(a) < 1 for a in slopes)
        at = [1 + a * width * polynomial(bump, 0) for a in slopes]
        assert at == [1] * len(radii)
        shifts = [
            [
                a * width**2 * (polynomial(primitive, y) - polynomial(primitive, x))
                for x, y in ((-1, 0), (0, 1))
            ]
            for a in slopes
        ]
        assert all(delta == 0 for pair in shifts for delta in pair)
        acceleration = [
            a * polynomial(derivative(bump), 0) / omega
            for a, omega in zip(slopes, at, strict=True)
        ]
        rows[name] = dict(
            stationClockRates=list(map(str, at)),
            radarRadii=list(map(str, radii)),
            circumferencesOverTwoPi=list(map(str, radii)),
            centreToShellRodLengths=list(map(str, radii)),
            initialInwardRadarAccelerations=list(map(str, acceleration)),
            radiusSquaredTimesAcceleration=[
                str(r * r * a) for r, a in zip(radii, acceleration, strict=True)
            ],
        )
    assert rows["inverseSquare"]["radiusSquaredTimesAcceleration"] == ["1", "1", "1"]
    T = Q(2)
    delta = Q(1, 100)
    v = Q(1, 100)
    jerk = Q(3, 200)
    error = 2 * delta + v * T + jerk * T**3 / 6

    def interval(d):
        return [str(2 * (d - e) / T**2) for e in (error, -error)]

    assert interval(Q(3, 50)) == ["0", "3/50"]
    assert interval(Q(2, 25)) == ["1/100", "7/100"]
    return dict(
        shellControls=rows,
        displacementError=str(error),
        unresolved=interval(Q(3, 50)),
        inward=interval(Q(2, 25)),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    original = run_path(str(HERE.parent / "check.py"))
    original["books"]()
    original["controls"]()
    path = HERE / "controls.json"
    result = json.dumps(controls(), indent=2, sort_keys=True) + "\n"
    if args.record:
        path.write_text(result)
    assert path.read_text() == result
    print("Verified four reconstructions and the finite one-clock release threshold.")
