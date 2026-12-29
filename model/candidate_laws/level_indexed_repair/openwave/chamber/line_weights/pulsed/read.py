"""Infer the chamber energy, radial phase and coherent aperture contrast from each paid book."""

from fractions import Fraction as F
import gzip
import json
from math import isqrt
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHAMBER = HERE.parents[1]
PREVIOUS = runpy.run_path(str(CHAMBER / "read.py"))
CLOCK = runpy.run_path(str(HERE.parents[3] / "experiments/energy_closure/check.py"))[
    "clock"
]
LABELS = ("red", "higher", "level 5", "level 6")
GAIN = (2**23 - 1, 2**30, 2**28, 2**26)


def scale(pair, k):
    return tuple(sorted(x * k for x in pair))


def add(*pairs):
    return tuple(sum(x) for x in zip(*pairs, strict=True))


def times(a, b):
    corners = [x * y for x in a for y in b]
    return min(corners), max(corners)


def interval(code, gain):
    return F(code - 1, gain), F(code + 1, gain)


def open_books(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def analyze(main, tail, observer, original):
    decode = PREVIOUS["decode"]
    calibration = PREVIOUS["estimate"](
        original["settings"], decode(original["books"][observer])
    )
    # Outward decimal enclosures of the earlier grating and radial-energy measurements.
    kinetic = (F("255.12"), F("256.76"))
    attraction = (F("15.85"), F("16.15"))
    for bounds, name in (
        (kinetic, "stencilKinetic"),
        (attraction, "stencilAttraction"),
    ):
        lo, hi = calibration[name]
        assert bounds[0] <= lo <= hi <= bounds[1]

    def words(bank):
        book = bank["books"][observer]
        dated = CLOCK(book)
        output = decode(book)
        assert len(dated["read"]) == len(dated["sample"]) == len(output)
        assert max(dated["sample"]) < min(dated["read"])
        return output

    assert set(main) == set(LABELS) | {
        "p reference",
        "higher d reversed",
        "negative red",
        "negative higher",
        "pump off",
    }
    assert set(tail) == set(LABELS)
    codes = {name: words(bank) for name, bank in main.items()}
    assert all(len(w) == 15 for w in codes.values())
    altered = {name: words(bank) for name, bank in tail.items()}
    assert all(len(w) == 1 for w in altered.values())
    power = {s: interval(w[0], GAIN[0]) for s, w in codes.items()}
    for arm in ("negative red", "negative higher", "pump off"):
        assert (
            codes[arm] == [0] * 15
        )  # Unresolved power. No normalized reading was made.
    for arm in LABELS:
        assert interval(altered[arm][0], GAIN[0])[1] < power[arm][0]
    assert codes["higher"][:7] == codes["higher d reversed"][:7]
    assert codes["higher"][7:11] == codes["higher d reversed"][11:15]
    assert codes["higher"][11:15] == codes["higher d reversed"][7:11]
    contrasts = [
        a - b
        for a, b in zip(codes["higher"][7:11], codes["higher"][11:15], strict=True)
    ]
    assert all(abs(c) > 2 for c in contrasts)
    for arm, signs in (("red", (1, -1, 1, 1)), ("higher", (1, -1, 1, -1))):
        assert all(q * s > 1 for q, s in zip(codes[arm][3:7], signs, strict=True))

    def energy(coefficients):
        # Combine arms first because the same two calibrations multiply all of them.
        gradient, radial = [
            add(
                *(
                    scale(interval(codes[label][i], GAIN[i]), weight)
                    for label, weight in coefficients.items()
                )
            )
            for i in (1, 2)
        ]
        return add(times(kinetic, gradient), scale(times(attraction, radial), -1))

    gaps = {arm: energy({arm: 1, "p reference": -1}) for arm in LABELS}
    net = energy({"higher": 4, "red": -5, "p reference": 1})
    weighted_net = add(
        scale(times(power["higher"], gaps["higher"]), 4),
        scale(times(power["red"], gaps["red"]), -5),
    )
    assert net[0] > 0 > weighted_net[1]
    # Nominal band energy inferred from the elapsed-contact calibration, separately from the taps.
    red = F(853, 16384)
    for n, arm in enumerate(LABELS, 3):
        nominal = F(4, 3) * red * (F(1, 4) - F(1, n * n)) / F(5, 36)
        assert gaps[arm][0] <= nominal <= gaps[arm][1]
    assert gaps["red"][1] < gaps["higher"][0]
    # For an input of norm 1 each stage contracts off-band by 1/sqrt(65).
    # Use a rational upper bound on the three-stage amplitude and allow 1e-5
    # in norm for the numerical solve and for cutting the exponential drive.
    offband_amplitude = F(isqrt(10**24 // 65**3) + 1, 10**12) + F(1, 10**5)
    assert (offband_amplitude - F(1, 10**5)) ** 2 >= F(1, 65**3)
    purity = {s: 1 - offband_amplitude**2 / power[s][0] for s in LABELS}
    assert all(x > F(997, 1000) for x in purity.values())
    return (
        gaps,
        net,
        weighted_net,
        power,
        contrasts,
        purity,
        {s: v[0] for s, v in altered.items()},
    )


def audit():
    data, tail = open_books("books.json.gz"), open_books("tail-books.json.gz")
    assert set(data) == set(tail) == {"4", "202"}
    old = json.loads((CHAMBER / "books.json").read_bytes())["arms"]
    readings = []
    for level in (4, 202):
        (original,) = (
            a for a in old if a["level"] == level and a["label"] == "original"
        )
        for who in ("Ada", "Bea"):
            readings.append(analyze(data[str(level)], tail[str(level)], who, original))
    assert all(r == readings[0] for r in readings)
    return readings[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    gaps, net, weighted, power, contrasts, purity, tail = audit()

    def show(x):
        return tuple(round(float(y), 8) for y in x)

    for arm in LABELS:
        print(
            arm,
            "spatial excitation energy",
            show(gaps[arm]),
            "power",
            show(power[arm]),
            "in-band fraction above",
            round(float(purity[arm]), 7),
            "altered-tail code",
            tail[arm],
        )
    print(
        "Four higher minus five red, normalized",
        show(net),
        "weighted by transmission",
        show(weighted),
    )
    print("Complementary aperture differences at four radii", contrasts)
