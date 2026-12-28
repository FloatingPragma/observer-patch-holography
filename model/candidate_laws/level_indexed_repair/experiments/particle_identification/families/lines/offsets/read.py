"""Decode three observers and bound a difference-frequency reading by their words."""

import cmath
from fractions import Fraction as F
import gzip
from itertools import product
import json
import math
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ENERGY = HERE.parents[2] / "energy"
DWELL = runpy.run_path(str(ENERGY / "dwell/read.py"))
CHAMBER = DWELL["chamber"]
GAIN = CHAMBER.GAIN


def remote(pages):
    """A bit is the position of payer 2766 on station 2603's own receipts."""
    assert len(pages) == 24
    value = 0
    for i, run in enumerate(pages):
        payers = [
            page["priority"][word - 3]
            for page in run
            for word in bytes.fromhex(page["words"])
            if word >= 3
        ]
        value += {(2766, 2442, 2446): 1, (2442, 2766, 2446): 0}[tuple(payers)] << i
    return value - 2**24 if value >= 2**23 else value


def both(arm):
    ada, bea = (CHAMBER.decode(arm["books"][who]) for who in ("Ada", "Bea"))
    assert ada == bea
    return ada


def coordinate(code):
    return tuple(F(2 * code + s, 2 * GAIN) for s in (-1, 1))


def minimum_square(interval):
    lo, hi = interval
    return 0 if lo <= 0 <= hi else min(lo**2, hi**2)


def subdivided_ranges(codes):
    # Coordinates of each half-box are integers in units of 1/(2G).
    halves = [((2 * n - 1, 2 * n), (2 * n, 2 * n + 1)) for n in codes]
    bounds = [[], []]
    retained = 0
    for x, y, u, v in product(*halves):
        deficits = [
            (2 * GAIN) ** 2 - minimum_square(a) - minimum_square(b)
            for a, b in ((x, y), (u, v))
        ]
        if min(deficits) < 0:
            continue
        retained += 1
        square = deficits[0] * deficits[1]
        radius = math.isqrt(square)
        radius += int(radius**2 < square)
        corners = [(a * c + b * d, a * d - b * c) for a, b, c, d in product(x, y, u, v)]
        for k, values in enumerate(zip(*corners)):
            bounds[k].extend(
                (F(min(values) - radius, 4 * GAIN), F(max(values) + radius, 4 * GAIN))
            )
    assert retained == 12
    return [(math.ceil(min(b) - F(1, 2)), math.floor(max(b) + F(1, 2))) for b in bounds]


def forecast(reading4, reading5):
    # Rectangles account for every half-code rounding at each receiver exposure.
    x, y, u, v = map(coordinate, (*reading4, *reading5))
    norm4 = minimum_square(x) + minimum_square(y)
    norm5 = minimum_square(u) + minimum_square(v)
    radius = F(16359, 10**11)
    assert 0 <= (1 - norm4) * (1 - norm5) < radius**2
    # Lower bound on |A5 conj(A4)|. Relative to its actual unit direction,
    # the exterior weight for a phase error of at least pi/2 is <= loss.
    loss = F(332, 10**9)
    assert norm4 * norm5 > (1 + radius - loss) ** 2
    products = [(a * c + b * d, a * d - b * c) for a, b, c, d in product(x, y, u, v)]
    ranges = []
    for coords in zip(*products):
        low = (min(coords) - radius) * GAIN - F(1, 2)
        high = (max(coords) + radius) * GAIN + F(1, 2)
        ranges.append((math.ceil(low), math.floor(high)))
    assert ranges == [(8327165, 8327171), (-1013414, -1013409)]
    return subdivided_ranges((*reading4, *reading5))


def main():
    with gzip.open(ENERGY / "flight/quadratures.json.gz", "rt") as source:
        pages = json.load(source)["readerPages"]
    phase = {
        setup: tuple(remote(fields[k]) for k in ("cosine", "sine"))
        for setup, fields in pages.items()
    }
    four = phase["short/locked4"]
    five = phase["short/local5"]
    assert four == phase["detour/locked4"] == (7423474, -3906502)
    assert five == (6897167, -4774706)
    bands = forecast(four, five)
    assert bands[1] == (-1013413, -1013409)
    with (ENERGY / "dwell/dwell-books.json").open() as source:
        earlier = json.load(source)["exposures"]["one"]["acquisition"]
    assert both(earlier) == [four[1]]
    archive = json.loads((HERE / "books.json").read_bytes())
    assert both(archive["disconnected"]) == [0]
    E = archive["ground"]
    indistinguishable = ("one", "fourFullTurns")
    for label, value in zip(
        ("one", "two", "three", "four", "fourFullTurns"),
        (-1013412, -1099262, -608047, -824447, -1013412),
    ):
        trial = archive["trials"][label]
        assert both(trial["acquisition"]) == [trial["oneUnit"]] == [value]
        assert [
            trial["acquisition"]["books"][n]["wordCompleteCredits"][-1]
            for n in ("Ada", "Bea")
        ] == [5077, 11154]
        assert (bands[1][0] <= value <= bands[1][1]) == (label in indistinguishable)
        for t, observed in ((4, four), (5, five)):
            amplitude = sum(
                w * cmath.exp(1j * (E + s) * t) for s, w in trial["offsets"]
            )
            decoded = (round(GAIN * amplitude.real), round(GAIN * amplitude.imag))
            if t == 4:
                assert decoded[1] == observed[1]
            assert (decoded == observed) == (
                label in indistinguishable or (label == "three" and t == 4)
            )
    assert {label: both(run) for label, run in archive["halfDwell"].items()} == {
        "one": [-507636],
        "fourFullTurns": [-491392],
    }
    print(
        "2603 predicts the one-unit sine word in",
        bands[1],
        "and Ada and Bea both read -1013412. Half dwell separates the full-turn control.",
    )


if __name__ == "__main__":
    main()
