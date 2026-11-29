"""Compare two independent interferometers without using the producer's orbital correction."""

import cmath
import gzip
import json
import math
from random import Random
from pathlib import Path


BASE = Path(__file__).resolve().parents[2] / "row_02/rest_reference"
SHOTS = 2**20
R = math.sqrt(4 * math.log(2 * 8192 / 0.01) / SHOTS)
SETTINGS = {
    "canonical": (0, 0, 0),
    "left": (0.375, 0, 0),
    "right": (0, 0.375, 0),
    "uniform": (0.375, 0.375, 0),
    "left_rephased_pointer": (0.375, 0, 0.375),
}


def demand(ok, where):
    if not ok:
        raise ValueError(where)


def quadratures(rows):
    return complex(*[(a - b) / SHOTS for a, b in rows])


def corrected(data):
    components = []
    for axis in data:
        demand(sum(sum(row[3:]) for row in axis) == SHOTS, "source denominator")
        components.append(
            sum(
                source * (parity or 1) * (bright - dark)
                for source, _, parity, bright, dark, _ in axis
            )
            / SHOTS
        )
    return complex(*components)


def phase_error(z):
    demand(abs(z) > R, "unresolved phase")
    return math.asin(R / abs(z))


def rotated_overlap(matrix, vector, n):
    v = vector
    for _ in range(n):
        v = [sum(t * x for t, x in zip(row, v, strict=True)) for row in matrix]
    return sum(a * b for a, b in zip(v, vector, strict=True))


def run():
    raw = json.loads(gzip.decompress((BASE / "counts.json.gz").read_bytes()))
    orbital = json.loads(gzip.decompress((BASE / "orbit.json.gz").read_bytes()))
    demand(
        raw["word_waits"] == [0, 16, 32, 64] and orbital["stride"] == 8,
        "exposure classes",
    )
    demand(raw["shots"] == SHOTS, "bank size")
    estimates = {0: [], 0.375: []}
    eighth = []
    checked = 0
    for lab in raw["labs"]:
        osc = [quadratures(lab["oscillator"][t]) for t in ("0", "1")]
        for port, stock in lab["sources"].items():
            a = rotated_overlap(stock["left_turn_on_occupied"], stock["occupied"], 8)
            b = rotated_overlap(stock["left_turn_on_blank"], stock["blank_vector"], 8)
            eighth.append(abs(a * b))
            for name, (left, right, pointer) in SETTINGS.items():
                pair = [
                    corrected(lab["panels"][f"{port}/pair/erased/{name}/{k}"])
                    for k in (0, 64)
                ]
                opt = [
                    corrected(lab["panels"][f"{port}/single/erased/{name}/{k}"])
                    for k in (0, 64)
                ]
                # Orbit, left material and the common erasing-pointer phase all cancel.
                optical_over_pair = (
                    opt[1] * pair[1].conjugate() * opt[0].conjugate() * pair[0]
                )
                incoming = osc[1] * osc[0].conjugate()
                rate = -cmath.phase(incoming * optical_over_pair)
                radius = sum(phase_error(z) for z in (*pair, *opt, *osc))
                demand(
                    abs(rate - right) < radius and abs(rate - (0.375 - right)) > radius,
                    port + "/" + name,
                )
                estimates[right].append((rate, radius))
                for k in raw["word_waits"]:
                    t = k / 64
                    for arm, offset in (
                        ("pair", right),
                        ("single", raw["oscillator_rate"]),
                    ):
                        nominal = cmath.exp(-1j * (left - offset - pointer) * t)
                        for other in (
                            cmath.exp(
                                -1j * ((left + 0.271) - offset - (pointer + 0.271)) * t
                            ),
                            cmath.exp(
                                -1j * (left + 8 * math.pi - offset - pointer) * t
                            ),
                        ):
                            demand(
                                abs(nominal - other) < 3e-14,
                                "reference degeneracy or exposure alias",
                            )
                            checked += 1
        # The forbidden material-only conversion bin and the complementary pulse's useful arm are distinct.
        for stock in lab["sources"].values():
            native, supplied = stock["moved_native_and_converter_control"]
            demand(
                sum(native) == sum(supplied) == SHOTS
                and native[0] == 0
                and supplied[0] > SHOTS * 0.49,
                "native conversion was claimed to exchange the optical rung",
            )
    for truth, rows in estimates.items():
        print(
            truth,
            len(rows),
            "min/max centers",
            min(r for r, e in rows),
            max(r for r, e in rows),
            "outer interval",
            min(r - e for r, e in rows),
            max(r + e for r, e in rows),
        )
    print(
        "Equivalent predicted coherences",
        checked,
        "eight-word canonical visibility range",
        min(eighth),
        max(eighth),
    )
    # Independent exploratory design check using sign-corrected Ramsey outcomes.
    # This toy acquisition controls both lifts and locks the erasing pointer.
    stream = Random(652021)
    n = 2**15
    good = []
    for visibility in eighth:
        hits = []
        for sign in (1, -1):
            bright = sum(
                stream.random() < (1 + sign * visibility) / 2 for _ in range(n)
            )
            hits.append(bright)
        good.append([(2 * k - n) / n for k in hits])
    bound = math.sqrt(2 * math.log(32 / 0.01) / n)
    demand(
        all(a - bound > 0 and b + bound < 0 for a, b in good),
        "eight-word calibration sign disagreement",
    )
    print(
        "Exploratory, fixed-pointer eight-word control",
        len(good) * 2 * n,
        "redrawn starts; nominal X range",
        min(x for x, y in good),
        max(x for x, y in good),
        "8pi-shift range",
        min(y for x, y in good),
        max(y for x, y in good),
        "radius",
        bound,
    )
    # Continuous co-drift still cancels even at eight words.
    demand(
        min(eighth) > 0.8 and abs(cmath.exp(-1j * 8 * math.pi / 8) + 1) < 1e-13,
        "proposed alias-breaking measurement",
    )


if __name__ == "__main__":
    run()
