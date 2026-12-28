"""Recover the observables using only the enrolled settings and one native notebook."""

import base64
import hashlib
import json
import math
from pathlib import Path
import zlib


HERE = Path(__file__).resolve().parent
T = 1 / 8192
GAIN = 2**23 - 1
NORM_LIMIT = 1024
# |8 sin(x/2)-sin(x)-3x| <= (1+8/32)|x|^5/120.
# Extra margin covers floating evaluation of the short-time matrix exponential.
ERR = T**4 * NORM_LIMIT**5 / 288 + 1.5 / (GAIN * T) + 1e-6


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def divide(a, b):
    assert a[0] >= 0 and b[0] > 0
    return a[0] / b[1], a[1] / b[0]


def scale(a, k):
    assert k >= 0
    return a[0] * k, a[1] * k


def product(a, b):
    assert a[0] >= 0 and b[0] >= 0
    return a[0] * b[0], a[1] * b[1]


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def decode(book):
    tape = zlib.decompress(base64.b64decode(book["compactBook"]))
    start, width = book["gateEnd"], book["frameEntries"]
    assert len(tape) > start and (len(tape) - start) % width == 0
    frames = [tape[i : i + width] for i in range(start, len(tape), width)]
    assert frames[0] != frames[1] and all(x < 6 for x in tape)
    labels = {frames[0]: 0, frames[1]: 1}
    bits = [labels[frame] for frame in frames[2:]]
    assert len(bits) % 24 == 0
    words = []
    for start in range(0, len(bits), 24):
        code = 0
        for bit in bits[start : start + 24]:
            code = 2 * code + bit
        words.append(code - 2**24 if code >= 2**23 else code)
    return words


def estimate(settings, words):
    assert len(words) == 2 * len(settings) and len(set(settings)) == len(settings)
    means = {}
    for i, setting in enumerate(settings):
        full, half = words[2 * i : 2 * i + 2]
        center = (8 * half - full) / (3 * T * GAIN)
        means[setting] = (center - ERR, center + ERR)

    def work(state, q):
        plus, negative = means[f"{state}/{q}"], means[f"{state}/{-q}"]
        avg = tuple((x + y) / 2 for x, y in zip(plus, negative))
        return minus(avg, means[f"{state}/0"])

    w1, w2 = work("bound", 8), work("bound", 16)
    ratio = divide(w2, w1)
    cos = (ratio[0] / 2 - 1, ratio[1] / 2 - 1)
    assert -1 < cos[0] <= cos[1] < 1
    h = (math.acos(cos[1]) / 8, math.acos(cos[0]) / 8)
    m = divide(
        (1 - cos[1], 1 - cos[0]), scale(product(product(h, h), work("pair", 8)), 2)
    )
    factor = (ratio[0] - 1, ratio[1] - 1)
    held_w = product(w1, product(factor, factor))
    observed_w = work("bound", 24)
    delta = [minus(means[f"site/{2 * i}"], means[f"site/{i}"]) for i in (16, 32, 64)]
    mid_err = (1 / (2 * 16 * 1024)) ** 2
    # The finite midpoint sum differs from the integral by less than this
    # fraction at all three ranges. The bin numbers are measured from the
    # declared radial origin in units of the inferred h.
    shape = (1 - mid_err, 1 / (1 - mid_err))
    coeff = divide(scale(product(delta[0], h), 32), (1 - mid_err, 1))
    kinetic = divide(scale(work("pair", 8), 2), (1 - cos[1], 1 - cos[0]))
    attraction = divide(scale(delta[0], 32), (1 - mid_err, 1))
    held_v = [product(scale(delta[0], s), shape) for s in (0.5, 0.25)]
    logarithmic = [delta[0], delta[0]]
    linear = [scale(delta[0], 2), scale(delta[0], 4)]

    def accepted(pred):
        return [overlaps(p, y) for p, y in zip(pred, delta[1:])]

    assert overlaps(held_w, observed_w) and all(accepted(held_v))
    assert not any(accepted(logarithmic)) and not any(accepted(linear))
    return dict(
        energyError=ERR,
        boundWork=[w1, w2, observed_w],
        heldWorkPrediction=held_w,
        h=h,
        kineticMass=m,
        potentialCoefficient=coeff,
        siteDifferences=delta,
        stencilKinetic=kinetic,
        stencilAttraction=attraction,
        heldPotentialPredictions=held_v,
        logShapeMatches=accepted(logarithmic),
        linearShapeMatches=accepted(linear),
    )


def read_all(record):
    out = []
    for arm in record["arms"]:
        results = [decode(arm["books"][name]) for name in ("Ada", "Bea")]
        assert results[0] == results[1]
        local = estimate(arm["settings"], results[1])
        data = b"".join(w.to_bytes(3, "big", signed=True) for w in results[1])
        out.append(
            dict(
                label=arm["label"],
                level=arm["level"],
                adcSHA256=hashlib.sha256(data).hexdigest(),
                AdaFinal=arm["books"]["Ada"]["finalCredit"],
                BeaFinal=arm["books"]["Bea"]["finalCredit"],
                **local,
            )
        )
    return out


if __name__ == "__main__":
    got = read_all(json.loads((HERE / "books.json").read_bytes()))
    assert (
        json.loads(json.dumps(got))
        == json.loads((HERE / "results.json").read_bytes())["readings"]
    )
    print("Both independent notebook decodes reproduce every reported interval.")
