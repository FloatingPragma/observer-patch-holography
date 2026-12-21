"""Can any fixed recalibration of a different count match the observed record?"""

import json
from pathlib import Path

import numpy as np
from model.candidate_laws.duet.receipts import same

from . import carrier, frequency, mixture

RECEIPT = Path(__file__).with_suffix(".json")


def polynomial(own, tag, count):
    # Shift the ground coordinate in the opposite direction to the excited pair.
    # A common phase on all three coordinates leaves all answers unchanged.
    # The axial ports preserve ground and its complement. Before the first
    # mixing turn only ground is occupied. After the last, the terminal tag
    # selects one of the two sectors. Factor out these common monomials by
    # the recorded ports, never by testing a floating coefficient for zero.
    axial = (1, carrier.law.ports.OPPOSITE[1])
    mixing = [i for i, (*_, turn) in enumerate(own) if turn and turn[0] not in axial]
    vec = np.eye(3, 1, dtype=complex)
    for i, (h, ready, price, turn) in enumerate(own):
        if ready:
            vec[0] *= carrier.STEP
        else:
            vec[1:] *= carrier.wait(price)
        if mixing and mixing[0] < i <= mixing[-1] and count(h, ready, turn):
            vec = np.pad(vec, ((0, 0), (0, 1)))
            vec[0] = np.roll(vec[0], 1)
        if turn:
            vec = carrier.mix(*turn) @ vec
    return vec[tag].conj()


def collect(data=None):
    if not __debug__:
        raise RuntimeError("Use assertions")
    records, _, sharp, _ = carrier.observations() if data is None else data
    result = dict(upper=mixture.slope_interval(sharp))
    ref = json.loads(Path(__file__).with_name("analysis.json").read_text())[
        "comparisons"
    ]["pooled"]["joint"]
    models = {
        "attempts": lambda h, ready, turn: True,
        "turns": lambda h, ready, turn: turn is not None,
        "home": lambda h, ready, turn: ready and h == 0,
    }
    for name, count in models.items():
        coeffs = []
        for own, tag, *_ in records:
            coeff = polynomial(own, tag, count)
            if len(coeff) > 1:
                coeffs.append(coeff)
        # Disabled equals setting the new count's rate to zero.
        trial = list(frequency.bins(coeffs))
        check = frequency.bound(trial, np.array([0.0]), 0.0)[0][0]
        assert abs(check - (ref[name] - ref["disabled"])) < 1e-7
        result[name] = frequency.invert(coeffs, ref[name])
    return result


def verify(data=None):
    result = collect(data)
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    result = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    print(result)
