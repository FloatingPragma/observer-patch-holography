"""Compare overlap volumes with shared action on three consecutive triples."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ... import source
from . import lens_ruler, single_history as h

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12


def pair_readings(trial):
    # Test equal colours in a common basis, retaining all outcomes.
    # On the invariant preparation this reads half of the even probability.
    words = np.indices((3,) * 5).reshape((5, 243))
    pairs = ((0, 1), (1, 2), (2, 3), (3, 4), (1, 3))
    result = []
    for i, j in pairs:
        same = words[i] == words[j]
        same_rate = trial.diagonal().real[same].sum()
        # Separate terminal swap question.
        perm = h.family.o.swaps(3)(i, j)
        odd = (1 - np.trace(perm @ trial).real) / 2
        assert abs(1 - 2 * same_rate - odd) < 1e-13
        result.append([round(same_rate * UNIT), round(odd * UNIT)])
    return result


def read():
    states, _ = h.family.inputs()
    data = json.loads(h.OUT.read_bytes())
    rates = [
        pair_readings(states[key])
        for key in ("reference", "uniform", "second_harmonic")
    ]
    obs = data["trials"]
    c, _ = h.decode(h.moments(19))
    active = []
    for j, key in enumerate(("reference", "uniform")):
        rs = [F(x, h.SCALE) for x in obs[key]["returns"]]
        x = sum(F(w) * rs[i] for i, w in zip(h.QUIET, c, strict=True))
        y = 3 - 4 * rs[1]
        active.append((x, y))
        for v, row in zip((x, y, y, x), rates[j][:4], strict=True):
            assert abs(v - F(row[1], UNIT)) < F(1, 10**10)
    # Per recorded rate, add one unit in the final place for encoding.
    err = F(".000100000001")
    x, y = [v - u for u, v in zip(*active, strict=True)]
    xl, xh = x - 2 * F("4.04") * err, x + 2 * F("4.04") * err
    yl, yh = y - 8 * err, y + 8 * err
    assert min(xl, yl) > F(".083")
    assert max(xh - yl, yh - xl) < F(".00162")
    assert F(".495") < yl / (yl + xh) < yh / (yh + xl) < F(".505")
    # Separate sign resolution. No stationarity inference from 481 here.
    long, short = [F(rates[1][k][1] - rates[0][k][1], UNIT) for k in (-1, 0)]
    d = 2 * F(".000010000001")
    low, high = (long - d) / (2 * (short + d)), (long + d) / (2 * (short - d))
    assert F(".1633") < low < high < F(".1638")
    return dict(
        inputs={f.name: source.digest(f) for f in [h.OUT, lens_ruler.OUT]},
        holders=data["chart"]["holders"],
        trials=["reference", "uniform", "second_harmonic"],
        unit=UNIT,
        columns=["same", "odd"],
        pairs=["12", "23", "34", "45", "24"],
        rates=rates,
        inner_share=[round(float(t), 9) for t in (yl / (yl + xh), yh / (yh + xl))],
        required_outer_intersection_over=".056",
        required_middle_only_over=".046",
        long_pair_candidate=[
            round(float(t), 9) for t in (low, long / (2 * short), high)
        ],
        measured_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
