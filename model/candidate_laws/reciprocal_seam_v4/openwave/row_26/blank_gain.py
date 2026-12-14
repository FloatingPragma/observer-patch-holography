"""A second detector calibration using independent colours on the five holders."""

from hashlib import sha256
import json
from math import exp, log, pi
from pathlib import Path

import numpy as np

from . import contact_clock as c
from . import low_inner, stationary_pair

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
LOW, HIGH = 354, 1158
D = 640


def positive(a):
    """Fraction-free leading minors of a real symmetric integer matrix."""
    assert np.array_equal(a, a.T)
    previous = 1
    while len(a):
        pivot = a[0, 0]
        assert type(pivot) is int and pivot > 0
        numer = pivot * a[1:, 1:] - np.outer(a[1:, 0], a[0, 1:])
        a, rem = numer // previous, numer % previous
        assert not rem.any()
        previous = pivot


def enclosure():
    # Lift each conserved inventory separately to a real block. The JSON
    # coefficients are Gaussian integers with exact sums below 2^53.
    raw = json.loads(c.WITNESS.read_bytes())
    for key in ("real", "imag"):
        assert len(raw[key]) == 120 and all(
            type(x) is int and abs(x) <= 100 for x in raw[key]
        )
    matrix = c.kernel()
    words = np.indices((3,) * 5).reshape(5, -1)
    labels = np.array([1, 3, 9, 27, 81]) @ np.sort(words, axis=0)
    assert not matrix[labels[:, None] != labels].any()
    x, y = (part.astype(np.int64) for part in (matrix.real, matrix.imag))
    assert np.array_equal(matrix, x + 1j * y)
    for label in np.unique(labels):
        ids = np.flatnonzero(labels == label)
        a, b = (v[np.ix_(ids, ids)].astype(object) for v in (x, y))
        block = np.block([[a, -b], [b, a]])
        eye = np.eye(len(block), dtype=object)
        positive(block + (D - LOW) * eye)
        positive((HIGH - D) * eye - block)
    return int((x * x + y * y).sum())


def read():
    lines = json.loads(low_inner.OUT.read_bytes())
    high = json.loads(stationary_pair.OUT.read_bytes())
    assert high["chart"] == lines["chart"] and c.DEN == D
    scale = 17 * pi**2 / 12
    inner = lines["trials"]["low"]["odds"][0][1] / lines["unit"]
    coherent = high["trials"]["coherent"]["odd"][3] / high["unit"]
    assert abs(coherent - 2 / 3) < 1e-10
    loss = scale * (1 / 3 - inner)
    rise = scale / 3
    spread = log(HIGH / LOW)
    contrast = loss + rise
    needed = contrast - spread
    trace2 = enclosure()
    correction = trace2 / (243 * D**2) * (1 / 2 + (D - LOW) / (6 * LOW))
    chance = scale / log(2) - 20
    assert 0 < chance < 1

    def pack(x):
        return round(x * UNIT)

    return dict(
        chart=lines["chart"],
        inputs={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (c.WITNESS, low_inner.OUT, stationary_pair.OUT)
        },
        unit=UNIT,
        reference_ratio=[LOW, HIGH, D],
        trace2=trace2,
        at_unit_speed=dict(
            loss=pack(loss),
            rise=pack(rise),
            contrast=pack(contrast),
            blank_contrast_floor=pack(needed),
            blank_ratio_floor=pack(exp(needed)),
        ),
        uniform_blank=dict(
            log_range=pack(spread),
            KL_ceiling=pack(correction),
            speed_ceiling=pack((log(D / LOW) + correction) / rise),
        ),
        synthetic=dict(
            chance_20_bits=pack(chance),
            blank_even=pack(2 / 3),
            blank_odd_word=[pack(1 / (3 * 2**n)) for n in (19, 20)],
            supplied_nats_per_odd=pack((19 + chance) * log(2)),
        ),
        proper_speed=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
