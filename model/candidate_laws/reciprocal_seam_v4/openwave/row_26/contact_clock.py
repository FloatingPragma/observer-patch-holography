"""A stationary five-holder preparation with flat matching records and a readable phase."""

from hashlib import sha256
from itertools import permutations, combinations
import json
from math import log
from pathlib import Path

import numpy as np

from ..row_27 import wait_loops as w
from . import contact_words as c

OUT = Path(__file__).with_suffix(".json")
WITNESS = OUT.with_name("contact_kernel.json")
INDEX = np.arange(243).reshape((3,) * 5)
REVERSE = INDEX.T.ravel()
EYE = np.eye(243)
DEN = 640


def kernel():
    raw = json.loads(WITNESS.read_bytes())
    op = np.zeros((243, 243), complex)
    for p, real, imag in zip(
        permutations(range(5)), raw["real"], raw["imag"], strict=True
    ):
        op[INDEX.ravel(), INDEX.transpose(np.argsort(p)).ravel()] += complex(real, imag)
    return op


def prepare():
    src = c.m.t.src
    _, layers = src.inputs()
    op = kernel()
    assert np.array_equal(op, op.conj().T) and np.trace(op) == 0
    step = layers[0][REVERSE]
    assert np.array_equal(step @ op, op @ step)
    power = np.linalg.matrix_power(op, 5)
    bound = int((abs(power.real) + abs(power.imag)).sum(axis=1).max())
    assert bound < DEN**5
    state = (EYE + op / DEN) / 243
    high = sum(
        (EYE - src.o.swaps(3)(i, j)) / 2 for i, j in combinations(range(5), 2)
    ) / (10 * 81)
    return state, high, layers, bound


def words(diagonal, leaders=(1, 3)):
    """A origin. Outcome order per pair is both, second only, first only."""
    out = np.zeros((3, 3, 3, 3, 3), dtype=diagonal.dtype)
    for d in np.ndindex((3,) * 5):
        u = (0,) if d[0] == d[1] else (1, 2)
        v = (0,) if d[2] == d[3] else (1, 2)
        for a in u:
            for b in v:
                out[d[leaders[0]], a, d[leaders[1]], b, d[4]] += diagonal[INDEX[d]] / (
                    len(u) * len(v)
                )
    return out


def split(table):
    # Retain both leading colours, the two changes and the waiting colour.
    bulk = np.zeros((3, 2, 3, 2, 3))
    for x, a, y, b, z in np.ndindex(table.shape):
        bulk[x, int(a == 1), y, int(b == 1), z] += table[x, a, y, b, z]
    return bulk


def entropy(a):
    p = a[a > 0]
    return -float(p @ np.log(p))


def read():
    ref, high, layers, bound = prepare()
    raw = words(ref.diagonal().real)
    base = split(raw)
    size = split(np.ones_like(raw))
    target = words(high.diagonal().real)
    assert abs(raw - 1 / 243).max() < 1e-13
    slope = -np.sum((split(target) - base) * np.log(base))
    assert abs(slope - log(2) / 30) < 1e-12
    rows = {}
    for name, rho in {
        "reference": ref,
        "opposite": 2 * EYE / 243 - ref,
        "mixed": EYE / 243,
        "one_in_24": (23 * ref + high) / 24,
        "one_in_7": (6 * ref + high) / 7,
        "odd": high,
    }.items():
        t = words(rho.diagonal().real)
        bulk = split(t)
        rates = w.calibration(rho, layers[0])
        f, h = w.interpolate(rates)
        direct, echo = w.propagate(rho, layers)
        _, pulse = w.propagate(rho, layers, w.ALPHA)
        assert abs(direct[1] - direct[0] - f) < 1e-12
        for data, angle in ((echo, 0), (pulse, w.ALPHA)):
            xy = w.quadratures(rates, data)
            assert abs(complex(*xy) - h * np.exp(1j * angle)) < 1e-12

        rows[name] = dict(
            repeats=w.pack(rates),
            F=w.pack(f),
            H=w.pack(h),
            baseline=w.pack(echo),
            control=w.pack(pulse),
            largest_word_error=w.pack(abs(t - 1 / 243).max()),
            bulk=w.pack(entropy(bulk)),
            conditional=w.pack(entropy(t) - entropy(bulk)),
            completion=w.pack(np.sum(bulk * np.log(size))),
            full=w.pack(entropy(t)),
            reversed_order=w.pack(entropy(words(rho.diagonal().real, (0, 2)))),
        )
    return dict(
        chart=c.m.t.src.shared_relays.preparation(4),
        unit=w.UNIT,
        kernel_sha256=sha256(WITNESS.read_bytes()).hexdigest(),
        fifth_power_bound=bound,
        denominator=DEN,
        entropy_slope=w.pack(slope),
        trials=rows,
        proper_wait=None,
        proper_volume=None,
        area=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
