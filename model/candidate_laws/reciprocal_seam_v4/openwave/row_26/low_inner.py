"""Certified repeat probabilities before and after an unread mark at 480."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import full_branches as fb


OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
ROW = 2


def read():
    lines = fb.read()
    binary = fb.base.read()
    assert lines["xy"][ROW] == binary["xy"][ROW] == [619802031, 178433188]
    launch = binary["witness"][ROW]
    f, _, _, x, y = fb.base.operators()
    # Complex amplitudes in two integer columns. Printed columns may be large.
    u, v = np.array(launch["v"], dtype=object).T
    real, imag = (a.astype(int).astype(object) for a in (f.real, f.imag))
    x, y = (a.astype(int).astype(object) for a in (x, y))
    norm = u @ u + v @ v
    weight = F(2 * norm, 3 * (u @ x @ u + v @ x @ v))
    assert 0 < weight < 1
    last = np.array([k % 2 for k in range(32) if k.bit_count() == 2])
    trials = {}
    for key, marks in (("low", [1]), ("unread_480", [last == 0, last == 1])):
        odd = [[F(0), F(0)] for _ in range(3)]
        for mask in marks:
            a, b = mask * u, mask * v
            for k in range(3):
                for j, op in enumerate((x, y)):
                    odd[k][j] += weight * F(a @ op @ a + b @ op @ b, 2 * norm * 256**k)
                a, b = real @ a - imag @ b, imag @ a + real @ b
        trials[key] = dict(
            odds=[[round(t * UNIT) for t in pair] for pair in odd],
            repeats=[[round((3 - t) * UNIT / 4) for t in pair] for pair in odd],
        )
    assert odd[0][0] == F(1, 3)
    return dict(
        chart=json.loads(OUT.with_name("contact_clock.json").read_bytes())["chart"],
        sources={
            p.name: sha256(p.read_bytes()).hexdigest() for p in (fb.base.OUT, fb.OUT)
        },
        line=ROW,
        multiplier=launch["z"],
        multiplier_unit=binary["witness_unit"],
        rest_of_mixture="all colour 1",
        weight=round(UNIT * weight),
        observers=[290, 483],
        visits=[[0, 1], [2, 3], [4, 5]],
        unit=UNIT,
        ideal_error_units=3,
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
