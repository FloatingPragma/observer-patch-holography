"""A marked comparison, a remote phase test and three letter prices."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np

from ..row_26 import letter_cost as delivery

s = delivery.six
OUT = Path(__file__).with_suffix(".json")
REFERENCE = -s.EYE[::-1]


def mark(rho, sites):
    out = rho.copy()
    for j in sites:
        different = s.EYE[j, :, None] != s.EYE[j, None, :]
        out[different] = 0
    return out


def hits(x, phase):
    v = np.ones(6, complex)
    v[2] = np.exp(1j * phase)
    r = v[:, None] * x * v.conj()
    answers = [r.diagonal().real]
    for h in [s.A, s.B, s.A, s.B]:
        r = h @ r @ h.conj().T
        answers.append(r.diagonal().real)
    return np.array(answers)


def read():
    chart = s.chart()
    meters = delivery.word.effects()[1]
    price = [delivery.native(chart, k)[3]["Q"] for k in range(1, 5)]
    assert price == [3] * 4
    records = []
    for flags in product([0, 1], repeat=3):
        sites = [k for k, v in enumerate(flags, 3) if v]
        # Coefficients per t/6 on the six marker words.
        x = mark(REFERENCE, sites) - REFERENCE
        q = s.scores(x)[0]
        silent = hits(x, 0)
        pulse = hits(x, np.pi / 6) - hits(x, -np.pi / 6)
        letters = np.zeros(3)
        for (k, start), slots in delivery.tickets().items():
            delta = delivery.joint(x, k, start, meters)
            cost = price[delivery.site_of_sender(k) - 1]
            letters += (
                float(cost)
                * slots
                * delta[..., [0, 2]].sum(axis=(-2, -1)).mean()
                / delivery.N
            )
        assert not silent[:4].any()
        assert abs(q.sum() + 4 * pulse[3, 1]) < 1e-13
        row = dict(
            marked=[s.PATH[j] for j in sites],
            Q=delivery.ratio(q.sum()),
            signed_291_at_three=delivery.ratio(pulse[3, 1]),
            passive_288_at_four=delivery.ratio(silent[4, 0]),
            letters=list(map(delivery.ratio, letters)),
        )
        for j, value in enumerate(row["letters"], 1):
            assert value == -3 * F(4 * j * j - 1, 1600 * j) * row["Q"]
        records.append(row)
    return dict(chart=chart, units="marked minus unmarked per t/6", records=records)


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, default=str))
