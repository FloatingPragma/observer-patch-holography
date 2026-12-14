"""Read the three stationary marker contrasts after B then A at 290 and 481."""

from fractions import Fraction as R
import json
from pathlib import Path

import numpy as np

from . import central_record, fourth_signal, six_radii as s

OUT = Path(__file__).with_suffix(".json")
UNIT = 24576


def pack(x):
    v = UNIT * np.asarray(x)
    assert np.max(abs(v - np.rint(v))) < 1e-9
    return np.rint(v).astype(np.int64).tolist()


def observe(delta, ref, before=1, between=1, sites=(2, 3), last=s.A):
    """Separate colour and sign-product trials. Uniform background is invariant."""
    phase = np.ones(6, complex)
    phase[list(sites)] = before
    step = s.B * phase
    phase[list(sites)] = between
    u = (last * phase) @ step
    x = u @ delta @ u.conj().T
    return np.array([ref + x[2, 2].real, 2 * x[2, 3].real])


def pair_rates(pair):
    (lo, x), (hi, y) = pair
    return np.array([(x - y) / 4, (lo - hi) / 2, -(x + y) / 4])


def solo_rates(hits):
    p, b, c = hits[1:] - hits[0]
    return np.array([-p, -b, p + b - 2 * c])


def cases():
    for name, x in s.launches():
        yield name, x - s.EYE / 6, 1 / 6
    odd = central_record.pulse_table(3)[0]
    even = central_record.pulse_table(2)[0]
    yield "weak_481_bias", fourth_signal.T * (odd - even) / 2, 1 / 3


def trial(delta, ref):
    pair = np.array([observe(delta, ref, before=z) for z in (-1j, 1j)])
    solo = np.array(
        [
            observe(delta, ref, a, b, (2,))[0]
            for a, b in [(1, 1), (-1, 1), (1, 1j), (1j, 1)]
        ]
    )
    rates = pair_rates(pair)
    o, m, i = rates
    assert pack(rates) == pack(solo_rates(solo))
    q = np.array([2 * o, 2 * o + m, o + m + i])
    return dict(
        pair=pack(pair),
        solo=pack(solo),
        rates=pack(rates),
        energy_end_to_centre=pack(q),
        pressure=pack(o),
        flux=0,
        Q_change=pack(2 * q.sum()),
        D=pack(s.RADII * (s.COUNTS[:, :3] @ q) / 2),
        predicted_288_five=pack((-o - 4 * m + i) / 8),
    )


def diagonal_backgrounds():
    # All occupation triples on the full guide. On a random pair the
    # probability of unequal colours is twice the odd rate.
    for a in range(7):
        for b in range(7 - a):
            stock = [a, b, 6 - a - b]
            unequal = 1 - R(sum(k * (k - 1) for k in stock), 30)
            repeat = (1 - unequal / 2 + 3 * R(2, 3)) / 4
            shift = 3 - 4 * repeat - R(1, 3)
            assert shift == unequal / 2 - R(1, 3)
            yield dict(
                occupations=stock,
                repeat=str(repeat),
                per_link_change=str(shift),
                Q_change=str(16 * shift),
                D=[str(k * shift) for k in (27, 198, 624)],
            )


def read():
    return dict(
        chart=s.chart(),
        diagonal_backgrounds=list(diagonal_backgrounds()),
        units_per_one=UNIT,
        pair_order=["minus", "plus"],
        columns=["hit_290", "sign_product_290_481"],
        solo_order=["idle", "pi_before_B", "half_pi_before_A", "half_pi_before_B"],
        trials={name: trial(delta, ref) for name, delta, ref in cases()},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
