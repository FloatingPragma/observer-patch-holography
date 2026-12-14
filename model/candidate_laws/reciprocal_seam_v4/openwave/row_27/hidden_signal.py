"""Earliest local phase probe of a stationary five-holder correlation."""

from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from ..row_26 import history_control as h

m = h.live_prompt.echo
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
DEN = 2520 * h.SCALE


def ray(j):
    mask = np.zeros(243)
    mask[m.ROWS[j][0]] = 1
    return mask


def blocks(mat, i):
    ids = m.ROWS[i].ravel()
    return (
        mat[np.ix_(ids, ids)].reshape(3, 81, 3, 81).transpose(0, 2, 1, 3).reshape(9, -1)
    )


def certify(gates):
    """Blindness for any single trace-preserving intervention and one-site read."""
    a, b = gates
    delta = h.hidden(gates)
    total = 0
    for phase, d in enumerate((delta, 4 * a @ delta @ a.conj().T)):
        assert np.array_equal(d, d.round()) and np.max(np.abs(d)) <= 4 * 2520 * 27852
        assert np.array_equal(16 * b @ a @ delta @ a.conj().T @ b.conj().T, 16 * delta)
        for k in range(3):
            assert not m.refs.region(d, k, 3).any()
        terms = [blocks(d, i) for i in range(5)]
        for j in range(5):
            for n in (1, 2):
                effect = m.pull(np.diag(ray(j)) + 0j, [phase, 1 - phase][:n])
                assert (
                    np.array_equal(effect, effect.round()) and np.max(abs(effect)) <= 16
                )
                for i, g in enumerate(terms):
                    q = (g @ blocks(effect, i).conj().T).reshape(9, 3, 3)
                    assert np.array_equal(q, q[:, :1, :1] * np.eye(3))
                    total += 1
    return total


def phase(st, gates):
    """Record both signs separately on 481 and 483 at each age."""
    rows = []
    for sign in [1, -1]:
        pulse = 1 + (sign * 1j - 1) * ray(0)
        y = pulse[:, None] * st * pulse.conj()
        out = []
        for k in range(4):
            op = gates[k % 2]
            y = op @ y @ op.conj().T
            out.append([np.dot(ray(j), np.diag(y)).real for j in (2, 3)])
        rows.append(out)
    return np.rint(UNIT * np.array(rows)).astype(int).tolist()


def exact(gates):
    g = h.hidden(gates)
    x = ray(0)
    diff = 4j * (x[:, None] - x) * g
    readings = []
    for n in range(1, 5):
        row = []
        for j in (2, 3):
            q = m.pull(np.diag(ray(j)) + 0j, [0, 1, 0, 1][:n])
            assert np.max(abs(q)) <= 4**n
            num = np.vdot(q, diff)
            assert num.imag == 0 and num.real == round(num.real)
            row.append(str(F(int(num.real), DEN * 4**n)))
        readings.append(row)
    return readings


def read():
    states, gates = h.distributions()
    return dict(
        source=h.source.digest(h.OUT),
        unit=UNIT,
        order=["minus", "reference", "plus"],
        signs=[1, -1],
        elapsed=[1, 2, 3, 4],
        sender=291,
        receivers=[481, 483],
        blind_checks=certify(gates),
        rates=[phase(t, gates) for t in states],
        plus_minus_contrast=exact(gates),
        measured_delay=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
