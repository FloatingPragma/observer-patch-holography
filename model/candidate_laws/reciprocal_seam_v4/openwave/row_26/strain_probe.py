"""Endpoint phase work on six holders and a shorter release."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import mechanical_wall as wall, momentum_work as work

OUT = Path(__file__).with_suffix(".json")


def launch(n, pair, phase):
    e = np.eye(n)
    i, j = pair
    return (np.exp(-1j * phase) * e[0] + (1 + 1j) * (e[i] - e[j]) / 2) / np.sqrt(2)


def read_score(z):
    """Common-basis matches, with isolated analyser turns for triple terms."""
    n = len(z)
    x = np.zeros((729, 1), complex)
    x[3 ** np.arange(5, 5 - n, -1), 0] = z

    def matches(seq):
        return (wall.SAME @ wall.terminal(wall.turn(x, seq)))[: n - 1]

    first = matches([])
    active = [i - (i - 1) % 2 for i in range(1, n - 1)]
    after = np.array([matches([j])[2 * i - 1 - j] for i, j in enumerate(active, 1)])
    p = 1 - 2 * first
    q = 2 * (p[0] + p[-1]) + sum(p[active]) + 2 * sum(1 - 2 * after)
    if n == 6:
        assert abs(q - wall.score(x)) < 1e-12
    return dict(matches=first.tolist(), after=after.tolist(), Q=float(q))


def pulse(n, pair):
    rows = [read_score(launch(n, pair, t)) for t in (0, np.pi)]
    return dict(n=n, pair=list(pair), stops=rows, contrast=rows[0]["Q"] - rows[1]["Q"])


def shifts(omega, splitting):
    # Half the high-minus-low energy at each pitch, in work units.
    lo, mid, high = (splitting / np.sin(omega)).tolist()
    return dict(near6=(lo + high) / 2, remote6=(lo - high) / 2, near4=mid)


def read():
    data = json.loads(work.OUT.read_bytes())
    k = np.array(data["pitch"])
    omega = np.arccos((1 + np.cos(k)) / 2)
    s = np.sin(omega)
    t = (s[2] - s[1]) / (s[2] - s[0])
    weight = ((1 - t) * s[2] - t * s[0]) / s[1]
    gap = (t * omega[0] + (1 - t) * omega[2] - omega[1]) / s[1]
    pulses = dict(
        near6=pulse(6, (2, 1)), remote6=pulse(6, (3, 4)), near4=pulse(4, (2, 1))
    )
    original = np.array([(high["Q"] - low["Q"]) / 2 for low, high in data["modes"]])
    predicted = shifts(omega, original)
    assert all(
        abs(predicted[key] - val["contrast"]) < 1e-10 for key, val in pulses.items()
    )
    alt = (
        np.array(data["tests"]["high"]["conditional_energy"])
        - np.array(data["tests"]["low"]["conditional_energy"])
    ) / 2
    cancel = (s[0] * alt[2] - s[2] * alt[0]) / (s[2] - s[0])
    return dict(
        chart=data["chart"],
        momentum_sha256=sha256(work.OUT.read_bytes()).hexdigest(),
        half_gaps=omega.tolist(),
        score_trials=pulses,
        score_from_modes=predicted,
        spectral_hypothesis=dict(
            common_zero=shifts(omega, alt),
            cancel_remote_offset=float(cancel),
            no_remote=shifts(omega, alt + cancel),
            remote_weight=float(weight),
            irreducible_difference=float(gap),
            lower_bound=float(gap / (1 + abs(weight))),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
