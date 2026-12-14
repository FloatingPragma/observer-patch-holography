"""Simultaneous local variations of the six-holder transfer action."""

import json
from pathlib import Path
import numpy as np

from . import six_radii as s

OUT = Path(__file__).with_suffix(".json")


def changes(w, theta, cut=False):
    """Arguments added to the original factors, indexed by pass and site."""
    shifts = {}
    for j in (0, 2, 4):
        x = theta * w[j] + (1 - theta) * w[j + 1]
        y = (1 - theta) * w[j] + theta * w[j + 1]
        shifts[1, j] = shifts[1, j + 1] = x
        shifts[-1, j] = shifts[-1, j + 1] = y
        if j:
            shifts[1, j] += w[j - 1] - w[j + 1]
    if cut:
        shifts[-1, 1] += shifts[-1, 0] - w[2]
        shifts[-1, 0] = w[2]
    return shifts


def open_turns(shifts):
    """Physical turns when either auxiliary end factor is a pure swap."""
    assert (1 + shifts[1, 0]) * shifts[-1, 0] == 0
    seq = []
    for d in (1, -1):
        for j in range(1, 6)[::d]:
            z = (1 + d * (-1) ** j) // 2 + shifts[d, j]
            seq.append((j - 1, z))
    return seq


def endpoint(cut):
    # The same test at two adjacent holders. Keep inactive turns explicit.
    turns = open_turns(changes([-1, -1, 0, 0, 0, 0], 0.5, cut))
    v = s.EYE[0]
    for j, z in turns:
        assert z in (-1, 0, 1)
        v = np.linalg.matrix_power(s.T[j], int(z) % 4) @ v
    return dict(
        turns=[[j, int(z)] for j, z in turns],
        twice_hits=[int(2 * (a.real**2 + a.imag**2)) for a in v],
    )


def scores(start):
    q = [2 * s.P[0]]
    for j in range(1, 5):
        a = j - (j - start) % 2
        q.append(s.P[a] + 2 * s.T[a].conj().T @ s.P[2 * j - 1 - a] @ s.T[a])
    return np.array(q + [2 * s.P[4]])


def curl(theta):
    initial = scores(1)
    later = s.A.conj().T @ scores(0) @ s.A
    x = theta * initial + (1 - theta) * later
    regional = np.einsum("ij,jkl->ikl", s.COUNTS, x)
    a, b = regional[:2]
    return 1j * (a @ b - b @ a)


def read():
    values = {}
    for name, rho in s.launches():
        # Every 12*rho is integer on this family.
        r = np.rint(12 * rho)
        assert np.array_equal(r / 12, rho)
        values[name] = []
        for theta in (0, 0.5, 1):
            value = np.trace(r @ curl(theta)) / 12
            assert value == int(value.real)
            values[name].append(int(value.real))
    return dict(
        chart=s.chart(),
        theta=["0", "1/2", "1"],
        regional_curl=values,
        original=endpoint(False),
        cut=endpoint(True),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
