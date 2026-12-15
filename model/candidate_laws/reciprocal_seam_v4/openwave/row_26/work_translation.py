"""Do two local scores predict the current, return phase, cell pitch and pressure?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import mechanical_wall as wall, pair_ruler as wave

OUT = Path(__file__).with_suffix(".json")
K = (np.pi / 6, np.pi / 4, np.pi / 3)
X = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]], complex)
Y = np.array([[0, -1j, 0], [1j, 0, 0], [0, 0, 0]])


def launch(k, b):
    # Even bonds first, angle per holder. Use a two-component eigenvector
    # only to prepare the wave. Read absolute amplitudes on fresh copies.
    a = np.sin(k)
    h = np.array([[1, a], [a, -1]])
    phi = np.linalg.eigh(h)[1][:, (b + 1) // 2]
    j = np.arange(6)
    return np.exp(1j * k * j) * (phi[0] + (-1) ** j * phi[1]) / np.sqrt(6)


def local(op, j, z):
    col = z.reshape((3,) * 6)
    return np.moveaxis(np.tensordot(op, col, axes=(1, j)), 0, j).ravel()


def records(u):
    initial = np.zeros(729, complex)
    initial[wave.IDS] = u
    after = wall.turn(initial, wall.B)
    later = wall.turn(after, wall.A)

    def odd(z, j):
        return 1 - 2 * (wall.SAME[j] @ wall.terminal(z[:, None]))

    # At B, the site 2 and 3 scores use the isolated middle visit.
    isolated = wall.turn(initial, (2,))
    train = [odd(initial, 2), odd(isolated, 1), odd(isolated, 3)]
    # At A, use the inactive face 23 after each of the two isolated turns.
    check = [odd(wall.turn(after, (j,)), 2) for j in (1, 3)]
    p = [np.linalg.norm(v[wall.WORDS[2] == 1]) ** 2 for v in [after, later]]

    def xy(z):
        return [[np.vdot(z, local(op, j, z)).real for op in (X, Y)] for j in [2, 3]]

    # Unconditional local quadratures on superpositions with the all-1 word.
    def coherent(z):
        v = z.copy()
        v[0] = 1
        return xy(v / np.sqrt(2))

    fringe = [
        [np.vdot(initial, local(X, j, local(op, j + 2, initial))).real for op in (X, Y)]
        for j in [2, 3]
    ]
    return dict(
        odd=train,
        pressure=check,
        occupancy=p,
        launch=coherent(initial),
        returning=coherent(later),
        fringe=fringe,
    )


def infer(odd):
    a, prev, nxt = odd
    left, right = a + 2 * prev, a + 2 * nxt
    q = 3 * (right + left)
    m = 3 * (right - left)
    if q <= 1e-10 or abs(m) >= q:
        raise ValueError("Calibration needs a nonzero time-like reading")
    v = m / q
    d2 = 1 / (1 - v * v)
    re = d2 - q / 2
    return dict(
        q=q,
        m=m,
        velocity=v,
        pressure=m * v,
        step=[re, 1 - d2],
        cell=[3 - 2 * d2, 2 * v * re],
        weight=q / np.sqrt(d2),
    )


def measured(r):
    def complex_column(data):
        return np.array(data) @ np.array([1, 1j])

    def parts(z):
        return [z.real, z.imag]

    v = 3 * np.diff(r["occupancy"])[0]
    p = 6 * (sum(r["pressure"]) - r["odd"][0])
    f = 3 * np.vdot(complex_column(r["launch"]), complex_column(r["returning"]))
    z = 1.5 * complex_column(r["fringe"]).sum()
    return dict(
        velocity=v, pressure=p, step=parts(f), cell=parts(z), weight=2 * abs(1 - f)
    )


def trial(k, b):
    r = records(launch(k, b))
    return dict(
        pitch=k, branch=b, raw=r, prediction=infer(r["odd"]), measured=measured(r)
    )


def report():
    old = wave.OUT.read_bytes()
    trials = [
        trial(direction * k, b) for k in K for b in [1, -1] for direction in [1, -1]
    ]
    # Equal incoherent mixture. Average the per-launch observables, not the
    # amplitudes on runs with unrecorded preparation phase.
    forward, reverse = trials[:2]
    mix = infer(np.mean([a["raw"]["odd"] for a in (forward, reverse)], axis=0))
    return dict(
        chart=json.loads(old)["chart"],
        impulse_sha256=sha256(old).hexdigest(),
        trials=trials,
        mixture=dict(
            prediction=mix,
            mean_pressure=sum(a["measured"]["pressure"] for a in [forward, reverse])
            / 2,
            mean_velocity=sum(a["measured"]["velocity"] for a in [forward, reverse])
            / 2,
            mean_return=np.mean(
                [a["measured"]["step"] for a in [forward, reverse]], axis=0
            ).tolist(),
        ),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
