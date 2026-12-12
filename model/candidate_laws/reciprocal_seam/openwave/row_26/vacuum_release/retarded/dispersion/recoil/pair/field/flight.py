"""A free opening, a wait with the field running, then all contacts again."""

import argparse
import json
from math import gamma

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.release import (
    mesh,
)

from ... import band
from . import aliases

HERE = aliases.HERE


def star():
    c = band.c
    edges = list(c.moves(frozenset(c.star(c.A)))) + [(c.A, w) for w in c.around(c.A)]
    result = []
    for k, (a, b) in enumerate(edges):
        current = swap_term(1, 0).flux if k < 6 else swap_term(5, 1).flux
        u, v = band.point(a) + 1, band.point(b) + 1
        cell, direction = [
            (r // 3, j)
            for j in range(6)
            for r in [u - mesh.V[j - 1]]
            if np.all(r % 3 == 0) and np.array_equal(r + mesh.V[j], v)
        ][0]
        result.append((cell, direction, current, (v - u) @ mesh.B / 3))
    return result


def transfers(radii, steps):
    # Project the unit c2 pilot on the actual nine by six oriented contacts.
    edges = star()
    offsets = np.array([p[0] for p in edges])
    pairs = (
        radii[:, None, None, None] * mesh.U[0]
        + offsets[None, None, :6, :]
        - offsets[None, :, None, :]
    )
    centers, inds = np.unique(pairs.reshape(-1, 2), axis=0, return_inverse=True)
    m = 2 * (steps + abs(centers).max() + 8)
    _, _, (_, y) = mesh.propagate(np.zeros((m, m)), centers, steps, single=True)
    j = np.array([p[1] for p in edges])
    q = np.array([p[2] for p in edges])
    y = y[:, inds.reshape(pairs.shape[:-1]), j[:, None], j[None, :6]]
    return y * (2 * q[:, None] * q[None, :6])


def velocity(angles, d):
    # Right centre, positive along the baseline. Separate the exact zero linear term.
    dist = np.array([p[3] for p in star()[:6]])
    C = np.exp(d - d[0] - 1j * aliases.DELTA[1] * np.arange(len(d)))
    x = angles
    np.testing.assert_allclose(x.sum(axis=-2), 0, atol=1e-14)
    jump = -2 * np.sin(x / 2) ** 2 - 1j * (np.sin(x) - x)
    return np.real(C[:, None, None] * jump.sum(axis=-2)) @ dist / 32


def coefficient(M):
    edges = star()

    def mid(u):
        return ((u[0] + mesh.U[u[1]] / 2) @ mesh.B)[0]

    def axis(u):
        return (mesh.U[u[1]] @ mesh.B)[0]

    geometry = sum(
        v[3][0] * u[2] ** 2 * (axis(u) * axis(v)) ** 2 * (mid(v) - mid(u))
        for u in edges
        for v in edges[:6]
    )
    beta = 7 / 288
    base = gamma(1 / 6) / (6 * beta ** (1 / 6))
    Ip = gamma(1 / 2) / (3 * beta**0.5)
    norm = np.exp(-M) * mesh.K**2 * base * Ip / (16 * np.pi)
    return dict(moment=geometry, coefficient=norm * geometry)


def rounding_factor(tau):
    # Taylor expansion of the cubic oscillatory integral after rotating by -pi/6.
    def term(m):
        return (
            gamma((m + 0.5) / 3)
            * (7 / 288) ** (-(m + 0.5) / 3)
            / 3
            * np.sin(np.pi / 4 + m * np.pi / 2 - (m + 0.5) * np.pi / 6)
        )

    angles = [term(j) for j in range(21)]

    def shifted(start):
        return sum(angles[j + start] * tau**j / gamma(j + 1) for j in range(20))

    return shifted(0) * shifted(1) / (angles[0] * angles[1])


def data():
    radii = np.array(
        [16, 24, 32, 48, 64, 20, 49, 69, 89, 109, 129, 149, 178, 198, 218, 247]
    )
    steps = round(radii.max() / mesh.C)
    x = transfers(radii, steps)
    d = aliases.moments(768, steps + 1)
    v = velocity(x, d)
    front_info = coefficient(d[0].real)
    checks = {}
    readings = {}
    for k, r in enumerate(radii):
        actual = v[:, k, 0]
        front = int(np.ceil(r / mesh.C))
        before = int(r // 2)
        assert not x[:before, k].any()
        if k >= 5:
            n = round(r / mesh.C)
            prediction = front_info["coefficient"] * np.cos(n / 162) / r ** (5 / 3)
            checks[str(r)] = dict(
                n=n,
                measured=actual[n],
                expected=prediction,
                ratio=actual[n] / prediction,
            )
            continue
        readings[str(r)] = {
            str(n): float(actual[n])
            for n in (before - 1, front, front + 6, front + 15, 200, 300, 320)
        }
    return dict(front=front_info, close_to_front=checks, windows=readings)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    records = data()
    if p.parse_args().verify:
        aliases.compare(records, json.loads((HERE / "flight.json").read_text()))
        print("Verified paired movement with the propagating field and all exits.")
    else:
        print(json.dumps(records, indent=2, allow_nan=False))
