"""A finite conservation argument and the signed field profiles it requires."""

from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import prod

import numpy as np
import sympy as sp

from . import null_beam as beam

Q = sp.Rational
LAST = (Q(-2, 3), Q(2, 3), Q(1, 3))
AXES = [(i, j) for i in range(4) for j in range(i, 4)]
STEP = 1 / 32


def directions():
    axes = [tuple(s * int(i == k) for i in range(3)) for k in range(3) for s in (1, -1)]
    pairs = [
        tuple(Q(3, 5) * int(i == k) + Q(4, 5) * int(i == j) for i in range(3))
        for k, j in combinations(range(3), 2)
    ]
    return axes + pairs + [LAST]


def gradients(n):
    # a_mu k^mu = 0, k = (1,n).
    return [(-n[i], *[int(i == j) for j in range(3)]) for i in range(3)]


def columns():
    return sp.Matrix(
        [[(1, *n)[i] * (1, *n)[j] for i, j in AXES] for n in directions()]
    ).T


def multipliers():
    # With the first nine independent dyads, any diagonal action on them
    # is allowed. A tenth with every component nonzero forces equal gains.
    c = columns()
    weights = c[:, :9].gauss_jordan_solve(c[:, 9])[0]
    if not all(weights):
        raise ArithmeticError("choose a direction outside every coordinate plane")
    return weights


def sky():
    rays = beam.h.sky()[0]
    return [tuple(Q(round(5 * x), 5) for x in ray) for ray in rays] + [LAST]


def coefficients(rays, d):
    # Each angular sample gives one homogeneous polynomial (T-n.r)^d.
    # Matching the symmetric tensors matches all polynomial coefficients.
    slots = list(combinations_with_replacement(range(4), d))

    def power(a):
        return [prod(a[i] for i in slot) for slot in slots]

    matrix = sp.Matrix([power((1, *[-x for x in ray])) for ray in rays]).T
    return slots, matrix


def fields():
    # Columns in the order 1,l,l²,w,w*l,w*l² for each of the 30 settings.
    rays = sky()
    result = []
    for d in range(4):
        slots, m = coefficients(rays, d)
        basis = list(m.rref()[1])
        b = m[:, basis]
        rows = list(b.T.rref()[1])
        inv = b[rows, :].inv()
        dst = []
        for ray in directions():
            k = (1, *[-x for x in ray])
            for a in gradients(ray):
                pure = [prod(k[i] for i in slot) for slot in slots]
                mixed = (
                    [
                        sum(
                            Q(1, d)
                            * a[i]
                            * prod(k[j] for v, j in enumerate(slot) if v != u)
                            for u, i in enumerate(slot)
                        )
                        for slot in slots
                    ]
                    if d
                    else []
                )
                if d <= 2:
                    dst.append(pure)
                if d >= 1:
                    dst.append(mixed)
        target = sp.Matrix(dst).T
        weights = inv * target[rows, :]
        if b * weights != target:
            raise ValueError("angular preparation cannot produce the target")
        result.append((basis, np.asarray(weights, dtype=float)))
    return result


def angular_taps(points, n, contact, degree):
    rays = np.array(sky(), dtype=float)
    u = points[:, 0, None] - points[:, 1:] @ rays.T
    loc = np.floor(n * u)
    t = n * u - loc
    w = np.stack(
        [
            -t * (t - 1) * (t - 2) / 6,
            (t + 1) * (t - 1) * (t - 2) / 2,
            -(t + 1) * t * (t - 2) / 2,
            (t + 1) * t * (t - 1) / 6,
        ],
        axis=-1,
    )
    offsets = np.arange(-4, 5)
    z = (loc[:, :, None, None] + np.arange(-1, 3)[:, None] + offsets) / n
    if abs(z).max() > 1 / 4:
        raise ValueError("outside plateau")
    taps = -np.sign(offsets) * contact[abs(offsets)] * n / 2
    primitive = z ** (degree + 1) / (degree + 1)
    if degree == 2:
        primitive -= z / (3 * n * n)
    if degree == 3:
        primitive -= z * z / (2 * n * n)
    return np.sum((primitive @ taps) * w, axis=-1)


def signed(points, n, contact, mix):
    f = []
    for d, (basis, weights) in enumerate(mix):
        raw = angular_taps(points, n, contact, d)[:, basis] @ weights
        f.append(raw.reshape(len(points), 30, -1))
    one, lin, w, ll, wl, wll = np.concatenate(f, axis=2).transpose(2, 0, 1)
    base = np.stack([lin, (one - ll) / 2, (one + ll) / 2], axis=-1)
    tilt = np.stack([wl, (w - wll) / 2, (w + wll) / 2], axis=-1)
    return np.concatenate([(base + tilt) / 2, (base - tilt) / 2], axis=-1)


def probes(n, contact, mix):
    # Measure all ten independent contractions at eight displaced centres.
    e = np.eye(4)
    probes = np.array([e[i] if i == j else e[i] + e[j] for i, j in AXES])
    points = [
        STEP * (s * axis + t * u)
        for axis in e
        for s in (-1, 1)
        for u in probes
        for t in (-1, 1)
    ]
    wave = signed(np.array(points), n, contact, mix).reshape(4, 2, 10, 2, 30, 6)
    signs = np.r_[beam.SIGN, -beam.SIGN]
    kernel = np.prod(wave, axis=3) @ signs
    gradient = -(kernel[:, 1] - kernel[:, 0]) / (4 * STEP**3)
    decomp = np.array(
        [[u[i] * u[j] * (1 if i == j else 2) for i, j in AXES] for u in probes]
    )
    measured = np.linalg.inv(decomp) @ gradient
    truth = []
    for ray in directions():
        covector = np.array([1, *[-x for x in ray]], float)
        for a in gradients(ray):
            truth.append(
                np.outer(
                    np.array(a, float), [covector[i] * covector[j] for i, j in AXES]
                )
            )
    diagonal = wave**2 @ signs
    return {
        "mesh": n,
        "max_diagonal": float(abs(diagonal).max()),
        "max_derivative_error": float(abs(measured - np.stack(truth, axis=2)).max()),
        "largest_measured_component": float(abs(measured).max()),
    }


def report():
    raw = beam.OUT.read_bytes()
    src = json.loads(raw)
    if (
        src["manifest_sha256"]
        != sha256(beam.h.t.pair.MANIFEST.read_bytes()).hexdigest()
    ):
        raise ValueError("beam calibration release changed")
    mix = fields()
    contact = 2 * beam.GUIDE.ordered(beam.GUIDE.tapes(beam.HORIZON)).imag
    angular = coefficients(sky(), 3)[1]
    return {
        "scope": "Signed source derivatives on prepared v4 guides. The local response law and physical geometry are hypotheses.",
        "source_sha256": sha256(raw).hexdigest(),
        "group": src["group"],
        "manifest_sha256": src["manifest_sha256"],
        "directions": [list(map(str, ray)) for ray in directions()],
        "independent": columns()[:, :9].rank(),
        "last_in_first_nine": list(map(str, multipliers())),
        "cubic_rank_before": angular[:, :-1].rank(),
        "cubic_rank_after": angular.rank(),
        "signed_preparations": 30,
        "observations": [probes(j, contact, mix) for j in (512, 1024)],
        "frozen_turn": probes(512, 0 * contact, mix),
        "coupling": None,
        "area": None,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
