"""Audit the joint estimates on the six physical letters, without fitting a frame."""

import json
from hashlib import sha256
from itertools import combinations
from math import log, sqrt

import numpy as np

from . import joint_ray as joint
from .test_untagged import LINKS, path

N = 2**32
HELD = np.array([*range(9), *range(24, 28)])
X, Y, Z = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
PAIRS = list(combinations(range(10), 2))


def local(v, seat):
    # Pauli effects from pair occupations before the detector swaps.
    def rows(j):
        return v[
            [
                PAIRS.index(tuple(sorted((i, j))))
                for i in range(10)
                if i not in (seat, seat + 1)
            ]
        ]

    legs = np.stack([rows(seat), rows(seat + 1)])
    single = legs.reshape(-1, 12)
    both = v[[PAIRS.index((seat, seat + 1))]]
    one = single.conj().T @ single
    two = both.conj().T @ both
    zero = v.conj().T @ v - one - two
    signs = np.einsum("kpi,akl,lpj->aij", legs.conj(), [X, Y, Z], legs)
    return np.array([[(one + s) / 2, (one - s) / 2, two, zero] for s in signs])


def independent_effects():
    src = []
    for route in ("centre", "plus"):
        word = (*joint.probe.radii.BALANCED[route], 0, 2, 4, 6)
        for letter in range(3):
            a, b = np.array(path(letter, word), float)
            src.append((a + 1j * b) / (sqrt(2) * 2**58))
    src = np.array(src).T
    odd = (src[::2] - src[1::2]) / sqrt(2)
    gram = src.conj().T @ src
    active = odd.conj().T @ odd
    np.testing.assert_allclose(active.diagonal(), [1, 1, 0] * 2, atol=1e-14, rtol=0)
    early = np.array(
        [np.kron(gram, a) for a in (X, Y, Z)]
        + [np.kron(active, np.eye(2)), np.kron(2 * active - gram, Y)]
    )
    v = np.zeros((45, 12), complex)
    for r, (i, j) in enumerate(PAIRS):
        if i < 8 <= j:
            v[r, j - 8 :: 2] = src[i]
    turns = []
    for k in (6, 1, 5, 7, 0, 3, 8, 4, 2):
        i, j = (*LINKS, (7, 8), (8, 9))[k]
        s = list(range(10))
        s[i], s[j] = j, i
        turns.append([PAIRS.index(tuple(sorted((s[a], s[b])))) for a, b in PAIRS])
    rows = []
    for _ in range(28):
        for swap in turns:
            v = ((1 - 1j) * v + (1 + 1j) * v[swap]) / 2
        rows.append([local(v, a) for a in (6, 8)])
    return early, np.array(rows)


def test_joint_counts_and_forecast():
    d = json.loads(joint.OUTPUT.read_bytes())
    p = joint.ray.OUTPUT.read_bytes()
    for key in ("manifest", "extract", "homes", "axes", "outcomes"):
        assert d[key] == json.loads(p)[key]
    assert d["preparation"] == sha256(p).hexdigest()
    assert d["seed"] == 202612171513 and d["trials_per_bank"] == N
    assert d["terminal_stops"] == 24 and d["held_stops"] == (HELD + 1).tolist()
    assert d["scores"] == ["X", "Y", "Z", "active", "activity_times_Y"]
    early, rows = independent_effects()
    target = np.vstack([early, rows[HELD, 1].reshape(-1, 12, 12)])
    weights = joint.prediction()[0]
    flat = weights.reshape(len(target), -1)
    difference = (flat @ rows[:24, 0].reshape(-1, 144)).reshape(-1, 12, 12) - target
    # The six-column frame is redundant. Bound the physical operator residual
    # using its least nonzero squared singular value.
    eig = np.linalg.eigvalsh(rows[0, 0, 0].sum(axis=0))
    assert abs(eig[:2]).max() < 1e-13 and eig[2] > 0.01
    assert max(np.linalg.norm(difference, axis=(1, 2))) < eig[2] * 1e-10
    # Multinomial range per single question. One extra independent Bernoulli
    # per HY target. Allocate the union over 5*(161+156) comparisons.
    width = (weights.max(axis=-1) - weights.min(axis=-1)) ** 2
    cost = width.sum(axis=(1, 2))
    factor = log(4 * 5 * len(cost) / 1e-6) / (2 * N)
    margin = np.sqrt(factor * cost) + 1e-10
    limits = np.sqrt(factor * (cost[5:] + 1)) + 1e-10
    for bank, (name, sign, corr) in zip(
        d["banks"],
        [
            ("load+", 1, 0),
            ("load-", -1, 0),
            ("agree", 0, 1),
            ("independent", 0, 0),
            ("opposed", 0, -1),
        ],
        strict=True,
    ):
        assert bank["programme"] == name
        a = 0.5 + sign / 16
        dist = np.diag([a / 4, a / 4, (1 - a) / 2] * 2)
        density = np.kron(dist, (np.eye(2) + sign * (X + Y + Z) / 3) / 2)
        density += corr * np.kron(dist @ np.diag([1, 1, -1] * 2), Y) / 2
        truth = np.einsum("hij,ji->h", target, density).real
        np.testing.assert_allclose(
            truth[:5],
            [sign / 3] * 3 + [a, 1 / 24 if sign else corr],
            atol=1e-14,
            rtol=0,
        )
        ut, hy = (np.array(bank[k]) for k in ("u_t", "h_y"))
        for counts in (ut, hy):
            assert (
                counts.dtype.kind == "i"
                and (counts >= 0).all()
                and (counts.sum(axis=-1) == N).all()
            )
        measured = np.einsum("...ij,ji->...", rows[:24, 0], density).real
        assert abs(ut / N - measured).max() < 6e-5
        assert abs(hy.ravel() / N - truth[5:]).max() < 6e-5
        predicted = flat @ (ut.ravel() / N)
        scores, forecast, terms = joint.forecast(ut)
        np.testing.assert_allclose(
            np.r_[scores, forecast.ravel()], predicted, rtol=0, atol=3e-11
        )
        np.testing.assert_allclose(terms * N, cost, atol=1e-12, rtol=1e-13)
        assert (abs(predicted - truth) < margin).all()
        # The signed joint score is E[(2A-1)Y], not E[AY].
        _, y, _, a_hat, joint_y = predicted[:5]
        twice_cov = joint_y - (2 * a_hat - 1) * y
        uncertainty = (
            margin[4]
            + abs(2 * a_hat - 1) * margin[1]
            + 2 * margin[3] * (abs(y) + margin[1])
        )
        assert abs(twice_cov - corr) < uncertainty
        if corr:
            assert corr * twice_cov - uncertainty > 0.999
        error = abs(predicted[5:] - hy.ravel() / N)
        assert (error < limits).all()
        np.testing.assert_allclose(
            [
                *bank["estimates"],
                *bank["half_width"],
                bank["maximum_error"],
                bank["maximum_allowance"],
            ],
            [*predicted[:5], *margin[:5], error.max(), limits.max()],
            rtol=0,
            atol=3e-11,
        )


def test_two_visits_and_one_occupation():
    """Simpler held discriminator for the balanced family alone. No inversion."""
    from ..row_27.test_material_rate import ORDER, turns

    # Integer columns: mix the six letters with weights (1,1,2)/8 per route.
    # Tensor the correlated (H + i*c*activity_sign*Y)/sqrt(2) preparation.
    # The denominator after the delivered letter and pilot is 2**59.
    occupied = np.array(
        [[int(i in pair) for pair in PAIRS] for i in (6, 7)], dtype=object
    )
    for corr in (1, -1):
        x, y = np.zeros((2, 45, 6), dtype=object)
        for col in range(6):
            seq = joint.probe.radii.BALANCED[("centre", "plus")[col // 3]]
            a, b = path(col % 3, (*seq, 0, 2, 4, 6))
            s = corr * (-1 if col % 3 == 2 else 1)
            for i in range(8):
                j, k = PAIRS.index((i, 8)), PAIRS.index((i, 9))
                x[j, col], y[j, col] = a[i], b[i]
                x[k, col], y[k, col] = -s * b[i], s * a[i]
        for n, expected in enumerate(([16, 36], [26, 51 + corr]), 1):
            x, y = turns(x, y, ORDER)
            numer = occupied @ (x * x + y * y) @ [1, 1, 2, 1, 1, 2]
            assert list(numer * 128) == [z * 8 * 4 ** (59 + 9 * n) for z in expected]
    d = json.loads(joint.OUTPUT.read_bytes())
    for bank, c in zip(d["banks"][2:], (1, 0, -1), strict=True):
        z = np.array(bank["u_t"])[:2, 2]
        single = (z[:, :2] + z[:, 2, None]) / N
        np.testing.assert_allclose(
            single, np.array([[16, 36], [26, 51 + c]]) / 128, atol=6e-5, rtol=0
        )
