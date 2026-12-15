"""Independent marker launches, label velocity and the stationary control."""

import json
import numpy as np
from scipy.linalg import eigh

from . import signal_speed as s

EYE = np.eye(6)
ADDRESS = np.arange(6)
# Site basis |j>, preserving the sign convention of the actual release.
SWAP = [EYE.copy() for _ in range(5)]
for k, h in enumerate(SWAP):
    h[[k, k + 1]] = h[[k + 1, k]]
TURN = [(EYE + 1j * h) / (1 + 1j) for h in SWAP]
ODD = [(EYE - h) / 2 for h in SWAP]


def direct(first):
    """Pull every detector back on one marker through the four free visits."""
    u = EYE
    for t in range(5):
        k = (first + t) % 2
        q = [2 * ODD[0]]
        for j in range(1, 5):
            a = j if j % 2 == k else j - 1
            other = j - 1 if a == j else j
            q.append(ODD[a] + 2 * TURN[a].conj().T @ ODD[other] @ TURN[a])
        q.append(2 * ODD[4])
        yield u.conj().T @ np.stack(q) @ u, u
        for edge in range(k, 5, 2):
            u = TURN[edge] @ u


def test_realized_speeds_and_marked_letter():
    receipt = json.loads(s.OUT.read_bytes())
    assert receipt == s.report()
    for first, key in enumerate(("B", "A")):
        launch, *later = direct(first)
        ref = launch[0]
        assert np.max(abs(ref @ np.ones(6))) == 0
        mark = later[0][1]
        jump = mark.conj().T @ np.diag(ADDRESS) @ mark - np.diag(ADDRESS)
        assert abs(np.linalg.norm(jump, 2) - 1 / np.sqrt(2)) < 1e-14
        for n, (final, _) in enumerate(later, 1):
            np.testing.assert_allclose(final.sum(0), ref.sum(0), atol=1e-14, rtol=0)
            delta = np.einsum("i,ijk->jk", ADDRESS, final - ref)
            # A score-null uniform component is immaterial.
            _, vec = eigh(delta[:-1, :-1], ref.sum(0)[:-1, :-1])
            v = np.r_[vec[:, -1], 0]
            v /= np.linalg.norm(v)
            bound = receipt["floor_in_billionths"][key][n - 1] / 1e9
            for direction, x in [(1, v), (-1, v[::-1])]:
                a = (x.conj() @ ref @ x).real
                b = (x.conj() @ final @ x).real
                rate = direction * ((b - a) @ ADDRESS) / (n * a.sum())
                assert bound < rate < bound + 1e-9


def test_difference_vs_full_and_stationary_readings():
    # Five pre-visit readings on the two launches.
    effects = np.stack([q for q, _ in direct(0)])
    pos, neg = s.pulse(1), s.pulse(-1)
    for arm, result in [(1, pos), (-1, neg)]:
        x = s.bend.launch(arm)
        np.testing.assert_allclose(x.conj() @ effects @ x, result, atol=1e-14, rtol=0)
        assert np.array_equal(s.bend.reading(s.bend.raw(arm))[1], result[:4])
    assert np.array_equal(pos - neg, EYE[1:] / 2)
    assert np.array_equal(
        np.minimum(pos, neg).min(0), np.array([0, 2, 1, 1, 2, 2]) / 16
    )
    for data, total, speed in [(pos, 9 / 4, 17 / 36), (neg, 7 / 4, 9 / 28)]:
        assert np.all(data.sum(1) == total)
        assert ((data[-1] - data[0]) @ ADDRESS) / (4 * total) == speed

    # Both preparations positive, one actually stationary. A new pair of trials.
    x, y = s.bend.launch(1), s.bend.launch(-1)
    reference = EYE / 6
    other = reference + (np.outer(x, x.conj()) - np.outer(y, y.conj())) / 6
    assert min(np.linalg.eigvalsh(other)) > -1e-15
    controls = np.stack(
        [np.einsum("tjab,ba->tj", effects, rho).real for rho in (reference, other)]
    )
    a, b = controls
    np.testing.assert_allclose(
        a, np.tile(np.array([2, 3, 3, 3, 3, 2]) / 6, (5, 1)), atol=1e-14, rtol=0
    )
    np.testing.assert_allclose(b - a, EYE[1:] / 12, atol=1e-14, rtol=0)
    np.testing.assert_allclose(b.sum(1), 11 / 4, atol=1e-14, rtol=0)
    assert abs((b[-1] - b[0]) @ ADDRESS / (4 * b[0].sum()) - 1 / 33) < 1e-14
