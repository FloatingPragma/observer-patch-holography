"""Compare the two-time reconstruction to v5 exponentials and explicit monitored branches."""

import json
from itertools import product

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.scale import (
    exact,
    orientation,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.scale import (
    readings as r,
)
from model.candidate_laws.reciprocal_seam_v5.research.holography.mirror.scale import (
    scale as s,
)
from scipy.linalg import expm


def payload(x):
    return json.loads(json.dumps(x))


def test_frozen_protocol():
    r.verify()
    assert r.hashes() == r.read("seal")
    assert r.forecast(r.read("train")) == r.read("forecast")
    for menu, name in ((r.CAL, "train"), (r.HELD, "held")):
        assert np.max(abs(np.array(r.read(name)) / r.SHOTS - r.means(menu))) < float(
            s.EPS
        )


def test_independent_operator():
    """Project into each first result and re-evolve, without the anticommutator identity."""
    expected = np.zeros((300, 9, 9), complex)
    for n in (0, 1, 2):
        sector = r.ins.native(r.ins.FIVE, [4] * n + [0] * (5 - n))
        u = np.eye(len(sector.words))
        for layer in sector.layers:
            u = expm(-1j * sector._generator(layer)) @ u
        powers = [np.linalg.matrix_power(u, k) for k in range(13)]
        ids = [
            (
                3 * i + j,
                sector.words.index(
                    tuple(4 * int(k) for k in (i == 2, i == 1, False, j == 1, j == 2))
                ),
            )
            for i, j in product(range(3), repeat=2)
            if int(i != 0) + int(j != 0) == n
        ]
        order = [x[0] for x in ids]
        starts = [x[1] for x in ids]
        idx = np.ix_(order, order)

        def operator(parameters, words=sector.words):
            W, t, s, sel = parameters
            return W[t][:, s], np.array([bool(w[sel]) for w in words])

        for i, (t, j) in enumerate(r.DATES):
            M, P = operator((powers, t, starts, j))
            expected[i][idx] = M[P].conj().T @ M[P]
        for k, (i, j) in enumerate(r.PAIRS):
            t, a = r.DATES[i]
            end, b = r.DATES[j]
            M, P = operator((powers, t, starts, a))
            Q = np.array([bool(w[b]) for w in sector.words])
            for left, right in [(P, Q), (~P, ~Q)]:
                branch = (powers[end - t][:, left] @ M[left])[right]
                expected[24 + k][idx] += branch.conj().T @ branch
    np.testing.assert_allclose(expected, r.effects(), atol=2e-13, rtol=0)


def test_full_channel_and_windows():
    got = s.run()
    assert payload(got) == r.read("result")
    epochs = orientation.report()
    assert epochs == r.read("orientation")
    for key in ["central", "arms"]:
        assert [v["preparations"] for v in epochs[key]] == [33, 33]
    assert [v["windows"] for v in epochs["arms"]] == [297, 297]


def test_exact_zero_and_rank():
    certificate = exact.certificates()
    assert payload(certificate) == r.read("exact")
    assert [v["row"] for v in certificate["zero_entries"]] == [26, 28]
    for row in certificate["zero_entries"]:
        assert row["pairs"] == [[0, j] for j in range(1, r.N)]
    assert len([col for col in certificate["determinants"] if all(col)]) == 31
    # Direct validation of every rational comparison before modular reduction.
    for (G, d), out in zip(exact.raw(), r.means(r.HELD), strict=True):
        obs = 2 * out - 1
        np.testing.assert_allclose(
            [G[i, j] / (d[i] * d[j]) for i, j in r.PAIRS],
            [obs[k + 24] - obs[i] * obs[j] for k, (i, j) in enumerate(r.PAIRS)],
            rtol=0,
            atol=1e-13,
        )


@pytest.mark.parametrize("w", [1, 2])
def test_opposite_epochs_and_gains(w):
    assert orientation.controls() == r.read("controls")
    for h in (0.07, 0.0, -0.09):
        for offset in [-0.42, 0.115]:
            K = orientation.control(h, offset, 3.6, w)
            gains = np.array([0.45, 0.2, 6.0, 0.8, 2.5, 0.3, 0.4, 0.7])
            K *= np.outer(gains, gains)
            h0, answers = orientation.recover(K, w)
            assert len(answers) == 1
            np.testing.assert_allclose(
                [h0, *answers[0]], [h, offset, 3.6], atol=1e-8, rtol=0
            )
            K[2, 7] *= 1.05
            K[7, 2] = K[2, 7]
            assert not orientation.recover(K, w)[1]
