"""Check the charged sign as a measured, positive effect before testing the receipts."""

from math import pi

import numpy as np
import pytest

from model.candidate_laws.duet import candidate as duet
from model.candidate_laws.duet.experiments.duet_paid import meter, release
from . import inverse, read, run


def operators(posts, split):
    v = release.local_slots(posts, split)
    identity = np.eye(100)
    r = np.stack(
        [run.reflect(col.reshape(20, 5), v).ravel() for col in identity], axis=1
    )
    s = np.stack([run.exchange(col.reshape(20, 5)).ravel() for col in identity], axis=1)
    return r, s, s @ r


def test_comparison_for_arbitrary_initial_state_and_nonuniform_rates():
    posts = np.arange(20) % 5
    r, s, u = operators(posts, 4)
    one = np.eye(100)
    # First sign, actual evolution, then the opposite sign at a home or contact.
    for n in (1, 2, 3, 4, 11, 24):
        z = s if n % 2 else r
        power = np.linalg.matrix_power(u, (n + 1) // 2)
        effect = np.zeros_like(u)
        for a in (-1, 1):
            branch = (one - a * z) @ power @ (one + a * r) / 4
            effect += branch.T @ branch
        un = np.linalg.matrix_power(u, n)
        expected = (2 * one - un - un.T) / 4
        np.testing.assert_allclose(effect, expected, rtol=0, atol=2e-13)
        np.testing.assert_allclose(u.T @ effect @ u, effect, rtol=0, atol=2e-13)
    # A clock counting the unprojected occupation cannot measure this effect.
    assert np.ptp(np.linalg.eigvalsh(effect)) > 0.1


def test_alternating_sign_and_infinite_limit():
    for d, s, mode in run.PANELS:
        v = release.local_slots(np.full(20, d), s)
        launch = v * meter.spatial(mode)[:, None]
        table = run.table(v, launch, run.LIMIT)
        n = np.arange(1, run.LIMIT + 1)
        p = read.design(d, s, mode)
        negative = table[1:, 20:].sum(axis=1)
        np.testing.assert_allclose(
            negative, np.sin(n * p["phase"] / 2) ** 2, rtol=0, atol=2e-11
        )
        assert not table[0, 20:].any()
        assert -1e-14 <= p["ideal"] - p["finite"] <= read.TAIL
        assert abs(negative @ (2 / (4 * n * n - 1)) - p["finite"]) < 1e-13
    n = np.arange(1, run.LIMIT + 1)
    x = np.linspace(0, pi, 121)
    tail = pi * np.sin(x / 2) / 4 - (np.sin(np.outer(x, n) / 2) ** 2) @ (
        2 / (4 * n * n - 1)
    )
    assert tail.min() >= -1e-13 and tail.max() <= read.TAIL


def test_price_against_ordinary_upper_face_and_two_real_payments():
    for d in (0, 16):
        for charged in (0, 1):
            held = run.opening(d, 2)
            run.book(held)
            ordinary = run.opening(d, charged)
            f = next(j for j, hs in enumerate(ordinary.face_homes) if 5 in hs)
            hs = ordinary.face_homes[f]
            event = duet.Opportunity("face", f, 0)
            for bit in ("ready", "wait"):
                row, answers = ordinary.compare(
                    event, recorded_choices=[{"answer": bit} for _ in hs]
                )
                assert row["before"] == row["after"]
                actual = answers[hs.index(5)]["probabilities"][0]
                assert abs(actual - run.ready(held, 5, charged)) < 1e-12
            out = bytearray()
            run.close(held, 19, 19, np.random.default_rng(445), out)
            assert read.payments([19], [19], out)[0] == 2
            assert held.flying == 0 and held.reserve2[5] == 8 + d
    with pytest.raises(ValueError):
        read.payments([19], [19], b"\\x03")
    with pytest.raises(ValueError):
        read.payments([5], [5], b"\\x03")


def test_second_probe_at_each_possible_collector():
    for d in (0, 16):
        direct = run.probes(np.full(20, d))
        np.testing.assert_allclose(direct, read.forecast(d), rtol=0, atol=1e-9)
        assert (np.sum(abs(direct[:20] - direct[20]), axis=1) > 1e-4).all()


def test_enclosure_at_likelihood_zeros_and_many_revolutions():
    n = np.array([0, 1, 1, 2, 5, 7, 7, 583, 4096])
    tag = np.array([False, True, False, True, True, False, True, True, False])
    data = inverse.summary(n, tag)
    x = np.linspace(0.001, pi - 0.001, 137)
    r = 0.0001
    bound = inverse.score(data, x, r)
    for t in np.linspace(-1, 1, 17):
        assert np.all(inverse.score(data, x + r * t) <= bound + 1e-10)
    many = np.repeat(n, 200)
    null = inverse.regions(many, np.zeros(len(many), bool))
    assert null[0][0] == 0
    with pytest.raises(ValueError, match="timeout"):
        inverse.summary(n, ~tag)
    assert inverse.subtract([(0, 2)], [(3, 4)]) == []
    assert inverse.ratios([(0, 2)], [(0, 1)]) is None
    with pytest.raises(ValueError, match="calibration"):
        read.instrument([[0] * 32] * 2)
