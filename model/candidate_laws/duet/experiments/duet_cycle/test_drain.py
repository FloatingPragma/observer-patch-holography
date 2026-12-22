"""Independent accounting and spectral checks on the two cancellations."""

import gzip
import json

import numpy as np
import pytest

from . import available, drain, memory


def test_paired_repairs():
    at_rest = []
    for index in (0, 1):
        for sign in (-1, 1):
            t = drain.Trail(index, sign, np.random.default_rng(77))
            sim = t.s
            assert np.max(abs(sim.hands[:, :4])) < 1e-12
            at_rest.append(
                [
                    sim.readiness_amplitudes(
                        sim.readiness_prices(i, sim.store_levels(i))[0]
                    )[0][4]
                    for i in range(20)
                ]
            )
            total = sim.total()
            assert total - 120 == 18
            assert t.drain() == (12 if index == 0 else 4)
            assert sim.total() == total
            assert np.sum(sim.electric**2) == (3 if index == 0 else 7)
            drain.available.minimum(sim, sign)
            v = sim.directions()
            for n in drain.STOPS + drain.FOLLOWUP:
                prob = memory.flight(v, 0, n)[20:].sum()
                lo, hi = available.bounds(sim.flying, n)
                assert lo <= prob <= hi
    np.testing.assert_array_equal(at_rest, [at_rest[0]] * 4)


def test_frequency_enclosure():
    p = -np.eye(20)
    for i, adj in enumerate(memory.layout()[0]):
        p[i, adj] = 1 / 3
    assert -np.linalg.eigvalsh(p)[-2] == pytest.approx(1 - np.sqrt(5) / 3)
    rng = np.random.default_rng(223)
    for w in range(19):
        for _ in range(5):
            rates = rng.uniform(available.LOW, available.P, 20)
            t = rates * w / 64
            h = rates * np.sqrt(np.sinc(t / np.pi))
            vals, v = np.linalg.eigh(np.diag(np.cos(t)) + h[:, None] * p * h)
            assert 1 - v[:, -1].sum() ** 2 / 20 < 0.002
            assert (
                np.cos(available.P * w / 64) - 1e-13
                <= vals[-1]
                <= np.cos(available.LOW * w / 64) + 1e-13
            )


def test_openings_and_extra_stop():
    first, second, answers = available.report()
    assert first == "8b45a8e0f80b433543d0d6bcd7f069fd679d5256ca72c8a7e937abe7d042a931"
    assert second == "ac65f877d96fda8097fef636bf490e6caf6ddb1041468f34a62018382fd49fad"
    for i, (_, original, final, paid) in enumerate(answers):
        assert original == ([12, 14] if i < 2 else [4])
        assert final == paid == ([12] if i < 2 else [4])
    fresh = json.loads(gzip.decompress(drain.EXTRA.read_bytes()))
    for i, (_, packets) in enumerate(fresh):
        settings = i // 2, 2 * (i % 2) - 1, 36
        assert drain.panel(settings, 1)[1] == packets[:1]
