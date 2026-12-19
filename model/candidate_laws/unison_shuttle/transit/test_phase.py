"""Controls for the signed phase test, plus decisions on the four real surveys."""

from hashlib import sha256
from itertools import product
import json
from math import log

import numpy as np
from scipy.sparse import csr_matrix

from ...unison_loom import connection
from . import phase, surveys


def test_legality_and_optional_stop():
    # Exhaust a two-offer example with oddness chosen from the first winner.
    # The second step may be skipped and the last product is unobserved.
    for lam in phase.LEVEL.ravel():
        expectation, stopped, lower = [], [], []
        for a, b in product([-1, 1], repeat=2):
            q = -3 if a == 1 else 0
            log1 = lam * a * 2 - (lam * 2) ** 2 / 2
            log2 = lam * b * q - (lam * q) ** 2 / 2
            expectation.append(np.exp(log1 + log2))
            u, v = (1 + 15 * np.exp([log1, log2])) / 16
            stopped.append(u * v if a == 1 else u)
            lower.append((u if a == 1 else 1) / 16)
        assert np.mean(expectation) <= 1 + 1e-14
        assert np.mean(stopped) <= 1 + 1e-14
        assert np.all(np.array(lower) <= stopped)


def test_central_turn():
    # Synthetic block matrices only test the algebra of the native drift.
    rng = np.random.default_rng(700)
    for m in (5, 6):
        x = rng.normal(size=(m, 5, 5)) + 1j * rng.normal(size=(m, 5, 5))
        x[:, :3, 3:] = x[:, 3:, :3] = 0
        x -= connection.adj(x)
        sign = rng.choice([-1, 1], m)
        gains = rng.choice([-1, 0, 1], m)

        def traces(f):
            u = connection.drift(x + f[:, None, None] * connection.Y)
            u[sign == -1] = connection.adj(u[sign == -1])
            y = connection.channels(np.linalg.multi_dot(list(u)))
            return y[::2] + 1j * y[1::2]

        np.testing.assert_allclose(
            traces(gains), phase.rotate(traces(gains * 0), sign @ gains), atol=1e-11
        )


def test_prior():
    rng = np.random.default_rng(702)
    f = rng.normal(size=(80, 4))
    c = rng.normal(size=f.shape)
    expected = []
    for t in range(len(c)):
        terms = [c[j] + f[j + 1 : t + 1].sum(0) for j in range(max(0, t - 3), t + 1)]
        expected.append(np.mean(terms, axis=0))
    np.testing.assert_allclose(expected, phase.prior(c, f), atol=1e-12)


def test_sensitivity():
    # A strong planted alternating response tests the reader, never the law.
    n = 3000
    ring = csr_matrix([[1, -1, 0, 0]])
    signs = np.tile([[1], [-1]], (n // 2, 1))
    reference = np.broadcast_to(np.array([3, 2]), (n, 4, 2))
    rotated = phase.rotate(reference, (ring.T @ signs.T).T / 2)
    limit = log(phase.LIMIT)
    assert phase.score(ring, signs, rotated, reference)["log_e"] > limit
    assert phase.score(ring, signs, reference, reference)["log_e"] < limit
    assert phase.score(ring, signs, rotated, reference, remote=True)["log_e"] < limit


def test_phase_decisions():
    report = json.loads((phase.HERE / "phase.json").read_bytes())
    assert report["plan"] == phase.plan()
    assert report["threshold"] == phase.LIMIT == 3200
    assert list(report["histories"]) == list(phase.NAMES)
    for name, (_, pin), counts in zip(
        phase.NAMES,
        surveys.ARCHIVES,
        [(14662, 101065), (3234, 22911), (7199, 50308), (12270, 84034)],
        strict=True,
    ):
        history = report["histories"][name]
        assert (
            history["manifest"]
            == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        )
        assert (history["terminal"], history["odd"]) == counts
        tests = history["tests"]
        assert len(tests) == 8
        for tag, detail in tests.items():
            reject = tag in ("reversed", "all_absent", "all_reversed") or (
                tag == "absent" and name in ("818010", "1020040")
            )
            assert (detail["log_e"] >= log(phase.LIMIT)) == reject
            for parts in detail["scores"]:
                for window in parts:
                    assert window["v"] > 0
