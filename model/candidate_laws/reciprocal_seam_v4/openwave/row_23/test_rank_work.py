"""Check the detector work, a full-generator commutator and a later free visit."""

from hashlib import sha256
import json

import numpy as np

from . import rank_work as r

DATA = json.loads(r.OUT.read_bytes())
G = np.pi / 4


def test_replay_and_conservation():
    runs = r.read()
    assert (
        runs["source_sha256"]
        == DATA["source_sha256"]
        == sha256(r.p.OUT.read_bytes()).hexdigest()
    )
    assert runs["manifest_sha256"] == DATA["manifest_sha256"]
    np.testing.assert_allclose(runs["blanks"], DATA["blanks"], atol=1e-12, rtol=0)
    for q, v in zip(runs["cases"], DATA["cases"], strict=True):
        assert q["pitches"] == v["pitches"]
        np.testing.assert_allclose(q["readings"], v["readings"], rtol=0, atol=1e-12)
    s, pairs, _ = r.p.guide(r.p.c.waves.wiring(False), 0)
    H = np.kron(s._generator(s.layers[1]), np.eye(2)) + np.kron(
        np.eye(66), r.detector(0).hamiltonian
    )
    for reflect in (True, False):
        v = r.pulse(s, pairs, reflect)
        assert np.array_equal(v[v], np.arange(132))
        miss = H[v][:, v] - H
        assert abs(abs(miss).max() - (0 if reflect else 1 / 6)) < 1e-12


def test_resonance_and_resolution():
    for (p, u, v), cut, expected in zip(
        DATA["blanks"], (0, 1, -2), (3 / 36, 5 / 36, -1 / 36), strict=True
    ):
        d = G * (1 - 2 * u) / p
        assert abs(d - expected) < 1e-13
        gap = np.arccos(v / (2 * p) - 1)
        assert abs(gap - np.hypot(2 * G, d)) < 1e-12
        assert (
            abs(gap - np.ptp(np.linalg.eigvalsh(r.detector(cut).hamiltonian))) < 1e-12
        )
    # Worst-case errors on chi/g before and after the matched pulse.
    e = 1e-6
    lam_error = (2 + 0.107) * e / (0.499 - e)
    assert (lam_error + (0.107 + 2 + 4 + 2 * 0.012) * e) / (1.25 - 2 * e) < 9e-6
    assert (4 + 2 * 0.015) * e / (2.58 - 2 * e) < 1.6e-6


def test_held_changes_and_mismatch():
    b, u, _ = DATA["blanks"][0]
    lam = (2 * u - 1) / b
    blind = []
    gains = []
    for q in DATA["cases"]:
        start, matched, free, altered, wrong, next_wrong, drift_wrong = np.array(
            q["readings"]
        )
        gains.append((free[0] - matched[0]) / (next_wrong[0] - wrong[0]))
        for j, (after, nxt, drift) in enumerate(
            [(matched, free, altered), (wrong, next_wrong, drift_wrong)]
        ):
            c, x, p, w = after
            work = G * (lam * p + 1 - 2 * w)
            chi = (work - 2 * G * (x - start[1])) / (c - start[0])
            if j:
                blind.append(chi)
                assert abs(work - 2 * G * (x - start[1]) - (c - start[0]) / 108) > 0.034
            else:
                assert abs(chi - 1 / 108) < 1e-12 and -0.114 < work < -0.078
                assert abs(c - start[0]) > 1.25 and nxt[0] - c > 2.58
                # No input from the last step or the companion's whereabouts.
                assert abs(nxt[0] - c - 18 * b * x) < 1e-12
                assert abs(nxt[1] - 2 * x * u) < 1e-12
                assert abs(drift[1] - 2 * x * u) > 0.0037
            for outcome, scale in [(nxt, 1), (drift, 1.25)]:
                assert (
                    abs(-2 * G * (outcome[1] - x) / (outcome[0] - c) - scale / 108)
                    < 1e-12
                )
                np.testing.assert_allclose(outcome[2:], after[2:], atol=1e-12, rtol=0)
    assert min(gains) > 21 and max(gains) > 168
    assert max(blind) < -0.018 and np.ptp(blind) > 0.002
