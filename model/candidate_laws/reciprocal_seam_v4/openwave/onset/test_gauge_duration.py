"""External checks of local projection, unread records and the duration margins."""

import json
from pathlib import Path
import numpy as np

from ...runner import check
from . import gauge_duration as gd


def test_replay():
    saved = json.loads(Path(gd.__file__).with_suffix(".json").read_bytes())
    check(gd.read(), saved)
    assert 11 not in gd.STOPS
    random = saved["random_stop"]
    assert random["copied_once"] < 1 - random["deficit"]
    assert random["private"] > 0.9901 and random["apart"] > 0.1505
    for key in ("binary", "decimal"):
        row = saved[key]
        assert row["private"] > 0.989 and row["apart"] > 0.146
        assert row["equal"] < 0.011 and row["contrast"] > 0.0728


def test_extra_and_missing_signals():
    rng = np.random.default_rng(212)
    v = rng.normal(size=(8, 4)) + 1j * rng.normal(size=(8, 4))
    v /= np.linalg.norm(v)
    reduced = v[[4, 2, 1]]
    np.testing.assert_allclose(
        gd.decode(gd.reports(v)), reduced @ reduced.conj().T, atol=2e-15
    )
    # No single ever, but an unconditioned XX sign is positive.
    v.fill(0)
    v[[0, 6], 0] = np.sqrt(0.5)
    record = gd.reports(v)
    assert record["pairs"][0][0] > 0.99999
    np.testing.assert_allclose(gd.decode(record), 0, atol=2e-15)


def test_registered_sweep_and_all_terminal_controls():
    u = np.eye(3, dtype=complex)
    chart = gd.local.check_chart()
    for n in range(1, 2048):
        i, j = (1, 2) if n % 2 else (0, 1)
        u[[i, j]] = ((1 - 1j) * u[[i, j]] + (1 + 1j) * u[[j, i]]) / 2
        if n in gd.STOPS or n == 11:
            target = gd.target(chart, n)
            np.testing.assert_allclose(
                target, np.exp(-1j * 5 * n / 108) * u, atol=2e-12, rtol=0
            )
            for wave in (True, False):
                rows = gd.trial(target, wave)
                assert abs(rows["one_percent_loss"] - 0.99) < 2e-12
                assert abs(rows["colour_copy"] - (0.5 if wave else 1)) < 2e-12


def test_two_bases_allow_arbitrary_escaped_outputs():
    bases = [np.array([np.kron(x, c) for x, c in gd.basis(t)]) for t in (False, True)]
    np.testing.assert_allclose(
        abs(bases[0].conj() @ bases[1].T) ** 2, 1 / 6, atol=2e-15
    )
    rng = np.random.default_rng(1757)
    ideal = np.eye(27, 6)
    for error in (0.00001, 0.001, 0.05, 0.3):
        # Three unread alternatives. Wrong-count and other private outputs allowed.
        noise = rng.normal(size=(81, 6)) + 1j * rng.normal(size=(81, 6))
        noise[:27] += ideal / error
        w, r = np.linalg.qr(noise)
        w = (w * np.sign(np.diag(r).real)).reshape(3, 27, 6)
        c = np.trace(w[:, :6], axis1=1, axis2=2) / 6
        root = np.linalg.norm(c)
        f = []
        for basis in bases:
            passed = np.einsum("ai,kij,aj->ka", basis.conj(), w[:, :6], basis)
            f.append(np.sum(abs(passed) ** 2) / 6)
        assert root**2 > sum(f) - 1 - 2e-14
        diff = w - np.einsum("k,ij->kij", c / root, ideal)
        assert abs(np.linalg.norm(diff) ** 2 - 12 * (1 - root)) < 2e-14
