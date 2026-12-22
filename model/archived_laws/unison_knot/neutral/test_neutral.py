"""Cross-check sign thresholds, alternatives, receipt integrity and reported floors."""

import gzip
import json
import numpy as np
import pytest

from ...unison_loom import connection
from .. import law, runs
from . import acquire, bounds, read


def same(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k, v in x.items():
            same(v, y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            same(a, b)
    elif isinstance(x, float):
        assert x == pytest.approx(y, abs=1e-11, rel=0)
    else:
        assert x == y


def test_seals_and_samples():
    result = read.report()
    same(result, json.loads((acquire.HERE / "read.json").read_text()))
    assert result["settlements"] == 2848 and result["receiver_checks"] == 56960
    assert result["local_discrepancy"] < 1e-12
    for key in ("at3", "at9", "independent3", "work"):
        assert result["samples"][key]["agrees"]
        assert result["samples"][key]["excludes_zero"]
    for key, n in (("scans", 0), ("allowance", 2)):
        rows = result[key]
        assert len(rows) == 8 and all(
            x["input_consistent"] and x["matched_at3"] for x in rows
        )
        assert sum(sum(x["overlaps"]) for x in rows) == 16
        assert sum(sum(x["omit_last"]) for x in rows) == n


def test_bound_assumptions_and_costs():
    result = bounds.report()
    same(result, json.loads((acquire.HERE / "bounds.json").read_text()))
    assert result["independent"]["plus_counts"] == [199, 127]
    assert result["paired"]["changes"] == [68, 45]
    for group in result["inferred_minima"]:
        limit = 0.0096 if group["abs_j"] == 1 else 0.0384
        assert 0 < group["lower_K"] < limit
    assert (
        0
        < result["independent"]["mean_K_floor"]
        < result["paired"]["mean_K_floor"]
        < 0.0384
    )
    corrupt = {key: np.zeros((1, 3)) for key in acquire.SERIES}
    corrupt[1, 5, -3][0, 0] = 1
    with pytest.raises(ValueError, match="wrong-direction"):
        bounds.paired_floor(corrupt)


def test_threshold_brackets_and_independent_replay():
    # Born probabilities by the block drift implementation. Both detectors
    # use just one block. No other outcome is used for conditioning.
    doc = json.loads((acquire.HERE / "read.json").read_text())
    for x in doc["scans"]:
        q, j = x["q"], x["j"]
        e = 0.4 * np.sin(j * np.pi / 6)
        for p, key in ((6 - q, "crossed"), (q, "matched")):
            H = read.ports.H
            u, v = connection.drift(1j * e * np.array([H[p] - H[q], H[q]]))
            at3 = abs(np.vdot(acquire.AT3, u @ read.D)) ** 2 / 2
            at9 = abs(np.vdot(acquire.AT9, v @ u.conj().T @ read.T)) ** 2 / 2
            for (lo, hi), value in zip(x[key], (at3, at9), strict=True):
                assert lo - 1e-11 <= value <= hi + 1e-11
                assert hi - lo == 2**-18
            # A fresh whole run straddling the two held-out brackets.
            mid = [x[key][0][0] - 1e-6, x[key][1][1] + 1e-6]
            trial = law.simulate(
                0, acquire.SEED, late=True, **acquire.settings(p, q, j, 322, mid)
            )
            law.audit(*trial)
            _, _, h, _ = law.deliver(*trial, 0)
            assert h[1, [3, 9]].tolist() == [1, -1]


def test_inversion_and_indistinguishable_extension():
    with pytest.raises(ValueError, match="crossed"):
        read.invert(1, 1, 0.25)
    with pytest.raises(ValueError, match="branch"):
        read.invert(1, 5, 0.36)
    for e in np.linspace(-0.5, 0.5, 21):
        for p, q in ((1, 5), (5, 1)):
            prob = read.forward(p, q, e)
            assert read.invert(p, q, prob) == pytest.approx(e, abs=1e-12)
    u = read.kick(1, 5, 0.4)
    # Special unitary triplet rotation fixing T. The two detectors are blind to it.
    frame = np.linalg.qr(read.T[:3, None], mode="complete")[0]
    z = np.eye(5, dtype=complex)
    z[:3, :3] = (frame * np.exp(1j * np.array([0, 0.1, -0.1]))) @ frame.conj().T
    alt = z @ u
    np.testing.assert_allclose(alt @ read.D, u @ read.D, atol=1e-12)
    np.testing.assert_allclose(alt.conj().T @ read.T, u.conj().T @ read.T, atol=1e-12)

    def cost(x):
        return 0.9 * np.sum(np.angle(np.linalg.eigvals(x)) ** 2)

    assert cost(u) == pytest.approx(0.0384)
    assert abs(cost(alt) - cost(u)) > 0.001


def test_tampering():
    key, *_ = next(acquire.cases())
    row = json.loads(gzip.decompress(acquire.BOOK.read_bytes()))["cases"][key]
    *_, (i, t, h) = next(acquire.load())
    bad = h.copy()
    bad[1, 9] *= -1
    with pytest.raises(ValueError):
        runs.verify(row, t, bad)
    changed = dict(t, view=t["view"].copy())
    changed["view"][1, 3] = read.T
    with pytest.raises(ValueError):
        read.audit((i, changed, h), 1, 1, -3, (i, t, h))
