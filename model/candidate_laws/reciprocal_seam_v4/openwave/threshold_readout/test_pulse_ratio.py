"""Alias, local and nonlocal controls for the one-count charge-price comparison."""

from itertools import product
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
import pytest

from . import pulse_ratio as p
from ...runner import check

RAW = json.loads(Path(p.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(p.read(), RAW)
    for row in RAW["settings"]:
        y = np.array(row["probabilities"])
        assert y.shape == (3, 5, 8) and np.all((0 < y) & (y < 1))
        delta = y[:, :, 4:] - y[:, :, :4]
        assert np.min(abs(delta[:, :, 1])) > 0.0048 and abs(delta).max() < 0.064
        assert (abs(delta[:, :, 3] / (2 * delta[:, :, 1])) < 0.20).all()
        target = (1.25 if row["control"] and row["ruler"] > 1 else 1) / 108
        for d in delta.reshape(-1, 4):
            _, miss = p.decode(d)
            if max(abs(miss)) < 1e-12:
                assert abs(p.unfold(d) - np.cos(target * 8)) < 1e-12
        miss = abs(np.array(row["charge_28_residual"]))
        if row["control"]:
            assert min(miss) > 0.000039
        else:
            assert max(miss) < 1e-12
            assert np.allclose(row["magnitudes"], target, atol=1e-12, rtol=0)


def test_alias_and_null():
    alpha = 8 / 108

    def sample(x):
        return np.sin(x * p.PULSES)

    x = sample(alpha)
    shifted = sample(alpha + 2 * np.pi / 19)
    assert max(abs(x[[1, 3]] - shifted[[1, 3]])) < 1e-12
    assert max(abs(p.decode(shifted)[1])) > 0.8
    for freq in [alpha, alpha + 2 * np.pi / 19, -alpha, alpha + 2 * np.pi]:
        assert abs(p.unfold(sample(freq)) - np.cos(freq)) < 1e-13
    assert max(abs(sample(alpha + 2 * np.pi) - x)) < 1e-13
    chart = p.c.d.wiring(False)
    s, second, _, _ = p.settings(chart, False)
    rho = np.eye(90)[None] / 90
    bank = p.readings(chart, False, p.WAVES[0], s, second, rho)[0]
    for d in bank[:, 4:] - bank[:, :4]:
        with pytest.raises(ValueError, match="unresolved"):
            p.decode(d)


def test_all_branches_with_uncertain_ports():
    iv = MPIntervalContext()
    iv.dps = 40
    # Parse the recorded decimal probabilities without a binary float conversion.
    raw = json.loads(
        Path(p.__file__).with_suffix(".json").read_bytes(), parse_float=str
    )
    noise = iv.mpf([-1, 1]) * iv.mpf("2e-7")
    for row in raw["settings"]:
        target = iv.mpf(5 if row["control"] and row["wave"][1] == -1 else 4) / 432
        for trial in row["probabilities"]:
            for index, probs in enumerate(trial):
                a, b, d, e = [
                    iv.mpf(y) - iv.mpf(x) + noise
                    for x, y in zip(probs[:4], probs[4:], strict=True)
                ]
                assert abs(b) > iv.mpf(".00479")
                u = e / (2 * b)
                assert abs(u) < iv.mpf(".201")
                r = iv.atan2(iv.sqrt(1 - u * u), u)
                failed = row["control"] and index == 4
                for j in range(10):
                    for s in (-1, 1) if j else (1,):
                        alpha = (2 * j * iv.pi + s * r) / 19
                        assert 0 < alpha and alpha < iv.pi
                        amplitude = b / iv.sin(19 * alpha)
                        diff9 = abs(amplitude * iv.sin(9 * alpha) - a)
                        diff28 = abs(amplitude * iv.sin(28 * alpha) - d)
                        if j:
                            minimum = iv.mpf(".00114" if failed else ".00142")
                            assert diff9 > minimum or diff28 > minimum
                        elif failed:
                            assert diff28 > iv.mpf(".000039")
                        else:
                            assert abs(alpha / 8 - target) < iv.mpf("2e-7")
                            assert 0 in diff9 and 0 in diff28


def test_orientation_and_precision():
    for i, j in [(0, 1), (2, 3)]:
        rows = [RAW["settings"][k] for k in (i, j)]
        deltas = []
        for rec in rows:
            y = np.array(rec["probabilities"])
            deltas.append(y[:, :4, 5] - y[:, :4, 1])
        patterns = np.array(p.WAVES)[:, p.CUTS]
        assert np.all(np.sign(deltas[1] / deltas[0]) == patterns[0] * patterns[1])
        # An unknown row orientation remains on each individual odd detector.
        for signs in product((-1, 1), repeat=4):
            action = patterns * np.array([r["magnitudes"][0][:4] for r in rows]) * signs
            h = action @ patterns.T
            positive = np.max(abs(h - h.T)) < 1e-12 and np.linalg.eigvalsh(h)[0] > 1e-12
            assert positive == all(x == 1 for x in signs)
    eps = 1e-7
    err = (1 + 0.4) * eps / (0.0048 - 2 * eps)
    assert err < 3e-5
    a = err / (0.979 * 19)
    assert a / 8 < 2e-7
    assert 2 * eps * (1 + 1 / 0.979) + 0.064 * a * (28 / 0.979 + 19 / 0.979**2) < 6e-6
