"""Return frequencies, physical loops and the independently driven receiver."""

from itertools import pairwise
import json

import numpy as np
import pytest
from scipy.linalg import expm

from . import charged_edge as e


def test_lines_and_nulls():
    _, f, mirror, profiles, _ = e.apparatus()
    w, u = e.spectrum(f)
    np.testing.assert_allclose(f[mirror], f[:, mirror], atol=2e-14, rtol=0)
    assert max(np.linalg.norm(f @ u - u * np.exp(-1j * w), axis=0)) < 1e-12
    parity = np.sign(np.diag(u.conj().T @ u[mirror]).real)
    assert np.linalg.norm(u[mirror] - u * parity) < 1e-9
    gap = np.angle(np.exp(1j * (w[None, :] - w[:, None])))
    assert min(abs(gap[~np.eye(len(w), dtype=bool)])) > 0.000863
    for x, sign, band, count in zip(profiles, (-1, 1), e.BANDS, (0, 13), strict=True):
        np.testing.assert_array_equal(x[mirror], sign * x)
        allowed = np.outer(parity, parity) == sign
        mask = (gap > 0) & (gap < band - 5e-7)
        assert mask.sum() == count and not np.any(mask & allowed)
        off = np.sort(abs(np.angle(np.exp(1j * (gap - band)))).ravel())
        assert off[0] < 5e-7 and off[1] > 0.000115
        element = u.conj().T @ (x[:, None] * u)
        assert min(abs(element[abs(gap - band) < 5e-7])) > 0.061
        assert max(abs(element[~allowed])) < 1e-10
    assert (1 / (e.M * np.sin(0.000115 / 2))) ** e.REPEATS < 4.3e-11


def test_direct_flux_writes_and_signed_outcomes(monkeypatch):
    # Short exact window to check the spectral sum by actual launch probabilities.
    monkeypatch.setattr(e, "M", 3)
    monkeypatch.setattr(e, "REPEATS", 1)
    source, f, _, profiles, loops = e.apparatus()
    links = e.p.c.waves.wiring(False)
    for loop in loops.values():
        assert loop[0] == loop[-1]
        assert all(edge in links for edge in pairwise(loop))
        assert all(
            edge not in source.edges and edge[::-1] not in source.edges
            for edge in pairwise(loop[1:])
        )
    w, u = e.spectrum(f)
    turn = np.linalg.matrix_power(f, e.DELAY)
    eye = np.eye(len(f))
    a, b = [source._generator(layer) for layer in source.layers]
    flux = np.asarray(source.fluxes)
    for x, (_, indices), band in zip(profiles, e.PROFILES, e.BANDS, strict=True):
        voltage = np.zeros(len(source.edges))
        for i, j in enumerate(indices):
            voltage[source.edges.index(e.p.EDGES[j])] = (-1) ** i
        raw = e.filtered(f, w, u, x, band)
        direct = np.zeros((2, 2, 2), complex)
        power = np.zeros(2, complex)
        for n in range(1, e.M + 1):
            phase = np.exp(-1j * n * band) / e.M
            step = np.linalg.matrix_power(f, n)
            power += phase * np.array(
                [x @ abs(t) ** 2 @ x / len(f) for t in (step, step @ turn)]
            )
        for q, dose in enumerate((9, 18)):
            for polarity in (-1, 1):
                altered = np.sum((flux + polarity * dose * voltage) ** 2, axis=1) / 108
                gate = expm(-1j * b) @ expm(
                    -1j * (a + np.diag(altered - source.electric))
                )
                for j, z in enumerate((1, 1j)):
                    for sign in (-1, 1):
                        prep = (eye + sign * z * turn) / (2 * np.sqrt(len(f)))
                        for mode, arm in enumerate((prep, prep * (x[:, None] != 0))):
                            v = gate @ arm
                            for n in range(1, e.M + 1):
                                r = np.sum(abs(v) ** 2, axis=1)
                                direct[q, mode, j] += (
                                    sign
                                    * polarity
                                    * (x @ r)
                                    * np.exp(-1j * n * band)
                                    / (2 * e.M)
                                )
                                v = f @ v
        np.testing.assert_allclose(e.decode(raw["returns"]), power, atol=2e-12, rtol=0)
        np.testing.assert_allclose(e.decode(raw["driven"]), direct, atol=2e-12, rtol=0)


def test_calibration_and_extra_gain():
    saved = json.loads(e.OUT.read_bytes())
    replay = e.read()
    assert saved["manifest_sha256"] == replay["manifest_sha256"] == e.p.c.waves.step.PIN
    for i, (name, _) in enumerate(e.PROFILES):
        row = replay["profiles"][name]
        data = saved["profiles"][name]
        for band, trial, old in zip(
            e.BANDS, row["measured"], data["measured"], strict=True
        ):
            for key in trial:
                np.testing.assert_allclose(trial[key], old[key], atol=1e-12, rtol=0)
            if band != e.BANDS[i]:
                assert max(abs(e.decode(trial["returns"]))) < 5e-11
                with pytest.raises(ValueError, match="unresolved"):
                    e.invert(trial, band)
        for factor, panel in ((1, row["measured"][i]), (1.25, row["higher_pulse"])):
            result = e.invert(panel, e.BANDS[i])
            assert abs(result["recovered_frequency"] - row["model_angle"]) < 1e-9
            assert abs(result["recovered_coefficient"] - factor / 108) < 1e-9
            assert abs(result["recovered_norm"] - result["predicted_norm"]) < 1e-10
            residual = abs(result["held_norm"] - result["predicted_norm"])
            assert residual < 1e-10 if factor == 1 else residual > 1.5e-5
