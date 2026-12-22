"""Independent checks on the chronological prediction, uniform bound and seals."""

from itertools import product
import json
from math import pi, sqrt

import numpy as np
import pytest

from .. import clock, duration, forecast
from . import collect, predict, score


def test_sealed_measurements():
    result = score.result()
    assert result == json.loads(score.REPORT.read_bytes())
    assert result["hits"] == [True] * 4
    assert result["controls_resolved"] == [True] * 3
    assert all(hi - lo == 2**-22 for lo, hi in result["intervals"])
    assert 0 < result["max_fraction"] < 3e-5
    assert result["static_chord_limit"] < 0.00773 < duration.EDGE


def test_full_pair_read():
    info, tape, _ = predict.opening()
    report, entry, mesh = forecast.response(info, tape)
    left, right = duration.pair(mesh, entry, report["turn"], 1)
    joint = left @ forecast.H @ right.T / sqrt(2)
    settings, _ = predict.settings(predict.angles())
    data = json.loads(predict.FILE.read_bytes())
    for ray, p in zip(settings, data["thresholds"], strict=True):
        assert abs(np.linalg.norm(ray.conj() @ joint) ** 2 - p) < 2e-12


def test_uniform_certificate_and_sensitivity():
    turns = predict.angles()
    assert predict.certificate(turns)["slope"] == 0.016
    # All ports muted. Moving a phase through identities has no effect.
    with pytest.raises(ArithmeticError):
        predict.certificate([0.0] * 4)
    settings, thresholds = predict.settings(turns)
    # Compare the independent Fourier expansion and actual matrix order
    # on the boundaries and interior. The interval proof covers the gaps.
    terms = [
        (m, complex(c.real.mid, c.imag.mid)) for m, c in predict.frequencies(turns)
    ]
    for triple in product(range(5), repeat=3):
        if sum(triple) > 4:
            continue
        q = np.array(triple) / 4
        amp = sum(c * np.exp(1j * pi / 6 * np.dot(m, q)) for m, c in terms)
        direct = predict.transport(turns, *q)
        p = abs(np.vdot(settings[0][:3], direct[:, 0])) ** 2 / 2
        assert abs(abs(amp) ** 2 / 2 - p) < 2e-11
        assert p >= thresholds[0] + 0.016 * sum(q) - 1e-13
    # The original single quadrature does allow a cancellation.
    ray = clock.rays()[0][:3]

    def old(a):
        return abs(np.vdot(ray, predict.transport(turns, a, 0, 1e-4)[:, 0])) ** 2 / 2

    assert old(0.0) > 0.25 > old(0.01)


def test_bad_seal_rejected(monkeypatch):
    verify = collect.runs.verify

    def damaged(row, tape, hand):
        row["seals"][19]["active_sha256"] = "0" * 64
        verify(row, tape, hand)

    monkeypatch.setattr(collect.runs, "verify", damaged)
    with pytest.raises(ValueError, match="invalid receipt"):
        collect.read()
