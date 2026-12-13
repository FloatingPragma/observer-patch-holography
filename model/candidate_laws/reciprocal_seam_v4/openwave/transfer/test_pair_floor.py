"""Check pair inference against the modes, multiply both one-stock branches and vary the detector."""

from copy import deepcopy
import json
from math import asin, atan, cos, pi, sqrt
from pathlib import Path

import numpy as np
import pytest

from . import pair_floor as f


def test_local_detector_and_alias():
    saved = json.loads(Path(f.__file__).with_suffix(".json").read_bytes())
    f.check(f.read(), saved)
    src = json.loads(f.d.SOURCE.read_bytes())
    for run, r in zip(src["runs"], saved["runs"], strict=True):
        v = r["speed"]
        m = run["sweeps"]
        p, k = [asin(n * v / sqrt(4 - v * v)) for n in (2, 1)]
        E = 2 * atan(0.5) - 2 * asin(cos(p) / sqrt(5))
        e = pi / 2 - 2 * asin(cos(k) / sqrt(2))
        gap = pi - 4 * asin(cos(p / 2) / sqrt(2)) - E
        for name, value in (
            ("pair_momentum", p),
            ("pair_phase", E),
            ("momentum_difference", p - 2 * k),
            ("translating_gap", v * (p - 2 * k) - E + 2 * e),
            ("circular_gap", gap),
        ):
            lo, hi = r[name]
            assert lo < value < hi
        alias = r["one_sweep_check"]
        for key in ("observed", "predicted"):
            lo, hi = alias[key]
            assert lo < E - 2 * e < hi
            assert hi - lo < 0.0001
        for j in range(1, m):
            z = E - 2 * e + 2 * pi * j / m
            assert abs(np.exp(1j * m * z) - np.exp(1j * m * (E - 2 * e))) < 1e-13
            assert abs(np.exp(1j * z) - np.exp(1j * (E - 2 * e))) > 1
        # One more exact phase check using all home records, no decoder.
        phases = []
        for rec, extra in zip(run["records"], alias["home_rates"], strict=True):
            init, final = (
                np.asarray([rec["probabilities"][0], extra]) * rec["weights"]
            ) @ f.action.PHASES.conj()
            assert abs(abs(final / init) - 1) < 1e-12
            phases.append(np.angle(final / init))
        assert abs(phases[0] - phases[1] - (E - 2 * e)) < 1e-12
        assert r["circular_gap_at_1e_9"][0] > 0


def single(q):
    return pi / 2 - 2 * np.arcsin(np.cos(q) / sqrt(2))


def test_folded_momenta_and_sharp_counterexample():
    # Sample both branches, including the alternate momentum sum p−π.
    for v in (0.4, 0.5):
        p = asin(2 * v / sqrt(4 - v * v))
        E = 2 * atan(0.5) - 2 * asin(cos(p) / sqrt(5))
        expected = 2 * single(p / 2) - E
        q = np.r_[np.linspace(-pi / 2, pi / 2, 10001), p / 2]
        other = (p - q + pi / 2) % pi - pi / 2
        u, w = single(q), single(other)
        sums = np.stack([u + w, pi - u + w, u + pi - w, 2 * pi - u - w])
        distances = np.abs(np.angle(np.exp(1j * (sums - E))))
        assert abs(distances.min() - expected) < 2e-14
        # The opposite-momentum pair can copy this frequency without matching p.
        q0 = np.arccos(sqrt(2) * np.sin(pi / 4 - E / 4))
        assert abs(2 * single(q0) - E) < 1e-14
    assert abs(single(0)) < 1e-14


def test_resolution_and_source():
    run = deepcopy(json.loads(f.d.SOURCE.read_bytes())["runs"][0])
    for rec in run["records"]:
        for key in list(rec):
            if key not in ("probabilities", "split", "weights"):
                del rec[key]
    assert f.infer(run, "1e-8")["circular_gap"][0] < 0
    run["records"][0]["probabilities"][0][0] += 1e-6
    with pytest.raises(ValueError, match="quadratures"):
        f.infer(run)
