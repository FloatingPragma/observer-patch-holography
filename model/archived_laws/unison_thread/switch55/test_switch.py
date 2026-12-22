"""Check the analytic box bound, time conversion and authenticated sign forecasts."""

import json
import numpy as np
import pytest
from . import region as g, read, score
from .. import reader
from ..compass import archive


def test_phase_amplitudes_and_reverse_slots(monkeypatch):
    # Independent, compact 22-write record. Exercise the same readers
    # at a different cut. No outcome from this preparation is pooled.
    key = "L3-1573002"
    info, tape = archive.inputs(key)
    signs = archive.answers(key)
    monkeypatch.setattr(read, "TURN", 9)
    monkeypatch.setattr(read, "END", 22)
    native = read.coefficients(info, tape, False)
    series = read.coefficients(info, tape, True)
    assert (
        [k for k, _ in native]
        == [k for k, _ in series]
        == read.backward(info, tape["lab"], signs)
    )
    assert (
        max(
            read.discrepancy(c, d)
            for (_, c), (_, d) in zip(native, series, strict=True)
        )
        < 1.0e-9
    )
    nominal = {
        (t, j): p
        for ((t, j, _), _), p in zip(
            native,
            g.probabilities(np.array([c for _, c in native]), g.NOMINAL),
            strict=True,
        )
    }
    reported = [r for r in reader.forecasts(info, tape) if r["t"] >= read.TURN]
    assert len(reported) > 10
    for r in reported:
        assert nominal[r["t"], r["j"]] == pytest.approx(r["p"], rel=0, abs=1e-9)
    bad = signs.copy()
    bad[8, 0] = 0 if bad[8, 0] else 1
    with pytest.raises(ValueError, match="missing"):
        read.backward(info, tape["lab"], bad)


def test_fourier_uniform_bound():
    a = np.array([0.13j, 0.14 + 0.1j, -0.35j])
    b = a.conj()
    for t in np.arange(100) * g.TAU / 100:
        p, q = g.probabilities(np.stack([a, b]), [t, 3 * t])
        assert abs(p - q) <= read.discrepancy(a, b) + 1.0e-14
    assert read.discrepancy(a, 1j * a) < 1.0e-12


def test_log_envelope_on_accepted_and_rejected_boxes():
    x, c = score.load()
    s = x[:, 3]
    centers = np.array([[0, 0], g.NOMINAL, [0.12, 1.78], [2.0, 1.1], [6.28, 0.4]])
    for h in (0.0, g.TAU / 2048, 0.3, np.pi / 2):
        upper = g.upper(g.harmonics(c, s), centers, h)
        for center, bound in zip(centers, upper, strict=True):
            for a in np.linspace(-h, h, 5):
                for b in np.linspace(-h, h, 5):
                    q = g.prob_sign(g.probabilities(c, center + [a, b]), s)
                    assert np.log(q + g.PAD).sum() <= bound
    bounds = g.upper(g.harmonics(c, s), centers, g.TAU / 2048)
    assert bounds[0] < g.lower(c, s) - g.LIMIT < bounds[1]


def test_retained_sets_and_rates():
    result = score.report()
    assert result == json.loads((read.HERE / "results.json").read_bytes())
    assert result["main"]["log_lower"] > 26.4
    assert result["at_397"]["n"] == 2 and result["at_397"]["log_lower"] < 0
    cells = {
        (i, j) for i, *runs in result["strips"] for a, b in runs for j in range(a, b)
    }
    assert len(cells) == result["counts"][-1] == 23055
    assert tuple((g.NOMINAL / g.TAU * g.N).astype(int)) in cells and (0, 0) not in cells
    assert len(result["duration"]) == 1
    ((a, b),) = result["duration"]
    assert 0.44761 < a < 1 < b < 1.17724
    # Any doublet wrap before the end of the first triplet turn.
    for t in (0.0, 1.0, 5.0, 10.0, 12.0 - 1.0e-7):
        cell = (g.NOMINAL * t % g.TAU * g.N / g.TAU).astype(int)
        assert any(lo <= t <= hi for lo, hi in g.duration(cell[None, :]))


def test_long_alias():
    x, c = score.load()
    phi = (1 + np.sqrt(5)) / 2
    near = g.NOMINAL - [0, g.TAU * phi**-50]
    assert abs(g.probabilities(c, near) - g.probabilities(c, g.NOMINAL)).max() < 3.0e-10
    assert (
        np.log(g.prob_sign(g.probabilities(c, near), x[:, 3])).sum()
        > g.lower(c, x[:, 3]) - g.LIMIT
    )
