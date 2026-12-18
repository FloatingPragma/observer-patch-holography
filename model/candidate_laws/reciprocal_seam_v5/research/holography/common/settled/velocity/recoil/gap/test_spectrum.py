"""Check a charged time series without trusting a fit to its generator."""

from functools import cache
import json
import os

from flint import arb
import numpy as np
import pytest

from . import experiment as e, fringes as f, inference as a, reader, spatial as s, spectrum as sp


@cache
def saved():
    return json.loads(e.OUTPUT.read_bytes()), json.loads(s.OUTPUT.read_bytes())


@cache
def counts():
    return dict(f.observations())


def test_independent_replay():
    root = os.environ.get("OPH_LDC_ROOT")
    rows = json.loads(f.OUTPUT.read_bytes())
    checked = {k: table for k, table, _ in f.replay(root, rows)}
    assert checked == rows
    assert s.experiment(root) == saved()[1]


def test_finite_spectrum_and_change_of_reference():
    data, _ = saved()
    for name in ("world", "sphere"):
        lines = []
        n = len(data["plans"][name]["indices"])+1
        key = name+str(n)
        band, clock, _ = reader.audit(data, key)
        u, bound = band.period(data["shots"][key]["order"], data["shots"][key]["groups"])
        truth = np.sort(np.angle(np.linalg.eigvals(u)))
        for field in (-3, -2):
            reads = counts()[name+str(field)]
            recovered, points, widths, origin = a.modes(data, name, field, reads)
            assert len(recovered) == n
            assert np.max(widths) < .00014
            # Check every measured line against the independent full OPH
            # product, with phases relative to the actual held spare.
            _, _, mats = f.settings(name, field, None)
            v = np.linalg.multi_dot(list(mats[::-1]))
            phases = np.sort(np.angle(np.linalg.eigvals(v[1:, 1:]/v[0, 0])))
            assert np.all(abs(points-phases) < widths)
            assert all(x.overlaps(arb(float(y), bound)) for x, y in zip(recovered, truth, strict=True))
            assert sum(abs(x) < band.gap() for x in recovered) == 1
            assert sum(abs(x) > band.gap() for x in recovered) == n-1
            lines.append((recovered, origin))
        assert (lines[0][1]-lines[1][1]).overlaps(6*clock.step)
        assert all(x.overlaps(y) for x, y in zip(lines[0][0], lines[1][0], strict=True))


def test_spatial_held_frequencies_and_evanescent_check():
    data, survey = saved()
    out = a.infer(data, survey, counts()["sphere-3"])
    band, clock, _ = reader.audit(data, "sphere80")
    assert len(out["rows"]) == 5
    assert out["slope"].overlaps(band.mix.sin()**2)
    assert out["gap"].overlaps(band.gap()) and out["edge_gap"].overlaps(band.gap())
    assert out["per_phase"].overlaps(band.gap()/clock.step)
    assert out["inertia"].overlaps(clock.step*band.gap()/band.speed2())
    assert out["gap"].rad() < 3e-5 and out["edge_gap"].rad() < 2e-5
    assert all(0 in v for v in out["held"])
    assert all(0 not in v for v in out["continuous"])
    assert not out["origin"][0].overlaps(out["origin"][1])
    assert out["decay"] > 0
    assert abs(out["edge"]) < out["gap"]
    for angle, q in out["rows"]:
        assert (4*(angle/2).sin()**2).overlaps(
            4*(band.gap()/2).sin()**2 + 4*(band.mix.sin()*q.sin())**2)


def test_weight_from_separate_spatial_filters():
    # Evaluate the finite stationary waves for the check only.
    _, _, turns = f.settings("sphere", -3, None)
    u = np.linalg.multi_dot(list(turns[::-1]))
    z, v = np.linalg.eig(u[1:, 1:]/u[0, 0])
    data, survey = saved()
    raw = counts()["sphere-3"]
    _, points, errors, _ = a.modes(data, "sphere", -3, raw)
    for (angle, row), target in zip(s.intensities(survey, points, errors, a.calibration(raw)),
                                    s.TUNINGS, strict=True):
        i = np.argmin(abs(np.angle(z)-target))
        assert angle.contains(float(np.angle(z[i])))
        x = (target-np.angle(z[i]))/2
        k = (np.sinc(s.WIDTH*x/np.pi)/np.sinc(x/np.pi))**8
        for j, weight in row.items():
            assert weight.contains(float(k*abs(v[j, i])**2))


def test_guided_comparison_by_full_matrices():
    pulse, idle, turns = f.settings("sphere", -3, None)
    _, gains, _ = s.motion()
    # Full matrix projection after each crossing. This keeps both arms.
    n = len(idle[0])
    forward = np.eye(n, dtype=complex)[:, :2]
    for j in range(1, n-1):
        layer, = (m for m in turns if abs(m[j, j+1]) > .1)
        # Disjoint edges cannot move either occupied position here.
        forward = layer @ (layer @ forward)
        forward[j] = 0
        ratio = (forward[j+1, 1]/forward[0, 0])**2
        assert abs(ratio-gains[j]) < 2e-12
    assert np.min(np.abs(gains)) > .95
    assert abs(pulse[0, 0, 1]) > .7


def test_reject_incomplete_or_corrupt_surveys():
    x = counts()["world-3"].copy()
    x[10, 3] //= 2
    with pytest.raises(ValueError, match="Fourth delay"):
        sp.phasors(x, f.N)
    with pytest.raises(ValueError, match="resolve"):
        sp.recover(np.ones(96), 1e-8, 12, (1, 8))
    with pytest.raises(ValueError, match="filter"):
        s.leakage(.1, np.array([.1, .12]), np.array([1e-6, 1e-6]))
    with pytest.raises(ValueError, match="contrast"):
        s.contrast({k: arb(1) for k in range(24)}, 2)
