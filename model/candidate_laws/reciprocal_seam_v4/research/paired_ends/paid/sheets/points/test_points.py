"""Check the unreduced generator, meter, line isolation and blind comparisons."""

from copy import deepcopy
import json

import numpy as np
import pytest

from .... import guide
from ... import spatial
from ...read import Unresolved, intersects
from .. import bench
from . import GRID, PAIRS, Q, SHARED, SIZE, T, TAPS, compare, emitter, pulse, reader as r
from .__main__ import cases, encode, run


@pytest.mark.parametrize("side", (1, -1))
def test_direct_projection_of_every_seat(side):
    """Build the actual two-arm superpositions in the 32-seat basis."""
    array = bench.Array()
    modes = emitter.modes(array)
    identity = np.eye(32)
    reversal = np.kron(np.eye(16)[::-1], np.eye(2))
    basis = np.kron(np.diag(np.repeat([1, -1], 8)), guide.SPIN)
    for i, j, winding in ((0, 0, 0), (1, 0, 0), (1, -1, 0), (0, 1, -1), (0, 0, 1)):
        p = ((51*i-34*j)*Q+2*np.pi*winding)/124
        k = np.array([i*Q, j*Q, p])
        selected = np.flatnonzero(np.max(abs(modes.momentum-k), axis=1) < 1e-14)
        assert len(selected) == 1
        idx = selected[0]
        values, columns = np.linalg.eigh(T*spatial.spatial(8, k, spatial.SLOPE))
        keep = (side*values > 0) & (side*values < 5)
        assert keep.sum() == 2
        np.testing.assert_allclose(side*values[keep], modes.energy[idx], atol=2e-12, rtol=0)
        project = columns[:, keep].conj().T
        volume = SIZE**2*124
        assert np.linalg.norm(project)**2/(32*volume) == pytest.approx(
            modes.weight, abs=1e-23)
        for setting in TAPS:
            if setting == "parity":
                # Uniform choices among the 16 matched left and right pairs.
                arm1 = identity[:, :16]
                arm2 = reversal[:, :16]
            else:
                x, y, z, axis = (PAIRS | SHARED)[setting]
                phase = np.exp(-1j*np.dot(k, [x, y, side*z*47]))
                arm1 = identity
                arm2 = phase*(identity if axis is None else 1j*basis[axis])
            norms = [np.linalg.norm(project @ (arm1+s*arm2))**2 for s in (1, -1)]
            signed = (norms[0]-norms[1])/sum(norms)
            assert signed == pytest.approx(emitter.contrast(modes, array, side, setting)[idx],
                                           abs=1e-12)


def test_pointer_integrals_and_centre():
    work = np.array([.25, .25000001, .3, .7, 1.234567, 4.8])
    marks, prob = emitter.pointer(work)
    np.testing.assert_allclose(prob.sum(axis=1), 1., atol=1e-14, rtol=0)
    np.testing.assert_allclose((marks*prob).sum(axis=1)/GRID, work, atol=1e-14, rtol=0)
    nodes, weights = np.polynomial.legendre.leggauss(16)
    for x, row, probabilities in zip(work, marks, prob, strict=True):
        edges = np.clip((row/GRID-x)/bench.WIDTH, -1, 1)
        total = np.zeros(4)
        for a, b in zip(edges[:-1], edges[1:], strict=True):
            z = (nodes*(b-a)+a+b)/2
            mass = weights*(b-a)/2*np.cos(z*np.pi/2)**2
            total += np.maximum(0, 1-abs(row[:, None]-GRID*(x+bench.WIDTH*z))) @ mass
        np.testing.assert_allclose(total, probabilities, atol=5e-11, rtol=0)


@pytest.fixture(scope="module")
def panels():
    return run(raw=True)


def test_every_used_line_has_its_declared_support(panels):
    for name, array, change in cases():
        modes = emitter.modes(array, change)
        for side, bank in ((1, "L"), (-1, "R")):
            found, _ = r.peaks(panels[name][bank]["data"])
            for key in (r.ZERO, r.X, r.Y, r.XX, r.XXX, r.XY, (0, 2), (1, -1)):
                count = 2 if key == r.ZERO else 1
                if key in (r.X, r.Y):
                    count = 2 if change == "ladder" else 3
                for level in range(count):
                    row = r.line(found, key, level)
                    work = modes.energy+side*array.fee
                    take = abs(work-row.work.mean()) < 1e-7
                    mult = 1 if key == r.ZERO and level == 0 else 2
                    if change == "ladder" and key in (r.X, r.Y) and level:
                        mult *= 2
                    assert take.sum() == mult
                    assert min(abs(work[~take]-row.work.mean())) > 2*r.EDGE
                    assert min(work[take]) >= row.work[0] and max(work[take]) <= row.work[1]
                    assert row.rate[0] <= mult*modes.weight <= row.rate[1]
                    observed = abs(modes.momentum[take, :2]/Q)
                    np.testing.assert_allclose(observed, np.tile(abs(np.array(key)), (mult, 1)))


def test_prediction_across_changes(panels):
    for name, array, change in cases():
        exact = T*array.coupling*min(abs(np.linalg.eigvalsh(guide.matrix(8))))
        for side, bank in ((1, "L"), (-1, "R")):
            result = panels[name][bank]["report"]
            frame = result["frame"]
            assert result["geometry"] and result["rest_pass"]
            assert result["common_speed"] == frame["isotropic"] == (change != "slow")
            assert tuple(frame["shift"]) == array.shift
            assert frame["period"] == array.period and frame["separation"] == array.separation
            assert result["rank_margin"] > .4
            assert result["ignored"] > 0
            assert intersects(result["rest"], result["parity"], (exact, exact))
            assert np.ptp(result["rest"]) < .00009
            assert intersects(result["fee"], [side*array.fee]*2)
            assert intersects(frame["normal"], [spatial.SLOPE*(.9 if change == "slow" else 1)]*2)
            assert intersects(frame["lateral"], [spatial.SLOPE]*2)
            assert len(result["held"]) == 9
            assert len(result["split"]) == (0 if change == "ladder" else 2)
            for key, row in result["held"].items():
                if change == "ladder" and key in ("1,0,-1", "1,0,1", "0,1,1", "0,1,-1"):
                    assert row.get("missing") or not row["price"]
                else:
                    assert row["price"] and row["displaced"]
                    assert row["current"] == row["shared"] == [True, True, change != "flip"]


def test_reproduction_and_blinding(panels):
    saved = panels["common"]["R"]
    data = json.loads(json.dumps(saved["data"], default=encode, allow_nan=False))
    result = compare.compare(data, saved["survey"], -1)
    found, _ = r.peaks(data)
    # Remove the rest counters altogether while reconstructing the geometry.
    found[r.ZERO] = found[r.ZERO][1:]
    frame = r.frame(found, r.fit(found))
    assert frame["period"] == 124 and frame["separation"] == 47
    for_fit = {key: [found[key][0]] for key in (r.X, r.XX, r.XXX)}
    np.testing.assert_array_equal(result["rest"], r.fit(for_fit)["rest"])
    del for_fit[r.XX]
    np.testing.assert_array_equal(result["parity"], r.parity_fit(for_fit, -1))
    with pytest.raises(Unresolved):
        r.fit(for_fit)
    # A shift of the withheld price cannot change the inferred value.
    for row in data["lines"]:
        if row[0]/GRID < .25:
            row[0] += 64
    edited = compare.compare(data, saved["survey"], -1)
    assert not edited["rest_pass"]
    np.testing.assert_array_equal(edited["rest"], result["rest"])
    for defect in ("repeated", "dropped", "phase"):
        bad = deepcopy(data)
        if defect == "repeated":
            bad["lines"][1][0] = bad["lines"][0][0]
        elif defect == "dropped":
            bad["other"]["local"][0] -= 1
        else:
            bad["lines"][0][2] = -1
        with pytest.raises(ValueError):
            r.peaks(bad)


def test_pulse_lift_and_independent_period(panels):
    meter = pulse.meter
    inputs = [meter.trial(-1), meter.trial(0)]
    unit = pulse.calibration(inputs)
    assert unit == pulse.pinned()
    with pytest.raises(ValueError, match="no unique"):
        pulse.calibration([meter.trial(-1, pulse_multiplier=1.25), inputs[1]])
    assert intersects(unit["exchange"], [np.pi/4]*2)
    assert intersects(unit["speed"], [spatial.SLOPE]*2)
    assert intersects(unit["rest"], [T*float(guide.modes(8)[2][0][0])]*2)
    for name, array, change in cases():
        for panel in panels[name].values():
            out = pulse.audit(panel["data"], panel["report"], unit)
            assert out["volume_pass"] == out["normal_pass"] == (change != "slow")
            assert out["lateral_pass"] and not out["lifted_pass"]
            assert out["rest_pass"] == (name != "weaker")
            assert np.ptp(out["period_from_work"]) < .006
            if name == "common":
                assert intersects(out["period_from_loss"], [128]*2)
                assert not intersects(out["period_from_loss"], out["period_from_work"])


def test_visible_weights_do_not_count_invisible_copies():
    # Independent NumPy replay of the marker comparison at 288.
    f = np.eye(6, dtype=complex)
    for start in (1, 0):
        for i in range(start, 5, 2):
            part = f[i:i+2].copy()
            f[i:i+2] = (part+1j*part[::-1])/(1+1j)
    assert f[0, 0] == pytest.approx(.5-.5j)
    assert np.trace(f)/6 == pytest.approx(1/6-.5j)
    assert np.linalg.matrix_power(f, 7)[0, 0] == pytest.approx((15-3j)/64)
    larger = np.kron(np.eye(2), f)
    for delay in range(8):
        here, there = (np.linalg.matrix_power(t, delay)[0, 0] for t in (f, larger))
        assert here == pytest.approx(there)
