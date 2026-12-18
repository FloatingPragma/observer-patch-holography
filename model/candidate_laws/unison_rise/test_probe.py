"""Bench controls and held predictions on the recorded instrument."""

import json

import numpy as np
import pytest

from ..chime.sphere import sphere
from ..unison.round_screen.geometry import chart
from . import probe, roll


def _record(surface, rates):
    p = probe.Probe(surface)
    return np.asarray([p.step(j, a) for j, a in enumerate(rates, 1)], dtype=float)


@pytest.mark.parametrize("level", (3, 4))
def test_launch_and_neighbour_transfer(level):
    g = chart(sphere(level))
    d2 = 1.5 / (9 * g.radius**2)
    m, n = 1.25, 1.75
    r = _record(g, (m, n))
    assert r.shape == (2, len(g.area), probe.WIDTH)
    assert np.count_nonzero(r[:, :, 2]) == 1 and r[0, 0, 2] == probe.UNIT
    assert abs(r[0, 0, 1] - r[0, 0, 0] - probe.UNIT * d2 * m**2) <= 1
    # With one stay and one crossing, only the masses at the two ends enter.
    b = g.edges[g.edges[:, 0] == 0, 1]
    assert np.all(r[0, b, 0] == r[0, b, 1]) and np.all(r[0, b, 0] > 0)
    transfer = r[1, b, 1] - r[1, b, 0]
    np.testing.assert_allclose(transfer, r[0, b, 0] * d2 * (m**2 + n**2), atol=2)


@pytest.mark.parametrize("start", [(1.25, -0.75), (1.25, -0.78125), (1, 0.125)])
def test_recover_changing_gap_on_all_ages(start):
    g = chart(sphere(3))
    du = np.sqrt(1.5) / (3 * g.radius)
    q, p = start
    rates = []
    for j in range(46):
        q, p, area, done = roll.step(q, p, du)
        if done:
            break
        rates.append(area / du)
    assert 20 <= len(rates) <= 46
    r = _record(g, rates)
    m2 = probe.read(g, r)
    check = probe.audit(g, r)
    assert max(abs(m2 - np.square(rates))) <= check["max_m2_error_bound"] < 0.00031
    assert check["held_step_failures"] == check["held_control_max_bin_error"] == 0
    assert check["control_within_rounding"]
    assert check["first_held_age"] == 3
    assert check["held_nonzero"] > 400
    rms = check["held_relative_rms"]
    assert rms["inferred"] < 1e-5 and min(rms[k] for k in rms if k != "inferred") > 0.01
    # Even a false reading on the opposite side cannot enter the near fit.
    r[-1, g.opposite[0], 0] += probe.UNIT
    np.testing.assert_array_equal(probe.read(g, r), m2)
    assert probe.audit(g, r)["held_step_failures"] > 0


def test_control_and_invalid_receipts():
    g = chart(sphere(3))
    r = _record(g, np.zeros(20))
    np.testing.assert_array_equal(r[:, :, 0], r[:, :, 1])
    assert probe.audit(g, r)["held_relative_rms"]["zero"] == 0
    with pytest.raises(ValueError, match="launch"):
        probe.read(g, r[1:])
    with pytest.raises(ValueError, match="successive"):
        probe.Probe(g).step(2, 1)
    with pytest.raises(ValueError, match="unstable"):
        probe.Probe(chart(sphere(0))).step(1, 8)


def test_delivered_tapes():
    from . import candidate

    shared = []
    vacuum = []
    for name, seed, delay, *_ in candidate.RUNS:
        root = candidate.ROOT
        log = json.loads((root / name / "home.json").read_text())
        assert log["seed"] == seed
        base = "quiet" if name == "quiet" else ("early" if delay else "rise")
        with np.load(root / base / "field.npz", allow_pickle=False) as field:
            tape = dict(field)
        with np.load(root / name / "lab.npz", allow_pickle=False) as record:
            book = dict(record)
        lab = tape["lab"] = book.pop("lab")
        candidate.versions.audit(log, tape, book)
        assert np.all(lab[:, :1, 0] == lab[:, :, 0])
        faces = np.asarray(log["faces"])
        copies = lab[lab[:, 0, 0] == 1, :, 5:].reshape(-1, faces.size, probe.WIDTH)
        first = np.unique(faces.ravel(), return_index=True)[1]
        reports = copies[:, first]
        np.testing.assert_array_equal(copies, reports[:, faces.ravel()])
        if name in ("rise", "detuned", "early", "late"):
            shared.append(reports)
        if name in ("quiet", "vacuum", "horizon"):
            vacuum.append(reports)
        check = probe.audit(chart(faces), reports)
        assert check["held_step_failures"] == check["held_control_max_bin_error"] == 0
        assert check["control_within_rounding"]
        rms = check["held_relative_rms"]
        assert rms["inferred"] < 4e-6 and rms["zero"] > 0.1
        if name in ("equilibrium", "frozen"):
            assert rms["frozen_opening"] < 4e-6
        else:
            assert rms["frozen_opening"] > 0.19
        if name == "frozen":
            assert rms["unit"] == 0
    assert len(shared) == 4
    assert len(vacuum) == 3
    for group in (shared, vacuum):
        for repeat in group[1:]:
            np.testing.assert_array_equal(repeat, group[0])
