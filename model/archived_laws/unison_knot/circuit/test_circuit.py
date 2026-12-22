"""Delivery controls and a matrix check independent of the circulation formula."""

import json
import numpy as np
import pytest
from ...chime import ports
from ...unison_loom import connection
from .. import law
from . import acquire, read


def test_complete_delivery_and_replay():
    rows = json.loads(acquire.BOOK.read_bytes())["cases"]
    for name, (info, t, h) in acquire.load():
        assert info["strict_repairs"] == 1 and info["final_loads"] == [1] * 20
        assert len(rows[name]["seals"]) == 20
        trial = law.simulate(
            0, acquire.SEED, late=True, source=acquire.Opening(name).source
        )
        law.audit(*trial)
        replay_info, replay_tape, _, _ = law.deliver(*trial, 0)
        assert replay_info == info
        for key in t:
            np.testing.assert_allclose(replay_tape[key], t[key], rtol=0, atol=1e-10)
        np.testing.assert_array_equal(trial[2]["hand"][: len(h)], h)


def test_closed_path_and_noisy_meters():
    out = read.report()
    saved = json.loads((acquire.HERE / "read.json").read_bytes())
    assert out.keys() == saved.keys()
    for k, v in out.items():
        if k == "receipt":
            assert saved[k] == v
        else:
            np.testing.assert_allclose(v, saved[k], rtol=0, atol=1e-13)
    assert out["words_at_0"] == [[10] * 3, [12, 28, 10]]
    assert out["source_first"] == 5 / 12
    assert out["max_electric_error"] < 1e-11
    assert out["max_loop_error"] < 1e-11
    assert out["field"] > out["source_first"]


def test_kinetic_and_potential_by_matrix_drift():
    for name, arm in acquire.load():
        info, t, h = arm
        mesh = connection.Mesh(info)
        chart, _, g = read.first(arm)
        angles = (t["lo"][0] - t["hi"][0]) / np.sqrt(12)
        u = np.array(
            [ports.pulse(p, a) for p, a in zip(chart.port, angles, strict=True)]
        )
        np.testing.assert_allclose(mesh.force(u), 0, atol=1e-13)
        after, e = mesh.step(u, np.zeros_like(u), g)
        expected = 5 / 12 if name == "circuit" else 0
        assert abs(np.vdot(e, e).real / 10 - expected) < 1e-12

        def v(x):
            return 6 / 25 * (5 - mesh.loops(x).trace(axis1=1, axis2=2).real).sum()

        assert (
            abs(v(after) - v(u) - (read.report()["potential"] if expected else 0))
            < 1e-12
        )


def test_bad_ring_and_broken_commitment():
    arms = dict(acquire.load())
    i, t, h = arms["circuit"]
    t["rate"][1, 0, 2] += 1e-5
    with pytest.raises(AssertionError):
        read.compare(arms["blocked"], (i, t, h))
    row = json.loads(acquire.BOOK.read_bytes())["cases"]["circuit"]
    with pytest.raises(ValueError):
        acquire.runs.verify(row, t, h)
