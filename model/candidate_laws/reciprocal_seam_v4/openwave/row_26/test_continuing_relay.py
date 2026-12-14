"""Replay the sequence and check two potentially misleading changes in procedure."""

import json

import numpy as np
import pytest

from . import continuing_relay as m

DATA = json.loads(m.OUT.read_bytes())


def test_schedule_and_rates():
    assert m.read() == DATA
    path = DATA["chart"]["holders"]
    trials = DATA["protocol"]
    assert len(trials) == 14 and trials[-1]["end"] == 40
    assert sorted(
        (path.index(x["sender"]), path.index(x["receiver"])) for x in trials
    ) == [(a, b) for a in range(5) for b in range(5) if abs(a - b) in (1, 2)]
    for x in trials:
        if "hit" in x:
            t = x["launch"]
            assert (x["hit"], x["reply"], x["end"]) == (t + 2, t + 3, t + 5)
    for table in DATA["joint_rates"].values():
        dd = np.einsum("nij,i,j->n", np.array(table) / m.UNIT, [1, -1], [1, -1])
        assert min(dd) > 0.026 and max(dd) < 0.042
        # Replacing the launch preparation before every echo gives a different answer.
        assert dd[5] - dd[0] > 0.002
    assert DATA["measured_proper_times"] is DATA["measured_extra_delay"] is None


def test_no_remote_condition_on_end_probe():
    # Even a missed reply leaves a local record. Sum both outcomes explicitly
    # using a correlated witness and compare the averaged instrument.
    v = np.zeros(243, complex)
    v[[0, 242]] = [1, 1j]
    state = np.outer(v, v.conj()) / 2
    out = np.zeros_like(state)
    for y in m.live.v.settings():
        p = m.replace(2, m.live.EYE, y)
        q = np.eye(243) - p
        out += (p @ state @ p + q @ state @ q) / 12
    np.testing.assert_allclose(out, m.terminal(state, 2), atol=1e-14, rtol=0)
    assert abs(out[0, 242] - state[0, 242]) > 0.24


def test_one_visit_earlier_control():
    # No uniform lower bound on the middle echo with immediate reply.
    i, j = 1, 3
    w = m.live.witness(i, j)
    assert np.vdot(w, m.live.roundtrip(i, j, 0) @ w).real < 0
    assert np.vdot(w, m.live.roundtrip(i, j, 1) @ w).real >= 3456


def test_wrong_appointment(monkeypatch):
    monkeypatch.setattr(m, "ECHO", (m.ECHO[1], m.ECHO[0], *m.ECHO[2:]))
    with pytest.raises(AssertionError):
        list(m.script())
