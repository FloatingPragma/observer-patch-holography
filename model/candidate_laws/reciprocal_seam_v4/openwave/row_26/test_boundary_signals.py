import json

import numpy as np

from . import boundary_signals as m
from .history_check import compare


def test_replay_and_instrument():
    data = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        data,
        (
            "weights",
            "reset_certificate",
            "score",
            "held_score",
            "at_eighteen",
            "signed_even",
            "held_four",
            "entropy_change",
            "modular_change",
        ),
    )
    assert data["rank"]["reset_reduction_rank"] == 8
    a = m.matrix(False, m.RESET)
    assert np.linalg.matrix_rank(a) == 8
    assert np.linalg.matrix_rank(m.matrix(True, m.STOPS)) == 10
    assert np.linalg.matrix_rank(m.matrix(True, tuple(range(4, 20, 2)))) == 9
    assert sum(abs(c) for c in data["score"][1:]) < 55.43 * m.SCALE
    assert sum(abs(c) for c in data["at_eighteen"][1:]) < 4.625 * m.SCALE


def test_hidden_control_and_log_partition():
    from scipy.special import softmax

    data = json.loads(m.OUT.read_bytes())
    d = data["d"]
    controls = data["readings"]
    p = np.array(controls["reference"]["weights"]) / m.SCALE
    w = np.array(controls["max_hidden"]["weights"]) / m.SCALE
    cost = m.matrix(False, m.RESET) @ (np.array(data["reset_certificate"]) / m.SCALE)
    assert max(abs(softmax(np.log(d) - cost) - w)) < 1e-9
    assert 0.00321294 < p @ np.log(p / w) < 0.00321296
    control = m.fit()[0]
    trials, (a, b) = m.sr.inputs()
    delta = control - trials["reference"]
    for layer in [a, b, a, b]:
        for axis in [0, 4]:
            t = delta.reshape([3] * 10).trace(axis1=axis, axis2=axis + 5)
            assert np.linalg.norm(t) < 1e-11
        delta = layer @ delta @ layer.conj().T
    assert (
        abs(controls["max_hidden"]["held_four"] - controls["reference"]["held_four"])
        / m.SCALE
        > 0.00136
    )


def test_entropy_upper_bound_on_each_line_and_mixtures():
    d = json.loads(m.OUT.read_bytes())
    p = np.array(d["readings"]["reference"]["weights"]) / m.SCALE
    c = np.array(d["score"]) / m.SCALE
    costs = m.matrix(True, m.STOPS) @ c
    # Positive held line weights and the computed decomposition test
    # the log probabilities without using the reconstruction's own inverse.
    assert max(abs(costs + np.log(p / d["d"]))) < 1e-7
    for w in [np.eye(10)[3], np.ones(10) / 10, np.arange(10) / 45]:
        use = w > 0
        s = -w[use] @ np.log(w[use] / np.array(d["d"])[use])
        assert w @ costs > s
