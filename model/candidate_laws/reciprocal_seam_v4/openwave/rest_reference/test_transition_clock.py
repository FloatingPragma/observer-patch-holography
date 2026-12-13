"""Independent two-time interference, marker controls and precision."""

import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import transition_clock as t

DATA = json.loads(Path(t.__file__).with_suffix(".json").read_bytes())
REF = json.loads(Path(t.c.__file__).with_suffix(".json").read_bytes())


def test_replay_and_margins():
    check(t.read(), DATA)
    assert len(DATA["panels"]) == 12
    eps = 39 * t.c.BUDGET
    assert eps < 0.000783
    for key, p in DATA["panels"].items():
        assert p["gain"] < 39
        assert 0.111 < p["initial"]["read"] < 0.134
        assert abs(p["lower_control"]["read"]) < 1e-8
        for n, trial in zip((1, 22, 23), p["comparisons"], strict=True):
            assert trial["sweeps"] == n
            a, b = trial["plus"], trial["minus"]
            difference = a["read"] - b["read"]
            assert abs(difference - trial["phase_prediction"]) < 1e-8
            assert abs(a["read"] + b["read"] - p["initial"]["read"]) < 1e-8
            if n == 1:
                assert difference - trial["duration_prediction"] > 0.0117
                assert trial["duration_prediction"] > 0
            else:
                assert difference > 0.031 and trial["duration_prediction"] < -0.026
            assert eps + 0.135 * 4 * n * REF["panels"][key]["duration_radius"] < 0.00155


def test_parity_and_timing_mark():
    for key, ref in REF["panels"].items():
        s, _ = t.c.launch_floor.setup(ref["setting"])
        _, u, _ = t.c.lapse.visits(s)
        # Select the lowest mode in each neutral parity without using the gap.
        p = np.eye(6)[
            [s.words.index(tuple({0: 4, 4: 0, 5: 5}[x] for x in w)) for w in s.words]
        ]
        vectors = []
        for parity in (1, -1):
            _, v = np.linalg.eigh(parity * p)
            v = v[:, -3:]
            lam, tiny = np.linalg.eig(v.T @ u @ v)
            vectors.append(v @ tiny[:, np.argmin((-np.angle(lam)) % (2 * np.pi))])
        e, o = vectors
        upper = np.diag((np.array(s.words)[:, 2] == 4).astype(float))
        for row in DATA["panels"][key]["comparisons"]:
            flight = np.linalg.matrix_power(u, row["sweeps"])
            arms = np.array([flight @ upper @ e, upper @ flight @ e])
            marked = sum(abs(arms @ o.conj()) ** 2) / 4
            assert abs(2 * marked - DATA["panels"][key]["initial"]["target"]) < 1e-12
            for sign, port in ((1, "plus"), (-1, "minus")):
                x = (arms[0] + sign * arms[1]) / 2
                assert abs(np.vdot(x, x) - row[port]["rates"][0]) < 1e-12
                assert abs(abs(np.vdot(o, x)) ** 2 - row[port]["read"]) < 1e-8
