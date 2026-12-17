"""Independent checks on routing, conditional moments and the five cuts."""

import json
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ..journey.test_readings import assert_same
from . import path
from . import shells as s


def saved():
    return json.loads(Path(__file__).with_name("receipt.json").read_text())


def test_replay():
    receipt = s.run()
    assert_same(receipt, saved())
    for row in receipt["stops"]:
        assert abs(row["observed"]["r2"] - row["predicted_r2"]) < 0.008
    for row in receipt["held_cuts"]:
        expected = row["prediction"]
        tol = sum(row["sampling_bounds"].values()) + abs(row["readout_shift"])
        assert abs(row["source_response"] - expected) < tol
        assert min(row["with_erasure"], row["uniform_radius"]) - expected > 4 * tol
    assert abs(receipt["no_local_phase"]["r2"] - 9 / 16) < 0.007
    assert abs(receipt["no_local_phase"]["r4"] - 31 / 80) < 0.007
    assert receipt["dephased"]["r2"] < 1e-6


def test_first_three_full_words():
    for origin, code in enumerate(saved()["first_three_word_codes"]):
        g = path.prepare(origin)
        vec = np.array([[1, 0, 0, 0]], complex)
        for setting in code:
            if setting % 8 < 6:
                g = path.walk(path.move(*path.PAIRS[setting % 8])) @ g
            for i in range(4):
                g = path.walk(path.phase(i) * ((setting // (8 * 4**i)) % 4)) @ g
            s.step(vec, np.array([setting]))
        assert abs(abs(np.vdot(g, path.BASIS @ vec[0])) - 1) < 5e-12
        for axis, mean in zip("XYZ", s.angular(vec)[0], strict=True):
            p = abs(path.walk(path.analyze(axis)) @ g) ** 2
            assert abs(p[:4].sum() - p[4:].sum() - mean) < 8e-12


def test_exact_average_one_round_arbitrary_entrance():
    for values in ((0, 3, 2, 1), (1, 0, 0, 0), (2, 1, 2j, 1j), (3 + 2j, 1, 1j, 2 - 1j)):
        v = values / np.linalg.norm(values)
        prob = abs(v) ** 2
        z = prob @ prob
        f = prob[0] * prob[3] + prob[1] * prob[2]
        phases = np.array(list(product([1, -1, 1j, -1j], repeat=4)))
        init = np.repeat(phases * v, 8, axis=0)
        s.step(init, np.arange(len(init)), False)
        r = abs(init) ** 2
        z1 = (r**2).sum(axis=1).mean()
        f1 = (r[:, 0] * r[:, 3] + r[:, 1] * r[:, 2]).mean()
        assert abs(z1 - 11 * z / 16 - 1 / 8) < 1e-14
        assert abs(f1 - f / 2 + z / 32 - 1 / 16) < 1e-14
        all_outputs = (init[:, None, :] * phases).reshape(-1, 4)
        r2 = np.sum(s.angular(all_outputs) ** 2, axis=1).mean()
        assert abs(r2 - 1 + 4 * f1) < 2e-14


def test_kernel_by_integration():
    for row in saved()["held_cuts"]:
        r = row["aperture"]
        expected = quad(lambda x, r=r: 3 * x * x * s.kernel(x, r), 0, r, epsabs=1e-13)[
            0
        ]
        flat = quad(lambda x, r=r: s.kernel(x, r), 0, r, epsabs=1e-13)[0]
        assert abs(expected - row["prediction"]) < 1e-12
        assert abs(flat - row["uniform_radius"]) < 1e-12
        assert abs(s.kernel(0, r) - r / (1 + sqrt(1 - r**2))) < 1e-14
        assert s.kernel(1.002, r) == 0


def test_sharp_reset_and_readiness():
    rec = saved()
    for i in range(8):
        pre = path.walk(path.reset(i))[:, i]
        assert abs(abs(pre[3]) - 1) < 1e-12
    assert len(rec["registration"]["homes"]) == 8
    assert rec["costs"]["with_source_check"] == 2 * s.WORDS * 512
    assert rec["costs"]["all_primaries_including_no_phase"] == 21 * s.WORDS * s.SHOTS
    assert 0.4997 < rec["registration"]["probability"] * 0.5 < 0.5
    b0, f0, b1, f1 = rec["source"]["BD_and_flip_counts"]
    assert abs(f0 / b0 - 0.5) < 0.001 and abs(f1 / b1 - 0.5) < 0.001
