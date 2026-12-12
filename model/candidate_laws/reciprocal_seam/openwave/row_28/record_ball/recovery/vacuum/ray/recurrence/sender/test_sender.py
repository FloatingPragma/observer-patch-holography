"""Independent source readings, free response and confidence checks."""

from fractions import Fraction as Q
import json
import math

import numpy as np

from . import read as r


def saved():
    return json.loads((r.HERE / "record.json").read_bytes())


def test_replay():
    assert r.measure() == saved()


def test_each_opening_and_unchanged_background():
    cat = json.loads(r.ray.marker.CAT.read_bytes())
    m = json.loads((r.ray.marker.FIELD / "manifest.json").read_bytes())
    words, targets = r.sharp(m)
    for a, b in cat["all_matched_openings"]:

        def replay(i):
            return r.ray.column(
                m, cat["source"], dict(zip(r.ground.SOURCES, words[i], strict=True))
            )[1]

        live, blank = replay(a), replay(b)
        for d, row in enumerate(targets):
            for i, x in enumerate(row):
                assert live[i + 2][70 + d] - blank[i + 2][70 + d] == x
    # A common arbitrary electric and magnetic shift on the final records cancels.
    _, _, C = r.ground.setup()
    rng = np.random.default_rng(30004791520251)
    e = rng.normal(size=(193, 2))
    e[:, 1] = e[:, 0]
    e[71, 0] -= 3
    b = np.repeat(rng.normal(size=(27, 1)), 2, axis=1)
    for t in range(1, 4):
        b -= C.T @ e / 3
        e += C @ b / 3
        if t > 1:
            for i, row in enumerate(targets):
                assert abs(e[70 + i, 0] - e[70 + i, 1] - float(row[t - 2])) < 1e-12


def test_joint_separation_without_equal_spacing():
    _, _, C = r.ground.setup()
    s = C.T @ C
    k, V = np.linalg.eigh(s)
    theta = np.arccos(1 - k / 18)
    a = C[71] @ V
    t = np.arange(3001)
    # E(t)=E(0)+ C sum B(j)/3. Sum sin(j theta) analytically.
    kernel = (np.sin(t[:, None] * theta / 2) * np.sin((t[:, None] + 1) * theta / 2)) / (
        np.sin(theta) * np.sin(theta / 2)
    )
    curve = np.abs(-3 + kernel @ (a * a) / 3)
    assert np.max(curve) <= 3 + 1e-10
    q = abs(curve - curve[2])
    v = abs(curve - curve[3])
    assert q[4] < 0.004 and v[1178] > 0.235
    early = q.copy()
    early[2] = np.inf
    best = np.minimum.accumulate(early)
    best[np.arange(3001) != 3] = np.minimum.accumulate(q)[np.arange(3001) != 3]
    gap = np.maximum(best, v)
    assert int(np.argmin(gap)) == 1178
    assert abs(float(gap.min()) - saved()["ordered_gap_floor"] / r.SCALE) < 1e-10


def test_subtraction_and_repeat_budget():
    for plan in saved()["plans"]:
        n = plan["per_arm_per_wait"]
        e = Q(plan["error"])
        assert n * e * e / 64 == Q(plan["tail_exponent"])
        # exp(x)>the first positive terms of its Taylor series.
        assert sum(
            Q(plan["tail_exponent"]) ** j / math.factorial(j) for j in range(20)
        ) > (600 if plan["calibrate"] else 400)
        bound = Q(plan["effective"])
        assert 2 * bound < Q(235, 1000)
        if plan["calibrate"]:
            for x in (Q(0), Q(3), Q(41, 27), Q(95, 81)):
                for s in (-1, 1):
                    for t in (-1, 1):
                        assert abs(3 * abs(x + s * e) / abs(3 + t * e) - x) <= bound
