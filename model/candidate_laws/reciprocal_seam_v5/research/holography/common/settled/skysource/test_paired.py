"""Independent checks on the six-seat spectrum and ten calibrations."""

import json
from fractions import Fraction as F

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skysource import (
    paired as p,
)


def inverse(matrix):
    # Exact left inverse, no floating-point rank decisions.
    a = [list(row) + [F(i == j) for j in range(10)] for i, row in enumerate(matrix)]
    for i in range(10):
        j = next(j for j in range(i, 10) if a[j][i])
        a[i], a[j] = a[j], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(10):
            if i != j:
                a[j] = [v - a[j][i] * w for v, w in zip(a[j], a[i], strict=True)]
    return [row[10:] for row in a]


def test_calibrations():
    rec = json.loads((p.HERE / "result.json").read_text())
    assert p.entrance()["manifest"] == rec["registration"]["manifest"]
    A = []
    for label, w in p.turns().items():
        reg = rec["native"][label]
        n, d, _ = p.inferred(w)
        p.close(n, np.array(list(map(float, map(F, reg["n"])))))
        assert p.rat(d) == reg["d"]
        f = list(map(F, reg["n"]))
        assert f[0] ** 2 - sum(x * x for x in f[1:]) == 1
        assert 3 * f[0] < 4
        A.append([(1 if a == b else 2) * f[a] * f[b] for a, b in p.COORDS])
    inv = inverse(A)
    assert max(sum(map(abs, row)) for row in inv) == F(224, 13)
    assert list(map(sum, inv)) == [1, 0, 0, 0, -1, 0, 0, -1, 0, -1]


def test_empty_arms_and_orthogonal_markers():
    for w in p.turns().values():
        p.close(p.read_lines(w, 0, [0, 0, 1], 1), [1, 0, 0, 0, 0, 0, 0])
        p.close(p.read_lines(w, 1, [0, 0, 1], 1)[4:6], 0)
        p.close(p.compare(w, 1, [0, 0, 0])[0], 0)
    p.close(p.read_lines("", 1, [0, 0, 1], -1), [0, 0, 0, 0.25, 0.25, 0.25, 0.25])


def test_full_energy_changes_at_same_direction():
    # Same transmission probabilities. Only the outgoing basis is turned.
    p.close(p.inferred("u")[0], p.inferred("")[0])
    for w, whole in [("", -9 / 16), ("u", 0)]:
        score = p.compare(w, 0.5, [0, 0, 0.75])
        p.close(score, [-9 / 32, whole, 0.5, 7 / 64])
    p.close(p.compare("u", 0.5, [0, 0, 0.75], True)[0], 0)


def test_different_exposures():
    data = p.reference_trials()
    raw = data["rest"]["parallel"]["probabilities"]
    assert list(map(F, raw)) == [F(i, 256) for i in (128, 0, 0, 107, 7, 7, 7)]
    assert data["Z+"]["one_filter_middle_k"] == "-81/128"
    assert data["Z-"]["one_filter_middle_k"] == "9/128"
    assert F(data["Z+"]["scores"][2]) / F(data["Z-"]["scores"][2]) == F(29, 11) ** 2
    assert max(v["simultaneous_bound_k"] for v in data.values()) < 0.017


def test_holdouts_and_contrasts():
    for design in p.audit_frames()["predictions"].values():
        assert len(design) == 10 and {d["middle"] for d in design} == {"-9/32"}
    rec = p.moving_tests()
    assert rec["held"][1]["unused_bits"] == "1/128"
    assert rec["held"][5]["blind_rail_swap"] != rec["held"][5]["score"]
    assert rec["fixed_volume"]["held_pilot_k_per_p"] > 0.32
    assert rec["fixed_volume"]["action_k_per_p"] < 0.10
