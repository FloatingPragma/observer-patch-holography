import json

import numpy as np
import sympy as s

from . import rail_chart as r


def read(name):
    return json.loads((r.HERE / f"{name}.json").read_bytes())


def test_adaptive():
    data = read("rail_chart")
    for expected, (_, a, b, k, d, _) in zip(
        data["step_and_depth"], data["features"], strict=True
    ):
        blind = [a, None, None, None]
        if a in (0, 1):
            blind[1] = b
        elif a in (3, 4):
            blind[3] = d
        step, depth, feats = r.adaptive(blind)
        assert [step, depth] == expected and feats[3] == k
    assert max(v for k, v in data["distinct_fixed_subsets"].items() if len(k) <= 2) == 9


def test_no_forward_or_branch_pilots():
    reg = read("rail_signals")
    data = read("rail_chart")
    X = s.Matrix(data["features"])
    for h, raw in reg["panels"].items():
        pilots = [[z[i] for i in (0, 1, 2, 4, 5)] for z in raw["pilot"]]
        y, err, _ = r.predict(X, pilots)
        assert all(z[2] == z[3] for z in raw["pilot"])
        assert y.tolist() == data["panels"][h]["prediction"]
        # Reversal of the GA pilot falsifies the held comparison.
        corrupt = [[-z[0], *z[1:]] for z in pilots]
        wrong, _, _ = r.predict(X, corrupt)
        assert abs(wrong[7, 2] - raw["held"][7][2]) * 2 > err[7, 2]
        # Check all decoded counts against the independent matched bins.
        reference = {v[2]: i for i, v in enumerate(raw["held"])}
        for trial, bin_counts in zip(
            raw["trials"], data["panels"][h]["blind_counts"], strict=True
        ):
            counts = [0] * 11
            for v, n in trial:
                counts[reference[v]] += n
            assert counts == bin_counts


def test_no_global_reflection_selected():
    data = read("rail_chart")
    reg = read("rail_signals")
    c = 1 / np.sqrt(5)
    phi = (1 + np.sqrt(5)) / 2
    xyz = np.asarray(
        [(i, i % 2 + (2 * (i % 2) - 1) * z * phi, z) for i, z in data["step_and_depth"]]
    ) * np.sqrt([(1 + c) / 2, (1 - c) / 2, (1 - c) / 2])

    def gram(x):
        delta = np.array([x[j] - x[i] for i, j, *_ in reg["edges"]])
        return delta @ delta.T

    target = gram(xyz)
    wrong = xyz.copy()
    wrong[-1, -1] *= -1
    reflected = gram(wrong)
    np.testing.assert_allclose(target, gram(xyz * [1, 1, -1]))
    np.testing.assert_allclose(target[:6, :], reflected[:6, :])
    assert np.isclose(target[6, 9], 1) and np.isclose(reflected[6, 9], c)
    for panel in reg["panels"].values():
        n = np.asarray(panel["trits"])
        M = (n[:, :, 1] - n[:, :, 2]) / n[:, :, 1:].sum(axis=2)
        empirical = M @ M.T / 4
        assert abs(target - empirical).max() < 0.00047
        assert abs(reflected[6, 9] - empirical[6, 9]) > 0.55


def test_replay():
    assert json.loads(json.dumps(r.make())) == read("rail_chart")
