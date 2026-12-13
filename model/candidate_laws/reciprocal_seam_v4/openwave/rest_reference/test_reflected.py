"""Independent ordered-mode replay using the original 2,048 contact priorities."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import reflected as r

SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay_and_mirrors():
    check(r.read(), SAVED)
    for name, sign in (("lower", 1), ("upper", -1)):
        row = SAVED[name]
        for arm in row["totals"]:
            assert max(abs(arm["K"]), abs(arm["P"])) < 1e-13
            assert abs(arm["magnitude"] - 2 * np.sqrt(23)) < 1e-13
        assert sign * row["signal"]["beat"] > 0.5448
        assert abs(row["control"]["beat"]) < 1e-13
        assert SAVED["phase_error"] < 0.052
        for key in ("signal", "control"):
            assert row[key]["visibility"] > 0.00081
            assert abs(row[key]["translation"]) < 1e-13


def native_modes(high):
    inertia = r.e.pair.gap.inertia
    doc = json.loads((r.e.pair.gap.guide.HERE / "guide.json").read_bytes())
    priorities = doc["priorities"]
    assert len(priorities) == 2048
    starts = np.array(SAVED["starts"])
    assert len(set(starts)) == 4
    prefix, parity = inertia.align(priorities)
    assert parity == 0 and len(prefix) == 40
    layers = [[] for _ in range(7)]
    ready = [0] * 2049
    for edge in sorted(range(2048), key=priorities.__getitem__):
        step = max(ready[edge : edge + 2])
        layers[step].append(edge)
        ready[edge] = ready[edge + 1] = step + 1
    launch = np.zeros((2049, 4, 7), complex)
    for j, start in enumerate(starts):
        launch[start : start + 5, j, 6] = 1 / np.sqrt(5)
        for i, p in enumerate(r.e.MOMENTA):
            t = inertia.parameter(1, p, high)
            for slot, parameter in [(i, t), (i + 3, 1 - t)]:
                x = np.array(
                    [inertia.study.amplitude((k,), parameter) for k in range(5)]
                )
                launch[start : start + 5, j, slot] = x / np.linalg.norm(x)
    end = launch.copy()
    for t, bonds in enumerate(prefix[::-1] + layers + prefix):
        left = np.array(bonds)
        delta = (end[left] - end[left + 1]) * (
            (1 - 1j if t < len(prefix) else 1 + 1j) / 2
        )
        end[left] -= delta
        end[left + 1] += delta
        supports = [np.flatnonzero(np.any(end[:, j, :], axis=1)) for j in range(4)]
        for a, b in combinations(sorted(supports, key=lambda x: x[0]), 2):
            assert 0 < a[-1] + 1 < b[0] < 2048
        assert not np.any(end[[0, -1]])
    return launch, end, starts


def test_all_native_rates():
    z = np.array([1, -1, 1j, -1j])
    for high, key in ((True, "upper"), (False, "lower")):
        launch, end, starts = native_modes(high)

        def compare(data, a, b):
            def event(v, d, ids):
                return np.prod([v[starts[j] + d, j, i] for j, i in enumerate(ids)])

            inner = np.prod(
                [
                    np.vdot(launch[:, j, i], launch[:, j, k])
                    for j, (i, k) in enumerate(zip(a, b, strict=True))
                ]
            )
            norms = 2 + 2 * (z * inner).real
            values = []
            for v, d in [(launch, 2), (launch, 4), (end, 2)]:
                lhs, rhs = event(v, d, a), event(v, d, b)
                values.append(abs(lhs + z * rhs) ** 2 / norms)
                # Mark the two arms, so each normalized mixture has norm factor 2.
                tagged = (abs(lhs) ** 2 + abs(rhs) ** 2) / 2
                assert abs(sum(z.conj() * 2 * tagged)) < 1e-14
            np.testing.assert_allclose(values, data["frequencies"], atol=1e-13, rtol=0)
            np.testing.assert_allclose(norms, data["norm_squared"], atol=1e-13, rtol=0)

        record = SAVED[key]
        for i, cal in enumerate(record["calibration"]):
            compare(cal, [6], [i])
        compare(record["signal"], [0, 0, 3, 3], [1, 2, 4, 5])
        compare(record["control"], [1, 2, 4, 5], [2, 1, 5, 4])
