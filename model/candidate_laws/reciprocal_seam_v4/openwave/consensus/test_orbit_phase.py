"""Check the local meters, phase orientation and an independent rank model."""

import copy
import json
from math import exp, pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import orbit_phase as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay_and_budget():
    check(m.read(), DATA)
    assert DATA["budget"]["held"] < 0.016
    assert DATA["budget"]["conditional"] < 0.019
    assert DATA["budget"]["omitted"] < 0.014
    assert DATA["terminal"] + 0.019 < 0.26 < DATA["omitted"]["lower"] - 0.014
    assert 2 * 137 * exp(-2 * 2**36 * m.EPS**2) < 0.001


def test_joint_meters_and_word_rows():
    s, _ = m.twins.d.sector(DATA["chart"], m.twins.ZERO)
    idx = m.SHARP
    recovered = [1, 1]
    for j, layer in enumerate(s.layers):
        energy, meter = m.joint(s, layer, pi / 4, 1 / 108)
        h = s._generator(layer)
        np.testing.assert_allclose(meter @ meter.T, np.eye(15), atol=1e-14, rtol=0)
        np.testing.assert_allclose((meter.T * energy) @ meter, h, atol=1e-14, rtol=0)
        row = expm(-1j * h)[idx]
        assert np.count_nonzero(abs(row) > 1e-12) == 2**j
        for k, record in enumerate(DATA["runs"]):
            probe = record["visits"][j]["conditional"]
            z = row[idx]
            assert len(probe["interferences"]) == 2**j - 1
            for trial in probe["interferences"]:
                a, b, c, d = trial["ports"]
                z += row[trial["other"]] * complex(a - b, c - d) / (2 * probe["sharp"])
            recovered[k] *= z
    for lamp, run in zip(recovered, DATA["runs"], strict=True):
        assert abs(lamp - m.closure(run)[0]) < 1e-12


def test_density_cycle_and_held_response():
    s, _ = m.twins.d.sector(DATA["chart"], m.twins.ZERO)
    steps, v, _, _, _ = m.twins.spectrum(DATA["chart"])
    for k, run in zip(m.PAIR, DATA["runs"], strict=True):
        rays = [step @ v[:, k] for step in steps[:3]]
        rho = [np.outer(x, x.conj()) for x in rays]
        actual = np.trace(rho[0] @ rho[1] @ rho[2])
        lam, _, cyclic = m.closure(run)
        assert abs(cyclic - actual) < 1e-13
        assert np.linalg.norm(steps[-1] @ v[:, k] - lam * v[:, k]) < 1e-12
        rotated = [
            x * np.exp(1j * t) for x, t in zip(rays, [2.1, 0.4, -0.7], strict=True)
        ]
        np.testing.assert_allclose(
            m.cyclic(rotated), run["cyclic_ports"], atol=1e-14, rtol=0
        )
        # Reversing the permutation changes the sign of the imaginary part.
        reverse = m.cyclic(rays[::-1])
        assert abs(reverse[1] + run["cyclic_ports"][1] - 1) < 1e-13
    rank = m.twins.d
    u, fields = rank.prediction(m.twins.ZERO, pi / 4, 1 / 108)
    order = [
        s.words.index(tuple(5 if rank.SITES.index(x) in pair else 1 for x in s.owners))
        for pair in rank.PAIRS
    ]
    trial = v[order][:, m.PAIR].sum(1) / np.sqrt(2)
    direct = (1 + fields[:, -1] / 4) @ abs(
        np.linalg.matrix_power(u, m.SWEEPS) @ trial
    ) ** 2
    assert abs(DATA["predicted"]["lower"] - direct) < 1e-13
    assert DATA["predicted"]["difference"] > 0 > DATA["omitted"]["difference"]
    assert abs(DATA["omitted"]["lower"] - direct) > 0.17


def test_unresolved_comparison_rejected():
    bad = copy.deepcopy(DATA["runs"][0])
    bad["cyclic_ports"] = [0.5, 0.5]
    with pytest.raises(ValueError, match="resolved"):
        m.closure(bad)
