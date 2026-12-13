"""Verify the stopped phase comparison with direct unitaries and bad timing."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import outgoing as o
from . import passage as p


def test_replay():
    check(o.read(), json.loads(Path(o.__file__).with_suffix(".json").read_bytes()))


@pytest.mark.parametrize("n", [1, 2])
def test_isolated(n):
    rng = np.random.default_rng(195)
    dim = len(p.coordinates(n)[0])
    a = p.unit(rng.standard_normal(dim) + 1j * rng.standard_normal(dim))
    np.testing.assert_allclose(
        o.rotate(a[:, None], n)[:, 0], p.flight(a, n, 1), atol=1e-13, rtol=0
    )


def test_gap_identity_and_bad_control():
    # Independent test with arbitrary incoming alternatives. Restricting
    # the bra is enough for a free factor on the ket inside its support.
    rng = np.random.default_rng(960)
    x, y, z = p.indices()
    j = y * (y - 1) // 2 + x
    a = p.unit(rng.normal(size=len(x)) + 1j * rng.normal(size=len(x)))
    b = p.flight(a, 3, 1)
    m = np.zeros((19900, 200), complex)
    m[j, z] = a
    isolated = o.rotate(m, 2)
    for k in (0, 10):
        prior = m * (np.arange(200)[None, :] - p.coordinates(2)[1][:, None] >= k)
        probe = o.rotate(prior.T, 1).T
        residual = abs(np.vdot(probe[j, z], b) - np.vdot(prior, isolated))
        if k:
            assert residual < 2e-12
        else:
            assert residual > 1e-4


def test_pulse_comparison():
    all_rows = json.loads(Path(o.__file__).with_suffix(".json").read_bytes())
    for row in all_rows["results"]:
        reading = row["panels"][1]
        assert reading["minimum_gap"] == 10
        if row["split"]:
            assert reading["compared"]["angle"] < 0
        else:
            assert abs(reading["compared"]["angle"] - row["input"]["angle"]) < 5e-6
            assert reading["compared"]["modulus"] > 0.9994
        assert abs(sum(row["weights"][0]) - 8) < 1e-11
        assert abs(sum(row["weights"][1]) - 8) < 1e-11


def test_isolation_bound():
    results = json.loads(Path(o.__file__).with_suffix(".json").read_bytes())["results"]
    assert p.reported_lower(0.9596754325691587) == results[0]["continuation"]["bound40"]
    for r in results:
        b = r["continuation"]
        distance = np.sqrt(2 * (b["accepted"] - b["return_modulus"]))
        assert abs(distance - b["chord"]) < 1e-12
        for k in (20, 40):
            escape = np.sqrt(b["accepted"] - b["initial"]) + k * distance
            lower = max(0.0, b["accepted"] - escape**2)
            assert 0 <= lower - b[f"bound{k}"] < 1e-8
        assert b["bound40"] <= b["direct40"] + b["omitted"] + 1e-11
        if r["split"]:
            assert b["direct40"] + b["omitted"] < 0.004
        else:
            assert b["bound40"] > 0.81 and b["bound20"] > 0.94
            assert b["direct40"] > 0.997
