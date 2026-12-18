"""Check both generators, the compiled success filters, and fresh detector trials."""

import json
from math import pi
import os
from pathlib import Path

import numpy as np
import pytest

from .....seeded_replay import check_draws
from . import apparatus as a, release as r, reader as d


def records():
    return json.loads(r.OUTPUT.read_bytes())


def test_replay():
    check_draws(records(), json.loads(r.render(r.experiment())),
                "0b77d0410df04e0d56b7920cb3a20b3ac86f5d3b1520214d8ebe68e278bc48b8")


def test_collider():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT to repeat the two preparations on the Collider")
    check_draws(records(), r.experiment(Path(root)),
                "0b77d0410df04e0d56b7920cb3a20b3ac86f5d3b1520214d8ebe68e278bc48b8")


def test_sender_exactly():
    # All numbers in this circuit are small dyadic Gaussian rationals.
    for name in a.FORMS:
        v, hits = a.run_small(a.launch(name))
        expected = a.prediction(name)
        np.testing.assert_array_equal(a.column(v), expected)
        assert np.vdot(expected, expected).real == hits[-1] == np.vdot(v, v).real
        assert np.all(np.diff(hits) <= 0)
        rate = {"sum": 3/2048, "difference": 1/512}.get(name, 7/512)
        assert hits[-1] == rate
        actual, native = r.prepare(-2, a.launch(name))
        np.testing.assert_allclose(native, hits, atol=1e-12, rtol=0)
        assert abs(abs(np.vdot(actual, expected))-rate) < 1e-13


def test_adjoint_including_outside():
    # Test the reciprocal detector on an arbitrary input with weight outside the code.
    rng = np.random.default_rng(202612171817)
    x = rng.normal(size=56) + 1j*rng.normal(size=56)
    x /= np.linalg.norm(x)
    for name, plan in r.programs().items():
        v, _ = a.run_small(plan)
        out, _ = a.run_small(a.adjoint(plan), a.embed(x))
        assert abs(out[0, 1]-np.vdot(a.column(v), x)) < 1e-14


def test_three_columns_and_work():
    order = sorted(range(7), key=a.registration()["ranks"].__getitem__)
    sector = a.source.p.law.Sector([a.source.EDGES[i] for i in order],
                                   dict.fromkeys(a.source.HOMES, 1) | {a.source.HOMES[0]: 5},
                                   [-2]*7)
    assert tuple(tuple(order[j] for j in g) for g in sector.layers) == r.FREE
    assert np.allclose(d.Q.conj().T @ d.Q, np.eye(3))
    assert np.allclose(r.sector(-2).electric, 68/108)
    for key, target in d.PROBES.items():
        v, _ = a.run_small(r.programs()[key])
        x = a.column(v)
        np.testing.assert_allclose(abs(np.vdot(x/np.linalg.norm(x), d.Q @ target)), 1, atol=1e-13)
    for layers in (r.FREE, r.BANKS):
        v = d.Q.copy()
        bill = np.zeros((3, 3), complex)
        for group in layers:
            h = r.matching(-2, group) - np.eye(56)*68/108
            bill += v.conj().T @ h @ v
            # Explicitly apply the primitive dyadic contact rule to all three columns.
            steps = [(k, 1) for k in group]
            v = np.stack([a.column(a.run_small(steps, a.embed(x), size=8)[0]) for x in v.T], axis=1)
        np.testing.assert_allclose(v, d.Q @ d.STEP, atol=1e-14, rtol=0)
        expected = np.diag([0, pi/2, pi/2])
        np.testing.assert_allclose(bill, expected, atol=1e-13, rtol=0)


def test_tomography():
    # Test arbitrary mixtures with active coherence, independent of the preparations.
    rng = np.random.default_rng(33)
    for _ in range(10):
        v = rng.normal(size=(3, 2)) + 1j*rng.normal(size=(3, 2))
        v /= np.linalg.norm(v)
        x = np.array([sum(abs(d.PROBES[k].conj() @ v)**2) for k in r.READERS])
        for n in range(4):
            expected = np.sum(abs(d.Q @ np.linalg.matrix_power(d.STEP, n) @ v)**2, axis=1)
            np.testing.assert_allclose(d.prediction(np.repeat(x[:, None], 3, axis=1), n)[:, 1],
                                       expected, atol=1e-13, rtol=0)
    with pytest.raises(ValueError):
        d.prediction(np.ones((8, 3)))


def test_detector_control():
    # Check separate ranks of position effects. The joint instrument uses both markers.
    index = np.array(a.LOCATIONS)
    for extra, joint, marginal in [(False, 7, 5), (True, 9, 7)]:
        effects = []
        for n in range(4):
            z = d.Q @ np.linalg.matrix_power(d.STEP, n)
            effects.append(d.effects(z.conj()))
            if extra:
                w = r.unitary(-2, ((5,),)) @ z
                effects.append(d.effects(w.conj()))
        full = np.vstack(effects)
        singles = np.array([e[index[:, k] == i].sum(axis=0) for e in effects
                            for k in (0, 1) for i in range(8)])
        assert np.linalg.matrix_rank(full, tol=1e-10) == joint
        assert np.linalg.matrix_rank(singles, tol=1e-10) == marginal


def test_counts():
    doc = records()
    assert doc["registration"] == a.registration() and doc["trials"] == r.N
    data = doc["balanced"]
    for mode in ("balanced", "detuned"):
        for name, row in doc[mode]["helpers"].items():
            assert sum(row) == r.N and min(row) >= 0
            assert len(row) == 1+sum(n == 0 for k, n in r.programs()[name])
        for shot in doc[mode]["shots"].values():
            assert sum(shot["positions"]) == r.N
            assert all(min(pair) >= 0 and sum(pair) <= r.N for pair in shot["returns"])
    for name in r.programs():
        a0, _, b0 = d.question(data, name)[:3].sum(axis=0)
        if name == "sharp":
            assert 0.049 < a0 < 11/224 < b0 < 0.05
        else:
            assert 0.99 < a0 < 1 < b0
    held = list(d.holds(data))
    assert len(held)*56 == 896
    for _, x, y in held:
        assert np.all(x[:, 0] <= y[:, 2]) and np.all(y[:, 0] <= x[:, 2])
        assert d.variation(x, y)[2] < 0.005
    for key in ("pilot", "other", "reverse", "split", "sharp"):
        for flag in ("balanced", "detuned"):
            u, v = [d.positions(doc[flag], key+"_"+stop) for stop in ("report", "late")]
            lo, _, hi = d.variation(u, v)
            if flag == "balanced" and key != "sharp":
                assert hi < 0.0008
            else:
                assert lo > 0.34
