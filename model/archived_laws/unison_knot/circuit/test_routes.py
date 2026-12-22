"""Independent checks on the route, hands, price and records."""

import json
import numpy as np
import pytest

from ...unison_loom import connection
from ...unison_spindle import law as spindle
from .. import law, runs
from . import compare, detour, spaced, exit as depart, seal, returning, return_read


def close(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            close(x[k], y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            close(a, b)
    elif isinstance(x, float):
        assert x == pytest.approx(y, abs=1e-11, rel=0)
    else:
        assert x == y


def test_all_seals():
    result = compare.report()
    close(result, json.loads((seal.HERE / "compare.json").read_bytes()))
    assert result["free"]["short"]["total"] == result["free"]["long"]["total"]
    assert result["free"]["different_seals"] == [6]
    assert result["separate"]["work_difference"] == pytest.approx(1 / 3)
    assert result["repeats"]["complete_matches"] == 7
    assert len(result["repeats"]["different_seals"]) == 16
    assert result["failed_signs"][0] != result["failed_signs"][1]


def test_independent_circuit_cost():
    for driver in (spaced, depart):
        pair, _ = next(compare.groups(driver))
        for arm, path in zip(pair, (detour.SHORT, detour.LONG), strict=True):
            i, t, h = arm
            mesh = connection.Mesh(i)
            links = np.tile(np.eye(5, dtype=complex), (30, 1, 1))
            e = np.zeros_like(links)
            for k in range(2):
                w = compare.rows_by_edge(arm, k)[:, 0]
                gain = w // 3 % 3 - w // 27
                # Source-first change with the force held fixed.
                kicked = e + gain[:, None, None] * connection.Y
                charge = (np.vdot(kicked, kicked) - np.vdot(e, e)).real / 10
                cost, _ = compare.trace(arm, path, driver == depart)
                assert charge == pytest.approx(cost[("first", "second")[k]])
                links, e = mesh.step(links, e, gain)
            V = 6 / 25 * (5 - mesh.loops(links).trace(axis1=1, axis2=2).real).sum()
            assert float(V + np.vdot(e, e).real / 10) == pytest.approx(
                cost["closing_KV"]
            )


def test_compatible_free_measurements():
    # An orthogonal decomposition for every single hand. The controlled
    # sign commutes with all tensor products of these projectors.
    G = spindle.G
    double = np.diag([0.0, 0.0, 0.0, 1.0, 1.0])
    tangent = G - spindle.RATIO * double
    axial = np.eye(5) - tangent - double
    Q = (axial, tangent, double)
    controlled = np.eye(25) - 2 * np.kron(double, double)
    plus = np.array([1.0, 0.0, 0.0, 1.0, 0.0]) / np.sqrt(2)
    for p in Q:
        compare.equal(p @ p, p)
        compare.equal(spindle.STEP @ p, p @ spindle.STEP)
        compare.equal(connection.Y @ p, p @ connection.Y)
        compare.equal(np.linalg.norm(p @ plus), np.linalg.norm(p @ spindle.STEP @ plus))
        for q in Q:
            compare.equal(controlled @ np.kron(p, q), np.kron(p, q) @ controlled)
    # A coherent analyser would not support the same argument.
    assert (
        np.linalg.norm(np.outer(plus, plus) @ double - double @ np.outer(plus, plus))
        > 0.1
    )


def test_return_held_out():
    report = return_read.report()
    close(report, json.loads((seal.HERE / "return_read.json").read_bytes()))
    assert report["meter_interval"][0] < 0 < report["meter_interval"][1]
    assert report["discordant"] == [14, 0]
    assert report["settlements"] == 292
    assert report["whole_agrees"] and report["drop_agrees"] and report["resolved"]
    for route in report["routes"].values():
        assert route["work_agrees"] and route["bracket_agrees"]
        assert route["inside"] and route["with_allowance"]
    p = [return_read.probability(m) for m in np.linspace(-0.75, 1.75, 101)]
    assert max(np.diff(p)) < 0
    with pytest.raises(ValueError, match="off branch"):
        return_read.infer(np.full(128, 3.0))


def test_tamper_and_replay():
    for driver in (detour, spaced, depart, seal, returning):
        key, (i, t, h) = next(driver.load())
        kwargs = dict(
            source=driver.Opening(key, None).source
            if driver == returning
            else driver.Opening(key).source,
            instrument=getattr(driver, "detector", None),
        )
        trial = law.simulate(0, driver.SEED, late=True, **kwargs)
        law.audit(*trial)
        info, tape, signs, _ = law.deliver(*trial, 0)
        assert info == i
        for name in t:
            compare.equal(tape[name], t[name])
        compare.equal(signs, h)
        header = json.loads(driver.BOOK.read_bytes())["cases"][key]
        wrong = dict(t, lo=t["lo"].copy())
        wrong["lo"][0, 3] *= -1
        with pytest.raises(ValueError):
            runs.verify(header, wrong, h)
