"""Independent primary and transfer controls, with every failure included."""

from itertools import product
import json
import os
from pathlib import Path

import numpy as np
import pytest

from .....seeded_replay import check_draws
from . import experiment as e, line, reader, source as s, transfer as t


def test_recorded_and_reachable_fields():
    archive = s.audit()
    assert archive["internal"] == {"0": 100, "1": 14, "3": 8, "4": 15}
    assert archive["fields_along_links"] == [0]*9+[4, 4]
    assert archive["final_loads"] == [1, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 2]
    fields = {v.flux for a, b in s.law.STOCKS for v in s.law.write(a, b, 0)}
    charges = set(s.law.Q)
    assert fields == {i-j for i in charges for j in charges} == {-4, -3, -1, 0, 1, 3, 4}
    assert {v % 4 for v in fields} == {0, 1, 3}


def test_best_by_exhaustion_on_world():
    rank = line.register()["world"]["ranks"]
    leaves = s.spares("world")
    candidates = []
    for bits in product((0, 1), repeat=len(rank)-1):
        route = (0,)+bits
        stops = [j for j in range(1, len(route)) if route[j] and
                 (not route[j-1] or rank[j-1] < rank[j])]
        if all(leaves[j] and leaves[j][0] > rank[j] for j in stops):
            h = np.cumsum(1-2*np.asarray(route))
            candidates.append((max(abs(h)), sum(h*h), len(stops), route))
    assert min(candidates)[-1] == s.best(rank, leaves)
    assert min(candidates)[0] == 2


def test_all_primary_rates():
    doc = json.loads(s.OUTPUT.read_bytes())
    assert doc["openings"] == line.register() and doc["archive"] == s.audit()
    assert doc["seed"] == s.SEED and doc["trials"] == s.TRIALS
    for name, row, times, prob, fields in s.probabilities():
        raw = doc["shots"][name]
        assert row == raw["plan"] and times == raw["services"]
        for key, target in (("charge", prob), ("field", fields)):
            np.testing.assert_allclose(np.asarray(raw[key])/s.TRIALS, target,
                                       rtol=0, atol=4/np.sqrt(s.TRIALS)+1e-10)
        cost, pos, flux = s.read(raw)
        assert abs(pos-flux) < 0.001
        assert cost == {"world": 8, "world_plain": 1, "sphere": 90, "sphere_plain": 2}[name]
    for key in ("world", "sphere"):
        assert s.read(doc["shots"][key])[2] > s.read(doc["shots"][key+"_plain"])[2]+1.5


def test_conditional_transfer_and_failure_weights():
    doc = json.loads(t.OUTPUT.read_bytes())
    old = json.loads(e.OUTPUT.read_bytes())
    assert doc["openings"] == line.register() and doc["seed"] == t.SEED and doc["trials"] == t.N
    records, jobs = t.prepare()
    for (name, plan), job in zip(records.items(), jobs, strict=True):
        row = doc["shots"][name]
        assert 5 not in plan["stock"]
        weights = plan.pop("weights")
        for key, entry in plan.items():
            assert row[key] == entry
        n = len(row["indices"])+1
        assert job["initial"] == [-2]*(n-1)
        fair = weights[:len(row["visits"])]
        assert abs(np.prod(fair)-1/8) < 1e-14
        assert min(weights[len(fair):]) > 0.997
        result = t.read(row)
        assert 0.12 < result["rate"] < 0.125
        assert abs(np.prod(weights)-result["rate"]) < 4/np.sqrt(t.N)
        raw = np.array(row["motion"]+row["delays"])
        wanted = -np.diff(np.r_[1, np.cumprod(weights)])
        np.testing.assert_allclose(raw[:, :-n]/t.N, np.broadcast_to(wanted, raw[:, :-n].shape),
                                   atol=4/np.sqrt(t.N)+1e-10, rtol=0)
        # Compare all stops with the earlier independently prepared release.
        u = np.eye(n)
        for step in line.oph(job):
            u = step @ u
        phase, motion = e.answers(u)
        np.testing.assert_allclose(result["p"][:-e.STOPS], motion[row["services"]],
                                   rtol=0, atol=result["radius"])
        np.testing.assert_allclose(result["p"][-e.STOPS:], phase, rtol=0, atol=result["radius"])
        original = old["shots"]["world12_opposite" if n == 12 else "sphere96"]
        np.testing.assert_allclose(result["p"][-e.STOPS:], reader.rates(original["readings"]["P"], n),
                                   rtol=0, atol=result["radius"]+reader.EPS)
        lo, _, hi = result["gap"]
        assert lo < np.arcsin(np.sin(np.pi/n)**2) < hi
        assert lo < reader.read(original)["gap"][1] < hi
        raw[0, 0] -= 1
        with pytest.raises(ValueError):
            t.read(dict(row, motion=raw[:-e.STOPS].tolist()))


def test_collider_primary():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT for the independent source replay")
    for module in (s, t):
        actual = module.experiment(Path(root))
        if module is t:
            check_draws(json.loads(module.OUTPUT.read_bytes()), json.loads(module.render(actual)),
                        "c6f6edecbb4ae73105d5c0ef4dcb804f7f8249958cca0520a92bab6c1c6497ac")
        else:
            assert module.render(actual) == module.OUTPUT.read_text(encoding="utf-8")
