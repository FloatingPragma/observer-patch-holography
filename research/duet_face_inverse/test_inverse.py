"""Offline checks. No stochastic survey or payment replay."""
from copy import deepcopy
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np
import pytest

from . import audit, bounds, exact, native, reader, separate
from .design import A, CORE, DEN, DRAWS, STOPS

HERE = Path(__file__).parent


def receipt(name):
    return json.loads((HERE / (name+".json")).read_bytes())


def test_graph_core_and_local():
    report = receipt("exact")
    assert json.loads(json.dumps(exact.geometry())) == report["geometry"]
    for stop in CORE:
        with pytest.raises(ValueError, match="missing core"):
            exact.geometry(stops=set(STOPS)-{stop})
    bad = A.copy()
    bad[0,6] = bad[6,0] = 0
    with pytest.raises(ValueError, match="graph"):
        exact.geometry(bad)
    local = exact.local()
    for key, row in local.items():
        for name, value in row.items():
            assert value == pytest.approx(report["local"][key][name], rel=1e-10)
    assert local["ablation"]["launches"] == local["hybrid"]["launches"] == 80609280


def test_orientation_and_mutations():
    rows = receipt("exact")["witnesses"]
    for row, sign in zip(rows, (1,-1), strict=True):
        assert exact.witness(row["t"], sign) == row
    t, a, g = (rows[1][k] for k in ("t","U","gradient"))
    sq = [[2*v*b for b in r] for v,r in zip(a,g)]
    for bad in (g, sq[::-1], [[2*abs(v)*b for b in r] for v,r in zip(a,g)]):
        with pytest.raises(ValueError, match="squared rows"):
            exact.verify_squared(t, bad)


def test_enclosures_and_missing_suffix():
    with ctx.workprec(192):
        profiles = next(bounds.batches([1]*10, 4))
        for row, p in zip(profiles.tolist(), bounds.evaluate(profiles, bounds.coefficients())):
            for approx, exact_row in zip(p, bounds.exact_returns(row)):
                assert all(abs(q-float(v)) < bounds.RADIUS for q,v in zip(exact_row, approx))
        assert separate.prefix_certificate() == receipt("separation")["prefix"]
    def truncated(prefix):
        yield next(bounds.batches(prefix))
    with pytest.raises(ValueError, match="missing suffix"):
        list(bounds.exhaustive([1]*10, truncated))


def test_closed_intervals():
    assert DEN == 57000
    with pytest.raises(ValueError, match="contract"):
        bounds.cp_outer(1, 512, 2*255*100)
    assert bounds.cp_outer(0,512)[0] == 0
    assert bounds.cp_outer(512,512)[1] == 1
    assert bounds.accepted(0,512,arb(0))
    assert bounds.accepted(512,512,arb(1))
    assert not bounds.accepted(512,512,arb(0))
    assert bounds.accepted(1,1,Fraction(1,DEN))
    assert bounds.accepted(1,1,arb(1)/DEN) is None
    assert not bounds.accepted(1,1,arb(1)/(DEN+1))


def test_corrupt_trials_and_categories(tmp_path):
    raw = bytes([0,5,39])
    assert len(native.histogram(raw,3)["counts"]) == 40
    with pytest.raises(ValueError):
        native.histogram(raw+raw[:1], 3)
    with pytest.raises(ValueError):
        native.histogram(raw+b"(", 4)
    raw = bytes(DRAWS[0])
    path = tmp_path / "neutral-0-0-1"
    path.write_bytes(raw)
    row = dict(home=0, stop=1, **native.histogram(raw,len(raw)))
    with pytest.raises(ValueError, match="stream mismatch"):
        audit.verify_survey(tmp_path,0,[dict(row, counts=row["counts"][:-1])])
    with pytest.raises(ValueError, match="duplicate"):
        audit.verify_survey(tmp_path,0,[row,row])


def test_blind_input_and_no_solution():
    rows = receipt("measurement")["runs"][0]["survey"]
    table = native.public(rows)
    with pytest.raises(ValueError, match="public"):
        reader.infer(dict(table, private_price=2))
    mutated = deepcopy(rows)
    for row in mutated:
        row.update(private_price=2, seed=4)
        row["counts"][30] += 1
    assert native.public(mutated) == table
    assert reader.infer(native.public(mutated)) == receipt("sealed")[0]
    table["counts"][0][0] = DRAWS[0]
    empty = reader.infer(table)
    assert empty["examined"] == 0 and not empty["compatible"]


def test_sealed_comparison():
    data = receipt("measurement")
    frozen = receipt("sealed")
    assert sha256(native.encode(frozen)).hexdigest() == data["sealed_sha256"]
    assert len(frozen) == len(data["runs"]) == 3
    with ctx.workprec(256):
        for run, seal, target in zip(data["runs"], frozen, receipt("separation")["benchmark"]):
            assert not seal["unresolved"] and seal["examined"] == 59049
            candidate, = seal["compatible"]
            assert candidate["prices"] == run["truth"] == target["target"]
            assert target["competitors"] == 59048 and not target["unresolved"]
            assert run["primary"] and run["full_agreement"]
            scores = audit.score(candidate, run["confirmations"])
            for name, value in scores.items():
                saved = run["scores"][0][name]
                if isinstance(value, float):
                    assert value == pytest.approx(saved, abs=1e-8)
                else:
                    assert json.loads(json.dumps(value)) == saved


def test_native_distributions_and_archive():
    # A delivery to h followed by its debit removes exactly the spare at 5.
    frozen = receipt("sealed")
    with ctx.workprec(192):
        for i, ref in enumerate(separate.archived()):
            sim, record = native.opening(i, ref)
            candidate, = frozen[i]["compatible"]
            assert candidate["prices"] == separate.prices(record)
            probs = bounds.exact_returns(candidate["prices"])
            sim.debit(0, 0)
            for h in range(5):
                d = native.ex.response(sim, h, STOPS)
                for n, row in zip(STOPS, probs):
                    assert abs(d[n][h]-float(row[h])) < 1e-12
            sim.deposit(0)
            sim.debit(1, 5)
            for h in range(5, 20):
                d = native.ex.response(sim, h, native.PAID)
                for j, n in enumerate(native.PAID):
                    assert abs(d[n][h]-candidate["paid"][(h-5)*3+j]) < 1e-11
            sim.deposit(5)
            native.ex.seal(sim)
