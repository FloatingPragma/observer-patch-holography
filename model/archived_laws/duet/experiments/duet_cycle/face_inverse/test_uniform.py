"""Offline checks for the uniform certificate and its limits."""
import json
import os
from pathlib import Path

from flint import ctx
import numpy as np
import pytest
from scipy.stats import binom

from . import bounds, half, obstruction, uniform
from .design import DEN, STOPS
from .envelope import decode
from .native import public
from .reader import infer
from .test_inverse import receipt


def test_inventory_and_bounds():
    report = receipt("uniform")
    proof = report["upper"]
    assert report["units"] == list(uniform.OPTIMUM)
    assert proof["groups"] == 2420
    assert proof["targets"] == 1185251
    assert proof["rival_count"] == 1185251*59048
    with ctx.workprec(256):
        assert uniform.factors() == proof["constants"]
        for pair in proof["refinements"]:
            assert json.loads(json.dumps(uniform.refine(pair["codes"]))) == pair
    assert len(proof["refinements"]) == 5


def test_lower_bound():
    proof = receipt("uniform")["lower"]
    boxes = []
    with ctx.workprec(256):
        for entry, saved in zip(obstruction.BOXES, proof["boxes"], strict=True):
            checked = obstruction.box_witness(entry)
            assert json.loads(json.dumps(checked)) == saved
            boxes.append(checked["upper"])
    assert obstruction.check_budgets(boxes) == proof["excluded_allocations"] == 42679
    for i in range(len(boxes)):
        with pytest.raises(ValueError, match="coverage mismatch"):
            obstruction.check_budgets(boxes[:i]+boxes[i+1:])


def test_native_rivals():
    report = receipt("uniform")
    for example in (report["opening_7"]["previous"], report["lower"]["proposal_example"]):
        table = example["table"]
        answer = infer(table, draws=tuple(table["draws"]))
        assert not answer["unresolved"] and answer["examined"] == 59049
        assert [c["prices"] for c in answer["compatible"]] == example["survivors"]
        assert sorted(map(sum,example["survivors"])) == [16,17]


def test_testing_error():
    with ctx.workprec(256):
        for i,j,n in ((1,4,50),(20,21,22000),(30,70,21)):
            from flint import arb
            lower = obstruction.overlap_lower(arb(i)/100,arb(j)/100,n)
            k = np.arange(n+1)
            exact = np.minimum(binom.pmf(k,n,i/100),binom.pmf(k,n,j/100)).sum()
            assert 0 < float(lower) <= exact+1e-12


def test_replay():
    previous = receipt("measurement")
    for name,result in receipt("uniform_replay").items():
        units = uniform.OPTIMUM if name == "optimum" else uniform.PROPOSAL
        assert result["launches"] == 15*sum(units)*half.UNIT
        assert result["exchanges"] == 15*sum(n*k for n,k in zip(units,STOPS))*half.UNIT
        for row, archive in zip(result["runs"],previous["runs"],strict=True):
            assert row["matches_original"] and not row["true_flags"]
            assert row["survivor_count"] == 1 and not row["unresolved"]
            for report, source in zip(row["survey"],archive["survey"],strict=True):
                assert sum(report["counts"]) == result["draws"][STOPS.index(report["stop"])]
                assert all(0 <= k <= m for k,m in zip(report["counts"],source["counts"],strict=True))
    run = receipt("uniform_replay")["optimum"]
    table = public(run["runs"][0]["survey"])
    table["draws"] = run["draws"]
    assert infer(table,draws=tuple(run["draws"])) == receipt("sealed")[0]


def direct_pairs(targets):
    """No bitsets. Evaluate every suffix of each selected prefix in NumPy."""
    with ctx.workprec(192):
        c = bounds.coefficients()
    output = set()
    limits = np.array([875,868,865,870])*20000000000
    for prefix,sites in targets.items():
        p = np.concatenate([bounds.evaluate(batch,c)[:,2:] for batch in
                            bounds.exhaustive(decode(prefix))])
        # NumPy orders trits in the opposite direction.
        indices = np.arange(59049)
        reverse = sum(indices//3**i%3*3**(9-i) for i in range(10))
        z = p[reverse]
        f = np.polynomial.polynomial.polyval(z,[1,1/6,3/40,5/112,35/1152,63/2816])
        q = (np.sqrt(z)*f*1e6).astype(np.int64)
        for i in sites:
            d = np.maximum(0,np.abs(q-q[i]).max(axis=2)-2)
            keep = ((d*d*half.UNIT*uniform.OPTIMUM[2:]) <= limits).all(axis=1)
            output.update((prefix,i,int(j)) for j in np.flatnonzero(keep) if j!=i)
    return output


def test_short_scan():
    targets = {41077:{12082,12106},41080:{11839,11863,11865}}
    direct = direct_pairs(targets)
    assert len(direct) == 5
    assert direct == {tuple(row["codes"]) for row in receipt("uniform")["upper"]["refinements"]}
    if "DUET_SCAN" in os.environ:
        with ctx.workprec(192):
            stats,_,pairs,_ = uniform.run_scan(Path(os.environ["DUET_SCAN"]),targets,
                                                uniform.OPTIMUM[2:],uniform.OPTIMUM[2:],2)
            assert stats[:2] == [2,5] and set(pairs) == direct


def test_staged():
    from .staged import early_certificate
    row = receipt("staged")
    replay = row.pop("replay")
    assert json.loads(json.dumps(early_certificate())) == row
    assert row["minimum_cut_difference"] == 41
    assert row["launches"] == replay["launches"] == 35389440
    assert row["exchanges"] == replay["exchanges"] == 245760000
    assert len(replay["runs"]) == 3
    for run in replay["runs"]:
        assert run["matches_original"] and run["true_flags"] == []
        assert run["survivor_count"] == 1 and not run["unresolved"]
