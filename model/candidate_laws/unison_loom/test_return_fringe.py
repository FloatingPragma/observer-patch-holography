"""Audit the route selection and the predictions of the extra five-cycle reader."""
import json
from math import pi, sqrt

import numpy as np
import pytest

from . import return_five as five, return_fringe as rf, travel


@pytest.fixture(scope="module")
def result():
    return rf.collect()


@pytest.mark.parametrize("key", list(rf.LOCAL))
def test_checked_routes(result, key):
    # Independent sweep over both hands at every contact. This also follows
    # every unselected hand and checks every observed sign address.
    src, _, paths, records, hops, _ = travel.prep(key)
    by_reset = {(int(i), int(w)):r for r,(i,_,_,w,_) in enumerate(records)}
    assert len(by_reset) == len(records)
    selected = result["routes"] if key == rf.KEY else []
    local = result["local"][key]["returns"]
    seen = set()
    for row in selected+[v["path"] for v in local]:
        origin = h = row["home"]
        w, moves = row["start"], 0
        for arm in row["legs"]:
            r = by_reset[h,w]
            if len(row["legs"]) == 2:
                assert r not in seen
                seen.add(r)
            i,j,t,start,_ = records[r]
            route = [int(x)%src.mesh.n for x in paths[r]]
            compact = [route[0]]+[b for a,b in zip(route, route[1:]) if a != b]
            assert arm == dict(end=t, homes=compact)
            assert src.stock[t-1, i]-1 == src.stock[t, j]-1 == row["charge"]
            moves += hops[r]
            h,w = j,t
        assert h == origin and moves == row["flights"] and w == row["start"]+row["age"]
    expected = [[-1, 1, -1], [1, -1, 1], [-1, -1, 1]] if key == rf.KEY else [[-1]*3]
    assert [v["ordinary_signs"] for v in local] == expected
    assert {v["path"]["charge"] for v in local} == ({-1} if key == rf.KEY else {1})


def test_stopping_and_reset():
    info, *_ = rf.booking(rf.KEY)
    with pytest.raises(ValueError, match="outside"):
        rf.charge_path(info, 0, info["passes"])
    with pytest.raises(ValueError, match="single"):
        rf.charge_path(info, info["initial_loads"].index(1), 0)
    with pytest.raises(ValueError, match="open path"):
        rf.charge_path(info, 227, 0, resets=1)
    with pytest.raises(ValueError, match="reset"):
        rf.charge_path(info, 267, 1)


def test_two_gaps_and_common_mode():
    low, high = (5-sqrt(5))/4, (5+sqrt(5))/4
    np.testing.assert_allclose(np.linalg.eigvalsh(five.cycle()), [0,low,low,high,high], atol=2.e-15)
    for k,g in [(1,1.), (2,high/low)]:
        for x in [0., .3, pi/2, pi, 2*pi, 8*pi]:
            assert five.overlap(25., [7.,18.-x], mode=k) == pytest.approx(
                np.cos(g*x/2)**2, abs=1.e-12)
    # A half turn catches a factor of two that a four-turn example would hide.
    assert five.overlap(pi, [0.], mode=1) < 1.e-25
    assert five.overlap(0., [0.]) == pytest.approx(1.)


def test_integrate_flights(result):
    spec = json.loads((five.HERE/"appointment_chart.json").read_bytes())
    for key in rf.LOCAL:
        rows = five.evaluate(key, spec, result["local"][key]["returns"])
        for row in rows:
            assert [r["growth"] for r in row["proposed"]] == [0., .001]
            for sample in row["proposed"]:
                assert sample["proper"] == pytest.approx(3-4*spec["period"], abs=1.e-12)
                assert sample["lower"] == pytest.approx(1., abs=1.e-10)
                assert sample["upper"] == pytest.approx(rf.relative(4), abs=1.e-10)
    c = result["contrast"]
    assert c["lower_only"] == 1 and c["dephased"] == .5
    assert c["ordinary_lower"] > .9789 and c["fast_upper"] < .044
    assert c["larger_loss"] > .996
    for err in [-.01, .01]:
        for ratio in [rf.RHO-.005, rf.RHO+.005]:
            assert rf.relative(4, ratio, 1, err, .96)+.001 <= c["fast_upper"]+1.e-12
            assert rf.relative(4, ratio, 0, err, .96)-.001 >= c["ordinary_lower"]-1.e-12


def test_single_return_panels(result):
    rows = result["routes"][:6]
    for short,long in zip(rows[::2], rows[1::2], strict=True):
        assert short["age"] == long["age"] and long["flights"]-short["flights"] == 4
    result1 = result["one_per_return"]
    assert result1["ordinary_lower"] > .9938 and result1["fast_upper"] < .02784
    # Check every real relative phase on a dense sample including the maximizer.
    d = 4*rf.RHO-round(4*rf.RHO)
    b = pi*d-.01
    x = np.r_[np.linspace(0,pi,5001), b/2]
    joint = np.cos(x)**2*np.cos(x-b)**2
    assert joint.max()+.002 == pytest.approx(result1["pair_upper"], abs=1.e-12)
    assert rf.paired(ratio=rf.RHO-.005)["fast_upper"] < .039


def test_split_panel(result):
    # Fine direct point evaluation plus an independent continuous enclosure.
    rows = result["routes"]
    x = np.arange(65536)/65536
    product = np.ones_like(x)
    for r in rows:
        phi = r["age"]*x-r["flights"]*rf.RHO
        dist = pi*abs(phi-np.round(phi))
        reduced = np.maximum(0., dist-.01)
        product *= np.minimum(1., np.cos(reduced/2)**4+.002)
    record = result["two_per_return"]
    assert .045 < product.max() < record["fast_upper"] < .04632
    assert record["ordinary_lower"] > .9756
    # Each clipped fourth-power factor has derivative bounded by
    # 2*pi*age. Use a much finer mesh with the product Lipschitz bound.
    assert product.max()+pi*sum(r["age"] for r in rows)/len(x) < .05
