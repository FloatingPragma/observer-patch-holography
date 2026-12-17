"""Nine independent harmonics from twelve bearings in two orders."""

import json

import sympy as sy

from . import rail_harmonic as rh


def test_arm_transformation():
    r = rh.read("rail_harmonic")
    assert json.loads(json.dumps(rh.make())) == r
    assert r["link_direction_control_rank"] == 3
    assert set(r["arms"]["P"]["selected"]) != set(r["arms"]["Q"]["selected"])


def test_interpolation():
    c = rh.Cut()
    d = rh.read("rail_caps")
    a, (Y, H, M, L, W) = rh.atlas(c, "P", d, rh.read("rail_pool"))
    assert rh.simplify(L.T * W) == sy.eye(9) * 12
    assert rh.simplify(Y.T * Y) == 12 * H
    ids = a["selected"]
    missing = list(set(range(12)) - set(ids))
    assert rh.inv(Y[ids, :]).shape == (9, 9)
    assert (Y[missing, :] * rh.inv(Y[ids, :])).to_DM(extension=True).rank() == 3
    assert M.to_DM(extension=True).rank() == 9
