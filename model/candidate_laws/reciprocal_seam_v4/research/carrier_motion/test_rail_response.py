"""Check every signed electric pair and the conserved offsets on fresh copies."""

import json
from fractions import Fraction as F

import pytest
import sympy as sy

from . import rail_response as rr
from .rail_motion import read


def test_replay():
    d = read("rail_response")
    assert json.loads(json.dumps(rr.make())) == d
    assert d["certificate"] == {
        "variables": 40,
        "prime": 1000003,
        "determinant_mod_prime": 779201,
    }


def test_signed_pairs():
    data = read("rail_response")
    for i, e in enumerate(data["links"]):
        row = data["direct"][e]
        lo, hi = [rr.decode(row[k]) for k in ("minus", "plus")]
        for j, K in enumerate(data["commutators"]):
            assert lo[j, :] - hi[j, :] == 2 * F(data["phase"]) * rr.decode(K)[i, :]
    assert len(set(map(tuple, data["static_parts"].values()))) == 4


def test_inconsistent_launch():
    c = rr.Cut()
    row = read("rail_response")["exterior"]
    data = {
        k: sy.Matrix.hstack(*(sy.Matrix(list(map(F, v[k]))) for v in row.values()))
        for k in c.views
    }
    data["left"][0, 0] += 1
    with pytest.raises(ValueError, match="sharp tree"):
        rr.predict(c, data)
