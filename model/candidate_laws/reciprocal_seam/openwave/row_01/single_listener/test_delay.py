"""Reconstruct the moment independently and check what its failure permits."""

from fractions import Fraction as F
from hashlib import sha256
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_01.single_listener import delay


def read():
    return json.loads((delay.HERE / "delay.json").read_bytes())


def test_from_the_rims():
    chart = json.loads((delay.HERE / "record.json").read_bytes())["chart"]
    edges = list(zip(chart["left"], chart["right"], strict=True))
    assert edges[:2] == [(0, 5), (7, 0)]
    # Cᵀv is supported on these three complete hexagons. No boundary term enters Pv.
    assert [chart["corners"][i] for i in (0, 5, 7)] == [6] * 3
    curl = {0: 2, 5: -1, 7: -1}
    pv = [F(curl.get(i, 0) - curl.get(j, 0), 9) for i, j in edges]
    assert (
        sorted(abs(x) for x in pv if x) == [F(1, 9)] * 8 + [F(2, 9)] * 4 + [F(1, 3)] * 2
    )
    vpv = pv[0] - pv[1]
    vp2v = sum(x * x for x in pv)
    parent = read()["parent"]
    assert F(parent[1]["difference"]) == -3 * vpv
    assert F(parent[2]["difference"]) == 3 * (vp2v - 3 * vpv)
    assert vpv - vp2v == F(4, 27)


def test_supplier_and_inverse():
    study = read()
    assert study["supplier_sha256"] == sha256(delay.SOURCE.read_bytes()).hexdigest()
    assert (
        study["timed_sha256"]
        == sha256((delay.HERE / "record.json").read_bytes()).hexdigest()
    )
    supplier = json.loads(delay.SOURCE.read_bytes())
    assert delay.check_record(study, supplier) == "4/27"
    assert study == read()
    assert study["controls"][0] == {"toH": "3/2", "local": ["0", "-1", "-29/9"]}
    with pytest.raises(ValueError, match="blind"):
        delay.ratio(0, 0)
    study["orders"][0]["readings"][1]["late"][1] = "0"
    with pytest.raises(ValueError, match="local contrast"):
        delay.check_record(study, supplier)


def test_endpoint_control_and_finite_precision():
    # Pure top mode. The consecutive contrast vanishes again after six updates.
    a, b = F(1), F(0)
    values = []
    for _ in range(6):
        values.append(a + b - 2)
        a, b = b, b - a
    assert values == [-1, -3, -4, -3, -1, 0]
    # A rational interior example can give an arbitrarily weak first signal.
    lam = F(1, 10**16)
    assert 1 + (1 - lam) - 2 == -lam
    # An irrational one-mode comparison violates the rational chart hypothesis.
    # lambda=(3-sqrt(5))/2 gives period ten in Q[sqrt(5)].
    a, b = (F(1), F(0)), (-F(1, 2), F(1, 2))
    for _ in range(9):
        u, v = b
        a, b = b, ((u + 5 * v) / 2 - a[0], (u + v) / 2 - a[1])
    assert a == b == (1, 0)
