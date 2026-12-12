"""Controls for the four-station responses."""

from fractions import Fraction as Q
import json
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_28.focal import read


def test_replay():
    saved = json.loads((read.HERE / "record.json").read_text())
    assert saved == read.result()
    assert min(Q(v["normalized"]) for v in saved["records"].values()) == Q(1, 864)


def test_no_promoted_blind_port():
    saved = json.loads((read.HERE / "record.json").read_text())
    for name, item in saved["records"].items():
        m = [[Q(v) for v in row] for row in item["block"]]
        assert sp.Matrix(m).rank() == item["rank"]
        a, b = [sp.sqrt(read.GAINS[read.NAMES.index(i)]) for i in name]
        assert sp.simplify(read.score(m, a, b)) != 0
        assert (read.score(m, 0, 0) == 0) == (item["full"] < item["single"])
    # Equal square roots can miss a rational antisymmetric block.
    assert read.score([[0, 1], [-1, 0]], sp.sqrt(2), sp.sqrt(2)) == 0


def test_control_geometry():
    # Flat line with P the midpoint, A at distance 2 normal to BC.
    A, B, C, P = map(sp.Matrix, ([0, 2], [-1, 0], [1, 0], [0, 0]))
    assert (B - P).norm() + (P - C).norm() == (B - C).norm() == 2
    assert (A - B).norm() ** 2 == (A - C).norm() ** 2 == (A - P).norm() ** 2 + 1
