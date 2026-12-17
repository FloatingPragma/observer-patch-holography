import json

from .rates import HERE, proof


def test_gap():
    r = proof()
    assert r == json.loads((HERE / "result.json").read_text())
    assert r["consistent_slope_ratio"] == "49/25"
