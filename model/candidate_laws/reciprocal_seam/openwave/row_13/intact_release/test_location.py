"""Check the detector ambiguity and the quantitative leakage bounds."""

from itertools import combinations
from fractions import Fraction as F
import json
import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_13.intact_release.location import (
    HERE,
    leakage,
)
from model.candidate_laws.reciprocal_seam.openwave.row_13.intact_release.permission import (
    c,
    trial,
)

R = json.loads((HERE / "result.json").read_bytes())


def test_bound():
    for name in ("neutral", "positive"):
        x = R[name]
        m = x["max_terms"]
        for d, k in [
            (F(1), "outside_per_million_at_seven"),
            (F(x["launch_deficit"]), "outside_per_million_at_launch"),
        ]:
            t = leakage(m, d)
            assert x[k] == t and 0 < t < 10**6

            def squared(v):
                r = F(v, 10**6)
                return ((m * (1 - r)) ** 0.5 + ((81 - m) * r) ** 0.5) ** 2 / 81

            assert squared(t) < 1 - d / 3 < squared(t + 1)
        assert leakage(54, F(0)) == 333333
        assert F(x["launch_deficit"]) / 3 < F(
            x["moved_probability_per_billion_upper"], 10**9
        )


def test_target():
    receipt = trial()
    assert receipt == R["permission"]
    g, _ = c.input_sphere()
    assert nx.shortest_path_length(g, 38, 11) == 4
    assert receipt["knows_permission"] == [False] * 4 + [True]
    classes = {(1, -3, 0, -3, 1): 39, (1, -3, 1, -3, 0): 77}
    selected = {}
    a = c.records(0)
    idx = [c.PATH.index(j) for j in [9, 11, 36, 38, 57]]
    for i, row in enumerate(a):
        if (obs := tuple(row[idx])) in classes:
            selected[i] = classes[obs]
    assert selected == {48: 39, 129: 39, 405: 39, 414: 39, 730: 77, 739: 77}
    assert selected == {v["index"]: v["donor"] for v in receipt["evidence"]}
    for sub in combinations(range(10), 4):
        good = {tuple(a[i, list(sub)]) for i in selected}
        bad = {tuple(v[list(sub)]) for i, v in enumerate(a) if i not in selected}
        assert good & bad
    for v in receipt["evidence"]:
        assert v["controls"] == [[0, 0, 0], [0, 3, -1], [4, 0, 1], [4, 3, 0]]


def test_distinguish():
    answers = R["permission"]["readers"]["identify"]["first"]
    loc = [c.PATH.index(j) for j in answers["holders"]]
    accepted = {tuple(x["reply"]): x["donor"] for x in answers["accept"]}
    identified = []
    for i, k in enumerate(c.KEYS):
        values = [(0, 1, 1, 1, 2, -3)[v] for v in c.word(k, 0)]
        word = tuple(values[j] for j in loc)
        if word in accepted:
            assert i == accepted[word]
            identified.append(i)
    assert identified == [48, 129, 405, 414, 730, 739]
