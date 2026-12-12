"""Recover the response from completed contacts without using the prepared address."""

from copy import deepcopy
from itertools import combinations, product, permutations
import json
import pytest
import numpy as np
from . import acquire as a
from . import read as r


def load(name):
    return json.loads((a.HERE / (name + ".json")).read_bytes())


def test_reports():
    archive = load("archive")
    assert archive["census_sha256"] == a.c.digest(a.tip.INPUT)
    assert archive["manifest_sha256"] == a.c.PIN
    assert archive["design_sha256"] == a.c.digest(a.HERE / "DESIGN.md")
    assert a.replay(archive) == load("openings")
    pan, result = r.measure(archive)
    assert pan == load("panels") and result == load("result")
    for panel in pan.values():
        path, arms = r.recover(panel)
        assert len(set(path)) == len(arms) + 1
    p = deepcopy(pan["split"])
    x = p["contacts"].index([a.RIVAL, a.EXAMPLE])
    p["arms"][1]["products"][x] += 1
    with pytest.raises(ValueError):
        r.recover(p)
    q = deepcopy(pan["split"])
    # Destroy cross-correlations in both arms while preserving marginals.
    for arm in q["arms"]:
        d = dict(zip(q["owners"], arm["sums"], strict=True))
        arm["products"] = [d[x] * d[y] // arm["n"] for x, y in q["contacts"]]
    with pytest.raises(ValueError):
        r.recover(q)


def test_ambiguous_launch():
    sample = load("archive")["samples"][0]
    assert dict(sample["opening"])[a.EXAMPLE] == 2
    assert dict(sample["opening"])[a.RIVAL] == 0
    first = r.panels(sample, a.EXAMPLE)[1]
    second = r.panels(sample, a.RIVAL, True)[1]
    for x, y in zip(first, second, strict=True):
        assert np.array_equal(x, y)
    found = []
    for i, v in sample["opening"]:
        if i != a.EXAMPLE and v != 0:
            continue
        d = dict(sample["opening"])
        d[a.EXAMPLE] = 0
        d[i] = 2
        edges = []
        for _, x, y, *_ in sample["ledger"]:
            if {d[x], d[y]} == {0, 2}:
                edges.append((x, y))
                d[x] = d[y] = 1
        panel = load("panels")["split"]
        arm = panel["arms"][1]
        eq = all(
            2 * z == -arm["n"] * d[k]
            for k, z in zip(panel["owners"], arm["sums"], strict=True)
            if dict(sample["opening"])[k] != 1
        )
        if eq:
            strict = [
                (x, y)
                for (x, y), p in zip(panel["contacts"], arm["products"], strict=True)
                if p * arm["n"]
                < arm["sums"][panel["owners"].index(x)]
                * arm["sums"][panel["owners"].index(y)]
            ]
            if set(edges) == set(strict):
                found.append(i)
    assert found == [a.RIVAL, a.EXAMPLE]
    e = a.repair_terms(6, 0)
    assert {m.collar[1] for m in e}.isdisjoint(
        {m.collar[1] for m in a.repair_terms(0, 6)}
    )
    assert set(m.flux for m in e) == {0, 3}
    assert set(m.flux for m in a.repair_terms(0, 6)) == {0, -3}


def test_cuts():
    for s in load("archive")["samples"][:2]:
        p, b = r.panels(s, s["sites"][0])
        path, _ = r.recover(p)
        z = [p["owners"].index(x) for x in path]
        n = len(path) - 1
        assert n in (3, 8)
        C = sum(np.cov(arm[:, z].T, bias=True) for arm in b)
        for mask in product([0, 1], repeat=n + 1):
            assert np.isclose(4 * np.array(mask) @ C @ mask, sum(np.abs(np.diff(mask))))
        assert np.isclose(
            np.linspace(1, 0, n + 1) @ C @ np.linspace(1, 0, n + 1), 1 / (4 * n)
        )


def test_small_complete():
    for bg in product(range(3), repeat=3):
        for schedule in permutations(combinations(range(4), 2)):
            lo, hi = [0, *bg], [2, *bg]
            edges = set()
            for x, y in schedule:
                for w in [lo, hi]:
                    if abs(w[x] - w[y]) == 2:
                        w[x] = w[y] = 1
                        edges.symmetric_difference_update({(x, y)})
                deltas = [v - u for u, v in zip(lo, hi, strict=True)]
                assert sorted(deltas) == ([0, 0, 1, 1] if edges else [0, 0, 0, 2])
                if edges:
                    degrees = [sum(i in e for e in edges) for i in range(4)]
                    assert [k % 2 for k in degrees] == deltas
                    assert (
                        max(degrees) <= 2
                        and len(edges) == sum(d > 0 for d in degrees) - 1
                    )


def test_restored_spectators_and_receiver_limit():
    sample = load("archive")["samples"][0]
    panel, arms = r.panels(sample, a.EXAMPLE)
    _, other = r.panels(sample, a.RIVAL, True)
    # Reapply the actual archived opening readings for the spectators on
    # both backgrounds. Estimate covariances on all pairs, before checking
    # which pairs had registered contacts.
    fixed = dict(sample["held_single_thirds"])
    assert list(fixed.values()).count(1) == 21
    bias = np.array([fixed.get(i, 0) for i in panel["owners"]])
    signatures = []
    for q, v in zip(arms, other, strict=True):
        z = 3 * q + bias
        assert np.array_equal(z, 3 * v + bias)
        signatures.append(np.cov(z.T, bias=True))
    changed = {
        tuple(sorted((panel["owners"][i], panel["owners"][j])))
        for i, j in combinations(range(len(bias)), 2)
        if signatures[0][i, j] != signatures[1][i, j]
    }
    path = r.recover(panel)[0]
    assert changed == {tuple(sorted(e)) for e in zip(path, path[1:])}
    assert 4 * len(panel["contacts"]) / 2**15 < 0.01
