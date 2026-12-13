"""Audit the archived population, boundary exclusions and inference from sharp copies."""

import json
from itertools import pairwise
from math import hypot, pi, sin
from pathlib import Path

import networkx as nx
import numpy as np
import pytest

from ....runner import check
from . import archived_openings as study
from . import one_count as m
from .opening import FIELDS, local, waves
from .meter import probability

DATA = json.loads(Path(study.__file__).with_suffix(".json").read_bytes())


def archive():
    links = waves.wiring(False)
    with np.load(waves.step.s.RUNS / "level4-seed2026120113.npz") as data:
        events, _ = study.windows(links, data)
        # Reconstruct the sample independently from the double side.
        graph, raw, electric = (data[key] for key in ("neighbors", "primary_rows", "electric"))
        reverse = sorted((int(graph[i, s]), int(i), -int(electric[i, s]))
                         for i, s in zip(*np.nonzero(raw[:, 4:7] >> 4 == 1), strict=True)
                         if raw[i, 0] == 2)
        assert events == reverse
    return links, events


def test_replay_and_routing_against_every_bridge():
    check(study.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    links, events = archive()
    assert len(events) == DATA["strict"] == 218
    assert sum(moved == -3 for _, _, moved in events) == 116
    graph = nx.Graph(links.keys())
    bridges = {tuple(sorted(edge)) for edge in nx.bridges(graph)}
    missing, kept = [], []
    for a, b, change, f, sites, yes in m.banks(links, events):
        allowed = True
        if tuple(sorted((a, b))) in bridges:
            graph.remove_edge(a, b)
            allowed = (len(nx.node_connected_component(graph, a)) > f+3 and
                       len(nx.node_connected_component(graph, b)) > -f)
            graph.add_edge(a, b)
        if allowed:
            assert len({a, b, *sites}) == 5
            assert m.identify(yes, DATA["one_count"]["radius"]) == abs(2*f+3)
            kept.append((a, b))
        else:
            assert sites is yes is None
            missing.append([a, b, f])
    assert len(kept) == 849 and len(set(kept)) == 218
    assert missing == DATA["one_count"]["excluded"]


def test_incompatible_or_ambiguous_first_counts_fail_closed():
    radius = DATA["one_count"]["radius"]
    for yes, budget in [(0, radius), (m.N, radius), (m.N//2, .00031),
                        (round(m.N*m.line(5)[0]), radius), (-1, radius)]:
        with pytest.raises(ValueError):
            m.identify(yes, budget)
    g = pi/4
    w = hypot(g, 5/72)
    assert .25 < m.line(5)[0] < .49917
    assert m.line(5)[0] == pytest.approx((g*sin(w)/w)**2, abs=1e-14)
    # Dropping the exchange calibration is consequential. A different rate at
    # index 1 can match the registered transfer at index 3.
    a, b = .7, g
    target = m.line(3)[0]
    for _ in range(52):
        rate = (a+b)/2
        w = hypot(rate, 1/72)
        p = (rate*sin(w)/w)**2
        if p > target:
            b = rate
        else:
            a = rate
    assert abs(p-target) < 1e-14 and g-rate > .0002
    r = 1/(72*rate)
    assert 2*r*(1/p-r*r)**.5 < .051 < m.line(3)[1]


def test_two_flanks_and_the_archived_direction():
    links, events = archive()
    assert DATA["later_flanks"] == 163 and len(DATA["windows"]) == 10
    usable = []
    for row in DATA["windows"]:
        path = row["path"]
        assert row["ranks"] == [links[e] for e in pairwise(path)]
        assert (*path[1:3], row["change"]) in events
        assert [c["field"] for c in row["copies"]] == list(FIELDS)
        for c in row["copies"]:
            if "component_sums" in c:
                assert min(c["component_sums"]) < 0 < max(c["component_sums"])
                continue
            usable.append(tuple(path))
            q = 1-c["odd"] if row["change"] == -3 else c["odd"]
            inferred = local(probability(q), probability(c["out"]))
            lo, hi = inferred["inertia"]
            p, mass = m.line(abs(2*c["field"]+3))
            assert lo < mass < hi
            assert abs(c["out"]-p) < 1e-14
            assert abs(2*c["orders"]*c["opposite"]-4*(q-.5)**2) < 1e-14
            signed = (q-.5)/c["out"]
            assert abs(signed-(2*c["field"]+3)/(18*pi)) < 1e-13
    assert len(usable) == 28 and len(set(usable)) == 7
    assert len({p[1:3] for p in usable}) == 6
