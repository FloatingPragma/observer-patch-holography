"""Controls for the two clocks and an independent whole-population hand permutation."""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np
import pytest

from . import lineage
from ..clock_past import order

HERE = Path(__file__).parent


@pytest.fixture(scope="module")
def delivery():
    info, data = lineage.packet.load()
    rev = lineage.certify.mates(data["labels"], data["words"], data["sign"])
    return info, data, rev


def test_claim_and_negative_control(delivery):
    claim = json.loads((HERE / "lineage.json").read_bytes())
    assert json.loads(json.dumps(lineage.report())) == claim
    _, data, rev = delivery
    graph = lineage.clocks(rev)
    # A missing contact at each deadline, and real reachability one label later.
    for p in claim["six"]:
        target = tuple(p["target"])
        source = tuple(p["source"])
        assert bool(graph[source][1] & graph[target][0]) == p["opportunity"]
        if not p["opportunity"]:
            assert p["first_slot"][0] == target[0] + 1
        if p["target_previous_reset"]:
            start = p["target_previous_reset"]
            assert start[:2] != p["source"]
            answer = lineage.trace(*start[:2], data["words"], rev, data["sign"])
            assert list(answer["release"][:2]) == p["target"]
    assert sum(not p["opportunity"] for p in claim["six"]) == 2


def test_permutation_and_all_first_signs(delivery):
    """Propagate all tokens in parallel using only raw digits and a legal layering."""
    info, data, rev = delivery
    labels, words, sign = data["labels"], data["words"], data["sign"]
    m, n = sign.shape
    edges, layers = order.earliest(info, labels)
    owners = np.arange(n)
    # A single token can be named at several successive closes before a read.
    pending = defaultdict(list)
    results = {}
    a, b = lineage.HOMES
    for t, row in enumerate(layers):
        for ids in row:
            u, v = edges[ids].T
            for x, y in ((u, v), (v, u)):
                for src, dst in ((a, b), (b, a)):
                    loc = np.flatnonzero(y == dst)
                    if len(loc):
                        assert all(
                            home != src for _, home in pending[owners[x[loc[0]]]]
                        )
            k = (labels[t, u] == v[:, None]).argmax(1)
            c = words[t, u, k]
            swap = ((c // 27 + c // 9 % 3) % 2 == 1) & (c // 27 != c // 3 % 3)
            i, j = u[swap], v[swap]
            owners[i], owners[j] = owners[j], owners[i]
        for h in np.flatnonzero(sign[t]):
            for start in pending.pop(owners[h], []):
                results[start] = (t + 1, int(h), int(sign[t, h]))
        for h in (a, b):
            pending[owners[h]].append((t + 1, h))
    for h in (a, b):
        for t in range(1, m + 1):
            path = lineage.trace(t, h, words, rev, sign)
            assert path["release"] == results.get((t, h))
            if sign[t - 1, h] and path["release"]:
                q, g, _ = path["release"]
                assert lineage.previous_reset(q, g, words, rev, sign)[:2] == (t, h)


def test_like_meeting_ends_material_identity_before_sign(delivery):
    _, data, rev = delivery
    p = lineage.trace(109, 1279, data["words"], rev, data["sign"])
    assert p["cut"]["kind"] == "like" and p["cut"]["at"][3] == 80
    assert len(p["hops"]) > p["cut"]["hops"] > 0
    assert p["cut"]["at"][0] < p["release"][0]
    # The minus outcome at a source is not needed as an input to this routing.
    flipped = lineage.trace(109, 1279, data["words"], rev, -data["sign"])
    assert p["hops"] == flipped["hops"]
    assert p["release"][2] == -flipped["release"][2]


def test_prefix_horizon(delivery):
    info, data, _ = delivery
    t = len(data["sign"])
    for h, g in (lineage.HOMES, lineage.HOMES[::-1]):
        # Propagate the latest root reference by the actual previous-version rule.
        neighbors = np.asarray(info["neighbors"])
        prior = np.zeros(len(neighbors), int)
        actual = []
        for i in range(1, t + 1):
            prior = np.maximum(prior, prior[neighbors].max(1))
            prior[h] = i
            actual.append(prior[g])
        d = lineage.terminal.distances(info["neighbors"], h)[g]
        np.testing.assert_array_equal(actual, np.maximum(0, np.arange(1, t + 1) - d))
