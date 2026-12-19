"""An independent primal-graph calculation on the delivered comparisons."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from heapq import heapify, heappop, heappush
import json

import numpy as np
import pytest

from . import analytic, corner, packet, read, return_packet
from .run import HERE, s


@pytest.fixture(scope="module")
def primal():
    """Split each original edge at its marked seam. A half-edge costs one half-tick."""
    info, data = packet.baseline.load()
    incident = defaultdict(list)
    for home, face in enumerate(info["faces"]):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            incident[tuple(sorted((a, b)))].append(home)
    assert len(incident) == 1920
    sides = sorted(incident)
    assert {v for edge in sides for v in edge} == set(range(642))
    graph = [[] for _ in range(len(sides) + 642)]
    for e, edge in enumerate(sides):
        for v in edge:
            graph[e].append(v + 1920)
            graph[v + 1920].append(e)
    homes = np.array([incident[edge] for edge in sides])
    assert homes.shape == (1920, 2)
    # The marked edge indices must refer to the same paired homes in both readers.
    pairs, line = read.geometry(info)
    np.testing.assert_array_equal(homes, pairs)
    return graph, homes, line, data


def earliest(graph, launches):
    """First reachable label at every mark, in doubled units until the end."""
    when = [10**9] * len(graph)
    heap = [(2 * int(t), int(e)) for t, e in launches]
    heapify(heap)
    while heap:
        t, i = heappop(heap)
        if t < when[i]:
            when[i] = t
            for j in graph[i]:
                if t + 1 < when[j]:
                    heappush(heap, (t + 1, j))
    assert max(when) < 10**9
    assert not any(x % 2 for x in when[:1920])
    return np.array(when[:1920]) // 2


def test_every_first_response(primal):
    graph, _, line, _ = primal
    trials = packet.load()[0] | return_packet.load()[0]
    proof = json.loads((HERE / "nonzero.json").read_bytes())
    support = json.loads((HERE / "feasible.json").read_bytes())
    assert proof["gains"] == support["ledger"] == s.digest(analytic.LEDGER)
    assert proof["outgoing"] == support["view"] == s.digest(packet.VIEW / "hashes.json")
    assert (
        proof["incoming"]
        == support["incoming"]
        == s.digest(return_packet.VIEW / "hashes.json")
    )
    for key, first, emitters, counted in [
        ("b15", 16, [742, 1883], 1790),
        ("b109", 110, [730, 1882], 1743),
        ("reply", 174, [4], 1731),
    ]:
        trial = trials[key]
        t, e = np.nonzero(trial["diff"])
        assert t.min() + 1 == first
        assert e[t == t.min()].tolist() == emitters
        at = earliest(graph, [(first, i) for i in emitters])
        through = int(max(at))
        # Later signed transfers can in principle start a faster path.
        np.testing.assert_array_equal(at, earliest(graph, zip(t + 1, e, strict=True)))
        np.testing.assert_array_equal(at, analytic.bound(trial["diff"], line))
        assert through == proof[key]["last"]
        assert proof[key]["certified"] == 1920 and not proof[key]["unresolved"]
        assert max(row["through"] for row in support[key].values()) >= through
        measured = trial["front"][0]
        assert np.all((measured == 0) | (measured >= at))
        assert (
            np.count_nonzero(measured == at)
            == counted
            == proof[key]["observed_at_bound"]
        )


def test_two_additional_settings(primal):
    graph, _, _, _ = primal
    samples = corner.load()
    for key, first, group in [("corner", 2, [1439]), ("reverse", 3, [156, 159])]:
        trial = samples[key]
        t, e = np.nonzero(trial["diff"])
        assert t.min() + 1 == first
        assert e[t == t.min()].tolist() == group
        times = earliest(graph, [(first, i) for i in group])
        if key == "reverse":
            assert [earliest(graph, [(0, i)])[1439] for i in group] == [2, 1]
        # Auxiliary check on the larger numerical record. Only the first
        # three labels have archived transfer differences in this packet.
        observed = trial["close"] != samples["base"]["close"]
        assert observed.shape[1] == 7 and observed.any(axis=0).all()
        np.testing.assert_array_equal(observed.argmax(axis=0) + 1, times[corner.SITES])
        for j, i in enumerate((1439, 159), start=-2):
            change = (
                trial["close"][:3, j] != samples["base"]["close"][:3, j]
            ).nonzero()[0]
            if len(change):
                assert change[0] + 1 == times[i]
            else:
                assert times[i] > 3


def test_four_station_design(primal):
    """Check the selection and the pre-existing reply only. No new launches."""
    graph, homes, _, data = primal
    marks = [4, 328, 529, 1914]
    assert homes[marks].tolist() == [[0, 256], [1033, 1038], [361, 982], [1212, 1215]]
    for i, t, words in zip(
        marks, [174, 2, 3, 2], [[28, 12], [12, 28], [68, 52], [28, 12]], strict=True
    ):
        assert data["labels"][t - 1, homes[i], -1].tolist() == homes[i, ::-1].tolist()
        assert data["words"][t - 1, homes[i], -1].tolist() == words
        distances = earliest(graph, [(0, i)])
        assert [distances[j] for j in marks if j != i] == [14] * 3
    # No earlier maximum, or earlier triple at the same maximum.
    radial = earliest(graph, [(0, 4)])
    pool = {}
    for t in (2, 3):
        for i in np.flatnonzero(radial == 14):
            if (data["labels"][t - 1, homes[i], -1] == homes[i, ::-1]).all() and data[
                "words"
            ][t - 1, homes[i, 0], -1] in (12, 28, 52, 68):
                pool.setdefault(i, t)
    table = {i: earliest(graph, [(0, i)]) for i in pool}
    choices = [
        (max(pool[i] for i in triple), triple)
        for triple in combinations(sorted(pool), 3)
        if all(table[i][j] == 14 for i, j in combinations(triple, 2))
    ]
    assert min(choices) == (3, tuple(marks[1:]))
    reply = return_packet.load()[0]["reply"]
    assert reply["front"][0, marks].tolist() == [174, 188, 188, 188]
    # One tick of total error per reciprocal distance.
    distortion = Fraction(32, 29)
    assert (15 * distortion) ** 2 < 2 * (13 / distortion) ** 2
    lo, hi = 13**2, 15**2
    assert (lo + hi) // 2 - 3 * (hi - lo) // 2 == 113
