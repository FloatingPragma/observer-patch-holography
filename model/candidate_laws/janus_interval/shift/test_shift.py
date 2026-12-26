"""Independently predict the response and bound earlier changes in complete deliveries."""

from heapq import heappop, heappush
import json

from ...janus_carry.trial import neighbours
from .. import stationary
from ..alternate.paired import LAUNCHES
from . import trial

ROUTES = ((66, 54), (66, 46), (65, 53), (65, 45), (54, 38),
          (53, 37), (46, 30), (45, 29), (38, 30), (37, 29))


def mismatch(x, i, j):
    return ((x >> i) ^ (x >> j)) & 1


def costs(near, x, source):
    distance = [3*len(near)] * len(near)
    ways = [0] * len(near)
    distance[source], ways[source] = 0, 1
    pending = [(0, source)]
    while pending:
        r, i = heappop(pending)
        if distance[i] != r:
            continue
        for j in near[i]:
            t = r+1+mismatch(x, i, j)
            if t == distance[j]:
                ways[j] += ways[i]
            elif t < distance[j]:
                distance[j], ways[j] = t, ways[i]
                heappush(pending, (t, j))
    return distance, ways


def response(near, x, source):
    # Independently computed product difference between pulse and reference.
    states = [0, 1 << source]
    for _ in range(10):
        value = states[-2]
        for i, adj in enumerate(near):
            for j in adj:
                if i < j:
                    old = states[-1-mismatch(x, i, j)]
                    if mismatch(old, i, j):
                        value ^= (1 << i) | (1 << j)
        states.append(value)
    return states


def test_ten_pairs():
    near = neighbours(1)
    for x in LAUNCHES:
        for i, adj in enumerate(near):
            assert sum(mismatch(x, i, j)*mismatch(stationary.SHORT, i, j)
                       for j in adj) % 2 == 0
        for pair in ROUTES:
            for origin, target in (pair, pair[::-1]):
                assert all(not ((stationary.SHORT >> j) & 1)
                           for i in pair for j in [i, *near[i]])
                d = 4+int(any(mismatch(x, origin, j) for j in near[origin]))
                r, ways = costs(near, x, origin)
                assert r[target] == d and ways[target] == 1
                # A word also depends on the raw disagreement count. The receiver
                # obtains neighbouring words, including their angle choices.
                assert all(r[j]+1 >= d for j in near[target])
                assert all(r[u]+2 >= d for j in near[target] for u in near[j])
                impulse = response(near, x, origin)
                signal = tuple((v >> target) & 1 for v in impulse)
                assert signal.index(1) == d+1
                assert len({trial.train(signal, q) for q in range(32)}) == 32
                assert "".join(str((v >> origin) & 1) for v in impulse) == "011101110111"


def test_releases():
    result = trial.collect()
    assert result == json.loads(trial.RECORD.read_text(encoding="utf-8"))
    assert result["counts"]["runs"] == 136
    assert result["counts"]["trains"] == 32
