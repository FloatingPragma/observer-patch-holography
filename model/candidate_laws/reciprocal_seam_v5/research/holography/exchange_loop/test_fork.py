"""Tests on successful and unsuccessful preparations and on every delayed reading."""

from itertools import combinations, product
import json

from flint import arb
import numpy as np
import pytest

from . import coherence, fork, fork_replay as replay, phase, source
from .test_openings import fork_sample


def test_registration_and_symmetries():
    data = source.registration(True)
    layers = []
    last = {}
    for j, k in enumerate(data["inside"]):
        i, h = (data["homes"].index(u) for u in data["pairs"][k])
        assert (i, h) == fork.EDGES[j]
        t = 1 + max(last.get(i, -1), last.get(h, -1))
        if t == len(layers):
            layers.append([])
        layers[t].append(j)
        last[i] = last[h] = t
    assert tuple(map(tuple, layers)) == fork.LAYERS
    prepared = [dict(word=fork.launch(w)[0], angle=[1, 0]) for w in product(range(1, 5), repeat=4)]
    assert {replay.standard(e)[0] for e in prepared} == set(fork.representatives())
    rows, library = phase.standards()
    assert len(rows) == 51
    for i, j in combinations(range(len(rows)), 2):
        separation = abs(library[i] - library[j]).max(axis=0)
        assert sorted(separation)[-2] > 0.000623


def routes(count):
    """Auxiliary start tags count the paths. The actual detectors never see them."""
    paths = [((0, 4), [])]
    for j in range(count):
        for k in fork.LAYERS[j % 3]:
            i, h = fork.EDGES[k]
            hop = {i: h, h: i}
            paths += [(tuple(hop.get(x, x) for x in pair), history)
                      for pair, history in paths if len(set(pair) & set(hop)) == 1]
        paths = [(pair, history + [pair]) for pair, history in paths]
        yield paths


def test_which_exchange():
    for stop, paths in enumerate(routes(11), 1):
        passing = [h for p, h in paths if p == (4, 0)]
        if stop < 11:
            assert not passing
        if stop == 8:
            assignments = [(h[3], p) for p, h in paths if set(p) == {2, 5}]
            assert sorted(assignments) == [((0, 2), (2, 5)), ((1, 2), (2, 5)),
                                           ((1, 3), (5, 2)), ((1, 4), (5, 2))]
    assert len(passing) == 2
    for h in passing:
        for i in range(2):
            assert {p[i] for p in h} >= set(range(5))
    ends = [(p, h) for p, h in paths if set(p) == {0, 4}]
    assert len(ends) == 67
    assert {tuple(sorted(h[5])) for p, h in ends if 5 in h[5]} == {(0, 5), (1, 5), (3, 5)}
    assert all((p == (4, 0)) == (set(h[5]) == {3, 5}) for p, h in ends)


def test_coherent_surroundings():
    assert coherence.counterexample(False) < arb("-0.0001069")
    assert coherence.counterexample(True) > arb("0.0019285")
    assert len(coherence.blocks()) == 79
    coherence.all_inputs()


def test_detector_blocks():
    document = json.loads(replay.OUTPUT.read_bytes())
    raw = fork_sample(document)
    counts, crossings = [], []
    n = replay.N
    assert document["copies"] == n
    eps = phase.allowance(n)
    classes = list(fork.representatives())
    for i, event in enumerate(replay.cases(replay.shots(raw))):
        rates = replay.expected(event)
        panel = replay.draws(i, rates)
        counts.append(panel)
        early = np.asarray(panel[:42]).reshape(7, 6)
        pair = np.asarray(panel[42:50])
        later = np.asarray(panel[50:]).reshape(2, 7)
        for k in range(6):
            prediction = phase.fit(np.delete(early, k, axis=1), pair, n, k)
            assert max(abs(early[:, k] / n - prediction.early)) <= eps
            assert np.all(abs(later.ravel() / n - prediction.late) <= prediction.error)
            assert prediction.radius < (0.00404 if i < 5 else 0.00965)
            if k == 0:
                reference = prediction
            assert prediction.index == reference.index and prediction.phase == reference.phase

        for a, b in combinations(range(6), 2):
            swapped = later.copy()
            swapped[:, [a, b]] = later[:, [b, a]]
            assert np.any(abs(swapped.ravel() / n - prediction.late) > prediction.error)

        # Only the score and simulation of additional withheld settings use these answers.
        w, z = replay.standard(event)
        assert classes[prediction.index] == w
        assert abs(prediction.phase - z) < prediction.radius
        assert np.max(abs(panel / np.float64(n) - rates)) < eps
        joint = (fork.calibrate(w).crossing @ [1, z]).real
        cross = replay.crossing_draws(i, joint)
        crossings.append(cross)
        recorded = np.asarray(cross) / n
        assert np.all(abs(recorded - prediction.crossing) <= prediction.crossing_error)
        if z in (1, -1):
            assert (pair[1] - pair[5]) / n * z.real < -0.00315 + 2 * eps
            assert (recorded[0] - recorded[1]) * z.real > 0.000398 - 2 * eps
            assert (recorded[3] - recorded[4]) * z.real > 0.000852 - 2 * eps
        if i < 5:
            assert document["fresh"][str(event["shot"])] == panel
            assert document["crossings"][str(event["shot"])] == cross

    assert len(counts) == document["blocks"] == 327
    assert sum(map(len, counts + crossings)) <= phase.BUDGET
    assert replay.digest(counts) == document["counts_sha256"]
    assert replay.digest(crossings) == document["crossings_sha256"]


def test_reject_incompatible_answers():
    n = replay.N
    with pytest.raises(ValueError):
        phase.fit(np.zeros((7, 6)), [0] * 8, n, 2)
    early = phase.standards()[1][0, :, 1:] * n
    with pytest.raises(ValueError, match="unresolved"):
        phase.fit(early, [0] * 8, n, 0)
    with pytest.raises(ValueError, match="Incompatible"):
        rates, _ = phase.standards()[0][0].predict(1)
        phase.fit(early, (rates + 0.2) * n, n, 0)
