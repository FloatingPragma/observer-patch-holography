"""Independent checks of the forecast weights, censoring, words and movement."""

from collections import defaultdict
import json

import numpy as np
import pytest
from scipy.integrate import quad_vec
from scipy.special import ndtr

from ..reading_check import check_readings
from . import endpoints as e


@pytest.fixture(scope="module")
def reports():
    return dict(e.archives())


def test_published(reports):
    original = json.loads((e.HERE / "results.json").read_bytes())
    for key, survey in reports.items():
        result, _ = e.read(survey)
        check_readings(result, original[key])
        for r in result["scores"].values():
            np.testing.assert_allclose(
                r["status"] + r["given_certification"],
                r["log_ratio"],
                atol=1e-12,
                rtol=0,
            )


def adaptive(means, price):
    """Integrate both halves together in signed meter units about the threshold."""
    sigma = np.sqrt(3.0)
    i, j, k = np.asarray(e.ORDERS).T
    cut = ndtr((price - means) / sigma)

    def terms(distance):
        def at(z):
            x = (z - means) / sigma
            f = np.exp(-x * x / 2) / np.sqrt(6 * np.pi)
            return ndtr(x), f

        low, f = at(price - distance)
        high, g = at(price + distance)
        a = f[:, j] * low[:, k]
        b = g[:, j] * (1 - high[:, i])
        return np.stack(
            [
                a * (cut[:, i] - low[:, i]),
                a * (1 - cut[:, i]),
                b * cut[:, k],
                b * (high[:, k] - cut[:, k]),
            ],
            axis=2,
        )

    return quad_vec(terms, 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)[0].reshape(
        len(means), 24
    )


def test_splits_and_first_arrivals(reports):
    launch = np.zeros((24, 3))
    kept = launch.copy()
    for p, order in enumerate(e.ORDERS):
        for count in range(4):
            for r, b in enumerate(order):
                m = 4 * p + count
                launch[m, b] = 2.0 ** (-1 - r)
                kept[m, b] = launch[m, b] * (0.25 if r < count else 1.0)
    for data in reports.values():
        m, w = data.signed
        for signed, b in [(m, 0.5), (-m, 0.5), (w, 0.5), (m, 0.0)]:
            z = e.weights(signed, b)
            np.testing.assert_allclose(z, adaptive(signed, b), atol=1e-11, rtol=0)
            np.testing.assert_allclose(
                z @ launch, e.launch_check.integrate(signed)[:, :3], atol=1e-11, rtol=0
            )
            np.testing.assert_allclose(
                z @ kept,
                e.stay.integrate(signed, b, adaptive=True)[:, :3],
                atol=1e-11,
                rtol=0,
            )


def reverse_cone(prior, neighbors, ballots):
    """Search upstream of each neutral edge for possible incoming origins."""
    tied = sorted(
        (
            (x, y)
            for x, nb in enumerate(neighbors)
            if prior[x] == 1
            for y in nb
            if x < y and prior[y] == 1
        ),
        key=lambda edge: tuple(sorted((ballots[v] for v in edge), reverse=True)),
        reverse=True,
    )
    past = [set() for _ in neighbors]
    marks = {}
    for x, y in reversed(tied):
        past[x] = past[y] = past[x] | past[y] | {(x, y)}
    for k, load in enumerate(prior):
        if load != 1:
            for j in neighbors[k]:
                for edge in past[j]:
                    marks.setdefault(edge, set()).add(k)
    return tied, marks


def test_paths_from_receiving_words(reports):
    with np.load(e.stay.PACKET, allow_pickle=False) as saved:
        for key, data in reports.items():
            closing = saved[key + "_closing"]
            first = saved[key + "_y"]
            head = data.head
            previous = None
            for i, t, a, q, nb, segments in e.trials(data):
                if t != previous:
                    previous = t
                    used = set()
                    tied, marks = reverse_cone(
                        data.words[t, :, -1] // 3 % 3,
                        head["neighbors"],
                        head["ballots"],
                    )
                rank = np.argsort(-closing[i])
                arms = [(a, nb[j]) for j in rank]
                split = int((closing[i] > 0.5).sum())
                schedule = arms[:split] + tied + arms[split:]
                words = data.words[t + 1]
                slots = data.slots[t + 1]
                path = [a]
                for left, right in schedule:
                    if path[-1] not in (left, right):
                        continue
                    if a not in (left, right):
                        origins = marks[left, right]
                        assert a in origins
                        if origins != {a}:
                            path.append(e.CENSORED)
                            break
                    pair = tuple(sorted((left, right)))
                    assert pair not in used
                    used.add(pair)
                    target = left + right - path[-1]
                    (slot,) = np.flatnonzero(slots[target] == path[-1])
                    code = int(words[target, slot])
                    assert (code // 27, code // 9 % 3) == (1, 1 + q)
                    if code // 3 % 3 == 1 + q:
                        path.append(target)
                assert path == e.trace(words, slots, a, q, segments)
                assert len(path) == 1 if first[i] == 3 else path[1] == nb[first[i]]
                if path[-1] != e.CENSORED:
                    assert words[path[-1], -1] // 3 % 3 == 1 + q


def tree(a, peers, neutral, order, split):
    """Enumerate chronological fair branches with exact dyadic weights."""
    arms = [(a, peers[j], False) for j in order]
    edges = arms[:split] + neutral + arms[split:]
    total = defaultdict(float)

    def visit(at, start, p):
        for step in range(start, len(edges)):
            x, y, stop = edges[step]
            if at in (x, y):
                if stop:
                    total[e.CENSORED] += p
                else:
                    visit(x, step + 1, p / 2)
                    visit(y, step + 1, p / 2)
                return
        total[at] += p

    visit(a, 0, 1.0)
    return total


def test_gate_probabilities(reports):
    for data in reports.values():
        for _, _, a, _, nb, neutral in e.trials(data):
            support, p = e.gates(a, nb, neutral)
            for r, order in enumerate(e.ORDERS):
                for split in range(4):
                    exact = tree(a, nb, neutral, order, split)
                    assert p[4 * r + split].tolist() == [
                        exact.get(b, 0.0) for b in support
                    ]


def test_tampering_detected(reports):
    data = reports[e.CASES[0]]
    _, t, a, q, _, segments = next(e.trials(data))
    slots = data.slots[t + 1]
    words = data.words[t + 1].copy()
    b = slots[a, 0]
    words[b, slots[b] == a] ^= 1
    with pytest.raises(ValueError, match="disagree"):
        e.trace(words, slots, a, q, segments)
