"""Exact comparisons of incoming words in the free wave of the Hinge candidate.

Run from the repository root with python -m model.candidate_laws.hinge.wave_readout.
The four preparations per phase each use the actual settlement and packet service.
"""

from typing import NamedTuple

import numpy as np

from . import law
from .screen import Screen

TICKS = 8


class Layout(NamedTuple):
    left: tuple[int, int]
    right: tuple[int, int]
    junction: int
    listener: int


def slot(screen, i, j):
    """Index in cell i's triplet of the word from j."""
    (k,) = np.flatnonzero(screen.across[i] == j)
    return int(k)


def layout(screen):
    """Walk around corner zero. The sixth cell is outside this pentagon."""
    ring = [0]
    for _ in range(5):
        i = ring[-1]
        (k,) = np.flatnonzero(screen.homes[i] == 0)
        ring.append(int(screen.across[i, k]))
    end = ring.pop()
    assert end == 0 and len(set(ring)) == 5
    a, b, c, d, e = ring
    (f,) = set(map(int, screen.across[d])) - {c, e}
    return Layout((b, c), (a, e), d, f)


def reference(screen, site, phase, seed):
    """Set the relative sign at the junction by changing the preparation."""
    if phase not in (-1, 1):
        raise ValueError("phase must be +1 or -1")
    signs, _, _ = law.settle(screen, law.opening(screen, seed))
    (b, c), (a, e), d, _ = site
    gauge = np.ones(screen.n_homes, dtype=np.int8)
    gauge[a] = signs[a, slot(screen, a, b)]
    gauge[e] = phase * signs[c, slot(screen, c, d)] * signs[e, slot(screen, e, d)]
    return gauge[:, None] * signs * gauge[screen.across]


def release(screen, ref, changes):
    """Each selected side starts reversed. Keep the actual integer receipts."""
    opening = ref.copy()
    for i, j in changes:
        opening[i, slot(screen, i, j)] *= -1
        opening[j, slot(screen, j, i)] *= -1
    signs, (h, k), counts = law.settle(screen, opening)
    repaired = {frozenset((i, j)) for i, j in zip(h, screen.across[h, k])}
    assert len(h) == len(changes) and repaired == set(map(frozenset, changes))
    assert np.array_equal(signs, ref)
    words = [law.start(screen, counts)]
    assert words[0].max() <= 6
    # Each exact step increases the absolute maximum by at most five.
    for _ in range(TICKS):
        words.append(law.step(screen, signs, words[-1], exact=True))
    return np.stack(words)


def incoming_signs(screen, first):
    """Positive initial counts make the first received sign unambiguous."""
    incoming = np.sign(first).astype(np.int64)
    if np.any(incoming == 0) or np.any(incoming != -incoming[screen.across, screen.back]):
        raise ValueError("inconsistent first signs")
    return incoming


def previous(screen, incoming, words):
    """Undo one integer step, rejecting words outside the integer image."""
    other = (incoming * words)[screen.across, screen.back]
    scaled = 2 * other.sum(axis=1, keepdims=True) - 3 * other
    if np.any(scaled % 9):
        raise ValueError("no integer predecessor")
    return scaled // 9


def forecast(screen, incoming, first_sum, second_sum):
    """Reconstruct packets through tick eight from signs and two sums per cell."""
    peer = screen.across

    def signed(sums):
        return (incoming * sums[peer]).sum(axis=1)

    # These are raw sums, equal to 3**(t+1) times the normalized mean.
    launch = second_sum - 2 * signed(first_sum)
    if np.any(launch % 27):
        raise ValueError("inconsistent opening counts")
    sums = [launch // 9, first_sum, second_sum]
    for _ in range(3, TICKS + 1):
        sums.append(9 * sums[-2] + 2 * signed(sums[-1]))
    result = [np.repeat((launch // 27)[:, None], 3, axis=1), incoming * sums[0][peer]]
    for t in range(2, TICKS + 1):
        result.append(2 * incoming * sums[t - 1][peer] + 6 * sums[t - 2][:, None] - 9 * result[-2])
    return np.stack(result)


def first_arrivals(screen, incoming, sources):
    """Predict the earliest possible tick and signed differences on its three lanes.

    A distance of -1 means beyond the eight measured ticks. Zero words at a
    positive distance mean exact cancellation on the first eligible tick.
    """
    peer = screen.across
    distance = np.full(screen.n_homes, -1)
    distance[list(sources)] = 0
    paths = (distance == 0).astype(np.int64)
    prediction = np.zeros_like(incoming)
    for t in range(1, TICKS + 1):
        new = (distance < 0) & (distance[peer] == t - 1).any(axis=1)
        terms = incoming[new] * paths[peer[new]]
        prediction[new] = 3 * 2 ** (t - 1) * terms
        paths[new] = terms.sum(axis=1)
        distance[new] = t
    return distance, prediction


def first_change(lane):
    """Tick of the first word incompatible with the blank on one incoming lane."""
    hits = np.flatnonzero(lane[1:] % 9)
    return int(hits[0]) + 1 if hits.size else None


def compare(screen, phase, seed=321):
    """Predict a held pair from the singles and check the full free histories."""
    site = layout(screen)
    left, right, d, f = site
    lane = slot(screen, f, d)
    ref = reference(screen, site, phase, seed)
    blank = release(screen, ref, ())
    incoming = incoming_signs(screen, blank[1])
    distance, front = first_arrivals(screen, incoming, left + right)
    assert distance[f] == 2

    # Two more paths reach the junction on its second triplet. Their
    # contributions at f on the third triplet use only the blank's signs.
    def sign(i, j):
        return int(incoming[j, slot(screen, j, i)])

    via = [sign(i, j) * sign(j, d) for i, j in (left, right)]
    predicted_third = 12 * sign(d, f) * sum(via)

    def signal(book):
        return int(book[2, f, lane])

    one = release(screen, ref, (left,))
    two = release(screen, ref, (right,))
    held = signal(one) + signal(two) - signal(blank)
    assert first_change(blank[:, f, lane]) is None
    assert predicted_third % 9
    expected_tick = 2 if held % 9 else 3
    both = release(screen, ref, (left, right))
    assert signal(both) == held
    observed_tick = first_change(both[:, f, lane])
    assert observed_tick == expected_tick
    delta = both - blank
    assert delta[3, f, lane] == predicted_third
    for t in range(1, TICKS + 1):
        assert not delta[t, (distance < 0) | (distance > t)].any()
        assert np.array_equal(delta[t, distance == t], front[distance == t])

    misses = 0
    for book in (blank, one, two, both):
        signs = incoming_signs(screen, book[1])
        assert np.array_equal(signs, incoming)
        sums = book.sum(axis=2)
        predicted = forecast(screen, signs, sums[1], sums[2])
        assert np.array_equal(predicted, book)
        misses += int(np.count_nonzero(sums[3:] != 3 * sums[2:-1]))
        for t in range(1, TICKS + 1):
            assert np.array_equal(previous(screen, signs, book[t]), book[t - 1])

    return dict(
        junction=d,
        listener=f,
        phase=phase,
        raw_at_two=[signal(x) for x in (blank, one, two, both)],
        held=held,
        junction_at_one=delta[1, d].tolist(),
        listener_at_three=int(delta[3, f, lane]),
        first_nonmultiple_of_nine=observed_tick,
        front_cells=int((distance > 0).sum()),
        predicted_words=4 * blank[3:].size,
        shifted_mean_misses=misses,
    )


if __name__ == "__main__":
    import json

    if not __debug__:
        raise RuntimeError("Run the checks with assertions enabled")
    for level in range(6):
        mesh = Screen(level)
        for phase in (1, -1):
            print(json.dumps(dict(level=level, **compare(mesh, phase))))
