"""Hinge detector checks using the reference words and the executable packet law."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import law
from .reversal_readout import (
    components,
    counts_from_means,
    eligible_links,
    incident_counts,
    reversed_links,
)
from .run import targets
from .screen import Screen


def changed_links(screen, before, after):
    """Independent answer key, never an input to the detector."""
    h, k = screen.sides()
    changed = before[h, k] != after[h, k]
    return set(zip(h[changed], screen.across[h[changed], k[changed]]))


def read(words, t, links):
    counts = incident_counts(words[:, 0], t)
    assert np.all(incident_counts(words, t) == counts[:, None])
    return reversed_links(counts, links)


def test_reference_arrivals():
    reference = json.loads((Path(__file__).parent / "records/reference_20.json").read_text())
    # Translate only the seating and tree convention to the record's cell names.
    screen = Screen(0)
    names = np.array(reference["home_of_screen"])
    corner = {tuple(pair): int(c) for c, ring in reference["rings"].items() for pair in ring}
    rank = np.empty(12, dtype=int)
    for i, j in np.ndindex(screen.homes.shape):
        rank[screen.homes[i, j]] = corner[names[i], names[screen.across[i, j]]]
    (root,) = np.flatnonzero(rank == 0)
    links = names[eligible_links(screen, root=root, rank=rank)]
    for seed, case in reference["runs"].items():
        by_cell = [[] for _ in range(20)]
        for pair, lane in case["sent"].items():
            i, j = map(int, pair.split(","))
            by_cell[j].append((i, lane))
        arrivals = np.array([[v for _, v in sorted(row)] for row in by_cell])
        assert arrivals.shape == (20, 3, 8)
        early = read(arrivals[:, :, 3], 4, links)
        late = read(arrivals[:, :, 7], 8, links)
        opening = {(i, j): sign for i, j, sign in case["opening"]}
        changed = {(i, j) for i, j, sign in case["settled"] if opening[i, j] != sign}
        assert early == late == changed
        assert (8, 17) in changed
        # Include impossible counts in the error total before checking rejection.
        wrong = (arrivals[:, :, 1] - 3) % 4
        correct = incident_counts(arrivals[:, :, 3], 4)
        assert np.count_nonzero(wrong != correct) == {"321": 24, "881": 36}[seed]
        with pytest.raises(ValueError, match="three sides"):
            incident_counts(arrivals[:, :, 1], 4)


def prepare(screen, signs, pairs):
    """Flip the specified links before settlement, preserving opposite readings."""
    h, k = screen.sides()
    values = signs[h, k].copy()
    for i, j in pairs:
        i, j = sorted((i, j))
        mask = (h == i) & (screen.across[h, k] == j)
        assert np.count_nonzero(mask) == 1
        values[mask] *= -1
    return law.place(screen, h, k, values)


def test_every_reversal_subset_on_one_settled_background():
    s = Screen(0)
    base, _, _ = law.settle(s, law.opening(s, 321))
    links = eligible_links(s)
    assert len(links) == 11
    for mask in range(1 << len(links)):
        selected = [e for bit, e in enumerate(links) if mask & (1 << bit)]
        opening = prepare(s, base, selected)
        final, _, q = law.settle(s, opening)
        assert np.array_equal(final, base)
        arrivals = law.start(s, q)
        for _ in range(4):
            arrivals = law.step(s, final, arrivals)
        assert read(arrivals, 4, links) == changed_links(s, opening, final)


@pytest.mark.parametrize("level", range(6))
@pytest.mark.parametrize("rule", ["hinge", "flat"])
def test_read_one_word_or_one_mean(level, rule):
    s = Screen(level)
    links = eligible_links(s)
    shapes = [(len(cells), cycle) for cells, cycle in components(s.n_homes, links)]
    assert [n for n, cycle in shapes if cycle] == [5]
    assert max(n for n, cycle in shapes if not cycle) <= 4
    for seed in (321, 881):
        opening = law.opening(s, seed)
        final, _, q = law.settle(s, opening, targets(s, rule))
        words = law.start(s, q)
        normalized = words.astype(np.float64)
        for t in range(1, 9):
            words = law.step(s, final, words)
            normalized = law.step(s, final, normalized, exact=False)
            if t in (4, 8):
                found = read(words, t, links)
                means = law.means(normalized).astype(np.float32)
                assert np.array_equal(counts_from_means(means, t), incident_counts(words[:, 0], t))
                assert found == changed_links(s, opening, final)


def test_matched_controls():
    """Cell 0 can distinguish a blank, a single reversal and two reversals."""
    s = Screen(5)
    base, _, _ = law.settle(s, law.opening(s, 321))
    links = eligible_links(s)
    left, right = (0, 1024), (0, 2048)
    assert tuple(s.across[0, [0, 2]]) == (left[1], right[1])
    for edges, last, spread in (
        ((), (9315, -9549, -12717), 0),
        ((left,), (9204, -8124, -10572), 97),
        ((right,), (11460, -8124, -12828), 97),
        ((left, right), (11349, -6699, -10683), 107),
    ):
        final, _, q = law.settle(s, prepare(s, base, edges))
        assert np.array_equal(final, base)
        words = law.start(s, q)
        reachable = np.zeros(s.n_homes, dtype=bool)
        for i, j in edges:
            reachable[[i, j]] = True
        if not edges:
            blank = []
        for t in range(1, 9):
            words = law.step(s, final, words)
            if not edges:
                blank.append(words)
            reachable |= reachable[s.across].any(axis=1)
            differences = (words != blank[t - 1]).any(axis=1)
            assert np.all(reachable[differences])
            if t in (4, 8):
                assert read(words, t, links) == set(edges)
                assert incident_counts(words[0, 0], t) == len(edges)
        assert tuple(words[0]) == last
        assert differences.sum() == spread


def test_even_cycle_hides_two_histories():
    """Two preparations at a six-cell root give identical entire free waves."""
    s = Screen(1)
    root = 12
    links = eligible_links(s, root)
    (ring,) = [c for c, closed in components(s.n_homes, links) if closed and len(c) == 6]
    edges = list(zip(ring, ring[1:] + ring[:1]))
    base, _, _ = law.settle(s, law.opening(s, 321), root=root)
    waves = []
    for pairs in (edges[::2], edges[1::2]):
        opening = prepare(s, base, pairs)
        final, _, q = law.settle(s, opening, root=root)
        assert np.array_equal(final, base)
        assert changed_links(s, opening, final) == {tuple(sorted(p)) for p in pairs}
        assert np.array_equal(q, 3 + np.isin(np.arange(s.n_homes), ring))
        wave = [law.start(s, q)]
        for _ in range(8):
            wave.append(law.step(s, final, wave[-1]))
        waves.append(wave)
        with pytest.raises(ValueError, match="even cycle"):
            read(wave[8], 8, links)
    assert np.array_equal(waves[0], waves[1])


def test_calibration():
    with pytest.raises(ValueError):
        incident_counts(4, 2)
    with pytest.raises(ValueError):
        incident_counts(6, 4)
    with pytest.raises(TypeError):
        incident_counts(4.0, 4)
    with pytest.raises(ValueError):
        counts_from_means(1.0, 12)
    with pytest.raises(ValueError):
        reversed_links([1, 0], [(0, 1)])
