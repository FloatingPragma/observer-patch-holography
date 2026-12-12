"""Charge-blind grouping checks and the nine-person exchange witness."""

from itertools import combinations
import numpy as np
from .pulses import run
from .lines import CHARGE_THIRDS as Q


def orientation(words, b, wave):
    """Two outward flux counters for each calibrated aperture on both orientations."""
    w = np.array(words)
    z = abs(wave) ** 2
    assert abs(sum(z) - 1) < 1e-9

    def masks(s, winding):
        q = np.array(Q)[s]
        f = winding + np.cumsum(q, axis=1)
        assert np.all(f[:, -1] == winding)
        records = []
        for j, k in [(0, 2), (3, 5), (6, 8), *((4 - i, 4 + i) for i in range(5))]:
            cut = f[:, k] - f[:, j - 1]
            assert np.array_equal(cut, q[:, j : k + 1].sum(axis=1))
            records.append(float(z @ cut / 3))
        return records

    left = masks(w, b)
    reflected = masks(w[:, [8, 7, 6, 5, 4, 3, 2, 1, 0, 9]], -b + Q[int(w[0, -1])])
    # Reflexion swaps the two exterior currents and reverses signs.
    assert np.allclose(left[:3][::-1], reflected[:3])
    assert np.allclose(left[3:], reflected[3:])
    return dict(triples=left[:3], enclosed=left[3:], reflected=reflected)


def witness(words, idx, wave, b):
    """Ballot at two pointer phases for every occupied endpoint and eligible arm."""
    w = np.array(words)
    supp = np.flatnonzero(wave)
    # Each of 81 assignments has the same 48 colour words.
    codes = np.where(w[:, :9] > 3, w[:, :9], 1)
    assignments, rows = np.unique(codes[supp], axis=0, return_inverse=True)
    assert len(supp) == 3888 and len(assignments) == 81
    label = dict(zip(supp, rows))
    prob = np.bincount(rows, weights=wave[supp] ** 2)
    assert min(prob) > 0 and abs(prob.sum() - 1) < 1e-10
    r = np.zeros((81, 81))
    coherent = np.zeros((81, 81), complex)
    for i in supp:
        g = label[i]
        weak = np.flatnonzero(codes[i] > 3)
        assert np.array_equal(weak // 3, [0, 1, 2])
        moves = [
            (j, k) for j in weak for k in range(j // 3 * 3, j // 3 * 3 + 3) if j != k
        ]
        moves.extend((j, k) for j, k in combinations(weak, 2) if w[i, j] != w[i, k])
        assert len(moves) == 8
        for j, k in moves:
            a, c = sorted((int(j), int(k)))
            path = list(range(a, c)) + list(range(c - 2, a - 1, -1))
            s, field = run(words[i], b, path)
            assert field[-1] == b
            t = idx[s]
            plus, minus, y, z = [
                abs(wave[i] + u * wave[t]) ** 2 / 4 for u in (1, -1, 1j, -1j)
            ]
            r[g, label[t]] += np.hypot(plus - minus, y - z)
            coherent[g, label[t]] += complex(plus - minus, y - z)
    assert np.max(abs(abs(coherent) - r)) < 1e-12
    assert np.all((r > 0).sum(axis=1) == 8) and np.allclose(r, r.T)
    weights = prob ** (-0.5)

    def score(a, weight):
        return float(weight @ a @ weight / (weight**2 @ prob))

    observed = score(r, weights)
    unweighted = score(r, np.ones(81))
    assert abs(observed - 8) < 1e-10
    # Record minority address on a separate detector. Internal
    # within-triple swaps survive, inter-triple weak swaps do not.
    minority_tag = 4 if np.sum(assignments[0] == 4) == 1 else 5
    group = np.argmax(assignments == minority_tag, axis=1) // 3
    lost = score(r * (group[:, None] == group[None, :]), weights)
    assert abs(lost - 6) < 1e-10
    # Retaining the type at site zero also deletes some edges.
    observed_zero = score(
        r * (assignments[:, 0, None] == assignments[None, :, 0]), weights
    )
    assert observed_zero <= 7 + 1e-10
    return dict(
        assignments=81,
        edges=648,
        least_assignment=min(prob),
        raw=unweighted,
        normalized=observed,
        with_minority_group_record=lost,
        with_first_label_record=observed_zero,
    )
