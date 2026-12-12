"""Short-exposure joint motion, with and without a retained rank-charge record."""

from collections import Counter
from math import sin

import numpy as np

from ...row_13.uniform_release.measure import require
from ...row_13.uniform_source.measure import MARKED, Q
from .meter import EXPOSURE, ANGLES, SLOTS


def commutators():
    # Compute [2H, .] on 9X. A permutation lists original slot numbers in
    # final order. Diagonal energy from the nine sites depends only on h.
    identity = tuple(range(10))

    def transposition(v, j):
        return v[:j] + (v[j + 1], v[j]) + v[j + 2 :]

    flips = [transposition(identity, j) for j in range(9)]
    value = [Counter({identity: 45 - h}) for h in range(10)]

    def d(h):
        return 16 if h in (0, 9) else 32

    for n in range(1, 4):
        nxt = [Counter() for _ in range(10)]
        for h, row in enumerate(value):
            for p, a in row.items():
                k = p.index(h)
                nxt[h][p] += a * (d(k) - d(h))
                for j, f in enumerate(flips):
                    nxt[h][transposition(p, j)] -= a
                    # Start at f[h] and swap first, then apply this row.
                    nxt[f[h]][tuple(f[i] for i in p)] += a
        value = [{p: a for p, a in row.items() if a} for row in nxt]
        if n % 2:
            yield value


def rank_words(words, sign):
    bank = {}
    for (x, _, _), (u, v) in words.items():
        if x[MARKED[-1]] != 4 + sign:
            continue
        labels = tuple(x[i] for i in MARKED[:-1])
        # A second run with the other cyclic port conjugates all amplitudes.
        bank[labels] = (u, v)
    require(len(bank) == 3888, "Rank words")
    return bank


def coefficients(words, sign):
    letters = rank_words(words, sign)
    groups = {}
    for x in letters:
        groups.setdefault(tuple(Q[i] for i in x), []).append(x)
    require(len(groups) == 81 and all(len(xs) == 48 for xs in groups.values()), "Multiplicity")
    q = sorted(groups)
    index = {v: i for i, v in enumerate(q)}
    cache = {}

    def compare(key):
        if key not in cache:
            u = []
            v = []
            w = []
            for i, charges in enumerate(q):
                dest = tuple(charges[j] for j in key)
                if dest not in index:
                    continue
                total = 0
                for x in groups[charges]:
                    y = tuple(x[j] for j in key)
                    if y not in letters:
                        continue
                    a, b = letters[x]
                    r, s = letters[y]
                    total += 2 * (a * r + b * s) - a * s - b * r
                if total:
                    u.append(i)
                    v.append(index[dest])
                    w.append(total / (48 * 6))
            cache[key] = (np.array(u, dtype=int), np.array(v, dtype=int), np.array(w))
        return cache[key]

    return np.array(q), compare


def odd_terms(bank, q, compare, P, K, amplitude):
    # All paths from one word to a particular final word yield the same
    # current along this open chain. The prefix differences telescope.
    columns = np.zeros((81, 10, 10), dtype=int)
    for h, slots in enumerate(SLOTS):
        columns[:, h, slots] = q
    prefixes = columns.cumsum(2)[:, :, :-1]
    kernel = P @ K @ P.T
    out = np.zeros((2, 3))
    for h, perms in enumerate(bank):
        for p, mult in perms.items():
            k = p.index(h)
            if k == h:
                continue
            key = tuple(i - (i > h) for i in p if i != h)
            i, j, weight = compare(key)
            if len(i) == 0:
                continue
            current = prefixes[j, k] - prefixes[i, h]
            overlap = np.exp(-np.einsum("vi,ij,vj->v", current, kernel, current) / 72)
            factor = mult * weight * amplitude[i, h] * amplitude[j, k] * overlap
            harmonic = np.array([sin((k - h) * angle) for angle in ANGLES])
            out[0] += factor.sum() * harmonic
            out[1] += factor[i == j].sum() * harmonic
    return out


def retain(words, sign, transfers, P, K, summary):
    q, compare = coefficients(words, sign)
    first, third = commutators()
    A = np.exp(-np.einsum("xhi,ij,xhj->xh", transfers, K, transfers) / 72)
    result = {}
    for key, amp in (("actual_herald", A), ("uniform_vacuum", np.ones_like(A))):
        amplitude = amp / np.linalg.norm(amp)
        speed = -odd_terms(first, q, compare, P, K, amplitude) / 18
        expected = summary[key]
        require(np.max(abs(speed - expected["initial_speed"])) < 1e-12, "Linear impulse")
        derivative = odd_terms(third, q, compare, P, K, amplitude) / 72
        gap = derivative[0] - derivative[1]
        t = EXPOSURE
        delta = gap * t**3 / 6
        error = 2 * 17**4 * t**5 / (120 * 9)
        v = expected["initial_speed"]
        v1 = (
            np.array(expected["vacancy_left_positive_kick"])
            - np.array(expected["vacancy_left_negative_kick"])
        ) / 2
        rank_min = min(v1) * sin(ANGLES[0]) / sin(ANGLES[-1])
        score = expected["group_score"] - 16 * (17 / 2) * t
        require(score > 7 and rank_min > 17**2 * t**2 / 12, "Rank motion and persistence")
        result[key] = {
            "preparation_return_displacement_error": (17 / 2) ** 3 * 4 * t**3 / 6,
            "unfiltered_minimum_rank_shift": (rank_min - 17**2 * t**2 / 12) * t,
            "min_group_score_at_readout": score,
            "third_derivative": derivative[0].tolist(),
            "marked_third_derivative": derivative[1].tolist(),
            "coherent_minus_marked_displacement_leading": delta.tolist(),
            "difference_error_upper": error,
            "conditioned_reference": list(v),
        }
    return result
