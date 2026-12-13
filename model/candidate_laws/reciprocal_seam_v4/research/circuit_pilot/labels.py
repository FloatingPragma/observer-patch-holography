"""Blind decoding, symmetry calibration and a size-independent energy comparison."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations

import numpy as np
from scipy.optimize import linear_sum_assignment

from ..free_records.box import cli
from ..free_records.split import EXAMPLES
from ..tie_code.study import signed, patterns, prefix


def pairs(w):
    cols = [i for i, v in enumerate(w) if v == 1]
    return frozenset(
        frozenset(pair) for pair in zip(cols[::2], cols[1::2], strict=True)
    )


@cache
def dictionary(incoming=0):
    # Generate every source word, then forget its initial rank and direction.
    d = defaultdict(set)
    for p in (0, 1):
        for w in patterns(p):
            source = w + (4 + p,)
            flux = tuple(x + incoming for x in prefix(source)[1:])
            for k in range(10):
                for sign in (-1, 1):
                    idx = [(k + sign * i) % 10 for i in range(10)]
                    charges = tuple(source[i] for i in idx)
                    electric = tuple(
                        flux[i] if sign == 1 else -flux[i - 1] for i in idx
                    )
                    pattern = frozenset(
                        frozenset(idx.index(j) for j in group)
                        for group in pairs(source)
                    )
                    d[charges].add((electric, pattern, idx.index(9), p))
    return d


def choices(word, field=None, bond=None, incoming=0):
    return {
        (p, j)
        for f, m, j, p in dictionary(incoming)[word]
        if (field is None or f == field) and (bond is None or m == bond)
    }


def name(options):
    if not options:
        return "none"
    if len({p for p, _ in options}) > 1:
        return "both_names"
    return "unique" if len(options) == 1 else "same_name"


def count(mode, p, shift=0):
    end, all_ten = (
        Counter(dict.fromkeys(["unique", "same_name", "both_names", "none"], 0))
        for _ in range(2)
    )
    for w, a in patterns(p).items():
        for j in range(10):
            s = w[:j] + (4 + p,) + w[j:]
            f = (
                tuple(i + shift for i in prefix(s)[1:])
                if mode in ("electric", "joint")
                else None
            )
            c = pairs(s) if mode in ("pairs", "joint") else None
            opt = choices(s, f, c)
            all_ten[name(opt)] += a * a
            if j == 9:
                if not shift:
                    assert (p, j) in opt
                end[name(opt)] += a * a
    return {"end": dict(end), "all": dict(all_ten)}


def missing(p):
    # The six colour positions in every charge sector carry the same signed tensor.
    raw = signed(p)
    source = EXAMPLES[p][:9]
    a = patterns(p)[source]
    z = {
        tuple(t for t in w if 1 <= t <= 3): v // a
        for w, v in raw.items()
        if tuple(1 if x <= 3 else x for x in w) == source
    }
    assert len(z) == 48 and sum(k * k for k in z.values()) == 48
    for w, v in raw.items():
        assert (
            v
            == z[tuple(x for x in w if x <= 3)]
            * patterns(p)[tuple(1 if x <= 3 else x for x in w)]
        )
    spectra = {}
    for i, j in combinations(range(6), 2):
        overlap = 0
        for w, b in z.items():
            swapped = list(w)
            swapped[i], swapped[j] = w[j], w[i]
            overlap += b * z.get(tuple(swapped), 0)
        spectra[(i, j)] = overlap
    assert all(v == (-48 if i // 2 == j // 2 else 0) for (i, j), v in spectra.items())
    tensor = np.zeros((3,) * 6)
    for w, v in z.items():
        tensor[tuple(x - 1 for x in w)] = v / np.sqrt(48)
    x = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)

    def collisions(y):
        ans = np.zeros(3)
        for w in np.ndindex(y.shape):
            if abs(y[w]) < 1e-13:
                continue
            assert all(w[j] != w[j + 1] for j in (0, 2, 4))
            absent = [3 - w[j] - w[j + 1] for j in (0, 2, 4)]
            for k, (i, j) in enumerate(combinations(range(3), 2)):
                if absent[i] == absent[j]:
                    ans[k] += abs(y[w]) ** 2
        return float(sum(ans))

    out = np.einsum(
        "abcdef,ia,jb,kc,ld,me,nf->ijklmn", tensor, x, x, x, x, x, x, optimize=True
    )
    assert abs(np.linalg.norm(out) - 1) < 1e-12
    assert collisions(tensor) == collisions(out) == 0
    return dict(odd_pairs=3, other_swap_means=0, collisions=[0, 0])


def match():
    # Each of 162 equal units indexes one term of the actual squared distribution.
    def units(p):
        return [
            prefix(w + (4 + p,))[1:]
            for w, a in patterns(p).items()
            for _ in range(a * a)
        ]

    x, y = (np.array(units(p)) ** 2 for p in (0, 1))
    actions = [(d, k) for d in (1, -1) for k in range(10)]
    aligned = np.stack([np.roll(x[:, ::d], k, axis=1) for d, k in actions])
    dominates = np.all(aligned[:, :, None, :] <= y[None, None, :, :], axis=-1)
    # A zero-cost perfect matching is a witness. Verify every assigned entry.
    allow = dominates.any(axis=0)
    ii, jj = linear_sum_assignment(1 - allow)
    assert list(ii) == list(range(162)) and sorted(jj) == list(range(162))
    elems = []
    for i, j in zip(ii, jj, strict=True):
        code = int(np.flatnonzero(dominates[:, i, j])[0])
        d, k = actions[code]
        diff = y[j] - np.roll(x[i, ::d], k)
        assert min(diff) >= 0
        elems.append([int(j), d, k])
    assert (y - x).sum() == 162 * 22
    return elems


def run(mounted=False):
    a, b = EXAMPLES
    n = a + (4,)
    diff = np.array(prefix(b)[1:]) ** 2 - np.roll(np.array(prefix(n)[1:]) ** 2, 1)
    assert min(diff) >= 0 and sum(diff) == 12
    for p, w in enumerate((n, b)):
        assert choices(w, prefix(w)[1:]) == {(p, 9)}
    return dict(
        ambiguity={
            mode: [count(mode, p) for p in (0, 1)]
            for mode in ("charges", "electric", "pairs", "joint")
        },
        changed_reading={
            str(h): [count("joint", p, h)["end"] for p in (0, 1)] for h in (-1, 1)
        },
        colour=[missing(p) for p in (0, 1)],
        pair_difference=diff.tolist(),
        matching=match(),
    )


if __name__ == "__main__":
    cli(run, __file__)
