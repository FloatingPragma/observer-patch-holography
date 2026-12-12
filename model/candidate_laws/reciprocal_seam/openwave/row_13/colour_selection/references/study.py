"""Delayed Bell comparisons on six independent retained qutrits."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json

import numpy as np

from ...field_tags import study as source


M = ((0, 1), (2, 3), (4, 5))
PAIRS = sorted(
    {
        tuple(sorted(tuple(sorted(t[i : i + 2])) for i in (0, 2, 4)))
        for t in permutations(range(6))
    }
)
LABELS = np.array(list(product(range(3), repeat=6)))
COLS = np.array(list(product(range(3), repeat=3)))
OMEGA = np.array([[1, 0], [0, 1], [-1, -1]])


def target():
    """Sort each material pair and keep the index of the missing colour."""
    arms = source.colour_arms()[0]
    basis = [
        tuple(j + 1 for missing in c for j in range(3) if j != missing) for c in COLS
    ]
    d = np.array([arms.get(w, 0) for w in basis])
    assert d @ d == 6 and len(arms) == 48
    return d


def outcomes(pairs):
    # First colour x, second x+a. A reference bra contributes omega^(-bx).
    words = np.empty((729, 27, 6), dtype=int)
    for k, (i, j) in enumerate(pairs):
        words[:, :, i] = COLS[:, k]
        words[:, :, j] = (COLS[None, :, k] + LABELS[:, 2 * k, None]) % 3
    phases = OMEGA[(-LABELS[:, 1::2] @ COLS.T) % 3]
    x, y = words[:, :, ::2], words[:, :, 1::2]
    weight = np.prod(np.sign(y - x), axis=2)
    missing = (3 - x - y) % 3
    index = missing @ np.array([9, 3, 1])
    compressed = np.zeros((729, 27, 2), dtype=int)
    np.add.at(compressed, (np.arange(729)[:, None], index), phases * weight[:, :, None])
    return compressed


def norm(v):
    x, y = v[..., 0], v[..., 1]
    return x * x + y * y - x * y


def rays(v):
    """Primitive coordinates of v times conjugate of its first nonzero entry."""
    u = v[np.arange(len(v)), (norm(v) > 0).argmax(axis=1)]
    x, y = v[..., 0], v[..., 1]
    a, b = u[:, 0, None], u[:, 1, None]
    # (x+yw) (a-b-bw), w²=-1-w.
    p = np.stack([x * (a - b) + y * b, y * a - x * b], axis=2)
    flat = p.reshape(len(v), -1)
    scale = np.gcd.reduce(flat, axis=1)
    assert (scale > 0).all()
    return [tuple(map(int, z)) for z in flat // scale[:, None]]


def label(i):
    return "".join(map(str, LABELS[i]))


def fourier(v, d):
    # The omitted colour transforms by the conjugate matrix up to
    # determinant and signs. On permutations these signs are constant.
    rows = COLS[d != 0]
    assert sorted(map(tuple, rows)) == sorted(permutations(range(3)))
    f = OMEGA[(-rows @ rows.T) % 3]
    a, b = f[..., 0], f[..., 1]
    x, y = v[:, d != 0, 0], v[:, d != 0, 1]
    z = np.stack([x @ a - y @ b, y @ a + x @ b - y @ b], axis=2)
    return norm(z).sum(axis=1)


def run():
    d = target()
    assert len(PAIRS) == 15
    win = 0
    counts = Counter()
    support_alias = Counter()
    fidelity = Counter()
    outputs = Counter()
    details = []
    for pairs in PAIRS:
        v = outcomes(pairs)
        n = norm(v).sum(axis=1)
        overlap = norm(np.einsum("k,bkj->bj", d, v))
        odd = n > 0
        exact = odd & (overlap == 6 * n)
        support = odd & (norm(v[:, d == 0]).sum(axis=1) == 0)
        uniform = support & (np.ptp(norm(v[:, d != 0]), axis=1) == 0)
        assert n.sum() == 729 * 8 and overlap.sum() == 6 * 216
        assert (overlap <= 6 * n).all() and (n <= 216).all()
        assert (uniform[exact]).all()
        crossed = not set(pairs).intersection(M)
        assert np.array_equal(uniform, crossed & (LABELS[:, ::2] == 0).all(axis=1))
        assert (n[uniform] == 6).all()
        alias = uniform & ~exact
        passes = fourier(v, d)
        assert (passes[exact] == 162).all()
        assert (passes[alias] == 9 * overlap[alias]).all()
        support_alias.update(str(Fraction(int(q), 162)) for q in passes[alias])
        win += int(n[exact].sum())
        counts.update(map(int, n))
        fidelity.update(
            str(Fraction(int(o), 6 * int(q)))
            for o, q in zip(overlap[odd], n[odd], strict=True)
        )
        outputs.update(rays(v[odd]))
        hit = [label(k) for k in np.flatnonzero(exact)]
        assert hit == (["000000", "010101", "020202"] if crossed else [])
        details.append(
            {
                "pairs": [list(x) for x in pairs],
                "odd_possible": int(odd.sum()),
                "target": hit,
            }
        )
    total = 15 * 729 * 216
    p = Fraction(win, total)
    odd_probability = Fraction(sum(q * k for q, k in counts.items()), total)
    assert p == Fraction(2, 32805) and odd_probability == Fraction(1, 27)
    assert support_alias == {"0": 144, "1/2": 48}
    assert sum(fidelity.values()) == sum(outputs.values()) == 10935 - counts[0]
    return {
        "tips": list(source.TIPS),
        "cases": details,
        "numerator_counts": {str(i): counts[i] for i in sorted(counts)},
        "denominator": 216,
        "matching_labels": 15 * 729,
        "target_labels": fidelity["1"],
        "fidelity_counts": dict(sorted(fidelity.items())),
        "rays": len(outputs),
        "ray_multiplicity": {
            str(i): k for i, k in sorted(Counter(outputs.values()).items())
        },
        "alias_fourier": dict(sorted(support_alias.items())),
        "all_odd": str(odd_probability),
        "odd_given_target_labels": "1/36",
        "success": str(p),
        "wrong_odd": str(odd_probability - p),
        "failed_signs": str(1 - odd_probability),
        "reject": str(1 - p),
        "target_given_odd": str(p / odd_probability),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
