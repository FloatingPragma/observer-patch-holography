"""Class-conditioned exterior letters after the five B then A signs."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from . import live_bit as h

OUT = Path(__file__).with_suffix(".json")
BINS = (
    (0, 1, 3, 4, 6, 7, 10, 12, 18, 22, 27, 28),
    (2, 5, 11, 14, 16, 19, 20, 21),
    (8, 9, 25, 26),
    (13, 15, 17, 23, 24, 29, 30, 31),
)


def weights():
    mass = np.trace(h.panel(), axis1=1, axis2=2) * 16
    assert np.array_equal(mass, mass.real.round())
    return [int(m.real) for m in mass]


def allocations():
    """All group totals with the three score masses and positive pure gain."""
    q, *rows = h.coordinates(h.columns(h.panel()))
    w = weights()
    groups = defaultdict(list)
    for i, row in enumerate(rows):
        groups[row].append(i)
    left, right = h.halves(groups, 2)
    keys = [groups[r] for r, _ in left + right]
    assert all(len({w[i] for i in group}) == 1 for group in keys)

    def emit(part, a=0, b=0, c=0, d=0, g=0, record=()):
        if not part:
            yield (a, b, c, d), g, record
            return
        row, limit = part[0]
        x, y, z, t = row
        mass = w[groups[row][0]]
        for j in range(limit + 1):
            yield from emit(
                part[1:],
                a + j * x,
                b + j * y,
                c + j * z,
                d + j * mass,
                g + j * t,
                (*record, j),
            )

    table = defaultdict(list)
    for key, gain, record in emit(left):
        table[key].append((gain, record))
    for (x, y, z, m), gain, record in emit(right):
        for f, first in table.get((-x, -y, -z, 240 - m), ()):
            if f + gain <= 0:
                continue
            totals = first + record
            for high in product(
                *(range(max(0, j - len(k)), j // 2 + 1) for j, k in zip(totals, keys))
            ):
                if sum(w[k[0]] * r for k, r in zip(keys, high)) != 80:
                    continue
                possible = 1
                for k, r in zip(keys, high):
                    for _ in range(r):
                        possible |= possible << w[k[0]]
                if possible & (1 << 40):
                    low = [len(k) - j + r for k, j, r in zip(keys, totals, high)]
                    yield keys, low, high, Fraction(f + gain, q[-1])


def pairs():
    """Yield all (class 0, union of classes 2 and 3), sorted word tuples."""
    for keys, low, high, _ in allocations():
        for z in product(*(combinations(k, c) for k, c in zip(keys, low))):
            zero = tuple(sorted(sum(z, ())))
            choices = (
                combinations([i for i in k if i not in zero], c)
                for k, c in zip(keys, high)
            )
            for t in product(*choices):
                yield zero, tuple(sorted(sum(t, ())))


def labels():
    """Post-sign terminal word masses in units of 1/2560 on the uniform blank."""
    n = h.n
    out = []
    for bits in product(range(2), repeat=5):
        u = n.ID
        for j, b in zip(h.ORDER, bits, strict=True):
            u = (n.P[j] if b else n.ID - n.P[j]) @ u
        # The intervening B turn contributes only a scalar phase.
        out.append(128 * (u @ u.conj().T).diagonal().real)
    x = np.array(out)
    assert np.array_equal(x, x.round()) and np.array_equal(x, x[:, ::-1])
    assert np.array_equal(x.sum(1), 8 * np.array(weights()))
    return x.astype(int)


def near_four(masses):
    """Double the cells for a fair terminal letter and pack in four bins."""
    seen = {(0, 0, 0, 0)}
    for x in masses * 2:
        seen = {
            tuple(sorted(a[:j] + (a[j] + x,) + a[j + 1 :]))
            for a in seen
            for j in range(4)
            if a[j] + x <= 81
        }
    return seen


def read(i, word):
    """Eight output labels using the shared report, sign 56 and slots 1,2."""
    b = int(word[0] == 4)
    if i in BINS[0]:
        return 2 * int(i % 2 == 0 and word[0] != word[1]) + b
    if i in BINS[1]:
        return 4 + b
    return 6 + int(i in BINS[3])


def report():
    w = weights()
    catalogue = set(pairs())
    zeros = {z for z, t in catalogue}
    assert (BINS[0], tuple(sorted(BINS[2] + BINS[3]))) in catalogue
    assert [sum(w[i] for i in block) for block in BINS] == [160, 80, 40, 40]
    cells = {
        tuple(sum(w[i] for i in z if i & 5 == k) for k in (0, 1, 4, 5)) for z in zeros
    }
    single = min(abs(m[0] + m[j] - 80) for m in cells for j in (1, 2))
    any_bit = min(
        abs(sum(sub) - 80)
        for m in cells
        for k in range(1, 4)
        for sub in combinations(m, k)
    )
    near = sorted(set().union(*(near_four(m) for m in cells)))
    x = labels()
    words = np.array(h.n.WORDS)
    parity = {}
    for a, b in combinations((0, 1, 4, 5), 2):
        diff = x[:, words[:, a] != words[:, b]].sum(1)
        parity[f"{a + 1}{b + 1}"] = int(
            min(abs(diff[list(z)].sum() - 640) for z in zeros)
        )
    refined = [0] * 8
    for i, row in enumerate(x):
        for t, count in zip(h.n.WORDS, row, strict=True):
            refined[read(i, t)] += int(count)
    return dict(
        manifest=json.loads(h.c.INPUTS.read_text())["manifest"],
        score_assignments=len(catalogue),
        class_zero_sets=len(zeros),
        exterior_histograms=len(cells),
        half_gaps_out_of_160=dict(single=single, any_bit=any_bit),
        four_bins_capped_at_81_out_of_320=near,
        terminal_parity_gaps_out_of_1280=parity,
        bins=BINS,
        refined_out_of_2560=refined,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
