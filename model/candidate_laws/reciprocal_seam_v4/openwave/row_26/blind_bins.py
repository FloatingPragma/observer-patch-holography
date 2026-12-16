"""A fixed exterior decoder on the second four-class exchange panel."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from . import exterior_bins as ex
from . import regional_null

OUT = Path(__file__).with_suffix(".json")
FEATURES = ("23", "45", "12", "56", "x1", "x2", "x5", "x6")


def decode(s23, s45, s12, s56, x1, x5, x6):
    """No access to sign 34, terminal letter 2 or the pooled class."""
    i = 16 * s23 + 8 * s45 + 4 * s12 + s56
    if i in (1, 4) or (i == 12 and x5 == x6) or (i in (0, 28) and x1 == x5 == x6):
        return 2 + x1
    if i == 5 or (x1 == 0 and (i in (0, 12, 16, 20) or (i == 28 and x5 == x6 == 1))):
        return 1
    return 0


def histories():
    """Joint blank masses, plus effects by available history."""
    h = ex.h
    n = h.n
    records = defaultdict(lambda: [0] * 4)
    effects = defaultdict(lambda: np.zeros_like(n.ID))
    for c, block in enumerate(ex.BINS):
        for i in block:
            s, t, u, v, w = map(int, f"{i:05b}")
            k = n.ID
            for link, odd in zip(h.ORDER, (s, t, u, v, w), strict=True):
                k = (n.P[link] if odd else n.ID - n.P[link]) @ k
            for row, word in zip(k, n.WORDS, strict=True):
                a, b, e, f = (bit // 4 for bit in word[:2] + word[4:])
                mass = 128 * np.vdot(row, row).real
                assert mass == int(mass)
                if mass:
                    records[s, t, u, w, a, b, e, f][c] += int(mass)
                    effects[s, t, u, w, a, b, e, f] += np.outer(row.conj(), row)
    assert np.array_equal(sum(effects.values()), n.ID)
    return records, effects


def panel():
    """Joint blank masses, plus effects of the class-blind letter alone."""
    records, fine = histories()
    effects = np.zeros((4, 20, 20), complex)
    for (s, t, u, w, a, _, e, f), effect in fine.items():
        effects[decode(s, t, u, w, a, e, f)] += effect
    return records, effects


def exclusive(records, drop):
    """Weight on observations possible only in class zero."""
    view = defaultdict(lambda: [0] * 4)
    for bits, masses in records.items():
        key = tuple(v for i, v in enumerate(bits) if i not in drop)
        for j, x in enumerate(masses):
            view[key][j] += x
    assert any(y and z for _, _, y, z in view.values())
    assert any(x and y for _, x, y, _ in view.values())
    return sum(a for a, b, c, d in view.values() if not (b or c or d))


def _choose(groups, target, col, selected=()):
    """Bounded multiplicities whose total mass in column col is target."""
    if not groups:
        if not target:
            yield selected
        return
    row, words = groups[0]
    for j in range(min(len(words), target // row[col]) + 1):
        yield from _choose(groups[1:], target - j * row[col], col, (*selected, j))


def _split(words, records):
    """Split the score-two words into two mass-320 labels."""
    pick = {0: ()}
    for w in words:
        a = records[w][0]
        pick.update({j + a: (*subset, w) for j, subset in pick.items() if j + a <= 320})
    return pick.get(320)


def marginal(records, histories):
    """All gains of marginal entropy on the fixed uniform joint table."""
    q, *rows = ex.h.coordinates(ex.h.columns(list(histories.values())))
    groups = defaultdict(list)
    for key, row in zip(histories, rows, strict=True):
        a, b, c, d = records[key]
        if not (c or d):  # The last two classes force label 0.
            groups[a, b, *row].append(key)
    shared, private = (
        [g for g in groups.items() if bool(g[0][1]) == flag] for flag in (True, False)
    )
    assert (len(shared), len(private)) == (8, 5)
    shared.sort(key=lambda group: -group[0][1])

    def total(bucket, counts):
        return tuple(
            sum(r[j] * k for (r, _), k in zip(bucket, counts, strict=True))
            for j in range(6)
        )

    left = {}
    for counts in _choose(shared, 320, 1):
        a, _, x, y, z, g = total(shared, counts)
        left.setdefault((a, x, y, z), {})[g] = counts
    right = set()
    rules = {}
    matches = set()
    for high in _choose(private, 640, 0):
        twos = [
            w for (_, words), n in zip(private, high, strict=True) for w in words[:n]
        ]
        half = _split(twos, records)
        if half is None:
            continue
        rest = [words[n:] for (_, words), n in zip(private, high, strict=True)]
        for ones in product(*(range(len(words) + 1) for words in rest)):
            scores = tuple(m + 2 * n for m, n in zip(ones, high, strict=True))
            a, _, x, y, z, g = total(private, scores)
            # Subtract twice the 640 already assigned to score two.
            key = (320 - (a - 1280), -x, -y, -z)
            right.add((*key, g))
            for extra, counts in left.get(key, {}).items():
                matches.add((*key, g, extra))
                gain = Fraction(g + extra, q[-1])
                choice = {w: 2 if w in half else 3 for w in twos}
                for words, k in zip(
                    [words for _, words in shared] + rest, counts + ones, strict=True
                ):
                    choice.update(dict.fromkeys(words[:k], 1))
                rules[gain] = "".join(
                    str(choice.get(w, 0)) for w in product((0, 1), repeat=8)
                )
    return dict(
        partial_sums=[sum(map(len, left.values())), len(right)],
        matches=len(matches),
        gain_witnesses={str(g): rules[g] for g in sorted(rules)},
    )


def report():
    records, effects = panel()
    weights = [[0] * 4 for _ in range(4)]
    for (s, t, u, w, a, _, e, f), masses in records.items():
        j = decode(s, t, u, w, a, e, f)
        for c, m in enumerate(masses):
            weights[c][j] += m
    one = {name: exclusive(records, (i,)) for i, name in enumerate(FEATURES)}
    two = max(exclusive(records, p) for p in combinations(range(8), 2))
    v, _ = regional_null.directions()
    score = effects[1] + 2 * (effects[2] + effects[3])
    leak = np.vdot(score, v)
    assert np.vdot(ex.h.n.Q, v) == 0 and leak == -105 / 4
    return dict(
        manifest=json.loads(ex.h.c.INPUTS.read_text())["manifest"],
        bins=ex.BINS,
        joint_out_of_2560=weights,
        full_exterior_histories=len(records),
        class0_exclusive_out_of_1280=dict(drop_one=one, best_six=two),
        marginal_letter_bits_per_V0=float(leak.real),
        marginal=marginal(*histories()),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
