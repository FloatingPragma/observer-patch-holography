"""Read raw c4 costs for both charge signs on the same five links."""

from fractions import Fraction as F
from itertools import combinations, product
from collections import defaultdict

from ....electric import CHARGE_THIRDS, swap_term
from ..dressed_charge import balanced_arm as fixture

U, L = 4, 5
ARMS = ((1, 2, 5, 6, 7), (3, 4, 8, 9, 10))
ORIGINAL = ((1, 2), (3, 4))
MIRROR = ((1, 7), (3, 9))


def site_labels(setting, words):
    labels = {0: U}
    for arm, seats, w in zip(ARMS, setting, words, strict=True):
        labels.update(zip(seats, w, strict=True))
        labels.update(zip((i for i in arm if i not in seats), (1, 2, 3), strict=True))
    return labels


def read(labels):
    q = {i: CHARGE_THIRDS[x] for i, x in labels.items()}
    f = []
    for a, b in reversed(fixture.TREE):
        f.append(-q[b])
        q[a] += q[b]
    return tuple(reversed(f))


def norm(v):
    return sum(i * i for i in v)


def meter(arm, seats):
    setting = list(ORIGINAL)
    setting[arm] = seats
    table = {}
    for w in product((U, L), repeat=2):
        words = [(U, L), (L, U)]
        words[arm] = w
        f = read(site_labels(setting, words))
        table[w] = f[5 * arm : 5 * arm + 5]
    return table


def survey():
    winners = []
    for arm, sites in enumerate(ARMS):
        same = []
        for seats in combinations(sites, 2):
            table = meter(arm, seats)
            uu, ll = table[U, U], table[L, L]
            span = sum(abs(j - i) == 3 for i, j in zip(uu, ll, strict=True))
            difference = F(norm(ll) - norm(uu), 3)
            assert difference.denominator == 1 and difference % 2 == span % 2
            if difference == 0 and norm(table[U, L]) == norm(table[L, U]):
                same.append(seats)
        assert same == [MIRROR[arm]]
        winners.append(same[0])
    return tuple(winners)


def dwell():
    # No label moves during the wait. Use the full balanced word.
    out = {}
    for seats in (ORIGINAL, survey()):
        result = defaultdict(set)
        for w in product((U, L), repeat=4):
            if w.count(L) != 2:
                continue
            labels = site_labels(seats, (w[:2], w[2:]))
            f = read(labels)
            assert f[0] + f[5] == 0
            for i in (0, 1):
                arm = f[5 * i : 5 * i + 5]
                word = w[2 * i : 2 * i + 2]
                result[i, word].add((arm[0], norm(arm), norm(arm[1:])))
        assert all(len(group) == 1 for group in result.values())
        out[seats] = [
            next(iter(result[i, w])) for i in (0, 1) for w in product((U, L), repeat=2)
        ]
    return out


def prepare():
    edges, launches = fixture.archive()
    fixture.aperture(edges)
    # Begin on a sharp upper,lower at each original contact. Move the
    # far label outward and restore colours by choosing their order.
    labels = site_labels(ORIGINAL, ((U, L), (U, L)))
    for k in (2, 3, 4, 6, 7, 8, 6):
        a, b = fixture.TREE[k]
        old = list(read(labels))
        t = swap_term(labels[a], labels[b], old[k])
        labels[a], labels[b] = t.left, t.right
        old[k] = t.flux
        assert tuple(old) == read(labels)
    assert labels == site_labels(MIRROR, ((U, L), (U, L)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    prepare()
    print(dwell())
