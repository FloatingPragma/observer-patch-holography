"""Terminal split tests after the round trip, with the schedule retained."""

from fractions import Fraction as F

from ..separated_clock import compare as c


def bounds(p):
    r = c.r
    col = r.column(p)
    left = {(0,) + w for w in col}
    right = {w + (0,) for w in col}
    sets = []
    for h, i, j in c.CHOSEN:
        sets.append(
            [
                w
                for w, t in col.items()
                if t == i
                and all(w[3 * n + k] in (4, 5) for n, k in enumerate(c.MASKS[j]))
            ]
        )
    a, b, z = sets
    assert len(a) == len(b) == len(z) == 48
    ranks = [
        (w + (0,), v + (0,))
        for w in a
        for v in [tuple(w[k] for k in r.PERM)]
        if v in b and r.blocked(w, v, col, col)
    ]
    slides = [
        ((0,) + w, w + (0,))
        for w in z
        if w in b and r.blocked((0,) + w, w + (0,), left, right)
    ]
    assert len(ranks) == 12 and len(slides) == 24

    def cost(pair):
        x, y = pair
        delta = [r.Q[k] - r.Q[t] for k, t in zip(x, y, strict=True)]
        # Unique zero-exterior translation on the analysis path.
        running = 0
        shift = []
        for t in delta:
            running += t
            shift.append(running)
        assert shift[-1] == 0
        return 2 * sum(t * t for t in delta) + sum(t * t for t in shift)

    return [(len(s), max(map(cost, s))) for s in (ranks, slides)]


def scores(duty, cert):
    w = c.weight(duty)
    assert len(set(w[k] for k in c.CHOSEN)) == 1
    prob = w[c.CHOSEN[0]] / 48

    def score(count, limit):
        # All transverse frequencies exceed 1 on the certified sphere.
        r = F(limit, 72)
        assert 0 < r < 128
        return int(10**9 * prob * count * (1 - r / 128) ** 128)

    return [[score(*pair) for pair in z] for z in cert]
