"""A finite resonant meter. Every input has one energy-preserving output."""

from fractions import Fraction as F

from .compare import CHOSEN, KEYS, MASKS, rounded, r


def sharpen(k, w):
    h, i, j = k
    assert w.index(5) // 3 == i
    assert all(w[3 * x + y] in (4, 5) for x, y in enumerate(MASKS[j]))
    return w[:h] + (0,) + w[h:]


def contrasts():
    col = r.column(1)
    left = {(0,) + w for w in col}
    right = {w + (0,) for w in col}
    a, b, c = CHOSEN
    groups = []
    for k in CHOSEN:
        keep = [
            w
            for w, i in col.items()
            if k[1] == i
            and all(w[3 * x + y] in (4, 5) for x, y in enumerate(MASKS[k[2]]))
        ]
        assert len(keep) == 48
        groups.append(keep)
    j = [(w, tuple(w[x] for x in r.PERM)) for w in groups[0]]
    ranks = [(w, v) for w, v in j if v in groups[1] and r.blocked(w, v, col, col)]
    slides = [
        w
        for w in groups[2]
        if w in groups[1] and r.blocked((0,) + w, w + (0,), left, right)
    ]
    assert len(ranks) == 12 and len(slides) == 24
    for w, v in ranks:
        x, y = sharpen(a, w) + (5,), sharpen(b, v) + (5,)
        f = r.gate.fields(x, 0)
        z, g = r.gate.run(x, f, list(r.routes())[9])
        assert z == y
        assert sum((v - u) ** 2 for u, v in zip(f, g)) <= 34
    for w in slides:
        x, y = sharpen(c, w) + (5,), sharpen(b, w) + (5,)
        f = r.gate.fields(x, 0)
        z, g = r.gate.run(x, f, range(9))
        assert z == y
        assert sum((v - u) ** 2 for u, v in zip(f, g)) == 15
    return [len(ranks), len(slides)]


def check(weights, delta, d):
    # Label energies are written as signed integer multiples of 1/d.
    starts = [d - delta[k] for k in CHOSEN]
    assert len(set(starts)) == 3 and 0 < min(starts) < max(starts) < d
    out = {(k, s): s + delta[k] for k in KEYS for s in starts}
    assert min(out.values()) > 0
    levels = sorted({0, *starts, *out.values()})
    # On each stock pair and supply support this map and its inverse
    # exchange disjoint basis pairs. All other inputs are idle.
    assert len({(k, t) for (k, s), t in out.items()}) == len(out)
    assert sum(weights.values()) == 1
    selected = []
    total = F(0)
    for (k, s), t in out.items():
        assert t - s == delta[k]
        total += weights[k] * F(t - s, 3 * d)
        if t == d:
            selected.append(k)
    assert sorted(selected) == sorted(CHOSEN)
    assert len(set(weights[k] for k in selected)) == 1
    chance = sum(weights[k] for k in selected) / 3
    a, b = contrasts()
    # At this output the 3 x 48 words have equal probabilities.
    # Vacuum overlap >= 1-d^2/72 on the registered modes with omega>1.
    ranks = F(a, 144) * (1 - F(34, 72))
    slide = F(b, 144) * (1 - F(15, 72))
    assert total > F(299, 10**5) and chance > F(179, 10**4)
    return dict(
        selected_h_i_mask=CHOSEN,
        mask_digits=[MASKS[k[2]] for k in CHOSEN],
        start_numerators=starts,
        levels=len(levels),
        largest_numerator=max(levels),
        success_probability_x1e9=rounded(chance),
        inclusive_gain_x1e9=rounded(total),
        gain_above_input_cap_x1e9=rounded(F(d - max(starts), d)),
        rank_and_slide_counts=[a, b],
        conditional_floor=[str(ranks), str(slide)],
        inclusive_floor_x1e9=[int(t * chance * 10**9) - 1 for t in (ranks, slide)],
    )
