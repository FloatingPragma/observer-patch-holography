"""A terminal message on only the twelve outer contacts."""

from fractions import Fraction as F

from mpmath import iv

from .read import RING, lead, seed, LIVE


def message(arm, links):
    def exchange(path):
        moves = list(zip(path, path[1:]))
        return moves + moves[-2::-1]

    # 968 to 998 via 1016 and 996, back the long way.
    word = exchange([968, 1016, 996, 999, 998]) + exchange(
        [998, 665, 667, 666, 689, 691, 688, 644, 968]
    )
    assert arm[968] == 4 and arm[998] == 1
    stocks = arm.copy()
    tags = {i: i for i in arm}
    impulse = {e: 0 for e in links}
    for i, j in word:
        term = lead.m.t.swap_term(stocks[i], stocks[j])
        stocks[i], stocks[j] = term.left, term.right
        tags[i], tags[j] = tags[j], tags[i]
        impulse[tuple(sorted((i, j)))] += term.flux * (1 if i < j else -1)
    assert stocks == arm and all(i == tags[i] for i in tags)
    assert sum(abs(x) for x in impulse.values()) == 12
    mean = sum(
        impulse[tuple(sorted((i, j)))] * (1 if i < j else -1)
        for i, j in zip(RING, RING[1:] + RING[:1])
    )
    assert abs(mean) == 12
    return [list(e) for e in word[:: mean // 12]]


def circle():
    old = iv.dps
    iv.dps = 30
    try:

        def number(q):
            return iv.mpf(q.numerator) / q.denominator

        def clip(x):
            assert x.delta < 1e-15
            return round(float(x.mid), 12)

        sigma = 9 / (4 * iv.sqrt(2))

        def prob(k, x):
            t = iv.mpf(1) / 8 + iv.mpf(["-1e-19", "1e-19"])
            for n in range(1, 11):
                w = iv.pi * n / 4
                t += (
                    2
                    * iv.sin(w / 2)
                    / (iv.pi * n)
                    * iv.exp(-sigma * w**2 / 2)
                    * iv.cos(w * (k - number(x)))
                )
            return t

        _, _, p = seed(4)
        blank = [prob(k, F(0)) for k in range(8)]
        live = [a * (1 - number(LIVE[4])) for a in blank]
        x, b = F(1), F(0)
        for weight in (p, 1 - 2 * p, p):
            for k in range(8):
                live[k] += number(weight * LIVE[4]) * (prob(k, x) + prob(k, -x)) / 2
            for _ in range(2):
                b -= 4 * x / 3
                x += b / 3

        def cost(y):
            return -sum(a * iv.ln(a) for a in y)

        gap = cost(live) - cost(blank)
        slope = -sum((a - b) * iv.ln(b) for a, b in zip(live, blank, strict=True))
        assert 0.0393 < gap < 0.0394 and gap < slope
        # Any later matched free age. The second moment is stationary
        # and |shift|^2 <= 9/8, even when its full law evolves.
        band = iv.mpf(["-1e-16", "1e-16"])
        for n in range(1, 11):
            w = iv.pi * n / 4
            coefficient = 2 * iv.sin(w / 2) / (iv.pi * n) * iv.exp(-sigma * w**2 / 2)
            cost_mode = -sum(iv.ln(p0) * iv.cos(w * k) for k, p0 in enumerate(blank))
            factor = iv.mpf(3) / 20 * w**2 / 2
            lower = max(0, (1 - w**2 * 9 / 96).a)
            band -= coefficient * cost_mode * factor * iv.mpf([lower, 1])
        assert 0.038 < band < 0.045
        return dict(
            positive=list(map(clip, live)),
            negative=list(map(clip, blank)),
            loss=clip(gap),
            all_ages_slope=[0.038, 0.045],
            loss_slope=clip(slope),
        )
    finally:
        iv.dps = old
