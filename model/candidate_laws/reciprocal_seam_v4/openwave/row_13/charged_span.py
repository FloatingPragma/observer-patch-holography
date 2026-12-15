"""Sharp terminal span test including every active contact on the charged guide."""

from functools import cache
from itertools import combinations, permutations
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx

from . import work_order as w

OUT = Path(__file__).with_suffix(".json")
LEFT, RIGHT = 215, 225
SCALE = 10**8


def launch(places, names):
    word = [0] * (RIGHT - LEFT + 1)
    for place, name in zip(places, names, strict=True):
        word[place - LEFT] = name
    return tuple(word)


def inputs():
    return [
        launch(sites, names)
        for sites in combinations(range(219, 224), 3)
        for names in permutations((1, 2, 5))
    ]


def hit(word):
    sites = [j for j, name in enumerate(word) if name]
    return sites[-1] - sites[0] > 4


def effect(times):
    # One word per site arrangement of two distinct positives and a lower.
    start = inputs()
    g = arb.pi() / 4

    @cache
    def phase(e):
        return acb(0, -arb(e) / 108).exp()

    @cache
    def turn(x, y):
        d = arb(y - x) / 216
        h = (g * g + d * d).sqrt()
        a = acb(0, -g - arb(x + y) / 216).exp()
        return a * acb(h.cos(), d * h.sin() / h), a * acb(0, g * h.sin() / h)

    def square(word, i):
        return (-3 + sum(-3 if c == 5 else 1 for c in word[: i + 1] if c)) ** 2

    state = {word: [acb(int(word == alt)) for alt in start] for word in start}
    for n in range(15):
        active = [k for k, t in enumerate(times[LEFT:RIGHT]) if t == n % 7]
        for word, row in state.items():
            assert not (times[LEFT - 1] == n % 7 and word[0])
            assert not (times[RIGHT] == n % 7 and word[-1])
            p = phase(
                sum(square(word, k) for k in range(RIGHT - LEFT) if k not in active)
            )
            state[word] = [p * r for r in row]
        for k in active:
            out = {}
            for word, row in state.items():
                x = square(word, k)
                if word[k] == word[k + 1]:
                    out[word] = [phase(x) * r for r in row]
                    continue
                alt = word[:k] + (word[k + 1], word[k]) + word[k + 2 :]
                stay, go = turn(x, square(alt, k))
                for dest, coef in ((word, stay), (alt, go)):
                    v = out.setdefault(dest, [acb(0)] * len(start))
                    for j, r in enumerate(row):
                        v[j] += coef * r
            state = out
    a = acb_mat([row for word, row in state.items() if hit(word)])
    return a.conjugate().transpose() * a


def positive(h, lower):
    # Hermitian elimination. A negative pivot gives a negative direction.
    a = h.tolist()
    for i, row in enumerate(a):
        p = row[i].real - arb(lower) / SCALE
        if p < 0:
            return False
        assert p > 0
        for j in range(i + 1, len(a)):
            coef = row[j].conjugate() / p
            for k in range(j, len(a)):
                a[j][k] -= coef * row[k]
    return True


def read():
    holders, times, manifest = w.chart()
    with ctx.workdps(56):
        h = effect(times)
        lower = 5248824
        assert positive(h, lower) and not positive(h, lower + 1)

        def scaled(p):
            return int((p * SCALE).floor().unique_fmpz())

        orders = {}
        for names in ((1, 2, 5), (1, 5, 2), (5, 1, 2)):
            j = inputs().index(launch((220, 221, 222), names))
            orders["".join("L" if x == 5 else "C" for x in names)] = scaled(
                h[j, j].real
            )

        def rate(d):
            g = arb.pi() / 4
            a = (g * g + (arb(d) / 216) ** 2).sqrt()
            return (g * a.sin() / a) ** 2

        passing = (1 - rate(32)) * rate(27) + rate(32) * rate(5)
        witness = rate(9) ** 2 * (
            (1 - rate(11)) * passing + rate(11) * (1 - rate(27)) * rate(27)
        )
        return dict(
            manifest=manifest,
            holders_215_to_225=holders[LEFT : RIGHT + 1],
            times_215_to_224=times[LEFT:RIGHT].tolist(),
            floor_scale=SCALE,
            write_15_minimum=lower,
            touching_distinct_colours=orders,
            control_compact_through_14=scaled(witness),
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
