"""Sharp total price for an opening and initial stock for uninterrupted service."""

from functools import cache
import json
from pathlib import Path

from flint import acb, acb_mat, arb, ctx
import numpy as np

from . import packed_threshold as prior

OUT = Path(__file__).with_suffix(".json")
Q = {".": 0, "C": 1, "U": 0, "D": -3}
PEAK = {"N": (13, "CCCCCC..U.DD"), "P": (17, "D.U.U.CCCCCC")}
OPEN = {"N": "CCDCU...CCDC", "P": "CCCU...CDCCU"}
UNIT = 10**32


def swap(w, k):
    return w[:k] + w[k + 1] + w[k] + w[k + 2 :]


def terms(w, enter, layer):
    f = enter
    fields = []
    for a in w:
        f += Q[a]
        fields.append(f)
    assert f == 0
    d = {k: (fields[k] + Q[w[k + 1]] - Q[w[k]]) ** 2 - fields[k] ** 2 for k in layer}
    return fields, d


def key(w, enter, layer):
    fields, d = terms(w, enter, layer)
    return 2 * sum(f * f for f in fields) + sum(d.values()), tuple(
        sorted(abs(z) for z in d.values() if z)
    )


def edge(key, upper=0):
    midpoint, diffs = key
    g = 27 * arb.pi()
    corr = sum((g * g + arb(d * d) / 4).sqrt() - g for d in diffs)
    return arb(midpoint) / 2 + (2 * upper * g + corr if upper else -corr)


def first_switch(w, enter, layers):
    """All-attempt probability of passing the first B switch on the lowest A line."""
    g = 27 * arb.pi()
    rate = arb(2) / 3
    _, d = terms(w, enter, layers[0])
    for k in (0, 8):
        rate *= g * g / (4 * g * g + d[k] ** 2)
    rev = swap(swap(w, 0), 8)
    _, d = terms(rev, enter, layers[1])
    for k, z in d.items():
        assert rev[k] != rev[k + 1]
        rate *= (1 + z / (4 * g * g + z * z).sqrt()) / 2
    return rate


def cone(target, layers):
    """Before each elementary turn, ignore all signs and cancellation."""
    live = {target}
    masks = []
    for k in reversed(sum(layers, [])):
        masks.append(live)
        live = live | {swap(w, k) for w in live}
    return masks


def branch(w, enter, layers, target, cap, odd=False):
    """Affordable motion or unrestricted with final high B. Optional odd A control."""
    gram, signs = prior.proof.colour()
    identity = acb_mat(np.eye(5, dtype=int).tolist())
    ket = acb_mat([[int(i == 0)] for i in range(5)])
    masks = cone(target, layers)
    g = 27 * arb.pi()

    @cache
    def allowed(k, high_delta):
        price = edge(k)
        if high_delta is not None:
            price += 2 * (g * g + arb(high_delta**2) / 4).sqrt()
        if cap:
            # Remove any exactly cancelling opposite radicals.
            equal = k == cap and (high_delta == 0 if odd else high_delta is None)
            if odd and high_delta and k[1].count(high_delta) >= 2:
                d = list(k[1])
                d.remove(high_delta)
                d.remove(high_delta)
                equal = (k[0], tuple(d)) == cap
            if not equal:
                diff = price - edge(cap) - 2 * g * int(odd)
                assert abs(diff) > arb("1e-20")
                if diff > 0:
                    return None
        return acb(0, -price / 108).exp()

    @cache
    def spectral(delta, t):
        d = arb(delta) / 2
        s = (g * g + d * d).sqrt()
        return (1 - t * d / s) / 2, -t * g / (2 * s)

    @cache
    def turn(e, f):
        a, b = prior.proof.coefficients(e, f)
        phase = acb(0, arb(e * e) / 108).exp()
        return a * phase, b * phase

    def advance(bank, layer, high, last, index, keep):
        mode = -1 if cap or index == 0 else (1 if last else 0)
        for word in list(bank):
            if cap or index == 0:
                _, d = terms(word, enter, layer)
                phase = allowed(
                    key(word, enter, layer), None if high is None else abs(d[high])
                )
                if phase is None:
                    del bank[word]
                    continue
                if not last:
                    bank[word] = phase * bank[word]
            elif not last:
                fields, _ = terms(word, enter, layer)
                bank[word] = (
                    acb(0, -arb(sum(f * f for f in fields)) / 108).exp() * bank[word]
                )
        for k, mask in zip(layer, keep, strict=True):
            t = 1 if k == high else mode
            after = {}
            for word, x in bank.items():
                other = swap(word, k)
                if word == other:
                    if word[k] == "C":
                        s = signs[word[:k].count("C")]
                        u = (
                            (identity - t * s) / 2
                            if t
                            else ((identity + s) - acb(0, 1) * (identity - s)) / 2
                        )
                        x = u * x
                    elif t == 1:
                        continue
                    if word in mask:
                        after[word] = x
                    continue
                if t:
                    _, d = terms(word, enter, [k])
                    a, b = spectral(d[k], t)
                else:
                    e = enter + sum(Q[c] for c in word[: k + 1])
                    a, b = turn(e, e + Q[word[k + 1]] - Q[word[k]])
                for dest, c in ((word, a), (other, b)):
                    if dest in mask:
                        y = c * x
                        after[dest] = after[dest] + y if dest in after else y
            bank = after
        return bank

    bank = {w: ket}
    for index, layer in enumerate(layers):
        keep = [masks.pop() for _ in layer]
        # Two upper signs would already exceed the odd control ceiling.
        choices = ([4] if index == 0 else [None, *layer]) if odd else [None]
        joined = {}
        for high in choices:
            data = advance(
                bank.copy(), layer, high, index == len(layers) - 1, index, keep
            )
            for label, x in data.items():
                joined[label] = joined[label] + x if label in joined else x
        bank = joined
    assert set(bank) == {target}
    x = bank[target]
    if cap:
        return abs((gram * x)[0, 0]) ** 2
    return (x.conjugate().transpose() * gram * x)[0, 0].real


def upper_bound(side, layers, enter):
    """All 55,440 layouts. Check the top B exactly and exclude its competitors."""
    raw, _, _ = prior.native.prepare(side)
    words, _, _, cuts = raw
    price = (cuts**2).sum(1)
    assert price.max() == (244 if side == "N" else 271)
    upper = edge(key(PEAK[side][1], enter, layers[1]), 4)
    assert upper > int(price.max()) + 6 * 27 * arb.pi()
    midpoint = 2 * price
    correction = np.zeros_like(price)
    active = np.zeros_like(price)
    for k in layers[1]:
        _, d = prior.mate(raw, k)
        midpoint += d
        correction += d * d
        active += (words[:, k] != words[:, k + 1]) | (words[:, k] == 1)
    # 672*(sqrt(g²+d²/4) - g) <= d². Round 2g up by less than .001.
    rate = 2 * 27 * arb.pi()
    assert rate * 1000 < 169647
    bound = (336 * midpoint + correction) * 1000 + 672 * 169647 * active
    candidates = words[bound >= 672000 * int(upper.floor().unique_fmpz())]
    assert len(candidates) == (8 if side == "N" else 4)
    target = key(PEAK[side][1], enter, layers[1])
    assert all(
        key("".join(".CCCUD"[i] for i in row), enter, layers[1]) == target
        for row in candidates
    )
    return upper


def receipt():
    spec = prior.proof.inputs()
    layers = spec["guide"]["layers"]
    result = dict(guide=spec["guide"], rate_scale=UNIT, price_scale=prior.proof.UNIT)
    with ctx.workprec(160):
        for side, body in spec["words"].items():
            w = "." + body + ".."
            enter = spec["entering"][side]
            initial = edge(key(w, enter, layers[0]))
            reversed_word = swap(swap(w, 0), 8)
            first = key(reversed_word, enter, layers[1])
            need = edge(first)
            cap = first if side == "N" else key(w, enter, layers[0])
            opening = branch(w, enter, layers * 4, OPEN[side], cap)
            control = branch(
                w, enter, layers * 4, OPEN[side], key(w, enter, layers[0]), odd=True
            )
            full = upper_bound(side, layers, enter)
            count, layout = PEAK[side]
            hit = branch(w, enter, (layers * 5)[: count + 1], layout, None)
            prices = [initial, need, edge(cap) - initial, full, full - initial]
            assert opening > arb("5e-25") and hit > arb("1e-12")
            result[side] = dict(
                prices=[prior.proof.centre(value) for value in prices],
                first_switch_rate=int(
                    (first_switch(w, enter, layers) * UNIT).floor().unique_fmpz()
                ),
                opening=OPEN[side],
                opening_rate=int((opening * UNIT).floor().unique_fmpz()),
                zero_stock_odd=int((control * UNIT).floor().unique_fmpz()),
                peak_after=count,
                peak_check=layout,
                peak_rate=int((hit * UNIT).floor().unique_fmpz()),
            )
    return result


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
