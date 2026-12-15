"""Two charged pulses. Sum the paths of the six original colour labels."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import permutations
import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np

from . import nested_screen as n

OUT = Path(__file__).with_suffix(".json")
SITES = "HGIDCFBA"
SOURCE = "HGIFBA"
START = (0, 1, 2, -1, -1, 3, 4, 5)
LAYERS = (("CB", "GI"), ("CD", "BF"), ("DG", "BA"), ("GH",))
CUTS = dict(CB="BFA", CD="CBFA", GI="I", DG="HGI", GH="H", BF="F", BA="A")
SCALE = 10**16


def field(word, link):
    side = CUTS[link]
    z = len(side) - 4 * sum(word[SITES.index(x)] < 0 for x in side)
    return z if link == "CD" else -z


def walks(omit=False):
    @cache
    def turn(change):
        # The phase of the entire incoming word was already charged.
        h = arb(change) / 216
        g = arb.pi() / 4
        k = (g * g + h * h).sqrt()
        z = acb(0, -g - h).exp()
        return z * acb(k.cos(), h * k.sin() / k), z * acb(0, g * k.sin() / k)

    state = {START: acb(1)}
    for j in range(9):
        for w in state:
            state[w] *= acb(0, -arb(sum(field(w, e) ** 2 for e in CUTS)) / 108).exp()
        for link in LAYERS[j % 4]:
            if omit and link == "CD":
                continue
            a, b = map(SITES.index, link)
            nxt = defaultdict(acb)
            for w, amp in state.items():
                swapped = list(w)
                swapped[a], swapped[b] = w[b], w[a]
                alt = tuple(swapped)
                stay, move = turn(field(alt, link) ** 2 - field(w, link) ** 2)
                nxt[w] += amp * stay
                nxt[alt] += amp * move
            state = nxt
        yield state


def effects(state):
    # Interfere only histories ending with the same two lowers.
    groups = defaultdict(list)
    for w, amp in state.items():
        mask = "".join(x for x, i in zip(SITES, w) if i < 0)
        groups[mask].append((tuple(i for i in w if i >= 0), amp))
    for mask, terms in groups.items():
        coeff = defaultdict(acb)
        for left, a in terms:
            inv = tuple(left.index(i) for i in range(6))
            for right, b in terms:
                coeff[tuple(right[i] for i in inv)] += a.conjugate() * b
        yield mask, coeff


@cache
def sources():
    raw, _, den = n.preparation()
    real, imag = n.powers()
    out = [(raw, 42 * den)]
    for k in (1, 3, 5, 7):
        y = tuple(42 * x[k] - x[k].trace() * n.EYE.astype(object) for x in (real, imag))
        out.append((y, 42**2 * n.DEN))
    return out


@cache
def moments(p):
    # Exact expectation of the output permutation on the unaltered six.
    # Extend by I on CDE before using the nonorthogonal determinant columns.
    w, words, piv, inv = n.basis()
    r = words[piv].copy()
    for i, j in enumerate(p):
        r[:, n.LABELS.index(SOURCE[j])] = words[piv, n.LABELS.index(SOURCE[i])]
    power = 3 ** np.arange(8, -1, -1)
    perm = inv @ w[np.searchsorted(words @ power, r @ power)]
    return tuple(
        tuple(Fraction(t, den) for t in n.read(pair, perm)) for pair, den in sources()
    )


def cycles(p):
    seen = set()
    z = 0
    for i in range(len(p)):
        if i in seen:
            continue
        z += 1
        while i not in seen:
            seen.add(i)
            i = p[i]
    return z


S3 = list(permutations(range(3)))


def product_moment(p):
    # I/27 on each triple or its derivative per unit switch.
    # D60 = -4 I + 6 sum(swaps) - 9 sum(three-cycles).
    def kernel(i):
        return {1: -9, 2: 6, 3: -4}[cycles(i)]

    out = [3 ** cycles(p), 0, 0]
    for x in S3:
        for group in (0, 1):
            perm = list(range(6))
            perm[3 * group : 3 * group + 3] = [j + 3 * group for j in x]
            out[group + 1] += kernel(x) * 3 ** cycles(tuple(perm[j] for j in p))
    return (Fraction(out[0], 729), Fraction(out[1], 1620), Fraction(out[2], 1620))


def parameters():
    rates = []
    for k in (0, 1):
        p = list(range(6))
        p[3 * k : 3 * k + 3] = [3 * k + 1, 3 * k + 2, 3 * k]
        z = moments(tuple(p))
        assert all(not v for _, v in z)
        rates.append(tuple(-v[0] / 2 for v in z[1:]))
    return rates


def predictions(state, rates):
    @cache
    def terms(p):
        vals = moments(p)
        base, x, y = product_moment(p)
        model = [base] + [a * x + b * y for a, b in zip(*rates)]
        return tuple(
            acb(arb(z.numerator) / z.denominator, arb(k.numerator) / k.denominator)
            for z, k in (*[(t, Fraction(0)) for t in model], *vals)
        )

    for mask, coeff in effects(state):
        scores = [acb(0) for _ in range(10)]
        for p, z in coeff.items():
            for i, t in enumerate(terms(p)):
                scores[i] += z * t
        assert all(0 in v.imag for v in scores)
        yield mask, [v.real for v in scores]


def report():
    with ctx.workprec(144):
        rates = parameters()
        out = {}
        for stop, state in enumerate(walks(), 1):
            if stop < 5:
                continue
            items = dict(predictions(state, rates))
            for name in ("C", "D", "G", "H", "I", "signed", "nonzero"):

                def weight(mask):
                    z = 4 * (1 - sum(x in "CBFA" for x in mask))
                    return (
                        z
                        if name == "signed"
                        else int(z != 0)
                        if name == "nonzero"
                        else int(name in mask)
                    )

                vals = [
                    sum(weight(k) * v[i] for k, v in items.items()) for i in range(10)
                ]
                row = [(v * SCALE + arb(1) / 2).floor().unique_fmpz() for v in vals]
                assert all(x is not None for x in row)
                out[f"{name}{stop}"] = list(map(int, row))
        return dict(
            manifest=n.reg.DIGEST,
            scale=SCALE,
            rates=[[str(x) for x in a] for a in rates],
            signals=out,
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
