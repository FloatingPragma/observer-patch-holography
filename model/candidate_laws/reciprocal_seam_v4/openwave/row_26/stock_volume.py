"""Read six terminal stocks. Enclose one-sweep Gram changes on all six-site trees."""

from functools import lru_cache
from hashlib import sha256
from itertools import permutations, product
import json
from math import log2
from pathlib import Path

from flint import arb, ctx

from . import member_correlation as mc

OUT = Path(__file__).with_suffix(".json")
S = ((0, 1), (2, 3), (4, 5))
LABEL = {0: "V", 4: "U", 5: "L"}
ALPHABET = ("LL", "LU", "LV", "UU", "UV", "VV")


@lru_cache(None)
def transfer(e, delta):
    if delta == 0:
        return arb("0.5")
    g = arb.pi() / 4
    h = (g * g + (arb(2 * e * delta + delta * delta) / 216) ** 2).sqrt()
    return (g * h.sin() / h) ** 2


@lru_cache(None)
def moved(word, a, b):
    w = list(word)
    w[a], w[b] = word[b], word[a]
    return tuple(w)


def paths(initial, visits):
    # Every crossing of a tree bond changes the vector of stocks on either
    # side by a unique ordered replacement. Hence no merging of amplitudes.
    bank = {initial: arb(1)}
    for (a, b), e in visits:
        for w, p in list(bank.items()):
            if w[a] == w[b]:
                continue
            delta = 3 * ((w[a] == 5) - (w[b] == 5))
            other = moved(w, a, b)
            assert other not in bank
            bank[other] = p * transfer(e, delta)
            bank[w] = p - bank[other]
    return bank


@lru_cache(None)
def entries(word, pairs):
    def eq(i, j):
        return int(word[i] == word[j])

    def cross(i, j):
        a, b = pairs[i]
        c, d = pairs[j]
        return eq(a, c) + eq(b, d) - eq(a, d) - eq(b, c)

    return [1 - eq(a, b) for a, b in pairs] + [cross(0, 1), cross(1, 2), cross(2, 0)]


def determinant(bank, pairs=S):
    # d,e,f are double the off-diagonal entries in cyclic order.
    row = [arb(0) for _ in range(6)]
    for word, p in bank.items():
        for i, coefficient in enumerate(entries(word, pairs)):
            if coefficient:
                row[i] += coefficient * p
    a, b, c, d, e, f = row
    return a * b * c + (d * e * f - a * e * e - b * f * f - c * d * d) / 4


def orders(edges):
    seen = set()
    for order in permutations(edges):
        key = tuple(tuple(e for e in order if i in e) for i in range(6))
        if key not in seen:
            seen.add(key)
            yield order


def settings(word, edges, f):
    for edge in edges:
        a, b = edge
        sign = 1 if word[a] == 5 else -1
        if edge in S:
            yield (sign * f, sign * (-f - 3))
        elif word[a] != word[b]:
            yield (sign * f,)
        else:
            yield sorted({f, -f})


def scan(endpoint):
    edges = S + ((0, 2), (endpoint, 4))
    schedules = list(orders(edges))
    count = 0
    low, high = arb(1), arb(0)
    for choices in product([0, 1], repeat=3):
        word = tuple(4 + int(i % 2 == choices[i // 2]) for i in range(6))
        controls = [replace(word, i) for i, v in enumerate(word) if v == 4]
        for f in (0, -1):
            for values in product(*settings(word, edges, f)):
                fields = dict(zip(edges, values, strict=True))
                for order in schedules:
                    visits = [(e, fields[e]) for e in order]
                    original = determinant(paths(word, visits))
                    for changed in controls:
                        delta = determinant(paths(changed, visits)) - original
                        assert delta > arb("3.80e-18") and delta < arb(".293")
                        low = low.min(delta)
                        high = high.max(delta)
                        count += 1
    return dict(
        orders=len(schedules),
        comparisons=count,
        minimum=low.str(10),
        maximum=high.str(10),
    )


def replace(w, site):
    return tuple(
        0 if (site == "all" or site == i) and q == 4 else q for i, q in enumerate(w)
    )


def record(word, pairs, visits):
    bank = paths(word, visits)
    assert sum(bank.values()).contains(1)
    entropies = []
    for i, j in pairs:
        table = dict.fromkeys(ALPHABET, 0.0)
        for w, p in bank.items():
            table["".join(sorted([LABEL[w[i]], LABEL[w[j]]]))] += float(p)
        entropies.append(
            round(-sum(q * log2(q) for q in table.values() if q), 10) or 0.0
        )
    det = determinant(bank, pairs)
    assert det >= 0 or det.contains(0)
    return dict(volume=round(float(det.nonnegative_part().sqrt()), 10), bits=entropies)


def report():
    raw = mc.OUT.read_bytes()
    source = json.loads(raw)
    samples = {}
    with ctx.workprec(128):
        transfer.cache_clear()
        for x in source["inputs"]["examples"]:
            pairs = tuple(map(tuple, x["strict"]))
            for f in (0, -1):
                s = mc.guide(x, f)
                trials = {}
                visits = list(zip(s.edges, s.fluxes[0], strict=True))
                first = [visits[k] for k in s.layers[0]]
                original = determinant(paths(s.initial, visits), pairs)
                for site in [
                    "intact",
                    *[i for i, q in enumerate(s.initial) if q == 4],
                    "all",
                ]:
                    w = replace(s.initial, site)
                    trials[str(site)] = [record(w, pairs, t) for t in (first, visits)]
                    if isinstance(site, int):
                        delta = determinant(paths(w, visits), pairs) - original
                        trials[str(site)][1]["det_increase"] = float(
                            f"{float(delta):.10g}"
                        )
                samples[f"{x['group']}/{f}"] = trials
        checks = {k: scan(i) for i, k in enumerate(("fork", "path"))}
    return dict(
        manifest_sha256=source["manifest_sha256"],
        member_sha256=sha256(raw).hexdigest(),
        panels="First layer then first sweep. Pairs 01,24,35. Key is removed upper site.",
        samples=samples,
        determinant_increase=checks,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
