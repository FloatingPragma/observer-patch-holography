"""Read delivered records. Compare exact Janus masses in Q(sqrt(5)) before taking logs."""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
import json
from math import comb, isclose, log, sqrt
from pathlib import Path

from ..fields.readings import decode
from ..hierarchy.causal_reader import inside

ROOT = Path(__file__).resolve().parents[1] / "records"
D = 40**3
R = sqrt(5)
A = (1 + 1 / R) / 2
B = 1 - A
ARMS = ("00", "11", "12", "21", "22")


def times(x, y):
    a, b = x
    c, d = y
    return (a * c + 5 * b * d, a * d + b * c)


def plus(*xs):
    return tuple(map(sum, zip(*xs, strict=True)))


def scaled(t, x):
    return tuple(t * c for c in x)


def pole(q, u):
    # Requests 0 and 1 have antipodes 3 and 2 respectively.
    assert q in (0, 1)
    return (-5, 5) if u in (q, 3 - q) else (5, -1)


def load(arm):
    doc = json.loads((ROOT / "entropy" / f"{arm}.json").read_text())
    words = doc.pop("words")
    assert doc == dict(
        arm=arm,
        seed=321,
        screen=20,
        order=2,
        readers=[[1, 4], [19, 9]],
        requests=[1, 1, 0],
        slots=[[0, 1], [1, 1], [1, 2]],
        pole_order="lexicographic 0..11 triples, last varies fastest",
        columns="xyw xyw xyw",
    )
    weights = defaultdict(lambda: (0, 0))
    for (u, v, z), w in zip(product(range(12), repeat=3), words, strict=True):
        assert len(w) == 9 and set(w) <= {"+", "-"}
        assert all((w[i] == w[i + 1]) == (w[i + 2] == "+") for i in (0, 3, 6))
        mass = times(times(pole(1, u), pole(1, v)), pole(0, z))
        weights[w] = plus(weights[w], mass)
    assert plus(*weights.values()) == (D, 0)
    return dict(weights), Counter(words)


def signs(w):
    return w[2], w[5], "+" if w[5] == w[8] else "-"


def k(w):
    return signs(w).count("-")


def parity(w):
    def typ(s):
        return 2 * (s[0] == "-") + (s[1] == "-")

    return inside(typ(w), 2) ^ inside(typ(w[3:]), 2)


def reduce_words(mass, label):
    result = defaultdict(lambda: (0, 0))
    for w, m in mass.items():
        result[label(w)] = plus(result[label(w)], m)
    return dict(result)


def entropy(ps):
    return -sum(p * log(p) for p in ps if p)


def measure(reference, velocity, denom, counts, slope, step):
    """Reference and tangent have the same denominator. Check both finite transfers."""

    def value(pair):
        return (pair[0] + R * pair[1]) / denom

    p = {i: value(ri) for i, ri in reference.items()}
    v = {i: value(vi) for i, vi in velocity.items()}
    assert all(x > 0 for x in p.values())
    assert isclose(sum(p.values()), 1) and abs(sum(v.values())) < 1e-13
    h = entropy(p.values())
    omega = sum(p[i] * log(counts[i]) for i in p)
    dh = -sum(v[i] * log(p[i]) for i in p)
    do = sum(v[i] * log(counts[i]) for i in p)
    assert abs(dh - slope) < 1e-12 and abs(do + slope) < 1e-12
    result = []
    for t in (-step, -0.01, 0.01, step):
        q = {i: p[i] + t * v[i] for i in p}
        assert min(q.values()) > 0
        kl = sum(q[i] * log(q[i] / p[i]) for i in p)
        change = entropy(q.values()) - h
        delta = sum((q[i] - p[i]) * log(counts[i]) for i in p)
        assert kl > 0 and abs(change + delta + kl) < 1e-12
        if abs(t) == 0.01:
            assert change * delta < 0
        result.append(dict(parameter=t, dH=change, dOmega=delta, KL=kl))
    return dict(
        labels=len(p), H=h, openness=omega, H_slope=dh, openness_slope=do, checks=result
    )


def pair_test(m):
    # Later page C summed out. Four opening weights (1 +/- r)/4.
    rr = defaultdict(lambda: (0, 0))
    vv = defaultdict(lambda: (0, 0))
    for arm in ARMS[1:]:
        for w, mass in m[arm].items():
            pair = w[:6]
            rr[pair] = plus(rr[pair], mass)
            vv[pair] = plus(vv[pair], scaled(1 if arm[0] == arm[1] else -1, mass))
    assert len(rr) == 16 and set(rr.values()) == {(D // 4, 0)}
    for w in rr:
        assert vv[w] == scaled(1 if w[2] == w[5] else -1, rr[w])
        assert (parity(w) == 0) == (w[:2] == w[3:5])
    # Home 1 already has B at v1. Retain it beside the parity, and every A is determined.
    assert len({(parity(w), w[3:5]) for w in rr}) == 16
    assert set(reduce_words(vv, lambda w: w[3:5]).values()) == {(0, 0)}
    results = {}
    for name, label, slope in (
        ("subset_parity", parity, -log(2) / 4),
        ("equal_only", lambda w: parity(w) == 0, log(3) / 4),
    ):
        counts = Counter(map(label, rr))
        expected = [2] * 6 + [4] if name == "subset_parity" else [4, 12]
        assert sorted(counts.values()) == expected
        h = measure(
            reduce_words(rr, label), reduce_words(vv, label), 4 * D, counts, slope, 0.5
        )
        assert abs(h["H"] + h["openness"] - log(16)) < 1e-12
        results[name] = h
    return results


def triple_test(m, n):
    ref = m["00"]
    assert len(ref) == 64
    assert set().union(*(m[s] for s in ARMS[1:])) == set(ref)
    for s in ARMS[1:]:
        assert len(m[s]) == 16
        assert {signs(w)[:2] for w in m[s]} == {
            tuple("+" if x == "1" else "-" for x in s)
        }
    sectors = Counter(map(k, ref))
    assert sectors == {0: 8, 1: 24, 2: 24, 3: 8}
    derivative = {}
    uniform = {}
    coeffs = [(3, 1), (2, 0), (2, 0), (3, -1)]
    for w, x in ref.items():
        # a,b have numerator (5,+/-1) over 10. A further factor 1/8 for the three orientations.
        num = (8, 0)
        for sign in signs(w):
            num = times(num, (5, 1 if sign == "+" else -1))
        assert num == x
        terms = [m[s].get(w, (0, 0)) for s in ARMS[1:]]
        assert plus(
            *(times(c, t) for c, t in zip(coeffs, terms, strict=True))
        ) == scaled(10, x)
        derivative[w] = plus(terms[2], scaled(-1, terms[1]))
        # Independent control using equal probabilities for the 12 poles per slot.
        assert (
            sum(c * n[s][w] for c, s in zip((4, 2, 2, 1), ARMS[1:], strict=True))
            == 9 * n["00"][w]
        )
        uniform[w] = n["21"][w] - n["12"][w]
    assert set(reduce_words(derivative, k).values()) == {(0, 0)}
    assert plus(*(ref[w] for w in ref if w[8] == "-")) == (2 * D // 5, 0)
    assert plus(*(derivative[w] for w in ref if w[8] == "-")) == (0, -D // 5)
    assert sum(uniform[w] for w in ref if w[8] == "-") == -(12**3) // 3
    results = {}
    for site, index in (("A", 0), ("B", 3)):

        def label(w, start=index):
            return (k(w), w[start : start + 2])

        counts = Counter(map(label, ref))
        assert sorted(counts.values()) == [4] * 8 + [8] * 4
        p = reduce_words(ref, label)
        v = reduce_words(derivative, label)
        assert sum(abs(a + b * R) for a, b in v.values()) == 2 * D
        for w, x in ref.items():
            d = counts[label(w)]
            assert d == 4 * comb(2, k(w) - (w[index + 2] == "-"))
            assert (d == 8) == (signs(w)[1 - index // 3] != signs(w)[2])
            if site == "A":
                assert (d == 8) == (w[8] == "-")
            assert p[label(w)] == scaled(d, x)
        results[site] = measure(
            p, v, D, counts, log(2) / R * (1 if site == "A" else -1), 0.1
        )
    bare = reduce_words(ref, lambda w: w[:2])
    assert {sum(1 for w in ref if w[:2] == i) for i in bare} == {16}
    assert set(bare.values()) == {(D // 4, D // 20), (D // 4, -D // 20)}
    assert reduce_words(derivative, lambda w: w[2]) == {"+": (-D, 0), "-": (D, 0)}
    return dict(
        sector_sizes=dict(sorted(sectors.items())),
        projections=results,
        unweighted_verdict_slope=-1 / 3,
        no_count_slack=log(2) - entropy([A, B]),
        no_count_entropy_slope=log(A / B),
    )


def overlaps():
    rows = []
    for run in json.loads((ROOT / "books.json").read_text())["runs"]:
        seals = run["seals"]
        graph = decode(seals)
        totals = []
        for h, (own, heard) in enumerate(seals):
            shared = {(h, i) for i in range(len(own))}
            for j, prefix in zip(graph[h], heard, strict=True):
                assert seals[j][0][: len(prefix)] == prefix
                shared.update((j, i) for i in range(len(prefix)))
            others = set()
            for j, (_, inbox) in enumerate(seals):
                if j != h:
                    others.update((j, i) for i in range(3))
                    for source, prefix in zip(graph[j], inbox, strict=True):
                        others.update((source, i) for i in range(len(prefix)))
            assert shared <= others
            totals.append(len(shared))
        rows.append(
            dict(
                n=len(seals),
                seed=run["seed"],
                slots=totals[:2],
                hist=dict(sorted(Counter(totals).items())),
            )
        )
    return rows


def analyze():
    if not __debug__:
        raise RuntimeError("Use enabled assertions")
    tables, counts, digests = {}, {}, {}
    for arm in ARMS:
        tables[arm], counts[arm] = load(arm)
        digests[arm] = sha256(
            (ROOT / "entropy" / f"{arm}.json").read_bytes()
        ).hexdigest()
    later = log(24) + 5 / 6 * entropy([A, B])
    return dict(
        sha256=digests,
        complete_runs=sum(sum(x.values()) for x in counts.values()),
        pairs=pair_test(tables),
        triples=triple_test(tables, counts),
        seals=overlaps(),
        ordinary_later_entropy=later,
        ordinary_later_slack=log(44) - later,
    )


def portable(x):
    """Keep displayed nats insensitive to differences in math libraries."""
    if isinstance(x, dict):
        return {str(k): portable(v) for k, v in x.items()}
    if isinstance(x, list):
        return list(map(portable, x))
    return round(x, 12) if isinstance(x, float) else x


if __name__ == "__main__":
    print(json.dumps(portable(analyze()), indent=2, sort_keys=True))
