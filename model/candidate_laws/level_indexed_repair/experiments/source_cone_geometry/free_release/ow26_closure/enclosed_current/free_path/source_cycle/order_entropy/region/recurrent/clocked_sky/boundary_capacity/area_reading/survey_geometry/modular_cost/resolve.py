"""Opening weights, conditional draws and directed transitions from local reports."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("phase.py")))
S, T = P["S"], P["T"]


def dictionary(reports):
    openings = defaultdict(set)
    decoder = {}
    for (s, a, b), r in reports.items():
        openings[r].add(s)
        assert decoder.setdefault((s, r), a) == a
    unique = {r: next(iter(o)) for r, o in openings.items() if len(o) == 1}
    assert len(unique) == 312
    assert sum(r in unique for r in reports.values()) == 984
    assert all(any(all(reports[s, a, b] in unique for b in T) for a in T) for s in S)

    def covers(subset):
        return all(
            any(reports[s, a, b] in unique for a, b in product(subset, repeat=2))
            for s in S
        )

    assert not any(covers(pair) for pair in combinations(T, 2))
    assert [x for x in combinations(T, 3) if covers(x)] == [((33, 0), (7, 0), (65, 0))]
    return decoder, unique


def joint(reports, w, q, transition=None):
    law = Counter()
    for s in S:
        if not w[s]:
            continue
        for a, b, c in product(T, repeat=3):
            x, y = reports[s, a, b], reports[s, b, c]
            if transition is None:
                law[x, y] += w[s] * q[s, a] * q[s, b] * q[s, c]
            else:
                mass = w[s] * q[s, a] * transition[s, a, b] * transition[s, b, c]
                for d in T:
                    law[x, y, reports[s, c, d]] += mass * transition[s, c, d]
    assert sum(law.values()) == 1
    return law


def recover_pairs(reports, dictionary, law):
    read, unique = dictionary
    marked = Counter()
    for (x, y), prob in law.items():
        if y in unique:
            s = unique[y]
            marked[s, read[s, x]] += prob
    weights, draws = {}, {}
    for s in S:
        h = sum(marked[s, a] for a in T)
        if not h:
            continue
        for a in T:
            draws[s, a] = marked[s, a] / h
        chance = sum(
            draws[s, a] * draws[s, b]
            for a, b in product(T, repeat=2)
            if reports[s, a, b] in unique
        )
        weights[s] = h / chance
    assert sum(weights.values()) == 1
    return weights, draws


def hidden_weights(rows, reports, dictionary, m):
    special = {(0, 1, 1, 2): -2, (0, 1, 2, 2): 1, (0, 2, 1, 2): 1}
    results = []
    for sign in (1, -1):
        x = {
            (s, a): 23 + sign * special.get(s, 0) * (-11 if a == (33, 3) else 1)
            for s, a in product(S, T)
        }
        assert min(x.values()) > 0
        count = {s: sum(x[s, a] for a in T) for s in S}
        total = sum(n * n for n in count.values())
        assert total == 1028592
        w = {s: F(n * n, total) for s, n in count.items()}
        q = {(s, a): F(n, count[s]) for (s, a), n in x.items()}
        two = joint(reports, w, q)
        assert recover_pairs(reports, dictionary, two) == (w, q)
        one = Counter()
        for (r, _), prob in two.items():
            one[r] += prob
        assert len(one) == 420
        frequency = tuple(sum(w[s] * q[s, a] for s in S) for a in T)
        missed = sum(w[s] * q[s, a] * m[s, a] for s, a in q)
        entropy = []
        for s in special:
            outcomes = Counter()
            for a in T:
                pair = tuple(rows[s, a][P["A"].index(i)] for i in (7, 33))
                outcomes[pair] += x[s, a]
            entropy.append(sorted(outcomes.values()))
        results.append((one, frequency, missed, two, entropy))
    a, b = results
    assert a[:3] == b[:3] and a[3] != b[3]
    assert a[4] == [[21, 21, 21, 42, 45]] + [[12, 24, 24, 24, 48]] * 2
    assert b[4] == [[1, 25, 25, 25, 50]] + [[22, 22, 22, 34, 44]] * 2
    print("420 positive probabilities identical, two reports recover both laws")


def stationary(back, s):
    # Solve pi(a) = sum_b pi(b) B(b,a) with sum pi=1.
    n = len(T)
    rows = [[back[s, b, a] - int(a == b) for b in T] + [F(0)] for a in T]
    rows.append([F(1)] * (n + 1))
    for j in range(n):
        k = next(i for i in range(j, n + 1) if rows[i][j])
        rows[j], rows[k] = rows[k], rows[j]
        r = rows[j] = [z / rows[j][j] for z in rows[j]]
        for i in range(n + 1):
            if i != j:
                rows[i] = [z - rows[i][j] * v for z, v in zip(rows[i], r, strict=True)]
    assert not any(rows[-1])
    return {a: rows[i][-1] for i, a in enumerate(T)}


def recover_triples(reports, dictionary, law):
    read, unique = dictionary
    marked = Counter()
    for (x, y, z), prob in law.items():
        if z in unique:
            s = unique[z]
            marked[s, read[s, y], read[s, x]] += prob
    weights, draws, transition = {}, {}, {}
    back = {}
    for s in S:
        freq = {b: sum(marked[s, b, a] for a in T) for b in T}
        if not sum(freq.values()):
            continue
        for b, a in product(T, repeat=2):
            back[s, b, a] = marked[s, b, a] / freq[b]
        p = stationary(back, s)
        for a in T:
            draws[s, a] = p[a]
        for a, b in product(T, repeat=2):
            transition[s, a, b] = p[b] * back[s, b, a] / p[a]
        chance = sum(
            p[a] * transition[s, a, b]
            for a, b in product(T, repeat=2)
            if reports[s, a, b] in unique
        )
        weights[s] = sum(freq.values()) / chance
    assert sum(weights.values()) == 1
    return weights, draws, transition


def correlated(reports, dictionary):
    # A directed six-cycle plus unequal self transitions and positive background.
    w = {s: F(i + 1, sum(range(1, 55))) for i, s in enumerate(S)}
    q, transition = {}, {}
    for i, s in enumerate(S):
        flow = {
            (a, b): 1 + int((j + 1) % 6 == k) * (i + 1) + int(j == k) * (k + 2)
            for j, a in enumerate(T)
            for k, b in enumerate(T)
        }
        for a in T:
            n = sum(flow[a, b] for b in T)
            assert n == sum(flow[b, a] for b in T)
            q[s, a] = F(n, sum(flow.values()))
            for b in T:
                transition[s, a, b] = F(flow[a, b], n)
    triples = joint(reports, w, q, transition)
    assert recover_triples(reports, dictionary, triples) == (w, q, transition)
    print(
        "Three reports recover all 54 stationary laws and 1944 directed transition probabilities"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    rows, answers, paths, m = P["measure"]()
    reports = P["reports"](answers)
    readout = dictionary(reports)
    hidden_weights(rows, reports, readout, m)
    correlated(reports, readout)
