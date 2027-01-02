"""Check two local reports and their predictions on the 43 releases."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A, B = 5170, 4720
U, V = 3502, 4937
DIGEST = "3eb99cd0cfe07ed11af1c78702eafdf4ad3224e70229922aa073984d95baf7a3"


def selection(links, hand, book, sink):
    # The qualification can be read entirely at B. Check all single grants
    # without assuming that a six-receipt run also qualifies for A.
    first = {u: (hand[u] + sum(book[u][:3])) % 3 for u in links}
    eligible = {}
    for h in links:
        if h in (A, B):
            continue
        u = h
        steps = {}
        row = []
        while u != sink:
            row.append(u)
            v = links[u][(first[u] + steps.get(u, 0)) % 3]
            steps[u] = steps.get(u, 0) + 1
            u = v
        if steps.get(B, 0) >= 6:
            eligible[h] = row
    return eligible


def check(root=HERE):
    g = run_path(str(root / "relative_gain.py"))
    c = g["C"]
    sink, links, hand, book = c["N"]["read"]()
    assert [sum(book[u][3:]) for u in (A, B, U, V)] == [215, 329, 656, 283]
    raw = decompress((root / "common_rates.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == c["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    trials = {h: p for h, p in paths.items() if p.count(B) >= 6}
    assert (
        len(paths) == 520
        and len(trials) == 43
        and sum(map(len, trials.values())) == 11871
    )
    assert len(links) == 6426 and selection(links, hand, book, sink) == trials
    touched = set.union(*(set(p) for p in trials.values()))
    assert len(touched) == 195 and not touched.intersection([0, 5])
    assert U not in trials and V not in trials
    # Verify all signed debits and receipts. Keep even discarded inputs.
    raw = decompress((HERE / "relay_pair.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert len(data) == 2
    records = defaultdict(dict)
    for rev, tests in enumerate(data):
        assert [h for h, _ in tests] == list(trials)
        for h, entries in tests:
            p = trials[h]
            assert [u for u, _, _ in entries] == sorted(set(p))
            positions = defaultdict(list)
            for i, u in enumerate(p):
                positions[u].append(i)
            for u, word, arrivals in entries:
                w = bytes.fromhex(word)
                assert all(x // 8 == 31 for x in w)
                slots = sorted((x for x in links[u] if x != sink), reverse=bool(rev))
                at = 0
                it = iter(arrivals)
                for turn, i in enumerate(positions[u]):
                    if i:
                        packet = next(it)
                        assert len(packet) == 14 and packet[0] == p[i - 1]
                        assert w[at] == 8 * packet[1] + 3 + slots.index(p[i - 1])
                        at += 1
                    v = p[i + 1] if i + 1 < len(p) else sink
                    door = (hand[u] + sum(book[u][:3]) + turn) % 3
                    assert w[at] % 8 == door and links[u][door] == v
                    at += 1
                assert next(it, None) is None and at == len(w)
                records[h].setdefault(u, []).append((h == u, w, arrivals))

    # A single reader fails even given both endpoint reports. The sets of
    # workers able to distinguish the two opposite-sign pairs are disjoint.
    def changed(h, k):
        return {u for u in touched if records[h].get(u) != records[k].get(u)}

    left, right = changed(3142, 3323), changed(6114, 5873)
    assert (len(left), len(right)) == (42, 31) and left.isdisjoint(right)
    assert not {A, B}.intersection(left | right)
    da, db = (c["distances"](links, u) for u in (A, B))
    assert (db[U], db[V]) == (6, 3)
    assert min(db[u] for u in left) == 6
    same = {h for h in trials if all(records[h][u] == records[3142][u] for u in (A, B))}
    assert len(same) == 19 and {3142, 3323, 6114, 5873} <= same
    print(
        "Different input histories on the two pairs",
        len(left),
        len(right),
        "overlap",
        len(left & right),
    )
    # Decode the actual reports without access to the distance weights.
    bits = {}
    for h, p in trials.items():
        r = records[h]
        for rev in range(2):
            u = U in r and bool(r[U][rev][2])
            arrivals = r[V][rev][2]
            assert len(arrivals) >= 2
            v = any(packet[0] == 5162 for packet in arrivals[:2])
            assert bits.setdefault(h, (u, v)) == (u, v)
        # At least one positive report is generated before B credit 333.
        end = [i for i, u in enumerate(p) if u == B][3]
        first = [i for i, u in enumerate(p) if u == U]
        second = [i for i, u in enumerate(p) if u == V][:2]
        hits = first + [i for i in second if p[i - 1] == 5162]
        assert bool(hits) == any(bits[h])
        if hits:
            assert min(hits) < end
    assert Counter(bits.values()) == {(0, 0): 27, (0, 1): 4, (1, 0): 9, (1, 1): 3}
    assert Counter(bits[h] for h in same) == {
        (0, 0): 11,
        (0, 1): 1,
        (1, 0): 4,
        (1, 1): 3,
    }
    assert all(any(bits[h]) for h in (3142, 6114))
    assert [i for i, u in enumerate(trials[3142]) if u == U] == [176]
    assert (
        trials[3142][175] == 3321
        and list(i for i, u in enumerate(trials[3142]) if u == B)[3] == 210
    )
    for h in (3142, 5873):
        assert [p[0] for p in records[h][V][0][2][:2]] == [4716, 4716]
    assert not any(bits[5873]) and not any(bits[3323])
    print("Two relay reports", Counter(bits.values()))
    rows = {
        h: (c["readings"](p, A, da), c["readings"](p, B, db)) for h, p in paths.items()
    }
    g["witnesses"](rows)
    certify(g, rows, bits)
    independent(g, rows, bits)
    four(g, rows, bits, same)


def four(g, rows, bits, same):
    # P at B, credit 332 to 333. Coefficients act on raw durations.
    test = {3142: 425, 3697: -179, 4728: -791, 4949: 448}
    assert test.keys() <= same and len(same) == 19
    keys = [g["E"], g["EXTRA"], (5166, 7, 2, 7, 3), (5397, 1, 2, 1, 3)]
    low = (714, 0, 163, 103)
    high = (717, 1568, 207, 0)
    for k in range(101):
        terms = [g["contributions"](rows, t, k) for t in keys]
        v = [z * g["gaps"](rows, h, k)[0] for h, z in test.items()]
        s, t = sum(v), sum(map(abs, v))
        if k <= 13:
            assert 2000 * s + t <= 0
        for weights, n, d in ((low, 0, 1), (low, 28, 25), (high, 28, 25), (high, 1, 0)):
            score = sum(
                z * (n * x + d * y) for z, (x, y) in zip(weights, terms, strict=True)
            )
            assert 200 * score <= d * (2000 * s - t)

    # All triples of fixed choices. Each row gives a pair of positive
    # predictions indistinguishable on some subset, in the same units.
    def scale(w, n):
        return {k: n * v for k, v in w.items()}

    def total(w, h, i):
        return sum(z * g["gaps"](rows, h, k)[i] for k, z in w.items())

    def check_fit(a, b):
        assert min(g["C"]["window"](x, y, a, b) for x, y in rows.values()) > 0
        for h, flags in bits.items():
            p, q = total(b, h, 0), total(b, h, 1)
            assert p > 0 and q > 0
            if any(flags):
                assert 3 * q < 4 * p
            else:
                assert 27 * q >= 37 * p

    pairs = json.loads((HERE / "three_intervals.json").read_text())
    assert len(pairs) == 202
    predictions = []
    all_triples = set(combinations(sorted(same), 3))
    covered = set()
    for row in pairs:
        common, a, b = ({int(k): v for k, v in w.items()} for w in row)
        for w in (common, a, b):
            assert min(w) >= 0 and all(type(x) is int and x > 0 for x in w.values())
        assert 14 <= max(common) <= 21 and max(a) <= 13 and max(b) <= 13
        cb = scale(common, 25)
        check_fit(scale(common, 28), cb)
        check_fit(a, b)
        equal = {h for h in same if total(cb, h, 0) == total(b, h, 0)}
        assert not test.keys() <= equal
        predictions.append({h: total(cb, h, 0) for h in equal})
        covered.update(combinations(sorted(equal), 3))
    assert len(covered) == 969 and covered == all_triples
    # Normalize the first answer to one. For every possible third choice
    # all convex mixtures of the tied pairs still fit, at fixed gain 28/25.
    checked = 0
    for x, y in combinations(sorted(same), 2):
        ratios = [(Q(d[y], d[x]), d) for d in predictions if x in d and y in d]
        spans = []
        for z in same - {x, y}:
            agreed = [q for q, d in ratios if z in d]
            spans.append((min(agreed), max(agreed)))
        left = max(lo for lo, hi in spans)
        right = min(hi for lo, hi in spans)
        assert 0 < left <= right and len(spans) == 17
        checked += 1
    assert checked == 171
    print("Adaptive second choices with a tied continuation for every third", checked)
    assert 1 - Q(9, 10000) > Q(1999, 2000) ** 2
    print(
        "Four fixed P readings distinguish the clocks at relative errors below 1/2000."
    )
    print("All", len(covered), "triples admit exact ties with both bounds on the 43.")


def independent(g, rows, bits):
    # All three strict inequalities use other releases. They require
    # positive differences L for the same two station profiles.
    e = (4716, 3, 4, 3, 5)
    j = (5397, 7, 2, 7, 3)
    k = (5638, 6, 1, 6, 2)
    cases = [
        (8, (5, 1, 3), (41, 30), {9: 7}, {1: 3, 7: 3, 9: 3}),
        (9, (47, 19, 19), (120, 90), {10: 2}, {7: 1, 9: 1}),
    ]
    for cap, coefs, (p_mult, q_mult), wa, wb in cases:
        ca, cb = [], []
        for d in range(cap + 1):
            p, q = g["gaps"](rows, 3142, d)
            a = b = 0
            for c, key in zip(coefs, (e, j, k), strict=True):
                u, v = g["contributions"](rows, key, d)
                a += c * u
                b += c * v
            ca.append(a)
            cb.append(b + p_mult * p - q_mult * q)
        assert max(ca + cb) <= 0
        print("Excluded radius", cap, "coefficients A", ca, "B", cb)
        assert max(*wa, *wb) == cap + 1
        margin = min((g["C"]["window"](a, b, wa, wb), h) for h, (a, b) in rows.items())
        assert margin[0] > 0
        yes = []
        no = []
        for h, flags in bits.items():
            p, q = (
                sum(w * g["gaps"](rows, h, d)[i] for d, w in wb.items())
                for i in range(2)
            )
            if any(flags):
                yes.append((Q(q, p), h))
                assert p_mult * p > q_mult * q
            else:
                no.append((Q(q, p), h))
                assert 30 * q > 41 * p
                if cap == 9:
                    assert 27 * q >= 37 * p
        assert (len(yes), len(no)) == (16, 27)
        assert (margin[0], max(yes)[0], min(no)[0]) == (
            (1, Q(39, 29), Q(33, 23)) if cap == 8 else (6, Q(37, 28), Q(31, 22))
        )
        print(
            "Radius",
            cap + 1,
            "minimum width",
            margin,
            "largest yes",
            max(yes),
            "smallest no",
            min(no),
        )


def certify(g, rows, bits):
    f = (5632, 4, 5, 4, 6)
    for k in range(101):
        cuts = [g["contributions"](rows, key, k) for key in (g["E"], f, g["G"], g["H"])]
        for h, flags in bits.items():
            p, q = g["gaps"](rows, h, k)
            if not any(flags) and h != 4505:
                assert 27 * q >= 37 * p
                continue
            d = 4 * p - 3 * q if any(flags) else 27 * q - 37 * p
            for n, m in ((0, 1), (28, 25), (1, 0)):
                e, f0, g0, b = (n * x + m * y for x, y in cuts)
                if m:
                    if h == 3142:
                        assert 23 * e + 3 * g0 + 8 * b <= 5 * m * d
                    elif h == 4505:
                        assert 17 * f0 + 19 * g0 <= 4 * m * d
                    elif h in (5166, 5397, 6114):
                        assert 11 * f0 + 10 * g0 <= 6 * m * d
                    else:
                        assert 7 * f0 + 4 * g0 <= 2 * m * d
                if n:
                    if h == 3142:
                        assert 4 * e + 10 * b <= m * d
                    else:
                        assert 3 * g0 + 6 * b <= m * d
    assert 30 * Q(4, 3) == 40 < 41 < 30 * Q(37, 27)
    assert Q(1 + Q(1, 739), 1 - Q(1, 739)) == 30 * Q(37, 27) / 41
    right = (Q(370, 9) ** 2 - 41**2) / 164 * Q(40**2, 41**2)
    assert Q(81, 164) > Q(12, 25) and right > Q(1, 19)
    # Independent profiles through seven disagree on exactly one launch
    # for this concrete witness. On 3142 the disagreement is compulsory.
    wa = {7: 7509}
    wb = {1: 6297, 2: 2110, 5: 1086, 6: 5136}
    assert min(g["C"]["window"](a, b, wa, wb) for a, b in rows.values()) > 0
    wrong = []
    for h, flags in bits.items():
        p, q = (
            sum(v * g["gaps"](rows, h, k)[i] for k, v in wb.items()) for i in (0, 1)
        )
        assert 30 * q != 41 * p
        if (30 * q < 41 * p) != any(flags):
            wrong.append(h)
    assert wrong == [3142]
    assert min(Q(q, p) for p, q in (g["gaps"](rows, 3142, k) for k in range(8))) == Q(
        37, 24
    )
    print("Independent short witness disagrees only on", wrong)
    print(
        "All common shapes with unknown fixed gain. Either relay yes forces Q/P < 4/3. Two no reports force Q/P >= 37/27."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
