"""Rebuild the echoes and check the loop constraints using only integer records."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
T = run_path(str(HERE.parent / "three_clocks.py"))
FACES = LAB["RINGS"]
A, B, C = LAB["STATIONS"]
BASE = "ae2502926f42281838dd903dddbf3f4d6d1388549818a84f655cb8e534877415"
EXTRA = "e9d1108ba546d3f46885f348c9d9d6a70bf9df7e88e3edb3854cedbe67cb0c95"


def archive(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def predict(links, start, u, funding, reverse, ring=None):
    # Independent short replay from the next unused doors. A relay earns
    # its extra grants on its first receipt. Copy only the recorded prefixes.
    excess = {u: 3}
    words = defaultdict(list)
    pos = {}
    for step in range(3 if ring else 2):
        arriving = defaultdict(list)
        for worker, count in excess.items():
            side = pos.get(worker, start[worker])
            for _ in range(min(3, count)):
                words[worker].append(248 + side)
                v = links[worker][side]
                if v in links:
                    arriving[v].append(worker)
                side = (side + 1) % 3
            pos[worker] = side
        excess = {}
        for v, senders in arriving.items():
            priority = sorted([a for a in links[v] if a in links], reverse=reverse)
            bonus = 0 if words[v] else funding.get(v, 0)
            for a in sorted(senders, reverse=reverse):
                words[v].append(251 + priority.index(a))
            excess[v] = len(senders) + bonus
            assert excess[v] <= 3
    target = ring[3] if ring else u
    assert excess[target] > 0
    words[target].append(248 + pos.get(target, start[target]))
    if ring:
        return [[bytes(words[v]).hex() for v in ring]]
    return [bytes(words[u]).hex(), [bytes(words[v]).hex() for v in links[u]]]


def verify(links, start, centres, extended):
    seen = Counter()

    def compare(org, rev, u, origin, funding, case, ring=None):
        first = 0 if ring else 3
        n = 3 if ring else 0
        result = []
        for flip, line in enumerate([org, rev]):
            assert line[:3] == [origin, case, list(funding.values())]
            assert line[3:] == predict(links, start, u, funding, flip, ring)
            word = bytes.fromhex(line[3][n] if ring else line[3])
            assert 248 <= word[-1] <= 250
            slots = sorted(links[ring[3] if ring else u], reverse=flip)
            result.append([slots[x - 251] for x in word[first:-1]])
        assert result[0] == result[1][::-1]
        expected = [ring[2], ring[4]] if ring else links[u]
        if case == "withhold":
            assert len(result[0]) == len(expected) - 1 and set(result[0]) < set(
                expected
            )
        else:
            assert sorted(expected) == result[0]
        seen["loop" if ring else "return", case] += 1

    for group, name, sig in [
        (centres, "echoes.json.gz", BASE),
        (extended, "loops.json.gz", EXTRA),
    ]:
        rows = archive(name, sig)
        assert len(rows) == 2 and len(rows[0]) == len(rows[1])
        pairs = iter(zip(*rows))
        for u in group:
            for case, w in LAB["grants"](u, links, start):
                compare(*next(pairs), u, u, w, case)
        if sig == EXTRA:
            for ring, case, w in LAB["courses"](links, start):
                compare(*next(pairs), ring[0], list(ring), w, case, ring)
        assert next(pairs, None) is None
    assert [
        seen[k, j] for k in ("return", "loop") for j in ("full", "minimum", "withhold")
    ] == [130, 130, 125, 18, 18, 15]
    print("Calibration cases before priorities and traversal", seen)


def balance(p):
    diff = Counter()
    for a, b in zip(p, p[1:]):
        diff[min(a, b), max(a, b)] += 1 if a < b else -1
    return tuple(sorted((e, n) for e, n in diff.items() if n))


def decomposition(edges):
    # A relation on the antisymmetric parts of the directed prices. Each
    # antipodal comparison kills one oriented sum around its six contacts.
    rings = [dict(balance(r + r[:1])) for r in FACES]
    assert all(len(r) == 6 and r.keys() <= edges for r in rings)
    sums = {}
    for coef in product((-1, 0, 1), repeat=len(rings)):
        z = Counter()
        for r, w in zip(rings, coef):
            for e, x in r.items():
                z[e] += w * x
        key = tuple(sorted((e, n) for e, n in z.items() if n))
        assert key not in sums
        sums[key] = coef
    used = Counter()
    gaps = {}
    for key, p in LAB["intervals"]():
        b = balance(p)
        used[sums[b]] += 1
        assert p[0] == p[-1] and (len(p) - 1) % 2 == 0
        gaps[key] = p
    # Each comparison is necessary. A price change on an edge unique to
    # that ring preserves the other two tests and all round trips.
    for j, r in enumerate(rings):
        free = set(r) - set().union(*(set(q) for i, q in enumerate(rings) if i != j))
        edge = min(free)
        assert any(dict(balance(p)).get(edge, 0) for p in gaps.values())
    assert len(gaps) == 3414 and used[0, 0, 0] == 3364
    print("Gap decomposition", used)
    return gaps


def weights(p):
    # Each direction used equally often on these paths, irrespective of
    # the three ring results. Coefficients count matched pairs of payments.
    assert not balance(p)
    return Counter((a, b) for a, b in zip(p, p[1:]) if a < b)


def distances(edges, anchor):
    incident = defaultdict(list)
    for edge in edges:
        for v in edge:
            incident[v].append(edge)
    d = {anchor: 0}
    todo = deque([anchor])
    while todo:
        e = todo.popleft()
        for u in e:
            for f in incident[u]:
                if f not in d:
                    todo.append(f)
                    d[f] = d[e] + 1
    assert d.keys() == edges
    return d


def floor(terms, d, k):
    coef = Counter()
    for w, p in terms:
        for e, n in weights(p).items():
            coef[e] += n * w
    return sum(x * k ** (-d[e] if x > 0 else d[e]) for e, x in coef.items())


def adversary(terms, edges, origin, k):
    dist = distances(edges, origin)
    value = sum(
        x * sum(n * k ** dist[e] for e, n in weights(p).items()) for x, p in terms
    )
    assert value < 0
    # Symmetric prices can meet a loose intake tolerance and still
    # overturn the sign. Check each direction of all 18 split trials.
    def arm(r):
        return sum(k ** dist[tuple(sorted(e))] for e in zip(r, r[1:]))

    ratios = []
    for ring in FACES:
        for i in range(6):
            r = ring[i:] + ring[:i] + ring[i : i + 1]
            a, b = arm(r[:4]), arm(r[3:])
            ratios.append(max(a, b) / min(a, b))
    limit = {Q(1011, 1000): Q(1015, 1000), Q(1023, 1000): Q(1031, 1000)}
    assert 1 < max(ratios) <= limit[k]
    print("Unequal prices", k, "worst arm ratio", float(max(ratios)))


def comparisons(gaps, edges, windows):
    read = T["READ"]
    first = run_path(str(LAB["SHELLS"] / "first_response.py"))
    _, _, _, books, paths, _ = first["inputs"]()
    relay = run_path(str(LAB["SHELLS"] / "relay_pair.py"))
    for panel in first["load"]("relay_pair.json.gz", relay["DIGEST"]):
        station = {h: (s, t) for h, rows in panel for u, s, t in rows if u == A}
        assert station[4947] == station[5172]
    assert sum(books[A][3:]) == 215
    for h, credit in [(4947, 229), (5172, 230)]:
        p = paths[h]
        j = p.index(A)
        assert p[j - 1] == 5401
        assert sum(books[4947][3:]) + p[1 : j + 2].count(4947) == credit
        assert gaps[h, A, 0] == [5170, 4947, 5170]
        assert gaps[h, A, 1] == [5170, 4945, 4724, 4945, 5166, 4945, 5170]
    d = distances(edges, (3892, 4093))
    ratio = {}
    for h, (u, t) in windows.items():
        x = Q(len(t) - 1, len(u) - 1)
        price = 316 + paths[h][1 : paths[h].index(C) + 2].count(4511)
        ratio[h] = x
        assert price in (317, 319)
        sign = 1 if price == 319 else -1
        terms = [(5 * sign, t), (-17 * sign, u)]
        assert floor(terms, d, Q(102, 100)) > 0
        if h == 3142:
            adversary(terms, edges, (6114, 6365), Q(1023, 1000))
    assert ratio[3892] == Q(53, 2) and ratio[3894] == Q(7, 25)
    print("At 4300", sorted(ratio.items()))
    pc, qd, qf = [gaps[3142, B, i] for i in range(2, 5)]
    assert Q(len(qd) + len(qf) - 2, len(pc) - 1) == Q(37, 71)
    assert floor([(4, pc), (-5, qd), (-5, qf)], d, Q(102, 100)) > 0
    panel = set(read["experiment"]())
    dw = distances(edges, (4509, 4724))
    for rev, trials in read["data"]("paid_return.json.gz", read["W"]["DIGEST"]):
        results = T["paid"](trials, rev)
        errors = []
        for h, answer in results.items():
            p = [gaps[h, B, i] for i in range(4)]
            times = [(len(t) - 1) // 2 for t in p]
            pred = "".join(str(int(T["dot"](w, times) > 0)) for w in T["TESTS"])
            if h == 3508:
                assert times == [5, 15, 20, 11] and pred == "10" and answer == "00"
            if h == 5401:
                assert times == [5, 9, 16, 19]
                assert answer == ("01" if rev else "00")
            if pred != answer:
                errors.append(h)
            if h in panel:
                for i, w in enumerate(T["TESTS"]):
                    sign = 1 if answer[i] == "1" else -1
                    terms = [(v * sign, t) for v, t in zip(w, p)]
                    assert floor(terms, dw, Q(126, 125)) > 0
                    if h == 5636 and i == 0:
                        adversary(terms, edges, (2963, 3134), Q(1011, 1000))
        assert len(results) == 43 and not panel.intersection(errors)
        assert sorted(errors) == [3323, 3508, 3699, 3892, 4294] + (
            [] if rev else [5401]
        )
        print("At 4720, reverse priority", rev, "wrong pairs", sorted(errors))


def check():
    _, links, _, _, start, centres, _, windows = LAB["settings"]()
    all_centres, edges = LAB["extended"](links)
    other = sorted(set(all_centres) - set(centres))
    assert len(other) == 12
    verify(links, start, centres, other)
    gaps = decomposition(edges)
    comparisons(gaps, edges, windows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
