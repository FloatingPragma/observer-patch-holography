"""Recover the first intake at each launch from independent observers' records."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
S = LAB["SHELLS"]
A, B, C = 5170, 4720, 4300
T = run_path(str(HERE.parents[1] / "three_clocks.py"))
RAW = "6bee0a1d606f635cb033e6c85732f8ceebf1f354516786f78614f939254a2202"


def arms(p, u, j):
    a, b, c = [i for i, v in enumerate(p) if i and v == u][j - 1 : j + 2]
    return p[a : b + 1], p[b : c + 1]


def disjoint(x, y):
    return set(x[1:-1]).isdisjoint(y[1:-1])


def first(x, y, rev, delay):
    a, b = len(x) - 1, len(y) - 1 + 2 * delay
    who = ([x[-2]] if a <= b else []) + ([y[-2]] if a >= b else [])
    return tuple(sorted(who, reverse=rev))


def intake(u, links, words, rev, cut, delay):
    w = bytes.fromhex(dict(words)[u])
    slots = sorted(links[u], reverse=rev)
    # If the first arm already came back before the second departure
    # the intake starts immediately after the paid cut.
    i = cut
    while i < len(w) and w[i] < 251:
        i += 1
    assert i - cut in ((0, 1) if delay else (2,))
    k = i
    while k < len(w) and w[k] >= 251:
        k += 1
    assert k < len(w) and 1 <= k - i <= 2
    return tuple(slots[z - 251] for z in w[i:k])


STEP_RAW = "33bce5d983d4b0863e53935705c6e2adefad18c1c4722a1d26ce72f5483d0b2f"


def replay(links, starts, h, u, k, j, delay, extra, rev):
    # Rebuild every signed contact. All workers on the trial have all five labels.
    history = defaultdict(list)
    hands = {}
    active = {h: 1}
    grant = 1
    top = extra
    side = h % 2
    while active:
        credits = defaultdict(list)
        later = {}
        for src, n in active.items():
            if src % 2 != side:
                later[src] = n
                continue
            pos = hands.get(src, starts[src])
            for _ in range(min(n, 3)):
                history[src].append(248 + pos)
                v = links[src][pos]
                pos = (pos + 1) % 3
                if v in links:
                    credits[v].append(src)
            hands[src] = pos
            if n > 3:
                later[src] = n - 3
        for v, incoming in credits.items():
            slots = sorted([a for a in links[v] if a in links], reverse=rev)
            for src in sorted(incoming, reverse=rev):
                history[v].append(251 + slots.index(src))
            later[v] = later.get(v, 0) + len(incoming)
        if grant and len(history[u]) >= k:
            assert len(history[u]) == k == 2 * j - 1 + (h == u) + delay
            later[u] = later.get(u, 0) + 1
            grant = 0
        if not grant and top and u in credits.get(4945, []):
            later[4945] += top
            top = 0
        active = later
        side = 1 - side
    assert not grant and not top
    return [[v, bytes(line).hex()] for v, line in sorted(history.items())]


def archive(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return iter(json.loads(raw))


def read():
    sink, links, hand, book, paths = LAB["setup"]()
    assert [sum(book[u][3:]) for u in (A, B, C)] == [215, 329, 370]
    start = {u: (hand[u] + sum(book[u][:3])) % 3 for u in links}
    samples = Counter()
    result = {}
    for special in (False, True):
        rows = (
            archive("steps.json.gz", STEP_RAW)
            if special
            else archive("returns.json.gz", RAW)
        )
        for rev in (False, True):
            for u, j in LAB["MENU"][:2] if special else LAB["MENU"]:
                for h, p in paths.items():
                    x, y = arms(p, u, j)
                    ok = disjoint(x, y)
                    if special and not ok:
                        continue
                    for d in (0, 1):
                        for n in (1, 2) if special else (0,):
                            header = [rev, u, j, h, d]
                            k = 2 * j - 1 + (h == u) + d
                            *prefix, w = next(rows)
                            assert prefix == header + [k] + ([n] if special else [])
                            assert replay(links, start, h, u, k, j, d, n, rev) == w, (
                                rev,
                                u,
                                j,
                                h,
                                d,
                                n,
                            )
                            observed = intake(u, links, w, rev, k, d)
                            right = (
                                y
                                if not special
                                else [u, 4945] + [4724, 4945] * (2 - n) + [u]
                            )
                            pred = first(x, right, rev, d)
                            samples[special, ok, d, pred == observed] += 1
                            result[rev, u, j, h, d, n] = observed
                            if u == A and ok and d and len(x) == 3:
                                word = bytes.fromhex(dict(w)[u])
                                assert word[k] >= 251 and tuple(
                                    word[k + 1 : k + 3]
                                ) == (248, 249)
        assert next(rows, None) is None
    print("Predictions by probe, separate interiors, delayed, correct", samples)
    assert len(result) == 960
    assert samples == Counter(
        {
            (False, True, 0, True): 236,
            (False, True, 1, True): 236,
            (True, True, 0, True): 136,
            (True, True, 1, True): 136,
            (False, False, 0, True): 76,
            (False, False, 1, True): 74,
            (False, False, 0, False): 32,
            (False, False, 1, False): 34,
        }
    )
    return paths, result, links


def comparisons(paths, result, links):
    # Independent complete packets. A and B never receive a primer here.
    packet = run_path(str(S / "relay_pair.py"))
    delivered = run_path(str(S / "first_response.py"))["load"](
        "relay_pair.json.gz", packet["DIGEST"]
    )
    series = []
    ratings = T["RATES"]
    stations = T["STATIONS"]
    for rev, panel in enumerate(delivered):
        words = {h: {v: (s, t) for v, s, t in g} for h, g in panel}
        assert set(paths) == set(words)
        common = [h for h, p in paths.items() if disjoint(*arms(p, A, 1))]
        assert len(common) == 17 and len({str(words[h][A]) for h in common}) == 1
        assert all(words[h][B] == words[4941][B] for h in (5166, 5401))
        assert len({tuple(arms(paths[h], B, 1)[0]) for h in (4941, 5166, 5401)}) == 1
        for h, z in [(4941, (4941,)), (5166, (4505, 4941)), (5401, (4505,))]:
            assert result[rev, B, 1, h, 0, 0] == (z[::-1] if rev else z)
        for u, j in LAB["MENU"]:
            dist = ratings["distances"](links, u)
            for h, p in paths.items():
                x, y = arms(p, u, j)
                if not disjoint(x, y):
                    continue
                if rev:
                    continue
                dates = list(ratings["readings"](p, u, dist).values())
                a, b, c = dates[j - 1 : j + 2]
                dif = [2 * m - left - r for left, m, r in zip(a, b, c)]
                who = result[rev, u, j, h, 0, 0]
                assert who[::-1] == result[1, u, j, h, 0, 0]
                sign = 0 if len(who) == 2 else (-1 if who[0] == x[-2] else 1)
                series.append((u, j, sign, dif))
                for profile in [T["JOINT"], T["SHARED"], T["PAIR"]]:
                    z = sum(w * dif[k] for k, w in profile[stations.index(u)].items())
                    assert (z > 0) - (z < 0) == sign
    assert Counter((u, j) for u, j, s, v in series) == Counter(
        {(A, 1): 17, (A, 4): 17, (B, 1): 41, (C, 1): 43}
    )
    assert sum(s == 0 for u, j, s, v in series) == 26
    assert all((v[3] > 0) - (v[3] < 0) == s for u, j, s, v in series)
    assert all(
        v[:3] == [0, -1, -1] and all(x == 0 for x in v[3:])
        for u, j, s, v in series
        if u == A and j == 1 and s == 0
    )
    return common


def comparison_clock(common, paths, result):
    stamps = {}
    witness = {}
    routes = {}
    for h in common:
        times = []
        for j in [1, 4]:
            x, y = arms(paths[h], A, j)
            assert disjoint(x, y) and x[1] == x[-2] == 4947
            assert y == [A, 4945, 4724, 4945, 5166, 4945, A]
            m = (len(x) - 1) // 2
            assert len(x) == 2 * m + 1 and 1 <= m <= 4
            assert routes.setdefault(m, x) == x
            times.append(m)
            for n in range(3):
                for d in range(2):
                    outcome = result[0, A, j, h, d, n]
                    assert outcome[::-1] == result[1, A, j, h, d, n]
                    expected = 3 - n + d
                    if len(outcome) == 2:
                        assert outcome == (4945, 4947)
                        witness[m, 3 - n, d] = (h, j)
                        assert m == expected
                    else:
                        assert m != expected and outcome == (
                            (4947,) if m < expected else (4945,)
                        )
        stamps[h] = tuple(times)
    assert set(witness) == {(p + d, p, d) for p in (1, 2, 3) for d in (0, 1)}
    assert Counter(stamps.values()) == Counter({(1, 1): 5, (2, 2): 4, (3, 4): 8})
    assert stamps[4947] == stamps[5172] == (1, 1) and stamps[3142] == (3, 4)
    # Different travel times and handling intervals give the same gaps.
    for unit in range(1, 9):
        for intercept in range(1, unit + 1):

            def price(m):
                return intercept + (m - 1) * unit

            assert all(price(m) == price(p) + d * unit for m, p, d in witness)
            handle = unit - intercept
            assert all(handle + price(m) == m * unit for m in range(1, 5))
    print("Coincidence witnesses", witness, "gap pairs", Counter(stamps.values()))
    return stamps


def sectors(stamps, result, paths):
    pointer = run_path(str(LAB["LAW"] / "three_phase.py"))["bright"]
    assert all(pointer(0, j, 1, j % 3) for j in range(6))
    differences = set()
    for h, (m, n) in stamps.items():
        for group in [(0, m, m + 3), (0, n, n + 3)]:
            for i, t in enumerate(group):
                differences.update(t - s for s in group[:i])
    assert differences == set(range(1, 8))
    # Orthogonality needs eight consecutive states. Check the sharp model.
    labels = (0, 1, 1, 1, 2, 2, 2, 0)
    for h, (m, n) in stamps.items():
        choices = []
        for offset in range(8):
            if all(labels[(offset + t) % 8] == s for s, t in enumerate((0, n, n + 3))):
                choices.append(offset)
        assert [labels[i] for i in (0, m, m + 3)] == [0, 1, 2]
        assert choices == {1: [0], 2: [0, 7], 4: [7]}[n]
        t = 8 + choices[0]
        assert m + 3 < t
        assert [labels[i % 8] for i in (0, m, m + 3, t, t + n, t + n + 3)] == [
            0,
            1,
            2,
        ] * 2
        if n != 2:
            for rev in [0, 1]:
                assert (result[rev, A, 4, h, 0, 0] == (4947,)) == (
                    labels[(t + 1) % 8] == 1
                )
    assert result[0, A, 1, 4947, 0, 0] != result[0, A, 1, 3142, 0, 0]
    assert stamps[4947][0] + 3 + 1 == stamps[4513][0] + 3
    # Test the distinct, stronger clock extension through the missing gap.
    equal = []
    for h in (5403, 5172, 4947):
        v = [i for i, s in enumerate(paths[h]) if i and s == A]
        equal.append(v.index(v[0] + 108) % 3)
    assert equal == [0, 1, 2]
    print("Distinct sectors at separations", sorted(differences))


def check():
    paths, result, links = read()
    common = comparisons(paths, result, links)
    stamps = comparison_clock(common, paths, result)
    sectors(stamps, result, paths)
    return stamps, result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
