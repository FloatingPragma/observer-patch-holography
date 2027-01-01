"""A positive support test and a local reweighting of short cleared cycles."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path
from runpy import run_path

P = run_path(str(Path(__file__).with_name("predict.py")))
X, A, Y, SINK = 0, 1, 3, -1
N = 12110
PEERS = {X: (1, 2, 3), Y: (6, 8, 0)}
HOLE = (7, 9, 2)


def tours(d, slots):
    """Partition all cleared starts by the preceding 156 X bits at each cut."""
    left = P["ORBITS"]["openings"](d)
    groups = defaultdict(list)
    for start in sorted(left):
        if start not in left:
            continue
        s, cuts, bits = start, [], bytearray()
        for _ in range(865):
            left.remove(s)
            cuts.append((s, len(bits)))
            s, words = P["pay"](d, slots, s, [A])
            bits.extend(v == slots[X][A] for v in words[X][::2])
        assert s == start and len(bits) == 483
        b = bytes(bits[-156:] + bits)
        rows = defaultdict(list)
        for s, i in cuts:
            rows[b[i : i + 156]].append(s)
        assert len(rows) == 342
        groups[tuple(sorted(rows))].append(rows)
    assert not left and len(groups) == 56
    return groups


def transport(row, col, edges):
    """Integral transportation with at least one unit per retained X word."""
    source, sink = "s", "t"
    residual = defaultdict(dict)

    def arc(i, j, m):
        assert m >= 0
        residual[i][j], residual[j][i] = m, 0

    for (i, j), words in edges.items():
        row[i] -= len(words)
        col[j] -= len(words)
        arc(i, j, N)
    for i in sorted(row):
        arc(source, i, row[i])
    for j in sorted(col):
        arc(j, sink, col[j])
    assert sum(row.values()) == sum(col.values())
    while any(residual[source].values()):
        queue, pred = [source], {source: None}
        for i in queue:
            for j, k in residual[i].items():
                if k and j not in pred:
                    queue.append(j)
                    pred[j] = i
            if sink in pred:
                break
        assert sink in pred
        path, j = [], sink
        while j != source:
            path.append((pred[j], j))
            j = pred[j]
        m = min(residual[i][j] for i, j in path)
        for i, j in path:
            residual[i][j] -= m
            residual[j][i] += m
    for (i, j), words in edges.items():
        q, r = divmod(residual[j][i], len(words))
        for k, word in enumerate(words):
            yield word, 1 + q + int(k < r)


def slices(d, keys, runs):
    cells = defaultdict(lambda: defaultdict(list))
    variants = set()
    for word in keys:
        blocks = [run[word] for run in runs]
        joint = {
            tuple(d[i][s[i]] for i in (X, Y, 6, 8)) for block in blocks for s in block
        }
        assert len(joint) == 1
        a, b, u, v = joint.pop()
        r = tuple(d[2][block[0][2]] for block in blocks)
        for block in blocks:
            assert len({s[2] for s in block}) == 1
            assert sorted(s[A] for s in block) == [
                i for i, j in enumerate(d[A]) if a != A or j != X
            ]
        variants.add(r)
        # Distinct tags keep the two vertex sets disjoint.
        cells[a, b][("r", r), ("c", u, v)].append(word)
    assert len(cells) == 8 and len(variants) in (3, 5)
    mass = {r: 9 if r[0] == X else 12 // (len(variants) - 1) for r in variants}
    for i in range(len(runs)):
        assert {z: sum(t for r, t in mass.items() if r[i] == z) for z in (X, 4, 5)} == {
            X: 9,
            4: 6,
            5: 6,
        }
        assert all((r[i] == X) == (r[0] == X) for r in mass)
    return cells, mass


def selector(cells, mass, shift):
    out = {}
    for (a, b), group in cells.items():
        # Independent numbers of compatible exterior choices.
        r = {("r", k): n for k, n in mass.items() if a != 2 or k[0] != X}
        c = {
            ("c", u, v): i * j
            for u, i in ((Y, 3), (7, 2), (SINK, 3))
            for v, j in ((Y, 21), (9, 12), (SINK, 21))
            if (b, u) != (6, Y) and (b, v) != (8, Y)
        }
        rows = {k: F(t * sum(c.values()), 9) for k, t in r.items()}
        cols = {k: F(t * sum(r.values()), 9) for k, t in c.items()}
        assert all(t.denominator == 1 for t in (*rows.values(), *cols.values()))
        rows = {k: int(t) for k, t in rows.items()}
        cols = {k: int(t) for k, t in cols.items()}
        if shift and a in (1, 2):
            for u, v in product((7, SINK), (9, SINK)):
                cols["c", u, v] += (48 if a == 1 else -32) * (
                    1 if (u == 7) == (v == 9) else -1
                )
        keep = {}
        for (i, j), words in group.items():
            if cols[j]:
                keep[i, j] = words
            else:
                out.update(dict.fromkeys(words, 0))
        out.update(transport(rows, cols, keep))
    return out


def label(d, i, slot):
    """Keep A's two distinct collector doors. Other neighbours have distinct payees."""
    v = d[i][slot]
    return -slot - 1 if i == A and v == SINK else v


def count(d, cuts):
    ans = {X: Counter(), Y: Counter()}
    for s, weight in cuts:
        if weight:
            for centre, peers in PEERS.items():
                key = tuple(label(d, j, s[j]) for j in peers)
                ans[centre][key, d[centre][s[centre]]] += weight
    return ans


def audit(d, hist):
    numbers = []
    for c, ns in PEERS.items():
        t = hist[c]
        assert sum(t.values()) == N
        assert sum(bool(v) for v in t.values()) in (51, 54)
        for key in product(*([label(d, i, k) for k in range(3)] for i in ns)):
            menu = [i for i, v in zip(ns, key, strict=True) if v != c]
            assert len({t[key, i] for i in menu}) <= 1
        # A weaker check uses the passive branch ratios, all six one-arm
        # conditionals and one test of independence at the first payee.
        ratios = {X: (F(1, 3), F(3, 7), F(72, 161)), Y: (F(3, 8), F(7, 18), F(21, 47))}[
            c
        ]
        for j in ns:
            cells = [(k, n) for (k, b), n in t.items() if b == j]
            total = sum(n for k, n in cells)
            assert total > 0
            none = F(1)
            for index, i in enumerate(ns):
                if i == j:
                    continue
                assert (
                    sum(n for k, n in cells if k[index] == c) == total * ratios[index]
                )
                none *= 1 - ratios[index]
            if j == ns[0]:
                assert sum(n for k, n in cells if c not in k) == total * none

        def marked(key, payee):
            return {i for i, v in zip(ns, key, strict=True) if v == c} | {payee}

        for size in (1, 2, 3):
            for pair in combinations(ns, size):
                numbers.append(
                    sum(n for (key, v), n in t.items() if set(pair) <= marked(key, v))
                )
    assert numbers == [
        7042,
        7398,
        7482,
        3754,
        3838,
        4194,
        1974,
        7185,
        7237,
        7482,
        3742,
        3987,
        4039,
        1974,
    ]
    assert lcm(*(F(n, N).denominator for n in numbers)) == N


def challenges(level, d, cuts, weights=None):
    """Compare the last one and two receipt bits with incoming reports at X."""
    one = both = 0
    for s, word in cuts:
        j = d[X][s[X]]
        i = d[X][(s[X] - 1) % 3]
        # A return from either passive arm is remembered until its next purchase.
        assert (word[-1] == 0) == (i != A and d[i][s[i]] == X)
        assert (word[-2:] == bytes(2)) == (
            j == A and d[2][s[2]] == X and d[Y][s[Y]] == X
        )
        factor = weights[word] if weights else 1
        one += factor * (word[-1] == 0)
        both += factor * (word[-2:] == bytes(2))
    if weights:
        assert both == 864
        assert one == (3660 if level == 2 else 3618)
    return one, both


def menu_test(tab):
    """What menu and incidence equalities force on local weights."""
    cells = Counter()
    for (key, payee), n in tab.items():
        incoming = tuple(i for i, v in zip(PEERS[X], key, strict=True) if v == X)
        cells[incoming, payee] += n
    q = cells[(), A]
    a = {i: cells[(i,), next(j for j in PEERS[X] if j != i)] for i in PEERS[X]}
    b = {j: cells[tuple(i for i in PEERS[X] if i != j), j] for j in PEERS[X]}
    # Per 12,110 positions, fourteen times the normalization in the note.
    assert q == 1424 and 2 * a[A] == q
    assert a == {A: 712, 2: 1068, Y: 1152}
    assert b == {A: 864, 2: 576, Y: 534}
    assert sum(b.values()) == 1974


def check(base, runs):
    level = base["level"]
    doors, slots = P["R"]["contacts"](base)
    d = [[v if v < 12 else SINK for v in row] for row in doors]
    groups = tours(d, slots)
    flags, witnesses = {}, {}
    pairs = {
        2: ((3, 1, 2, 100), (4, 1, 0, 100), (9, 12, 6), (0, 6, 6)),
        202: ((3, 2, 2, 295), (4, 2, 0, 295), (9, 9, 3), (6, 0, 6)),
    }[level]
    ref = count(d, ((s, 1) for s in P["ORBITS"]["openings"](d)))
    for table in ref.values():
        for k, v in table.items():
            assert v % 9 == 0
            table[k] = v // 9
    alt = {k: v.copy() for k, v in ref.items()}
    for a, u, v, b in product((1, 2), (7, SINK), (9, SINK), PEERS[Y]):
        alt[Y][(u, v, a), b] += 96 * (-1) ** ((a == 2) + (u == SINK) + (v == SINK))
    assert all(ref[Y][HOLE, b] == 96 and alt[Y][HOLE, b] == 0 for b in PEERS[Y])
    assert sum(abs(n - alt[Y][k]) for k, n in ref[Y].items()) == 2304
    for i in range(3):

        def drop(table):
            totals = Counter()
            for (key, b), n in table[Y].items():
                totals[key[:i] + key[i + 1 :], b] += n
            return totals

        assert drop(ref) == drop(alt)
    menu_test(ref[X])
    audit(d, ref)
    audit(d, alt)

    complete, shifted, misses = {}, {}, Counter()
    for keys, group in groups.items():
        assert not shifted.keys() & set(keys)
        cells, mass = slices(d, keys, group)
        w = selector(cells, mass, True)
        assert set(w) == set(keys)
        shifted.update(w)
        holes = set()
        for run in group:
            raw = count(d, ((s, 1) for block in run.values() for s in block))
            absent = set(ref[Y]) - set(raw[Y])
            assert not set(ref[X]) - set(raw[X])
            assert len(absent) <= 1 and all(k == HOLE for k, b in absent)
            holes.add(bool(absent))
            if absent:
                misses[sum(raw[Y][HOLE, b] for b in PEERS[Y])] += 1
            assert count(d, ((s, w[k]) for k in keys for s in run[k])) == alt
        assert len(holes) == 1
        if not holes.pop():
            w = selector(cells, mass, False)
            assert set(w) == set(keys) and min(w.values()) > 0
            complete.update(w)
            for run in group:
                assert count(d, ((s, w[k]) for k in keys for s in run[k])) == ref
    assert sum(misses.values()) == 18 and min(misses) == 9 and max(misses) == 21
    assert len(complete) == 44 * 342 and len(shifted) == 56 * 342
    print(
        level,
        "weight maxima",
        max(complete.values()),
        max(shifted.values()),
        "holes",
        misses,
    )

    first = tuple(
        next(v for v in reversed(bytes.fromhex(w)) if v < 3) for w in base["words"]
    )
    seen, positive = set(), 0
    cost, lost = [], []
    observed = Counter()
    for ell, j, a, b, primer, previous, current, following, _tail in runs:
        if ell != level:
            continue
        initial, _ = P["replay"](
            d,
            slots,
            first,
            [7] * j + [4] * a + [10] * b,
            list(map(bytes.fromhex, primer)),
        )
        start, _ = P["replay"](
            d, slots, initial, [A] * 865, list(map(bytes.fromhex, previous))
        )
        end, path = P["replay"](
            d, slots, start, [A] * 865, list(map(bytes.fromhex, current))
        )
        assert initial == start == end and not seen.intersection(path)
        seen.update(path)
        bits = bytes(
            v == slots[X][A]
            for block in (previous, current)
            for v in bytes.fromhex(block[X])[::2]
        )
        assert len(bits) == 966
        k, cuts = 483, []
        for s, t in zip(path, path[1:] + path[:1], strict=True):
            cuts.append((s, bits[k - 156 : k]))
            if d[A][(s[A] + 1) % 3] == X:
                k += (t[X] - s[X] - 1) % 3 + 1
        assert k == 966
        one, both = challenges(level, d, cuts)
        observed[one, both] += 1
        # Last two X receipts are non-A at just one kind of entrance block.
        # Each such block has two entrances. Count blocks directly at X.
        h = sum(bits[482 + i : 484 + i] == bytes(2) for i in range(483))
        assert both == 2 * h
        issues = bytes.fromhex(current[X])[1::2]
        from_arm = bytes.fromhex(current[X])[::2]
        assert all(issues.count(i) == 161 for i in range(3))
        assert [from_arm.count(slots[X][i]) for i in (2, Y)] == [69, 72]
        challenges(level, d, cuts, shifted)
        assert count(d, ((s, shifted[v]) for s, v in cuts)) == alt
        cost.append(sum(abs(shifted[v] - 14) for s, v in cuts) // 2)
        lost.append(sum(shifted[v] == 0 for s, v in cuts))
        # The same weights in blocks from X alone, with one receipt of look-ahead.
        # The next cycle is used for the last mark.
        read_x = bytes.fromhex(current[X])
        assert current == previous and current == following
        blocks = []
        next_bits = bits[484:] + bytes([bytes.fromhex(following[X])[0] == slots[X][A]])
        for i, issue in enumerate(read_x[1::2]):
            if next_bits[i]:
                word = bits[484 + i - 156 : 484 + i]
                blocks += [word] * (2 if d[X][issue] == A else 3)
        assert Counter(blocks) == Counter(v for s, v in cuts)
        assert sum(shifted[v] for v in blocks) == N
        possible = cuts[0][1] in complete
        for i in range(483):
            word = bits[483 + i - 156 : 483 + i]
            assert flags.setdefault(word, possible) == possible
        for trial in pairs[:2]:
            if (j, a, b) == trial[:3]:
                h = count(d, ((s, 1) for s in path))[Y]
                offset = 2 * trial[3]
                witnesses[trial] = (
                    (read_x * 2)[offset : offset + 310],
                    tuple(h[HOLE, v] for v in PEERS[Y]),
                )
        if possible:
            positive += 1
            challenges(level, d, cuts, complete)
            assert count(d, ((s, complete[v]) for s, v in cuts)) == ref
    base_count = 270 if level == 2 else 267
    assert observed == {
        (base_count - 3 * i, 56 + 2 * i): n
        for i, n in enumerate((15, 4, 30, 36, 23, 12, 6))
    }
    print(level, "Unweighted one-bit and two-bit totals", observed)
    assert positive == 108 and len(seen) == 108990
    assert len(flags) == 27048 and sum(flags.values()) == 44 * 483
    u, v, c0, c1 = pairs
    assert witnesses[u][0] == witnesses[v][0]
    assert witnesses[u][1] == c0 and witnesses[v][1] == c1
    print(level, len(seen), "native cuts", positive, "full tables")
    print(
        "Distance from equal entrance weights in units of 1/12110",
        min(cost),
        max(cost),
        "cuts at weight zero",
        min(lost),
        max(lost),
    )


def main():
    books = (P["THREE"] / "books.json.gz").read_bytes()
    assert (
        sha256(books).hexdigest()
        == "4645899efee68908c465c866411e183e7ccc843b5b8af90556201440b6e9986d"
    )
    data = decompress((P["HERE"] / "four_cycles.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "2ec18911ea03ee5f65a0322fa38a65bc95ee36dbc84ec91b715b34c7fde8efcc"
    )
    for r in json.loads(decompress(books)):
        if r["kind"] == "work" and not r["priority"]:
            check(r, json.loads(data))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
