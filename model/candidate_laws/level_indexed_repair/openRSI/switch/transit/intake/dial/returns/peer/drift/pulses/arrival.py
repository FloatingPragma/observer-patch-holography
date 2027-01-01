"""Two reconstructed marks for 131 and a limitation of opposite-lane readers."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "payer.py"))
D = P["D"]
R = D["REPLAY"]
STOPS = (61, 62, 68)


def panels(group):
    if group in ("2", "3", "4"):
        return R["D"]["trials"](int(group))
    return P["inputs"](group)


def setup(group, key):
    if group == "within":
        return D["setting"]("paired", key.replace("fresh", "paired"))
    return D["setting"](group, key)


def prior(books, r, key, i):
    """Trace every possible receipt registration through A_i from before the cut."""
    ports = {int(u): v for u, v in r["roster"].items()}
    old = R["D"]["PEER"]["RAW"]["opening"][key[0]]
    words = {
        u: D["N"]["S"]["answer"](u, bytes.fromhex(old.get(str(u), "")), ports)
        + books.get(u, ())
        for u in set(books) | set(map(int, old))
    }
    sends = defaultdict(list)
    for u, word in words.items():
        receipts = 0
        for inc, v in word:
            if inc:
                receipts += 1
            else:
                sends[u, v].append(receipts)
    links = defaultdict(list)
    for u, word in words.items():
        rank = Counter()
        for inc, v in word:
            if inc:
                links[u].append((v, sends[v, u][rank[v]]))
                rank[v] += 1
    cut = len(words[131]) - len(books[131])
    at = [j for j, e in enumerate(books[131]) if e == (1, 170)][i - 1]
    prefix = words[131][: cut + at + 1]
    marks = []
    reached = {}
    for k in range(1, 1 + sum(inc for inc, _ in prefix)):
        stack = [(131, k)]
        while stack:
            u, end = stack.pop()
            start = reached.get(u, 0)
            if end > start:
                reached[u] = end
                stack.extend(links[u][start:end])
        marks.append(reached.copy())
    return prefix, marks


WITNESSES = (
    (("4", "B/0-29-31-46"), ("4", "B/0-29-46-50"), 2),
    (("dispatch", "A/move-12-44"), ("dispatch", "A/move-5-44"), 11),
    (("dispatch", "B/move-71-12"), ("watches", "B/cross-71-14"), 8),
    (("dispatch", "A/move-71-12"), ("watches", "A/cross-71-29"), 7),
)


def check_witnesses(reports):
    changed = []
    for a, b, i in WITNESSES:
        word, x, m = reports[a]
        other, y, n = reports[b]
        assert word == other and m[i - 1] != n[i - 1] and m[: i - 1] == n[: i - 1]
        diff = {
            u
            for p, q in zip(x, y, strict=True)
            for u in p.keys() | q.keys()
            if p.get(u, 0) != q.get(u, 0)
        }
        changed.append(diff)
        print(a, b, "A", i, "credit", len(x), "N", m[i - 1], n[i - 1])
        print("even", sorted(u for u in diff if not u % 2))
        print("earlier", m[: i - 1], n[: i - 1])
    assert changed[0] == {77, 100, 135}
    assert len(changed[1]) == 56 and not changed[0] & changed[1]
    assert 100 not in changed[2] | changed[3]
    assert all(u % 2 == 1 for u in changed[2] & changed[3])


SOURCES = (100, 12, 106, 135, 174, 264, 170)


def receipt_marks(w, r):
    """A block per reporter. Carry reached receipts by union. Read the last set bit."""
    from collections import deque

    gap = max(len(w.get(u, ())) for u in SOURCES) + 1
    mask = (1 << gap) - 1
    base = {u: i * gap for i, u in enumerate(SOURCES)}
    queue = defaultdict(deque)
    ready = deque(w)
    here = {u: (0, 0, 0) for u in w}
    rows = []
    while ready:
        u = ready.popleft()
        pos, receipts, bits = here[u]
        tape = w[u]
        while pos < len(tape):
            flag, v = tape[pos]
            if flag:
                q = queue[v, u]
                if not q:
                    break
                bits |= q.popleft()
                if u in base:
                    bits |= 1 << (base[u] + receipts)
                    receipts += 1
                if u == 131:
                    rows.append(
                        tuple(((bits >> j) & mask).bit_length() for j in base.values())
                    )
            elif v != r["sink"]:
                q = queue[u, v]
                if not q:
                    ready.append(v)
                q.append(bits)
            pos += 1
        here[u] = pos, receipts, bits
    assert all(here[u][0] == len(w[u]) for u in w) and not any(queue.values())
    return rows


def project(w, r, ns):
    word = bytes(3 * f + (96, 168, 170).index(u) for f, u in w[131])
    marks = receipt_marks(w, r)
    assert r["start"]["131"][0] == 23
    baseline = [r["start"][str(u)][0] for u in SOURCES]
    assert baseline == [39, baseline[1], 25, 21, 12, 4, 16]
    assert baseline[1] in (152, 153)
    i = j = 0
    for v in word:
        j += v >= 3
        if v == 5:
            assert marks[j - 1][3] == sum(flag for flag, _ in w[135][: ns[i]])
            i += 1
    assert i == len(ns)
    return [word.hex(), marks, ns]


def build(data):
    records, reports = {}, {}
    wanted = {case: i for a, b, i in WITNESSES for case in (a, b)}
    for group, cases in data.items():
        for key, w, r, *_ in panels(group):
            tag = (group, key)
            if tag in wanted:
                reports[tag] = (*prior(w, r, key, wanted[tag]), cases[key][0])
            label = setup(group, key)
            if label not in records:
                records[label] = [group, key, *project(w, r, cases[key][0])]
        print(group, len(records), flush=True)
    check_witnesses(reports)
    assert len(records) == 3275
    return list(records.values())


def extensions(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    N = D["N"]
    source = json.loads(decompress((N["R"]["LOOPS"] / "source.json.gz").read_bytes()))
    for key, case in json.loads(raw).items():
        panel = case["panel"]
        _, r = N["F"]["disclosed"]("plain/" + key, dict(panel, words={}), source)
        ports = {int(u): v for u, v in r["roster"].items()}
        w = {
            int(u): N["S"]["answer"](int(u), bytes.fromhex(t), ports)
            for u, t in panel["words"].items()
        }
        yield path.stem, key, *project(w, r, P["lengths"](w, r)[0])


def pulse_rows(records):
    for _, key, word, marks, ns in records:
        word = bytes.fromhex(word)
        marks = tuple(tuple(t) for t in marks)
        i = j = 0
        for k, v in enumerate(word):
            j += v >= 3
            if v == 5:
                yield (ns[i], word[: k + 1], marks[:j], key[0])
                i += 1
        assert i == len(ns) and j == len(marks)


def native(row):
    n, word, m, opening = row
    # Clip each mark by a fixed threshold, independent of the opening.
    # 12 starts at 152 on A,C and 153 on B. A register never records the opening name.
    shift = int(opening != "B")
    return word, tuple((x[0], max(0, x[1] - shift), x[2]) for x in m[-9:])


# Zero-based pulse rows in the pinned projection, paired to prove the lower bound.
LOWER = (
    (454, 44211),
    (33103, 28944),
    (48906, 48920),
    (355, 44019),
    (35803, 42368),
    (9804, 10056),
    (28496, 28748),
    (48920, 48948),
    (24791, 34746),
    (35500, 35570),
    (35514, 35528),
)
POSITIONS = ((0, 1, 3), (0, 8), (0, 1, 3, 7))


def sparse(row):
    word, m = native(row)
    return word, tuple(
        m[-1 - i][v] if i < len(m) else None
        for v, offsets in enumerate(POSITIONS)
        for i in offsets
    )


def adjusted(row):
    word, m = native(row)
    offsets = ((0, 1, 2, 3), (0, 8), (0, 1, 3, 7))
    return word, tuple(
        m[-1 - i][u] if i < len(m) else None
        for u, indices in enumerate(offsets)
        for i in indices
    )


def minimum(rows):
    # Use the complete signed word. Each different label requires a mark at
    # one of the positions where the two clipped histories differ.
    sets = []
    for i, j in LOWER:
        a, b = rows[i], rows[j]
        assert a[1] == b[1] and a[0] != b[0]
        x, y = native(a)[1], native(b)[1]
        changed = {
            (u, k)
            for k, (p, q) in enumerate(zip(reversed(x), reversed(y), strict=True))
            for u in range(3)
            if p[u] != q[u]
        }
        assert changed
        sets.append(changed)
    # Five disjoint demands of one each, then two groups of three demands.
    # In each of the last groups no position serves all three.
    groups = [[s] for s in sets[:5]] + [sets[5:8], sets[8:]]
    assert all(not set.intersection(*g) for g in groups[5:])
    unions = [set.union(*g) for g in groups]
    assert sum(map(len, unions)) == len(set.union(*unions))
    assert sum(map(len, POSITIONS)) == 9
    assert (0, 2) not in set.union(*unions)


def current(row):
    n, word, m, _ = row
    return word, (21 + m[-1][3]) % 4


def bits(row):
    m = row[2]
    return tuple(m[j - 24][4] % 2 for j in STOPS if j <= 23 + len(m))


def history(row):
    return row[1], tuple(t[3] for t in row[2])


def single_bit(row):
    m = row[2]
    return len(m) >= 38 and m[37][5] in (12, 15)


def table(rows, base, extra):
    index = defaultdict(set)
    for z in rows:
        index[base(z)].add(z[0])
    ties = {key for key, values in index.items() if len(values) > 1}
    out = {}
    for z in rows:
        k = base(z)
        out.setdefault((k, extra(z) if k in ties else None), set()).add(z[0])
    return ties, out


def scores(records, additions):
    base_rows = list(pulse_rows(records))
    minimum(base_rows)
    all_new = [z for g in additions for z in pulse_rows(g)]
    follow = defaultdict(set)
    for z in all_new:
        follow[adjusted(z)].add(z[0])
    assert all(len(x) == 1 for x in follow.values())
    for label, fn, aux in (
        ("opposite", native, None),
        ("nine marks", sparse, None),
        ("adjusted", adjusted, None),
        ("parities", current, bits),
        ("one bit", history, single_bit),
    ):
        ties, out = table(base_rows, fn, aux or (lambda z: None))
        assert not any(len(values) > 1 for values in out.values())
        print(label, "ambiguous before extra marks", len(ties), "signatures", len(out))
        if label == "opposite":
            for keep in (8, 9):

                def recent(z):
                    word, m = fn(z)
                    return word, m[-keep:]

                d = defaultdict(set)
                for z in base_rows:
                    d[recent(z)].add(z[0])
                ambiguous = [t for t, values in d.items() if len(values) > 1]
                assert len(ambiguous) == int(keep == 8)
                if ambiguous:
                    print(
                        "Eight-mark collision",
                        [(z[3], z[0]) for z in base_rows if recent(z) == ambiguous[0]],
                    )
        if label == "parities":
            assert len(ties) == 17
            for pair in combinations(STOPS, 2):

                def reduced(row):
                    m = row[2]
                    return tuple(m[j - 24][4] % 2 for j in pair if j <= 23 + len(m))

                _, partial = table(base_rows, fn, reduced)
                assert any(len(values) > 1 for values in partial.values())
        if label == "one bit":
            assert len(ties) == 7
            assert (
                len(
                    table(
                        base_rows,
                        lambda z: (history(z), tuple(t[6] for t in z[2])),
                        single_bit,
                    )[0]
                )
                == 7
            )
            ambiguous = [z for z in base_rows if fn(z) in ties]
            assert len(ambiguous) == 73
            assert all(
                z[1].count(5) == 11 and z[0] == 77 + single_bit(z) for z in ambiguous
            )
        for group in additions:
            later = list(pulse_rows(group))
            what = Counter()
            for row in later:
                k = fn(row)
                y = out.get((k, aux(row) if k in ties and aux else None))
                what["unseen" if not y else "right" if y == {row[0]} else "miss"] += 1
            print(label, group[0][0], what)
            conflicts = {
                k
                for k, s in table(later, fn, aux or (lambda z: None))[1].items()
                if len(s) > 1
            }
            assert not what["miss"]
            if label == "nine marks" and len(later) == 385:
                assert len(conflicts) == 1
                hit = [
                    (v[1], z[0])
                    for v in group
                    for z in pulse_rows([v])
                    if (fn(z), None) in conflicts
                ]
                assert len(hit) == 9
                assert {("B/further7-12", 110), ("B/further7-44", 112)} <= set(hit)
            else:
                assert not conflicts
            print("conflicts within new purchases", len(conflicts))


def read():
    raw = decompress((HERE / "payer.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == P["DIGEST"]
    data = json.loads(raw)
    raw = decompress(Path(__file__).with_name("arrival.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "214a902f2b08350e581199d02f63600068df8f6a4cddb003bf2c16d40cadb801"
    )
    result = json.loads(raw)
    assert len(result) == 3275
    assert len({setup(g, k) for g, k, *_ in result}) == 3275
    for group, key, _, _, labels in result:
        assert labels == data[group][key][0]
    assert sum(len(r[-1]) for r in result) == 49864
    return result


def main():
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument("--rebuild", action="store_true")
    parser.add_argument("--further", type=Path, default=D["HERE"] / "further.json.gz")
    args = parser.parse_args()
    records = read()
    if args.rebuild:
        raw = decompress((HERE / "payer.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == P["DIGEST"]
        assert json.loads(json.dumps(build(json.loads(raw)))) == records
    more = [
        list(
            extensions(
                D["HERE"] / "payer_marks.json.gz",
                "ec961c48055b41f8dcb242f75e6315adc573f2669c2d66c7741afb6b7bd91323",
            )
        )
    ]
    if args.further:
        more.append(
            list(
                extensions(
                    args.further,
                    "ec0af2863c36852fb438d11e31d874430d88c25d31dbc9475cd549f8c70a77ad",
                )
            )
        )
    scores(records, more)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
