"""Compare erasing a reported path with actually omitting its grant."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "paths.py"))
PANEL, MOVE, ROUTES, STARTS, _ = D["B"]["Q"]["census"]()
SITES = tuple(PANEL["sites"])
OPENINGS = sorted(STARTS)
ORDERS = [o for k in range(1, 5) for o in permutations(SITES, k)]
COST = (0, 0, 0, 7, 33, 65)
TRIPLE = (0, 7, 33)
DOC = HERE / "omission.json.gz"
DIGEST = "a86d4e0f12bc362ae547074cfc5e9d16e2ca715b868831d35f0b86d0a1320d38"


def slot(b):
    tail = list(COST)
    tail.remove(b)
    return [b, *tail]


def programs():
    for order in ORDERS:
        yield list(order)
    for b in SITES:
        yield slot(b)
    for order in (TRIPLE, (0, 0, 33), (0, 33)):
        yield [v for b in order for v in slot(b)]


def circuit(word):
    # Identical menu of openings in every arm. Connecting grants are excluded.
    here = D["B"]["U"]
    prefix = D["PLAN"]["prefix_to"]
    seq, starts = [7, 7, 33, 33, 65, 65], []
    for opening in OPENINGS:
        seq.extend(prefix(here, MOVE, opening))
        starts.append(len(seq))
        here = opening
        for u in word:
            seq.append(u)
            here = MOVE[here][u]
    seq.extend(prefix(here, MOVE, D["B"]["U"]))
    return seq, starts


def acquire():
    pay = run_path(str(HERE / "acquire.py"))["BANK"]["acquire"]
    banks = [pay(circuit(word)[0]) for word in programs()]
    return json.dumps(banks, sort_keys=True, separators=(",", ":")).encode()


def read(word, bank):
    seq, offsets = circuit(word)
    # The intervention list is given. Starting grants by each buyer are
    # ordered in its own book, even when some other books are silent.
    paths = D["PASS"]["read_paths"](PANEL, bank["books"])
    # Reconstruct each route by matching directed tickets. Terminal key
    # alone need not order paths with the same buyer, so also check the
    # predicted buyer's origin ordinal while tracing the known sequence.
    issued = Counter()
    tapes = {u: bytes.fromhex(w) for u, w in zip(SITES, bank["books"], strict=True)}
    pos = Counter()
    ordered = []
    for buyer in seq:
        u = buyer
        path = []
        while True:
            d = tapes[u][pos[u]]
            assert d == issued[u] % 3
            pos[u] += 1
            issued[u] += 1
            path.append((u, d))
            v = PANEL["doors"][str(u)][d]
            if v == PANEL["sink"]:
                assert paths.pop((u, issued[u])) == tuple(path)
                ordered.append(tuple(path))
                break
            code = tapes[v][pos[v]]
            assert code >= 3 and PANEL["incoming"][str(v)][code - 3] == u
            pos[v] += 1
            u = v
    assert not paths and all(pos[u] == len(tapes[u]) for u in SITES)
    # Only now open the laboratory cuts. Check the preparation at each start.
    rows = list(D["W"]["G"]["routes"](PANEL, bank))
    assert len(rows) == len(ordered) == bank["collector"]
    assert all(
        tuple(v) == tuple(i for i, _ in p) and e == p[-1]
        for (v, e, _), p in zip(rows, ordered, strict=True)
    )
    samples = []
    for s, index in zip(OPENINGS, offsets, strict=True):
        assert tuple((i + 1) % 3 for i in rows[index - 1][2]) == s
        sample = ordered[index : index + len(word)]
        for p, b in zip(sample, word, strict=True):
            assert p == ROUTES[s, b][0]
            s = MOVE[s][b]
        samples.append(sample)
    return samples


def refined(p):
    if len(p) >= 4 and p[0][0] == 0:
        return len(p), p[1][0]
    return len(p), int(len(p) == 5 and p[-1][0] == p[0][0])


def shared(p):
    return len(p), p[1][0] if len(p) >= 6 and p[0][0] == 0 else 0


def project(samples, order, t, fn):
    return [tuple(fn(p[order.index(j)]) for j in t) for p in samples[order]]


def erasures(samples, fn):
    from itertools import combinations

    comparisons = 0
    for o in ORDERS:
        for k in range(len(o)):
            for t in combinations(o, k):
                if t:
                    assert Counter(project(samples, o, t, fn)) == Counter(
                        project(samples, t, t, fn)
                    )
                comparisons += 1
    assert comparisons == 568


def equations(samples, fn):
    rows = set()
    for o in ORDERS:
        for j in o[:-1]:
            t = tuple(i for i in o if i != j)
            a, b = (project(samples, u, t, fn) for u in (o, t))
            for x in set(a + b):
                v = tuple(int(z == x) - int(y == x) for z, y in zip(a, b, strict=True))
                if any(v):
                    rows.add(v)
    return sorted(rows)


def bin_test(samples, b, ps, common):
    # Let the named buyer refine its reading, leaving all other buyers
    # at work alone. A refinement by everyone must pass this projection.
    def read(p):
        return p if p[0][0] == b else len(p)

    rows = set()
    for o in ORDERS:
        if b not in o:
            continue
        comparisons = [
            (tuple(i for i in o if i != j), tuple(i for i in o if i != j))
            for j in o[:-1]
            if j != b
        ]
        if common:
            comparisons.append((tuple(sorted(o)), tuple(sorted(o))))
        for t, ref in comparisons:
            a, c = (Counter(project(samples, u, t, read)) for u in (o, ref))
            idx = t.index(b)
            for x in a.keys() | c.keys():
                if x[idx] in ps:

                    def val(p):
                        key = x[:idx] + (p,) + x[idx + 1 :]
                        return a[key] - c[key]

                    rows.add(tuple(map(val, ps)))
    fn = shared if common else refined
    # All indicator functions preserving the comparison are exactly
    # unions of the proposed bins, including the empty and full sets.
    for pattern in product((0, 1), repeat=len(ps)):
        legal = all(
            sum(x * y for x, y in zip(row, pattern, strict=True)) == 0 for row in rows
        )
        unions = len({(fn(p), v) for p, v in zip(ps, pattern, strict=True)}) == len(
            set(map(fn, ps))
        )
        assert legal == unions


def classify(samples):
    erasures(samples, len)
    for common, fn, n, c in [(False, refined, 25, 8), (True, shared, 20, 1)]:
        erasures(samples, fn)
        counts = 0
        for b in SITES:
            paths = {s[0] for s in samples[b,]}
            counts += len(set(map(fn, paths)))
            for k in set(map(len, paths)):
                ps = sorted(p for p in paths if len(p) == k)
                bin_test(samples, b, ps, common)
        assert counts == n
        for o in ORDERS:
            if common:
                t = tuple(sorted(o))
                assert Counter(project(samples, o, t, fn)) == Counter(
                    project(samples, t, t, fn)
                )
        assert (
            len(
                {
                    frozenset(Counter(project(samples, o, SITES, fn)).items())
                    for o in permutations(SITES)
                }
            )
            == c
        )
        print(n, "bins,", c, "different four-buyer laws after aligning labels")
    key = ((2, 0), (5, 1))
    assert [
        Counter(project(samples, o, (0, 7), refined))[key] for o in ((0, 7), (7, 0))
    ] == [2, 1]


def witnesses(samples):
    for fn, x, y in (
        (lambda p: p[-1][0], (33, 7), [3, 6]),
        (D["sweep"], (1, -1), [1, 0]),
    ):
        assert [
            Counter(project(samples, o, (0, 33), fn))[x] for o in (TRIPLE, (0, 33))
        ] == y
    assert OPENINGS[project(samples, TRIPLE, (0, 33), D["sweep"]).index((1, -1))] == (
        2,
        2,
        1,
        0,
    )
    index = OPENINGS.index((2, 2, 1, 0))
    for order, expected in [
        (TRIPLE, [(0, 65, 0, 33), (7, 0, 7), (33, 0, 65)]),
        ((0, 33), [(0, 65, 0, 33), (33, 0, 7, 0, 65)]),
    ]:
        assert [tuple(u for u, _ in p) for p in samples[order][index]] == expected
    for fn, r in ((len, 35), (refined, 38), (lambda p: p[-1], 54)):
        rows = equations(samples, fn)
        assert D["rank"](rows) == r
        print("Single deletion equations, rank", r)


def mixtures(samples):
    # Nine disjoint supports make nonnegativity equivalent to nonnegative
    # coefficients. The code checks them against the measured samples.
    groups = [
        ["0000", "1010", "2100", "2102"],
        ["0012", "0022", "1021", "2121"],
        ["0202", "1111", "1211", "2201"],
        *[[s] for s in ("0002", "0102", "1011", "1012", "2101", "2111")],
    ]
    blocks = [[OPENINGS.index(tuple(map(int, s))) for s in group] for group in groups]
    assert len(set(sum(blocks, []))) == 18
    sweep = D["sweep"]
    sweep_rows = equations(samples, sweep)
    assert D["rank"](sweep_rows) == 45
    home_rows = equations(samples, lambda p: tuple(u for u, _ in p))
    for t, block in enumerate(blocks):
        for row in home_rows:
            assert sum(row[i] for i in block) == 0
        for b in SITES:
            scored = sorted(sweep(samples[b,][i][0]) for i in block)
            if t >= 3:
                assert scored == [0]
            elif b == 0:
                assert scored == [0, 0, 0, 1]
            elif b == (65, 33, 7)[t]:
                assert scored == [-1, 0, 0, 1]
            else:
                assert scored == [0, 0, 0, 0]
    assert sum(sweep(p[0]) >= 2 for p in samples[0,]) == 6

    def extra(p):
        return sweep(p), int(p[-1] == D["column"](p[-1][0], 1, 0)[-1])

    assert D["rank"](equations(samples, extra)) == 54
    print(
        "Signed turns and unnumbered home paths admit the same nine extreme mixtures."
    )
    print("Adding just the first versus second outlet bit gives rank 54.")


def action(samples):
    for b in SITES:
        assert {MOVE[s][b] for s in OPENINGS} == set(OPENINGS)
        sizes = Counter(a[0] for a in samples[b,])
        assert 1 in sizes.values()
        seen = {OPENINGS[0]}
        while True:
            nxt = seen | {MOVE[s][j] for s in seen for j in SITES if j != b}
            if nxt == seen:
                break
            seen = nxt
        assert len(seen) == 54
        for j in SITES:
            assert all(MOVE[MOVE[s][j]][b] == MOVE[MOVE[s][b]][j] for s in OPENINGS)


def restored(samples, arms):
    slots = dict(zip(SITES, arms[:4], strict=True))
    joint = set()
    for b in SITES:
        assert len(set(MOVE[s][b] for s in OPENINGS)) == 54
    for i, s in enumerate(OPENINGS):
        firsts = []

        def seven_before_grant(paths):
            pages = 0
            for p in paths:
                if p[0][0] == 7:
                    return pages
                pages += 2 * sum(u == 7 for u, _ in p)
            raise AssertionError

        assert seven_before_grant(slots[7][i]) == 0
        assert seven_before_grant(slots[0][i]) > 0
        for j in SITES:
            a = slots[j][i]
            issues = Counter(u for p in a for u, d in p)
            receipts = Counter(u for p in a for u, d in p[1:])
            assert [issues[u] for u in SITES] == [6, 3, 3, 3]
            assert [receipts[u] for u in SITES] == [3, 2, 2, 2]
            assert a[0] == samples[j,][i][0]
            firsts.append(a[0])
        joint.add(tuple(firsts))
        for batch, word in zip(arms[4:], (TRIPLE, (0, 0, 33), (0, 33)), strict=True):
            assert batch[i] == [p for j in word for p in slots[j][i]]
        assert arms[4][i][::12] == arms[5][i][::12] == arms[6][i][::6]
    assert len(joint) == 54
    # A common multiset must allow all first choices. Test every shorter
    # nonempty intervention, even without requiring that common property.
    for k in range(1, 7):
        count = 0
        counts = Counter()
        for word in product(SITES, repeat=k):

            def final(s):
                for b in word:
                    s = MOVE[s][b]
                return s

            if all(final(s) == s for s in OPENINGS):
                count += 1
                counts[word.count(0)] += 1
                if set(word) == set(SITES):
                    assert sorted(word) == list(COST)
        assert count == (211 if k == 6 else 0)
        if k == 6:
            assert counts == {0: 90, 3: 120, 6: 1}
    print(
        "54 distinguishable joint readings. Restored schedules advance all four clocks."
    )


def main():
    raw = gzip.decompress(DOC.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    allruns = [read(w, b) for w, b in zip(programs(), json.loads(raw), strict=True)]
    assert len(allruns) == 71
    samples = dict(zip(ORDERS, allruns[:64], strict=True))
    classify(samples)
    witnesses(samples)
    action(samples)
    mixtures(samples)
    restored(samples, allruns[64:])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Use assertions. Pass --acquire to repeat the native schedules."
        )
    main()
