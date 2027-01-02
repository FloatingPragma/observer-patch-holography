"""Check seven comparisons of returns. See RETURN_DIFFERENCE.md."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pair_mark.py"))
Q, S = P["Q"], P["S"]
A, B, M = S["A"], S["B"], S["M"]
DIGEST = "5340c6b363b899bc8fd5e2a8c4db4854557a14017bfed64b3c5a74a120f1260b"


CYCLE = "0846f8b86127c98dcae73a363c139752467c48a1c40bbb09b0f44f62933a8d15"


def data(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def main_path(m):
    if m == 4:
        return [A, M, 3253, M, A]
    if m == 6:
        return [A, M, 3253, 3436, 3253, M, A]
    mid = [3074, 2901, 3074]
    return [A, M, 3253] + ([3436, 3253] if m == 10 else []) + mid + [3253, M, A]


def compare(rev, h, extra, late, test, plain, contacts, state, heads, cycle=False):
    j, cuts, posts, incoming, kept = test
    books = S["L"]["unpack"](posts)
    row = {u: [-contacts[u][b % 8] for b in w] for u, w in books.items()}
    program = S["Z"]["CASES"][j].copy()
    if extra:
        program.append((3253, M, 1))
    assert len(cuts) == len(set(u for u, k, n in cuts)) == len(program)
    for u, v, n in program:
        target = A if u == B and late else -v
        if cycle and (u == 3249 or (j == 8 and u == 3070)):
            target = 3070 if u == 3249 else 2899
        assert [u, row[u].index(target) + 1, n] in cuts
    seen, trail = P["replay"](state.copy(), posts, contacts)
    assert len(incoming) == 3 and incoming == [e[0] for e in seen[:3]]
    assert kept == list(seen[2][2]) == P["claim"](A, rev)
    for (i, payer, pages), bits, _ in seen[:3]:
        assert pages == P["claim"](payer, rev)
        assert bits == (29 if payer == M else 13)
    m = 6 if extra else 4 if h in (1350, 1852) else 8 if h == 3633 else 10
    assert [e for e in trail if e[2] in (M, A)] == [
        (3253, 23 if extra else 24, M, 17),
        (M, 17, A, next(k for k, v, w in incoming if v == M)),
    ]
    branch = S["branch"](row, j)
    assert set(branch).isdisjoint(main_path(m))
    for u, part in branch.items():
        word = books[u][: len(part)]
        assert heads.setdefault((u, j), word) == word
    assert books[A][:2] == plain[A][:2]
    for u, n in Counter(main_path(m)[1:-1]).items():
        if extra and u == 3253:
            assert row[u][:5] == [-M, 3436, 3074, -3436, M]
        elif not cycle and (m, j, late, u) == (10, 4, False, 2901):
            assert row[u][:4] == [-v for v in sorted([3072, 3074], reverse=rev)] + [
                3074,
                2732,
            ]
        else:
            assert books[u][: 2 * n] == plain[u][: 2 * n]
    r = j + 2 * (late + cycle)
    order = S["answer"](row[A])
    assert order == (
        tuple(sorted((B, M), reverse=rev)) if r == m else (M,) if m < r else (B,)
    )
    result = P["identify"](seen, books[A])
    assert result == ("pair" if r == m else "main" if m < r else "reference")
    return m, j, late, result


def predict(x10, x8, y10, y8, y4):
    """Return the first/second odds for the missing short interval."""
    assert x10 > x8 > 0 and y10 > y8 > 0 and y4 > 0
    lam = x10 - x8
    r = (y8 - y4) / (y10 - y8)
    second = 1 + (2 - r) * lam
    assert second > 0 and x8 > 2 * lam
    return (x8 - 2 * lam) / second


def nested(reference, links, slots):
    # Untreated copies only. The keys include both signed histories,
    # carrying the masks of the actual labelled placement.
    waits = run_path(str(HERE / "loop_waits.py"))
    unpack = S["L"]["unpack"]
    rev, muted, _, low, pre, series = reference
    assert not muted
    start = [unpack(low), *map(unpack, pre)]
    groups, books = {}, {}
    counts = Counter()
    for h, step, tests in series:
        assert tests[0][0] == 0
        posts = unpack(tests[0][2])
        streams = {u: iter(w) for u, w in S["contacts"](posts, links, slots).items()}
        path = [2893]
        while (v := next(streams[path[-1]], None)) is not None:
            assert v > 0 and next(streams[v]) == -path[-1]
            path.append(v)
        assert path[-1] == 3422 and all(next(w, None) is None for w in streams.values())
        windows = waits["compare"](path, [*start, unpack(step)], posts, books)
        key = len(path) - 1
        counts[key] += 1
        assert groups.setdefault(key, windows) == windows
    assert counts == {91: 43, 89: 3, 81: 90}
    example = []
    for n in (91, 89, 81):
        a, b, c, d, e, f = [Counter(row[1:] for row in win) for win in groups[n]]
        assert c + d > a + b and e > c + d
        margins = c + d - a - b, e - c - d, d, f
        if n == 91:
            fixed = margins
            second = b
        assert fixed == margins
        if n == 89:
            assert b == second
        example.append(
            tuple(Fraction(x.total(), y.total()) for x, y in ((a, b), (c, d), (e, f)))
        )
    x, y, z = zip(*example, strict=True)
    for witness in (y, z):
        assert predict(x[0], x[1], *witness) == x[2] == Fraction(2, 29)
    print(rev, counts, "labelled nesting, both count examples verified")


def check():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert (
        sha256((HERE / "RETURN_DIFFERENCE_PLAN.md").read_bytes()).hexdigest()
        == Q["DELTA_PLAN"]
    )
    assert (
        sha256((HERE / "LAG_CYCLE_PLAN.md").read_bytes()).hexdigest() == Q["CYCLE_PLAN"]
    )
    cycles = data(Q["CYCLE"], CYCLE)
    assert len(cycles) == 2
    base = data(Q["FILE"], P["DIGEST"])
    archive = data(Q["DELTA"], DIGEST)
    assert len(archive) == 2
    _, links, *_ = Q["R"]["A"]["load"]()
    for k, (rev, muted, sites, low, pre, series) in enumerate(archive):
        reference = base[2 * k]
        assert (
            [rev, muted, sites, low, pre] == reference[:5]
            and rev == bool(k)
            and not muted
        )
        contacts = {
            u: [-v for v in row] + sorted((v for v in row if v in links), reverse=rev)
            for u, row in links.items()
        }
        nested(reference, links, {u: q[3:] for u, q in contacts.items()})
        labels = dict(zip(sites, [1, 2, 4, 8, 16], strict=True))
        start = {u: (0, labels.get(u, 0), (0,) * 10) for u in links}
        for rows in [low, *pre]:
            P["replay"](start, rows, contacts)
        cases = {h: (step, tests) for h, step, tests in reference[-1]}
        assert Counter(h for h, _, _ in series) == Counter(Q["PANEL"])
        history = {}
        ties = set()
        total = Counter()
        for h, step, tests in series:
            path, old = cases[h]
            assert step == path
            plain = S["L"]["unpack"](old[0][2])
            state = start.copy()
            P["replay"](state, step, contacts)
            variants = [False, True] if h in (None, 4230) else [False]
            assert [(e, d, t[0]) for e, d, t in tests] == list(
                product(variants, [False, True], [4, 6, 8, 10])
            )
            for e, d, t in tests:
                if t[0] == 8 and not e and not d:
                    assert t == old[1]
                m, j, late, res = compare(
                    rev, h, e, d, t, plain, contacts, state, history
                )
                if res == "pair":
                    ties.add((m, j, late))
                total[res] += 1
        assert ties == {(j, j, False) for j in [4, 6, 8, 10]} | {
            (j + 2, j, True) for j in [4, 6, 8]
        }
        assert total == {"main": 29, "reference": 15, "pair": 12}
        cycle = cycles[k]
        assert cycle[:5] == archive[k][:5]
        singles = {}
        for h, _, tests in series:
            for e, d, (j, _, posts, _, _) in tests:
                if d:
                    singles[h, e, j] = S["L"]["unpack"](posts)[A][:5]
        combo = Counter()
        again = set()
        for (h, step, tests), (other, s, _) in zip(cycle[-1], series, strict=True):
            assert h == other and s == step
            state = start.copy()
            P["replay"](state, step, contacts)
            variants = [False, True] if h in (None, 4230) else [False]
            assert [(e, d, t[0]) for e, d, t in tests] == list(
                product(variants, [False, True], [4, 6, 8])
            )
            plain = S["L"]["unpack"](cases[h][1][0][2])
            for e, d, t in tests:
                m, j, late, res = compare(
                    rev, h, e, d, t, plain, contacts, state, history, True
                )
                if res == "pair":
                    again.add((m, j, d))
                if not d:
                    assert S["L"]["unpack"](t[2])[A][:5] == singles[h, e, j]
                combo[res] += 1
        assert again == {(j + 2, j, False) for j in (4, 6, 8)} | {
            (8, 4, True),
            (10, 6, True),
        }
        assert combo == {"main": 27, "pair": 8, "reference": 7}
        # A changed lag can fit every order without the proposed ratio.
        for times in ((2, 3, 4, 5, 6), (2, 3, 4, 6, 7)):
            for a, j, d in product(range(4), range(4), (0, 1, 2)):
                if j + d > 4:
                    continue
                assert (times[a] < times[j + d]) == (a < j + d)
                assert (times[a] == times[j + d]) == (a == j + d)
            # Two independent, additive shifts each lifting one step.
            for i in (0, 1):
                lag = times[i + 1] - times[i]
                defect = times[i + 2] - (times[i] + 2 * lag)
                assert defect == int(times[3] == 6 and i == 1)
            x, y, z = times[0], times[2], times[3]
            assert (y - x) == (2 if z == 5 else 1) * (z - y)
        print(
            rev,
            total,
            len(ties),
            "distinct pairs. Moved and combined",
            combo,
            len(again),
        )


if __name__ == "__main__":
    check()
