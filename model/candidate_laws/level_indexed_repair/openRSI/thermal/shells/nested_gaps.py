"""Two orders with identical incoming data. See NESTED_GAPS.md."""

from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A, B, C, D = 5170, 4720, 4509, 4945
X, Y = "ABBBAAABBBAA", "BBAAABBBAAAB"
DIGEST = "443ae1af6c36129dc0b34fb2245530281a9866e26d808a70252b60c70f3df1b6"


def order(p):
    return "".join("A" if u == A else "B" for u in p if u in (A, B))


def pay(p, u):
    return tuple(p[i - 1] for i, v in enumerate(p) if i and v == u)


def read():
    r = run_path(str(HERE / "radial.py"))
    sink, links, hand, _, _ = r["read"]()
    same, books, _ = r["pair_data"]()
    assert links == same and len(links) == 6426
    r["audit"](links, hand, sink, book := books[2], {732: 8192, 2124: 8192})
    return sink, links, hand, book


def filtered(routes):
    return {
        h: p
        for h, p in routes.items()
        if pay(p, A) == (5401, 4947, 4945) * 2 and pay(p, B) == (4509, 4505, 4941) * 2
    }


def audit(links, book, sink, initial, trials, rev, readers, doors):
    r = run_path(str(HERE / "reversal.py"))
    for u, w in zip(readers, initial, strict=True):
        assert r["audit_words"](links, rev, book, u, bytes.fromhex(w)) == len(w) // 2
    for h, p, words, incoming in trials:
        assert h not in readers and p == r["walk"](links, doors.copy(), h)
        assert words[:2] == trials[0][2][:2]
        for u, w, arr in zip(readers, words, incoming, strict=True):
            slots = sorted(links[u], reverse=rev)
            events = [i for i, v in enumerate(p) if v == u]
            raw = []
            for i, m in zip(events, arr, strict=True):
                assert len(m) == 14 and m[:2] == [p[i - 1], 31]
                raw.extend(
                    (
                        248 + 3 + slots.index(m[0]),
                        248 + links[u].index(p[i + 1] if i + 1 < len(p) else sink),
                    )
                )
            assert bytes(raw).hex() == w


def reporters(paths):
    common = set.intersection(*(set(p[1:]) for p in paths.values())) - paths.keys()
    assert len(common) == 25
    whole = []
    for u in common:
        a = {h: pay(p, u) for h, p in paths.items()}

        def separates(k):
            return not (
                {a[h][:k] for h, p in paths.items() if order(p) == X}
                & {a[h][:k] for h, p in paths.items() if order(p) == Y}
            )

        assert not separates(min(map(len, a.values())))
        if separates(None):
            whole.append(u)
    assert sorted(whole) == [5172, 5403]


def bounds():
    # Strict containments in the two merged orders, with one-based labels.
    for word, outer, i, j, k, m in [
        (X, "A", 1, 2, 1, 3),
        (X, "B", 3, 4, 2, 4),
        (X, "A", 4, 5, 4, 6),
        (Y, "B", 2, 3, 1, 3),
        (Y, "A", 3, 4, 3, 5),
        (Y, "B", 5, 6, 4, 6),
    ]:
        a = [n for n, u in enumerate(word) if u == outer]
        b = [n for n, u in enumerate(word) if u != outer]
        assert a[i - 1] < b[k - 1] < b[m - 1] < a[j - 1]
    for d in [3, 16, 10000]:
        e = Q(1, d)
        a = (-e, 2 + e, Q(5, 2), 3 - e, 5 + e, Q(11, 2) + e)
        b = range(6)
        slopes = [z - v for v, z in zip(a, a[1:])]
        assert max(slopes) / min(slopes) == (2 + 2 * e) / (Q(1, 2) - e)
        for m, n, word in [
            (a, b, X),
            ([-q for q in reversed(b)], [-q for q in reversed(a)], Y),
        ]:
            assert len(set(m) | set(n)) == 12
            assert (
                "".join(
                    v for _, v in sorted([(q, "A") for q in m] + [(q, "B") for q in n])
                )
                == word
            )


def check():
    raw = decompress((HERE / "nested_gaps.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert [rev for rev, _ in data] == [False, True]
    sink, links, hand, book = read()
    doors = {u: (hand[u] + sum(book[u][:3])) % 3 for u in links}
    paths = filtered(
        run_path(str(HERE / "acquire_common_rates.py"))["selection"](
            links, hand, book, sink
        )
    )
    assert len(paths) == 28 and Counter(map(order, paths.values())) == {X: 5, Y: 23}
    reporters(paths)
    assert [sum(book[u][3:]) for u in (A, B)] == [215, 329]
    same = set(paths)
    for rev, ((initial, trials), (base, control)) in data:
        assert len(trials) == 28 and {h: p for h, p, _, _ in trials} == paths
        audit(links, book, sink, initial, trials, rev, (A, B, C, D), doors)
        audit(links, book, sink, base, control, rev, (1754, 1756), doors)
        assert [h for h, *_ in control] == [1891, 1627]
        left, right = [t[-1] for t in control]
        assert list(map(len, left)) == [5, 5]
        assert [v[1][0][:4] for v in (left, right)] == [
            [1891, 31, 2189, 1871],
            [1891, 31, 2195, 1876],
        ]
        assert (
            left[0] == right[0]
            and left[1][1:] == right[1][1:]
            and left[1][0][4:] == right[1][0][4:]
        )
        payload = {h: v[:2] for h, p, w, v in trials}
        selected = {h for h, q in payload.items() if q == payload[5873]}
        assert len(selected) == 19 and {5873, 3142, 5636} <= selected
        same &= selected
        assert all(m[2:4] == [2196, 1876] for rows in payload[5873] for m in rows)
        counts = Counter()
        for h, p, w, v in trials:
            c, d = v[2][0][0], v[3][0][0]
            assert (order(p) == X) == (c == 4724 and d != 5170)
            counts[c, d] += 1
        assert counts == {
            (4724, 5166): 3,
            (4724, 4724): 2,
            (4724, 5170): 12,
            (4298, 4724): 11,
        }
        assert Counter(
            (pay(paths[h], C)[0], pay(paths[h], D)[0]) for h in selected
        ) == {(4724, 5166): 3, (4724, 4724): 2, (4724, 5170): 10, (4298, 4724): 4}
    assert len(same) == 19
    for h, i, j, k in [(5873, 7, 45, 34), (3142, 50, 56, 57)]:
        p = paths[h]
        assert [t for t, v in enumerate(p) if v == A][:2] == [i, j]
        assert p[j + 1] == D and p.index(D) == k and pay(p, C)[0] == 4724
    bounds()
    print("28 payer matches, 19 complete matches, 2 orders, 6 strict containments")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
