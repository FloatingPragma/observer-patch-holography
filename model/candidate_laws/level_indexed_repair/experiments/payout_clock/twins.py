"""What a price at 40 implies for any clock restricted to signed books at 23."""
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RELAY = run_path(str(HERE / "relay.py"))
SOURCE = RELAY["SOURCE"]
A = SOURCE["A"]
DIGEST = "46b001749635c86ea0673f4efa8b92e3a17c618cb779a47bcf3e6e73e547fbfc"


def read():
    raw = decompress((HERE / "twins.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def returns(books):
    # Work with issues, not completion dates.
    sent = 0
    positions = []
    for peer in books[23]:
        if peer == -40:
            sent += 1
        if peer == 40:
            positions.append(sent)
    replies = list(range(1, sent + 1, 3))
    assert positions == replies
    assert books[40] == ([23, -23, 23, 0, 23, 0] * len(replies))[:2 * sent]
    return sent


def interval(m, f, p, q):
    a, b, c = 2 * m, 33 * m // 10, 46 * m // 10
    assert all(j % 3 == 0 for j in (a, b, c))
    t = [p * i + q * value for i, value in enumerate(f)]
    return Q(t[b] - t[a + 1], t[c + 1] - t[a + 1]), Q(t[b + 1] - t[a], t[c] - t[a])


def ceiling(f, g, raw=False):
    """Eliminate all three nuisance parameters by a positive combination."""
    rows = []
    for j in range(1, len(f), 3):
        # Coefficients of price, advance, origin in A, then advance in B.
        rows.append((j, (j - 1, f[j - 1], 1, -g[j], j)))
        rows.append((-j, (-j, -f[j], -1, g[j - 1], 1 - j)))
    assert len(rows) == 2 * 531
    select = {76: 12, 121: 2353, -1108: 7275, 1585: 4910}
    assert [sum(select.get(j, 0) * line[i] for j, line in rows) for i in range(5)] == [
        0, 0, 0, 758625, 14550
    ]
    for j, line in rows:
        a, b, c, d, rhs = line
        assert a < rhs
        value = 10291 * a + 62 * b + (9983 if raw else 9851) * c + 194 * d
        assert value <= 10115 * rhs
        if j in select:
            assert value == 10115 * rhs
    limit = Q(14550, 758625)
    assert limit == Q(194, 10115) and 49 * limit < Q(19, 20)
    return limit


def check():
    batches = run_path(str(HERE / "acquire.py"))["TWINS"]
    panel = []
    for group, base in zip(read(), SOURCE["read"](), strict=True):
        key, opening, *cases = group
        assert group[:2] == base[:2] and key[0] == bool(panel)
        assert [tuple(g) for g, _, _ in cases] == batches
        rev = key[0]
        results = []
        for left, right in zip(cases[::2], cases[1::2], strict=True):
            m = left[0][-1]
            assert sum(left[0]) == sum(right[0]) == 33 * m
            equal = {u for u, v, w in zip(A["D"], left[1], right[1], strict=True) if v == w}
            assert equal == {10, 23, 38, 40}
            pair = []
            for side, (grants, words, raw) in enumerate((left, right)):
                f = RELAY["marks_at_launch"](opening, rev, grants, words, raw)
                assert len(f) == returns(A["P"]["decode"](words, rev))
                assert f[0] == 0
                failed = [(i, y - x) for i, (x, y) in enumerate(zip(f, f[1:]), 2)
                          if (y - x) % 4 != y - x]
                assert failed == ([(145, 6)] if m == 30 else [])
                for p, q in ((20, 19), (79, 77)):
                    lo, hi = interval(m, f, p, q)
                    if side:
                        assert Q(52, 100) < lo < hi < 1
                    else:
                        assert Q(49, 100) < lo < hi < Q(51, 100)
                pair.append(f)
            assert pair[0] != pair[1]
            if m == 330:
                ceiling(*pair)
                ceiling(*([v - 120 for v in row[2][1]] for row in (left, right)), raw=True)
            results.append((m, len(pair[0])))
        panel.append(results)
    assert panel[0] == panel[1]
    return panel[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Both priorities", check())
