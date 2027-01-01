"""Infer the panel at 129 from receipt intervals before checking the purchases."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import accumulate, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P = A["P"]
SIGNALS = run_path(str(HERE.parent / "pulses.py"))["signals"]
PATH = {
    38: (35, 38, 33, 96, 129),
    64: (71, 64, 129),
    96: (103, 96, 129),
    56: (45, 56, 35, 38, 33, 96, 129),
    37: (60, 37, 38, 33, 96, 129),
}
DIGEST = {
    37: "ead5ba4d1d08975680a06f8b389942ce4542fa40afa8316f0c7d027bc86383dc",
    96: "1ae3699ddc6894076f9e29244cdd758898111d5999a34c48ba73d61c364f71cb",
    56: "18daf728d38462942a7e2850d99136e5fb425eb18efa4a0bc4c8e89651499d48",
}


def releases():
    raw = gzip.decompress((HERE.parent / "price.gz").read_bytes())
    assert sha256(raw).hexdigest() == P["DIGEST"]
    yield from json.loads(raw)
    for root in (96, 56, 37):
        raw = gzip.decompress((HERE / f"root_{root}.gz").read_bytes())
        assert sha256(raw).hexdigest() == DIGEST[root]
        (row,) = json.loads(raw)
        assert row["core"][0] == root
        yield row


def intervals(row, issuer, receiver):
    """Only the receiver's receipt stream and the identity of the issuer."""
    i = row["core"].index(receiver)
    src = 3 + row["inlet"][i].index(issuer)
    receipts = bytes.fromhex(row["books"][i])[::2]
    assert min(receipts) >= 3
    marks = (j for j, s in enumerate(receipts) if s == src)
    return bytes(b - a for a, b in pairwise(marks))


def period(w):
    """Shortest repeating prefix after the first 100 gaps. Reserve the last 5%."""
    data = w[100:]
    train = data[: len(data) * 19 // 20]
    prefix = [0] * len(train)
    for j in range(1, len(train)):
        k = prefix[j - 1]
        while k and train[k] != train[j]:
            k = prefix[k - 1]
        prefix[j] = k + int(train[k] == train[j])
    n = len(train) - prefix[-1]
    assert n < len(train) and data[n:] == data[:-n]
    return n, sum(data[-n:])


def predict(row):
    root = row["core"][0]
    path = PATH[root]
    u = F(0)
    spans = {}
    for p, v in pairwise(path):
        n, delta = spans[v] = period(intervals(row, p, v))
        rate = F(delta, 3 * n)
        u = rate + rate**2 * u
    assert period(intervals(row, 129, 134)) == (1, 1)
    L = 1 / rate
    (other,) = {64, 96} - {path[-2]}
    arms = {134: F(1, 3), path[-2]: L - 1 / u, other: F(8, 3) - L}
    V = (8 * u - 3) / 9
    middle = F(4, 3) + 1 / (2 * u)
    Q = F(4, 3) - 1 / (2 * u) + V + 2 * u / 3 + 2 * u * (L - middle) ** 2
    G = [
        [
            (arms[i] if i == j else 0) + u * (1 - arms[i]) * (1 - arms[j])
            for j in P["PANEL"][1:]
        ]
        for i in P["PANEL"][1:]
    ]
    print("Root", root, "local spans", spans, "L", L, "u", u, "Q", Q, "V", V)
    return spans, L, arms, u, G, Q, V


def verify(row, prediction):
    spans, L, arms, u, G, Q, V = prediction
    root, nodes = row["core"][0], row["core"]
    ids = nodes + row["feed"]
    d = dict(zip(ids, row["near"], strict=True))
    inlet = dict(zip(ids, row["inlet"], strict=True))
    core = {v: d[v] for v in nodes}
    # Align a recurrent cut for verification only, after all homes have issued.
    at = Counter()
    tapes = {i: bytes.fromhex(x) for i, x in zip(nodes, row["books"], strict=True)}
    for _ in range(16384 if root == 56 else 4096):
        v = root
        while v in core:
            j = at[v]
            at[v] += 2
            v = core[v][tapes[v][j + 1]]
    assert all(at[v] > 0 for v in nodes)
    last = {v: core[v][tapes[v][at[v] - 1]] for v in nodes}
    assert all(last.get(w) != v for v, w in last.items())
    for p, v in pairwise(PATH[root] + (134,)):
        marks = tapes[v][at[v] :: 2].count(3 + inlet[v].index(p))
        assert marks > spans.get(v, (1, 1))[0]
    # Verify the observed periods using the independent tree recurrence.
    for p, v in pairwise(PATH[root]):
        m, k, c = P["FORK"]["periods"]({w: x for w, x in core.items() if w != p}, v)[0]
        assert spans[v] == (m, 3 * k) and c == 1
    (other,) = {64, 96} - {PATH[root][-2]}
    (signal,) = SIGNALS(core, other, 129)
    assert windows(signal, 141) == (
        {52: 1, 53: 7} if root in (38, 37) else {54: 359, 55: 9}
    )
    n = spans[root][0]
    offers = {n: A["BUYS"][root]} if root in DIGEST else P["OFFERS"]
    work = P["bought"](row, d, inlet, n, offers)
    # Compare the full four-by-four response, before taking any differences.
    assert work[0][0] == u
    for i, v in enumerate(P["PANEL"][1:], 1):
        assert work[0][i] == work[i][0] == arms[v] * u
        for j, w in enumerate(P["PANEL"][1:], 1):
            assert work[i][j] == (arms[v] if i == j else 0) + u * arms[v] * arms[w]
            assert G[i - 1][j - 1] == u + work[i][j] - work[i][0] - work[0][j]
    (a, b, c), (_, e, f), (_, _, g) = G
    assert Q == a * e - b * b + a * g - c * c + e * g - f * f
    assert V == a * e * g + 2 * b * c * f - a * f * f - e * c * c - g * b * b
    v = 0 if PATH[root][-2] == 64 else 2
    assert G[v][v] - G[2 - v][2 - v] == 4 * u / 3 * (L - F(4, 3) - 1 / (2 * u))
    P["show"]("Clock area", P["area"](Q, V)[0])


def windows(word, size):
    prefix = list(accumulate(word * (size // len(word) + 2), initial=0))
    return Counter(prefix[i + size] - prefix[i] for i in range(len(word)))


def test_time(row):
    root = row["core"][0]
    parent = PATH[root][-2]
    long = root not in (38, 37)
    a = intervals(row, parent, 129)
    b = intervals(row, 129, parent)
    n, m = (2521, 1104) if long else (55, 24)
    assert a[n:] == a[:-n] and b[m:] == b[:-m]
    assert sum(a[:n]) == 3 * m and sum(b[:m]) == 3 * n
    x = windows(a[:n], 322)
    y = windows(b[:m], 141)
    assert x == ({423: 2449, 424: 63, 425: 9} if long else {420: 5, 421: 16, 422: 34})
    assert y == ({963: 27, 966: 1077} if long else {969: 21, 972: 3})
    # Match both directions by ordinal. The immediately preceding receipt at
    # the parent funds the call which sponsors this reply.
    i, j = row["core"].index(129), row["core"].index(parent)
    child = bytes.fromhex(row["books"][i])
    up = bytes.fromhex(row["books"][j])
    issued = [k for k, d in enumerate(child[1::2]) if row["near"][i][d] == parent]
    got = [k for k, d in enumerate(up[::2]) if row["inlet"][j][d - 3] == 129]
    sent = [k for k, d in enumerate(up[1::2]) if row["near"][j][d] == 129]
    received = [k for k, d in enumerate(child[::2]) if row["inlet"][i][d - 3] == parent]
    anchors = dict(zip(sent, received, strict=True))
    for k, index in zip(issued, got, strict=True):
        assert 0 <= k - anchors[index - 1] <= 2
    print("Root", root, "tested long spans", len(a) - n + 1, len(b) - m + 1)
    return a[:n], b[:m]


def check():
    rows = list(releases())
    predictions = [predict(row) for row in rows]
    (_, _, _, u, _, q, v), (_, _, _, u2, _, q2, v2) = predictions[:2]
    assert (u, v) == (u2, v2) == (F(552, 1049), F(141, 1049))
    assert q - q2 == F(27, 386032)
    assert all(x[2:] == predictions[1][2:] for x in predictions[2:4])
    assert predictions[4][2:] == predictions[0][2:]
    # With both inlet placements the two readings at 129 determine the arms.
    a, b = predictions[1][1], predictions[2][1]
    assert predictions[1][2] == {64: F(8, 3) - b, 96: F(8, 3) - a, 134: F(1, 3)}
    assert u2 == 1 / (a + b - F(8, 3))
    words = [test_time(row) for row in rows]
    assert words[4][0] in words[0][0] * 2
    assert words[4][1] in words[0][1] * 2
    for j, k in enumerate((322, 141)):
        for survey in words[1:4]:
            x, y = words[0][j], survey[j]
            for h in range(1, k):
                assert windows(x, h).keys() & windows(y, h).keys()
            assert not windows(x, k).keys() & windows(y, k).keys()
    # A whole suffix is a different detector from its total duration.
    for j, k in enumerate((64, 28)):

        def chunks(indexes, length):
            return {
                (w * 4)[i : i + length]
                for index in indexes
                for w in [words[index][j]]
                for i in range(len(w))
            }

        assert not chunks((0, 4), k) & chunks((1, 2, 3), k)
        assert chunks((0, 4), k - 1) & chunks((1, 2, 3), k - 1)
    for row, prediction in zip(rows, predictions, strict=True):
        verify(row, prediction)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
