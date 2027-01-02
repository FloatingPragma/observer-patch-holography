"""Matched past of W and a paired replay. No common stopping cut is read."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "predict.py"))
S = run_path(str(HERE / "read.py"))
DOORS, ORDER, W = P["DOORS"], P["ORDER"], 35
BIT = (0, 1)
CASES = tuple(product(BIT, (39, 40), BIT, BIT))
GRANT = ((0, 3, 101), (3, 12, 70), (12, 15, 55), (15, 28, 56), (28, W, 43))
REPORT = ((11, 14, 73), (14, 13, 58), (13, 22, 59), (22, W, 44))
CHANGE = (
    (0, 5, 104),
    (5, 0, 73),
    (0, 11, 105),
    (11, 18, 74),
    (18, 31, 58),
    (31, 28, 44),
    (28, 15, 44),
    (15, 28, 59),
    (28, W, 45),
)


def path(f, words, start, edges):
    """Match an issue to a receipt and require strict progress on each relay."""
    at = edges[0][0]
    for u, v, k in edges:
        assert at == u and start < P["nth"](words[u], P["sent"](u, v), k)
        start = P["nth"](words[v], P["received"](f, u, v), k)
        at = v
    assert at == W
    return start


def past(f, words, entry):
    """Least closed prefixes containing W's entry. Only the last match per edge matters."""
    end = [0] * 38
    pending = [(W, entry)]
    while pending:
        v, n = pending.pop()
        if n <= end[v]:
            continue
        end[v] = n
        for u in ORDER[v]:
            k = words[v].count(P["received"](f, u, v), 0, n)
            if k:
                pending.append((u, P["nth"](words[u], P["sent"](u, v), k)))
    return [w[:n] for w, n in zip(words, end, strict=True)]


def issues(word):
    return sum(x < 251 for x in word)


def predict(f, words):
    # R84, its closing issue, R85, the issue after R87, R88.
    w = words[W]
    assert w[169] >= 251 > w[170] and w[171] >= 251
    assert w[176] < 251 <= w[177]
    assert [n - issues(w[:n]) for n in (170, 172, 177, 178)] == [84, 85, 87, 88]
    pre, post = (past(f, words, n) for n in (171, 172))
    assert tuple(map(issues, pre[:2])) == (296, 299)
    assert tuple(map(issues, post[:2])) == (301, 303)
    assert issues(post[0][:506]) == 300 and post[0][505] < 251
    assert path(f, post, 506, GRANT) == 172
    prefix = past(f, words, 178)
    assert issues(prefix[28]) == 130 and len(prefix[28]) == 260
    assert path(f, prefix, 0, REPORT) == 178
    bit = int(prefix[11][437] >= 251)
    assert P["nth"](prefix[11], P["sent"](11, 14), 73) == 438 + bit
    assert prefix[11][435] < 251 and all(x >= 251 for x in prefix[11][436 : 437 + bit])
    assert bit == 1 - P["forecast"](f, prefix)
    return bit


def play(initial, slots, t, a, b, extra=False):
    """Legal half-visits from clearance. Only local counts trigger inputs."""
    hand, lane = initial
    head = hand.copy()
    balance = [96, 96] + [0] * 36
    words = [bytearray() for _ in balance]
    paid = [0] * 38
    got = 0
    grants = {0: (300, a), 1: (300, b)}
    if extra:
        grants[28] = (131, 1)
    trace = []
    for step in range(218):
        out = [[] for _ in balance]
        into = [[] for _ in balance]
        for u in range(lane, 38, 2):
            for _ in range(min(3, balance[u])):
                v = DOORS[u][head[u]]
                words[u].append(248 + head[u])
                head[u] = (head[u] + 1) % 3
                out[u].append(v)
                paid[u] += 1
                balance[u] -= 1
                if v < 38:
                    into[v].append(u)
        for u, sources in enumerate(into):
            sources.sort(key=slots[u].index)
            words[u].extend(251 + slots[u].index(v) for v in sources)
            balance[u] += len(sources)
        got += len(into[W])
        if got == t and into[W]:
            balance[W] += 3
        for u, (k, amount) in list(grants.items()):
            if paid[u] >= k:
                assert paid[u] == k
                balance[u] += amount
                del grants[u]
        if step == 198:
            assert paid[0] == 300 and len(words[0]) == 506
        trace.append(out)
        lane = 1 - lane
    assert not grants and got >= 90
    return list(map(bytes, words)), trace


def outcome(f, words):
    end = S["closing"](words[W], 89)
    assert words[W][178] < 251 <= words[W][179]
    slots = ORDER[W][::-1] if f else ORDER[W]
    return tuple(slots[x - 251] for x in words[W][179 : end - 1])


def compare(f, base, funded, control):
    x, left = base
    y, right = funded
    z, other = control
    assert left[:206] == right[:206]
    for n in (200, 202, 204):
        assert left[n][0] == [3, 11, 5]
    for n, (u, v, k) in enumerate(REPORT, 209):
        for trace in (left, right):
            assert v in trace[n][u]
            assert sum(v in r[u] for r in trace[: n + 1]) == k
    expected = [
        ([3, 11], [3, 11, 5]),
        ([8], [8, 0]),
        ([5, 3], [3, 11, 5]),
        ([14], [14, 18]),
        ([], [31]),
        ([18], [18, 28]),
        ([31], [31, 15]),
        ([10, 12], [10, 12, 28]),
        ([15], [W]),
    ]
    for n, (u, v, k) in enumerate(CHANGE, 206):
        assert (left[n][u], right[n][u]) == expected[n - 206]
        assert v in right[n][u] and v not in left[n][u]
        assert sum(v in r[u] for r in right[: n + 1]) == k
        assert sum(v in r[u] for r in left[: n + 1]) == k - 1
    assert path(f, y, 506, CHANGE) == 180
    assert left[213][31] == [28, 36] and right[213][31] == [36]
    assert left[213][W] == right[213][W] == [22]
    for trace in (left, right):
        assert trace[214][22] == [13, 21] and trace[216][22] == [W]
    assert left[216][28] == [W] and right[215][W] == [38]
    assert past(f, x, 177) == past(f, y, 177)
    assert past(f, x, 178) != past(f, y, 178)
    assert P["EARLY"]["common"](x[W], y[W]) == 179 + f
    assert left[:213] == other[:213] and other[214][28] == [15, W]
    assert past(f, x, 178) == past(f, z, 178)
    assert outcome(f, z) == (28,)


def check():
    base = S["C"]["BASE"]
    doors, order, start, _ = base["opening"]()
    assert doors == DOORS and order == ORDER
    prep, predicted = {}, {}
    for f in BIT:
        slots = [row[::-1] for row in ORDER] if f else ORDER
        h, runs, _ = base["run"](doors, slots, start, (25, 3))
        prep[f] = list(map(bytes.fromhex, S["C"]["R"]["pages"](runs)))
        for t, b in product((39, 40), BIT):
            args = ((h, runs[-1][0]), slots, t)
            pair = [play(*args, a, b) for a in BIT]
            compare(f, *pair, play(*args, 0, b, extra=True))
            for a, (words, _) in enumerate(pair):
                assert predict(f, words) == a
                expected = (28,) if a else ((28, 22) if f else (22, 28))
                assert outcome(f, words) == expected
                predicted[f, t, a, b] = words, expected

    # Only now open the completed books. No use of service marks or company labels.
    trials = S["archive"]() | S["crossings"]()
    for f, t, a, b in CASES:
        setup, words, _, _ = trials[f, 2 * (t - 25), a, b]
        forecast, expected = predicted[f, t, a, b]
        assert prep[f] == setup and all(
            w.startswith(z) for w, z in zip(words, forecast, strict=True)
        )
        assert predict(f, words) == a and outcome(f, words) == expected
    print(
        "16 signed trials. Earliest matched access to admissions R85, to a signed distinction R88."
    )
    print(
        "8 pairs. W89 alone exactly with donor 0 funded. 8 extra-grant replay controls switch W89."
    )


if __name__ == "__main__":
    check()
