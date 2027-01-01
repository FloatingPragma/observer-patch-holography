"""Recover the paid work matrices and test them on separate one-grant records."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
U, B, W, D, E = range(5)
REFERENCE = {
    # Delta, S, 64 A_U^2, 64 A_W^2, 16 A_OU^2
    None: (F(3, 55), F(6, 55), F(9, 55), F(8, 55), F(11, 55)),
    D: (F(1, 18), F(17, 144), F(1, 6), F(7, 48), F(29, 144)),
    U: (F(1, 16), F(17, 144), F(1, 6), F(1, 6), F(11, 48)),
}


def contacts(row):
    sites = row["sites"]
    n = len(sites)
    ids = sites + [row["sink"]]
    doors = [[ids.index(v) for v in line] for line in row["doors"]]
    incoming = [[ids.index(v) for v in line if v >= 0] for line in row["incoming"]]
    ext = None if n == 4 else min(doors[E])
    assert (n == 4 or (n == 5 and ext in (U, D))) and len(set(ids)) == n + 1
    edges = {(U, B), (B, W), (W, D)}
    if ext is not None:
        edges.add((ext, E))
    for i, site in enumerate(sites):
        peers = sorted(j for e in edges if i in e for j in e if j != i)
        assert sorted(incoming[i]) == sorted(v for v in doors[i] if v < n) == peers
        assert all((site - sites[v]) % 2 for v in peers)
        assert row["addresses"][i][1] == site % 2
    assert all(doors[i][d] == n for i, d in enumerate(row["selected"]))
    return doors, incoming, ext


def purchase(sites, chart, first, budget, logs):
    """Replay all issues and the registered receipt order. No inferred duration."""
    doors, incoming, _ = chart
    n = len(sites)
    tapes = [bytes.fromhex(w) for w in logs]
    rebuilt = [bytearray() for _ in sites]
    hands = first[:]
    stock = budget + [0]
    lane = 0
    while sum(stock[:n]):
        paid = [set() for _ in sites]
        for i, v in enumerate(sites):
            if v % 2 != lane:
                continue
            for _ in range(min(3, stock[i])):
                d = hands[i]
                j = doors[i][d]
                rebuilt[i].append(d)
                hands[i] = (d + 1) % 3
                stock[i] -= 1
                stock[j] += 1
                paid[i].add(j)
        for i, v in enumerate(sites):
            if v % 2 != lane:
                for k, j in enumerate(incoming[i]):
                    if i in paid[j]:
                        rebuilt[i].append(3 + k)
        lane = 1 - lane
    assert tapes == rebuilt and stock[n] == sum(budget)
    return [sum(x < 3 for x in tape) for tape in tapes], hands


def train(chart, last, buyer, m, logs):
    """Trace each single purchase until its collector, matching by directed ordinal."""
    doors, incoming, _ = chart
    tapes = [iter(bytes.fromhex(w)) for w in logs]
    history = []
    paid = Counter()
    for _ in range(m):
        history.append(tuple(last))
        i = buyer
        while True:
            d = next(tapes[i])
            assert d == (last[i] + 1) % 3
            last[i] = d
            paid[i] += 1
            j = doors[i][d]
            if j == len(tapes):
                break
            assert next(tapes[j]) == 3 + incoming[j].index(i)
            i = j
    assert all(next(t, None) is None for t in tapes)
    assert tuple(last) == history[0]
    return history, [paid[i] for i in range(len(tapes))]


def det(g):
    (a, b, c), (d, e, f), (h, i, j) = g
    return a * (e * j - f * i) - b * (d * j - f * h) + c * (d * i - e * h)


def survey(matrix, ext):
    # Matrix columns were purchased on separate copies.
    assert matrix == list(map(list, zip(*matrix, strict=True)))
    for i, row in enumerate(matrix):
        for j in range(4):
            diagonal = 3 - F(int(i == ext), 3)
            assert diagonal * row[j] - sum(
                matrix[k][j] for k in range(4) if abs(i - k) == 1
            ) == int(i == j)
    delta = det([r[:3] for r in matrix[:3]])
    S = det(
        [
            [
                matrix[i][j] - matrix[i][D] - matrix[D][j] + matrix[D][D]
                for j in range(3)
            ]
            for i in range(3)
        ]
    )
    (a, b, c, _), (_, d, e, _), (_, _, f, _), _ = matrix
    result = delta, S, d * f - e**2, a * d - b**2, a * (d + f - 2 * e) - (b - c) ** 2
    assert result == REFERENCE[ext]
    return result


def census(history, doors, selected, ext, buyer, targets, K):
    m = len(history)
    short = buyer == ext
    if short:
        assert history[:48] * 3 == history and len(set(history)) == 48
    else:
        assert len(set(history)) == m
    counts = Counter()
    hist = [Counter(), Counter()]
    for state in history:
        dest = [doors[i][d] for i, d in enumerate(state)]
        assert all(dest[j] != i for i, j in enumerate(dest) if j < len(doors))
        left, middle, right = (dest[i] == i + 1 or dest[i + 1] == i for i in range(3))
        u, b, w = [state[i] == d for i, d in enumerate(selected)]
        for h, i, exit_hit in zip(hist, (U, W), (u, w), strict=True):
            h[0 if dest[i] == B else 2 if exit_hit else 1] += 1
        counts["volume"] += u and b and w
        counts["readers"] += left and middle and right
        counts["U"] += b and w
        counts["W"] += u and b
        counts["OU"] += u and middle
        for start in range(4):
            j = start
            for _ in range(3):
                if dest[j] < 4:
                    j = dest[j]
            assert dest[j] >= 4
            if start == D and j < D and state[j] == selected[j]:
                counts["from", j] += 1
            if start < D and j == D:
                counts["to", start] += 1
    if short:
        assert counts["readers"] in (15, 18) and counts["readers"] != m * targets[1]
        return counts["readers"]
    assert tuple(counts[key] for key in ("volume", "readers", "U", "W", "OU")) == tuple(
        m * t for t in targets
    )
    for j in range(3):
        assert F(counts["to", j], 2 * counts["from", j]) == K
    expected = {
        None: ((13, 21, 21), (15, 16, 24)),
        D: ((34, 55, 55), (40, 40, 64)),
        U: ((39, 42, 63), (39, 42, 63)),
    }
    assert tuple(tuple(h[i] for i in range(3)) for h in hist) == expected[ext]
    return "full"


def check():
    data = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75"
    )
    groups = defaultdict(set)
    results = Counter()
    for row in json.loads(data):
        sites = row["sites"]
        n = len(sites)
        chart = contacts(row)
        doors, _, ext = chart
        key = row["level"], tuple(sites[:4]), row["priority"], tuple(row["selected"])
        groups[key].add(ext)
        m = 55 if n == 4 else 144
        prime, hands = purchase(sites, chart, row["first"], [1] * n, row["prime"])
        assert min(prime) > 0
        last = [[x for x in bytes.fromhex(w) if x < 3][-1] for w in row["prime"]]
        turns = []
        for j in range(4):
            budget = [0] * n
            budget[j] = m
            paid, after = purchase(sites, chart, hands, budget, row["full"][j])
            assert after == hands and all(k % 3 == 0 for k in paid)
            turns.append(paid)
            budget[j] -= 1
            assert purchase(sites, chart, hands, budget, row["short"][j])[1] != hands
        matrix = [[F(col[i], 3 * m) for col in turns] for i in range(4)]
        targets = survey(matrix, ext)
        visits = bytes.fromhex(row["full"][W][W])
        asked = visits.count(doors[W].index(D))
        heard = visits.count(3 + chart[1][W].index(D))
        assert (asked, heard) == {None: (24, 8), D: (64, 24), U: (63, 21)}[ext]
        K = F(1)
        if ext is not None:
            # On the purchase by the neighbour of E, compare their paid contacts.
            x = bytes.fromhex(row["full"][ext][ext])
            sent = x.count(doors[ext].index(E))
            returned = x.count(3 + chart[1][ext].index(E))
            assert F(returned, sent) == F(1, 3)
            if ext == D:
                K -= F(returned, 2 * sent)
        for buyer, logs in zip((U, D), row["trains"], strict=True):
            history, bill = train(chart, last[:], buyer, m, logs)
            assert bill == turns[buyer]
            results[
                census(history, doors, row["selected"], ext, buyer, targets, K)
            ] += 1
    assert len(groups) == 12 and all(s == {None, D, U} for s in groups.values())
    assert results == {"full": 48, 15: 10, 18: 14}
    print("144 complete purchases restore every hand. 144 one-less controls fail.")
    for ext, values in REFERENCE.items():
        print({None: "original", D: "at D", U: "at U"}[ext], *values)
    print("72 single-grant trains:", dict(results))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
