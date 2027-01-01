"""Reconstruct the bills, contacts and held products from deposited local records."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "modes.py"))
R = M["R"]
Q = run_path(str(HERE.parent / "probe.py"))
N, W, P, Z = CREW = R["LAB"]["CREW"]
BUYERS = (32670726, 32676864, 33360896, 33363974, 33358338, 33358340)
DIGEST = "834b5832eec07e4ca77d7937bd0e8a874d6f5b6074530a5777181b5d35f6b7f7"
PREVIOUS = "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf"


def read(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def measured(requests):
    """Compute the two moments before revealing any detector replies or grant order."""
    assert len(requests) == 2306
    # Request bits follow increasing address. Accounts use W1,W2,P1,P2,Z1,Z2.
    slots = tuple(sorted(BUYERS).index(v) for v in BUYERS)
    bills = [tuple(1 - ((code >> j) & 1) for j in slots) for code in requests]
    assert all(sum(v) == 4 for v in bills)
    results = []
    for f in zip(*(M["accounts"](v) for v in bills), strict=True):
        mean = F(sum(f[:2304]), 2304)
        products = tuple(
            sum((f[i] - mean) * (f[i + k] - mean) for i in range(2304))
            for k in (0, 1, 2)
        )
        results.append((mean, tuple(x / products[0] for x in products)))
    return bills, tuple(results)


def verify(row, order, lab, commands, reference, bills):
    graph = {int(k): v for k, v in row["graph"].items()}
    original = {int(k): v for k, v in row["before"].items()}
    assert all(graph[int(k)] == v for k, v in lab["chart"].items())
    assert all(original[int(k)] == v for k, v in lab["preparation"]["start"].items())
    hand = {k: v[1] for k, v in original.items()}
    stock = {k: v[0] for k, v in original.items()}
    raw = {int(k): bytes.fromhex(v) for k, v in row["words"].items()}
    pos = {k: 0 for k in raw}
    seen = {N: [1], W: [0]}
    worker_words = bytearray()
    counts = [0, 0]

    def take(u, code):
        assert raw[u][pos[u]] == code
        pos[u] += 1

    def issue(u):
        d = hand[u]
        take(u, d)
        assert stock[u] > 1
        stock[u] -= 1
        hand[u] = (d + 1) % 3
        v = graph[u][0][d]
        if v is None:
            assert u in BUYERS
            counts[1] += 1
            return None
        r = 3 + graph[v][1].index(u)
        take(v, r)
        stock[v] += 1
        counts[0] += 1
        if v in seen:
            # Each peer first learned its own enlarging reading. Only its direct
            # contact can carry a newer value here. Buyer returns are older.
            peer = W if v == N else N
            seen[v].append(len(seen[peer]) if u == peer else seen[v][-1])
        return v

    def grant(letter, retain=False):
        u = CREW["NWPZ".index(letter)]
        stock[u] += 1
        while u in CREW:
            assert stock[u] == 2
            u = issue(u)
        assert u in BUYERS
        if not retain:
            stock[u] -= 1
        return u

    def inquiry(bill):
        start = hand.copy()
        n, w = len(seen[N]), len(seen[W])
        deposited = [grant(letter, True) for letter in order[:4]]
        assert tuple(deposited.count(v) for v in BUYERS) == bill
        for u in sorted(BUYERS):
            j = BUYERS.index(u)
            stock[u] += 1 - bill[j]
            assert stock[u] == 2
            v = issue(u)
            assert v == CREW[1 + j // 2]
            stock[v] -= 1
            stock[u] += 2
            for _ in range(2):
                v = issue(u)
                if v is not None:
                    assert v not in (*CREW, *BUYERS)
                    stock[v] -= 1
        deposited.extend(grant(letter) for letter in order[4:])
        assert tuple(deposited.count(v) for v in BUYERS) == (2, 2, 2, 2, 1, 1)
        assert hand == start and stock == {u: v[0] for u, v in original.items()}
        assert (len(seen[N]) - n, len(seen[W]) - w) == (5, 5)

    grant("W")
    worker_words.extend(raw[N][: pos[N]])
    after = hand.copy()
    inquiry(bills[0])
    for command, bill in zip(commands, bills[1:], strict=True):
        first = pos[N]
        credit = len(seen[N])
        for letter in command:
            grant(letter)
        assert len(seen[N]) - credit == 14
        worker_words.extend(raw[N][first : pos[N]])
        inquiry(bill)
    assert hand == after
    assert all(pos[u] == len(raw[u]) for u in raw)
    for site in (N, W):
        assert seen[site] == list(accumulate(row["front"][str(site)]))
    assert worker_words.hex() == reference["words"][str(N)]
    replies = [R["reading"](R["BEGIN"])] + [
        R["reading"](t) for t, _ in R["decode"](worker_words, R["table"]())
    ]
    assert [M["vector"](s, order[:4]) for s in replies] == bills
    if order == Q["PROBE"]:
        # Keep only marks delivered directly by N. Remove commission and account for
        # the first extra inquiry before applying the original 19-credit decoder.
        r = 3 + graph[W][1].index(N)
        incoming = (v for v in raw[W] if v >= 3)
        marks = [c for x, c in zip(incoming, seen[W][1:], strict=True) if x == r]
        assert marks[0] == 2
        first = tuple(m - 2 for m in marks[1:4] if 2 < m < 7)
        assert Q["table"]()[first] == replies[0]
        assert Q["decode"](tuple(m - 5 for m in marks[4:]), 2305) == replies[1:]
    return tuple(counts)


def check():
    M["proof"]()
    data = read(HERE / "jobs.json.gz", DIGEST)
    prior = read(HERE.parents[1] / "later.json.gz", PREVIOUS)
    out = {}
    labs = R["LAB"]["read"]("books.json.gz")
    assert data.keys() == labs.keys()
    for label, lab in labs.items():
        reference = prior[label]
        commands = [
            "".join(q + "N" * 6 for q in (d, e, e)) + r
            for (d, e), r in zip(prior["pairs"], reference["resets"], strict=True)
        ]
        for order in M["ORDERS"]:
            row = data[label][order]
            requests = bytes.fromhex(row["requested"])
            assert all(x < 64 for x in requests)
            bills, moments = measured(requests)
            assert moments == M["expected"](order)
            totals = verify(row, order, lab, commands, reference, bills)
            out[label, order] = (moments, totals)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, result in check().items():
        print(name, result)
