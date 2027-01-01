"""Price, period, transferred mark and joint answers in the continuing books."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
G = C["G"]
OLD = json.loads(decompress(C["BASE"].joinpath("late.json.gz").read_bytes()))
IDS = OLD[0]["ids"]
N = 5445
H = (2144, 987, 376, 141, 47, 441, 147, 189, 63, 63)


def returns(w, order):
    # On the enrolled fully funded interval triples of issues at 0
    # delimit groups even when none of the three neighbours pays.
    next_issue = bytes((w[0], (w[0] + 1) % 3, (w[0] + 2) % 3))
    j = 0
    out = {v: bytearray() for v in order}
    while w[j : j + 3] == next_issue:
        j += 3
        for rank, u in enumerate(order):
            take = j < len(w) and w[j] == rank + 3
            out[u].append(take)
            j += take
    assert j >= 3 and (j == len(w) or w[j] < 3)
    return {i: bytes(b) for i, b in out.items()}


def audit(job, order, grants):
    books = list(map(bytes.fromhex, job["words"]))
    sent = Counter()
    received = Counter()
    bill = []
    for i, w in enumerate(books):
        paid = len(w) - sum(w.count(q) for q in (3, 4, 5))
        assert 2 * paid - len(w) == grants.get(IDS[i], 0)
        issue = [u for u in w if u < 3]
        assert all(u == (issue[0] + j) % 3 for j, u in enumerate(issue))
        bill.append(sum(w.count(j) for j, v in enumerate(G[i]) if v == 22))
        for j, v in enumerate(G[i]):
            if v != 22:
                sent[i, v] += w.count(j)
        for j, v in enumerate(order[i]):
            received[v, i] += w.count(j + 3)
    assert sent == received and sum(bill) == sum(grants.values())
    if "bill" in job:
        assert bill == job["bill"]
    # 5 reports its contemporaneous receipt count on each direct payment.
    clock = 0
    direct = []
    for v in books[11]:
        clock += int(v >= 3)
        if v == G[11].index(0):
            direct.append(clock)
    if "reported" in job:
        assert direct == job["reported"]
    else:
        marks = [
            m
            for v, m in zip([u for u in books[0] if u >= 3], job["marks"], strict=True)
            if order[0][v - 3] == 11
        ]
        assert marks == direct
    return returns(books[0], order[0])


def advance(grants):
    return (
        sum(H[IDS.index(u) - 11] * v for u, v in grants.items()) * pow(H[0], -1, N) % N
    )


def shifted(seq, start, q):
    return bytes(seq[(j + start + q) % len(seq)] for j in range(N))


def block(ref, observed, start):
    # All three channels are read on the same new triples.
    c = start - 1
    v = observed[11][c : c + N]
    w = observed[21][c : c + N]
    assert len(v) == len(w) == N
    assert sum(v) == 2144 and sum(w) == 1815
    for arm, period in ((1, 1919), (21, 3)):
        assert observed[arm][c : c + N] == shifted(ref[arm][:period], c, 0)
    a = shifted(ref[11][:N], c, 0)
    k = (a + a).find(v)
    together = sum(x * y for x, y in zip(v, w, strict=True))
    return k, together


def lag(job, base, order):
    for i, n, positives, elapsed in [(1, 1919, 861, 2583), (11, N, 2144, 6432)]:
        seq = base[i]
        assert seq[n:] == seq[:-n]
        assert sum(seq[:n]) == positives and gcd(positives, n) == 1
        received = [v for v in bytes.fromhex(job["words"][i]) if v >= 3]
        ticks = [j for j, q in enumerate(received) if order[i][q - 3] == 0]
        # Compare every pair of matched local receipts one return cycle apart.
        spans = [b - a for a, b in zip(ticks, ticks[n:])]
        assert spans[1924] == spans[16000] == elapsed
        misses = [(j, q) for j, q in enumerate(spans) if q != elapsed]
        assert misses == ([(0, 2582)] if i == 1 and order[1][0] == 0 else [])
    assert (sum(job["bill"][1:11]), sum(job["bill"][11:21])) == (14506, 15952)


def verify():
    forecast = (HERE / "forecast.json").read_bytes()
    assert (
        sha256(forecast).hexdigest()
        == "7e99ad608bd609a3d609af88cbe800a5b3b25cfc4835b753ff91765910cbbeaf"
    )
    held = C["load"](
        "held.json.gz",
        "65fcead34626483ac2e4a2ecf882bc8564e718257a01bbbb0d6afc1f6381e7c9",
    )
    phases = C["load"](
        "phases.json.gz",
        "56bf273a4f58a0273e46d789d6a8587c29c1773c9274d9dc7b6a76b699353556",
    )
    revs = C["load"](
        "restore.json.gz",
        "355a6a90b6fc609c25c0c1c88b554ec76d8a089b0c6610fc2d7cc754e39ecfa6",
    )
    for i, v in enumerate(H, 11):
        assert 3 * v - sum(H[j - 11] for j in G[i] if 11 <= j <= 20) == N * (i == 11)
    out = []
    for rev, goal in enumerate(json.loads(forecast)):
        row = next(r for r in OLD if r["reverse"] == rev)
        order = [[IDS.index(i) for i in r if i >= 0] for r in row["order"]]
        a, b = held[rev]
        for trial, label in [(a, "baseline"), (b, "test")]:
            seal = goal[label]
            assert [
                sha256(bytes.fromhex(w)).hexdigest() for w in trial["words"]
            ] == seal["words"]
            assert trial["bill"] == seal["bill"]
            assert (
                sha256(json.dumps(trial["reported"]).encode()).hexdigest()
                == seal["reports"]
            )

        def first(x, y):
            return next(
                (j for j, (v, w) in enumerate(zip(x, y), 1) if v != w),
                None if len(x) == len(y) else min(len(x), len(y)) + 1,
            )

        differences = [
            first(bytes.fromhex(x), bytes.fromhex(y))
            for x, y in zip(a["words"], b["words"], strict=True)
        ]
        assert differences == goal["change"]["first_entries"]
        assert (differences[0], differences[11], differences[19]) == (
            23167,
            13102 - rev,
            381,
        )
        assert (
            first(a["reported"], b["reported"]) == goal["change"]["direct_mark"] == 2184
        )
        assert (a["reported"][2183], b["reported"][2183]) == (6551, 6552)
        assert all(
            y - x == (u == 27)
            for u, x, y in zip(IDS, a["bill"], b["bill"], strict=True)
        )
        base = audit(a, order, {0: 48000})
        extra = audit(b, order, {0: 48000, 27: 1})
        lag(a, base, order)
        assert first(base[11], extra[11]) == 5548
        assert len(base[11]) == 26311
        assert base[11][5547:5549] == bytes((0, 1)) and extra[11][5547:5549] == bytes(
            (1, 0)
        )
        assert block(base, base, 16001) == (0, 700)
        answers = []
        for trial in phases[rev]:
            u, n = trial["u"], trial["grant"]
            prev = bytes.fromhex(trial["words"][IDS.index(u)])[: trial["stop"]]
            assert prev[-1] >= 3 and sum(v >= 3 for v in prev) == trial["receipt"]
            observed = audit(trial, order, {0: 48000, u: n})
            answer = block(base, observed, 16001)
            if (u, n) != (27, 1):
                assert answer[0] == advance({u: n})
            answers.append((u, n, *answer))
        assert answers == [
            (75, 1, 2593, 705),
            (29, 1, 4409, 739),
            (46, 1, 2781, 700),
            (27, 3, 2781, 700),
            (27, 1, -1, 699),
        ]
        sequence = []
        for control, trial in enumerate(revs[rev]):
            grants = Counter()
            for u, cost, n, credit, end in trial["log"]:
                assert credit == cost + int(control and u == 5)
                w = bytes.fromhex(trial["words"][IDS.index(u)])[:end]
                assert w[-1] >= 3 and sum(v >= 3 for v in w) == credit
                assert all(q >= 3 for q in w[-(credit - cost + 1) :])
                grants[u] += n
            assert sum(grants.values()) == 12
            assert advance(grants) == 1816 * control
            obs = audit(trial, order, {0: 60000, **grants})
            points = [block(base, obs, s) for s in (3000, 16000, 26000)]
            assert points == [
                (0, 700),
                (2593, 705),
                (1816 * control, 700 + 5 * control),
            ]
            sequence.append(points)
        out.append((answers, sequence))
    assert out[0] == out[1]
    return out[0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
