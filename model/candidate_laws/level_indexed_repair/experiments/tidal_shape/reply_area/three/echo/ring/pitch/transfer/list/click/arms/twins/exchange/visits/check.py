"""Check each paid visit, the purchase receipts, the joint forecast and its failures."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "wave.py"))
D, P, IDS, S = (W[x] for x in ("D", "P", "IDS", "S"))
C = D["C"]
DIGEST = {
    "books": "e2506589d6a11c93ca070611bb5d0a63174f3c3aab9918c84853d9e7001e4bdc",
    "sales": "55ab0dad5a3be32f35b25455e2e6ddc52fbbf574eb1205ea94b93bb83c2b8ebb",
}
MAIN = (48, 61, 62, 63, 64, 81, 82, 83, 84)
HELD = (70, 72, 74, 76)


def load(name):
    buf = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(buf).hexdigest() == DIGEST[name]
    return json.loads(buf)


def observations(pair, rows, base):
    _, _, relay, right, _, _ = D["outside"](pair)
    gate = P["NEAR"][IDS.index(relay)].index(right)
    return [
        (j, x, y)
        for j, (x, y, w) in enumerate(rows, 1)
        if base < j <= base + 24 and gate in w
    ]


def samples(obs):
    return tuple(sum(q) for q in zip(*[(x, y, x * y) for i, x, y in obs], strict=True))


def period(bits):
    x = tuple(bits[:4])
    assert sum(x) == 2 and x * (len(bits) // 4) == tuple(bits)
    return C["period"](x)


def trips(pair, b, f, start):
    a, z = C["stamps"](b, f)
    if pair[0] == 10:
        a, z = [[(t, k, i) for t, i, k in w] for w in (z, a)]
    return tuple(sorted(w[-1] for w in C["E"]["trip"](a, z, start)))


def compare_visits(early, late, arm):
    assert len(early) == len(late) == 12
    assert samples(early) == (6, 6, 6)
    assert samples(late) == (6, 6, arm * 6)
    for (j, x, y), (k, a, b) in zip(early, late, strict=True):
        assert k - j == 108 and y == x and b == 1 - y
        assert a == (x if not arm else 1 - x)
    for stream in (early, late):
        for i in range(11):
            assert stream[i + 1][0] == stream[i][0] + 2
            assert all(stream[i][k] + stream[i + 1][k] == 1 for k in (1, 2))
    # Ten starts at actual visits, no phase wrap or random subsampling.
    for n in range(1, 4):
        words = [
            Counter(tuple(z[j] for z in v[i : i + n]) for i in range(10))
            for v in (early, late)
            for j in (1, 2)
        ]
        assert all(q == words[0] for q in words)


def price_test(pair, pr, b, rows, bills):
    relay = D["outside"](pair)[2]
    i = IDS.index(relay)
    # Signed position at the end of the incoming group, before service.
    cut = sum(1 + x + y + len(z) for x, y, z in rows[:120])
    costs = []
    for (x, y, z), (pos, bill, book) in zip(rows[120:124], bills, strict=True):
        cut += 1 + x + y
        assert pos == cut and b[i][cut - 1] >= 3 and b[i][cut] < 3
        doors = bytes((z[0] + t) % 3 for t in range(3))
        expected = {str(relay): doors.hex()}
        for peer in P["NEAR"][i]:
            expected[str(peer)] = bytes([3 + P["slots"](pr)[peer].index(relay)]).hex()
        assert book == expected
        assert tuple(doors[: len(z)]) == z
        assert bill == [int(t >= len(z)) for t in range(3)]
        costs.append(bill)
        cut += len(z)
    assert sum(map(sum, costs)) == 6
    return tuple(sum(bill[t] == 0 for bill in costs) for t in range(3))


def tests():
    keys = D["singles"]()
    for name in ("books", "sales"):
        domain = {
            (key, u, n, m)
            for key in keys
            for u in key[1]
            for n in ((5,) if name == "sales" else (0, 1, 4, 5, 6))
            for m in (HELD if name == "sales" else (MAIN if n == 5 else (48,)))
        }
        census = Counter()
        for pr, pair, h, first, u, n, m, pos, raw, f, *sales in load(name):
            pair = tuple(pair)
            key = pr, pair, tuple(h), first
            domain.remove((key, u, n, m))
            arm = pair.index(u)
            b, tr = S["trial"](key, u, (n, 0), threshold=m)
            assert [
                item for batch in tr.values() for item in batch if item[0] == pair[1]
            ] == [(pair[1], n, pos)]
            assert b == tuple(map(bytes.fromhex, raw))
            assert C["reports"](pr, b) == f
            rows, turns = W["arrivals"](raw, pr, pair)
            for i, (x, y, z) in enumerate(rows[:159]):
                assert len(z) == 1 + x + y and int(0 in z) == turns[i]
            early, late = observations(pair, rows, 16), observations(pair, rows, 124)
            assert samples(early) == (6, 6, 6)
            if n == 5:
                compare_visits(early, late, arm)
                assert period(turns[151:159]) == 2 + 2 * arm
                assert trips(pair, b, f, 124) == (7, 8)
            if name == "sales":
                (bills,) = sales
                jobs = price_test(pair, pr, b, rows, bills)
                assert jobs == (4, 2 - arm, arm)
                # A later direct contact exists before scoring the far returns.
                assert any(turns[124:140])
                assert jobs[1] * period(turns[140:156]) == 4
                assert trips(pair, b, f, 140) == (7, 8)
                census[jobs] += 1
            else:
                assert not sales
                census[
                    n,
                    arm,
                    samples(late),
                    period(turns[124:148]),
                    trips(pair, b, f, 124),
                ] += 1
        assert not domain
        print(name, census)
        if name == "sales":
            assert census == {(4, 2, 0): 80, (4, 1, 1): 80}
        else:
            for arm in (0, 1):
                assert census[5, arm, (6, 6, 6 * arm), 2 + 2 * arm, (7, 8)] == 180
                assert census[0, arm, (6, 6, 6), 4, (8, 10)] == 20
            for n in (1, 6):
                assert (
                    sum(
                        v
                        for (a, j, s, p, t), v in census.items()
                        if a == n and s[0] == 0
                    )
                    == 20
                )
            assert (
                census[4, 0, (6, 6, 0), 2, (8, 9)]
                == census[4, 1, (6, 6, 0), 2, (7, 8)]
                == 20
            )


def limits():
    count = Counter()
    examples = {}
    for pr, pair, h, k, _, _, tests in D["records"]():
        for start, (raw, _) in zip((40, 19), tests, strict=True):
            rows, turns = W["arrivals"](raw, pr, pair)
            w = tuple(len(z) for x, y, z in rows[124:128])
            p = period(turns[124:148])
            count[tuple(sorted(w)), p] += 1
            if not pr and pair == [21, 38] and start == 40 and k == 1:
                examples[tuple(h)] = (w, p)
    a, b = [examples[tuple(map(int, s))] for s in ("00020101", "00021011")]
    assert a == ((1, 1, 3, 1), 4) and b == ((1, 1, 3, 1), 2)
    assert count == {
        ((1, 1, 1, 3), 4): 364,
        ((1, 1, 1, 3), 2): 104,
        ((1, 1, 2, 2), 4): 872,
        ((1, 1, 2, 2), 2): 1900,
    }
    print("Unselected", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests()
    limits()
