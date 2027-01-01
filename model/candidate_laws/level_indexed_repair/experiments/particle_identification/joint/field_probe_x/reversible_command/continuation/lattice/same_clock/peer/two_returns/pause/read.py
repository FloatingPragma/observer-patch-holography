"""Compare the joint phase records and check the finite timing witnesses."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def replay(chart, sites, run, grants):
    """Independent settlement through the collector with payments in both books."""
    p, h, d, s, x, f, y = sites
    stock = Counter({u: 321 if u in (p, h, d) else 1 for u in sites})
    hand = Counter()
    logs = defaultdict(bytearray)
    idle = lane = t = 0
    funded = []
    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                k = hand[u]
                logs[u].append(k)
                hand[u] = (k + 1) % 3
                stock[u] -= 1
                v = chart[u][0][k]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for i in sorted(slots):
                stock[v] += 1
                logs[v].append(3 + i)
                if v == p and chart[v][1][i] == h:
                    t += 1
        if lane == 1 and t in grants:
            stock[grants[t]] += 2
            funded.append(t)
        idle = 0 if paid else idle + 1
        lane = 1 - lane
    assert funded == sorted(grants)
    assert {str(u): w.hex() for u, w in logs.items()} == run["words"]
    assert stock[-1] == run["loss"] and max(v for k, v in stock.items() if k >= 0) == 1

    # Only P's recorded pairs of answers enter the timing witnesses.
    groups = bytes.fromhex(run["words"][str(p)]).split(bytes(range(3)))
    assert not groups[0] and len(groups) >= 106
    a, b, c = [3 + chart[p][1].index(u) for u in (s, f, h)]
    assert all(len(set(g)) == len(g) and c in g for g in groups[1:105])
    return tuple((int(a in g), int(b in g)) for g in groups[25:105])


def distinguish(words):
    """A distinct sharp output at some common future query forces orthogonality."""
    for i, left in enumerate(words):
        for k, right in enumerate(words):
            limit = len(left) - 8
            assert limit == len(right) - 8 == 8 * (len(words) - 1)
            for j in range(-limit, limit + 1):
                a, b = max(j, 0), max(-j, 0)
                different = left[a : a + 8] != right[b : b + 8]
                assert different == bool(j % 8 or (i - k) % 4)
    # Every one of the 32 possible starting positions has a distinct continuation.
    assert len({w[j : j + 8] for w in words for j in range(8)}) == 32


def constants(m):
    # Window length, second moment upper bound, and allowance for a negative band.
    a = Q(1, 10)
    L = 49
    assert L - 1 + 8 <= 56
    v = Q(10, 16 * (L + 1) ** 2)
    assert v == Q(1, 4000)
    clock = Q(7, 16)
    equal = clock + Q(m - 1, 2)
    lower = equal - a - m * v / (2 * a**2) - 10 * (m - 1) * v
    assert lower == {3: Q(259, 200), 4: Q(89, 50)}[m]
    return lower, equal


def archives():
    original = archive(
        HERE.parent / "books.json.gz",
        "f9e2f99c56551fe117744ebf8a60c8326e8474ee79156c7ddf73e5b089b29773",
    )
    trials = archive(
        HERE / "pulses.json.gz",
        "40a4e5144b0b96d3aa02441ff7b2578cd39cbcdbbf2ef7945e021bacdcb7e794",
    )
    eighth = archive(
        HERE / "eighth.json.gz",
        "fec8bf36aba7e6ed5f246133e13546409475731e03a5034cee040a7b7eb8f340",
    )
    assert len(original) == len(trials) == len(eighth) == 2
    return original, trials, eighth


def check():
    original, trials, eighth = archives()
    out = {}
    for lab, follow, control in zip(original, trials, eighth, strict=True):
        sites = lab["sites"]
        p, h, d, s, x, f, y = sites
        assert sites == follow["sites"] == control["sites"]
        chart = {int(key): v for key, v in lab["chart"].items()}
        for key, v in follow["chart"].items():
            assert chart.setdefault(int(key), v) == v
        for key, v in control["chart"].items():
            assert chart.setdefault(int(key), v) == v
        free, plus, minus = [
            replay(chart, sites, lab["runs"][tag], {} if not u else {16: u})
            for tag, u in (("free", None), ("F", f), ("Y", y))
        ]
        words = [free]
        for k in range(1, 8):
            grants = {2 + 3 * i: f for i in range(k)}
            word = replay(chart, sites, follow["runs"][str(k)], grants)
            assert word == tuple(
                (a, b) for (a, _), (_, b) in zip(free, free[k:] + free[:k], strict=True)
            )
            words.append(word)
        assert plus == words[1] and minus == words[3] and free == words[4]
        distinguish([w[:64] for w in words])
        out[p] = [sum(a * b for a, b in w[:64]) for w in words]
        assert out[p] == [16, 24, 16, 16] * 2
        grants = {2 + 3 * i: f for i in range(8)}
        held = replay(chart, sites, control["runs"]["8"], grants)[8:]
        assert held == free[8:]
        # One eighth of a contact per grant predicts the free run one step later.
        raw = bytes.fromhex(lab["runs"]["free"]["words"][str(p)])
        groups = raw.split(bytes(range(3)))
        a, b, c = [3 + chart[p][1].index(u) for u in (s, f, h)]
        assert len(groups) >= 107 and c in groups[105]
        expected = tuple((int(a in g), int(b in g)) for g in groups[34:106])
        assert expected == held[1:] + held[:1]
        assert sum(u != v for u, v in zip(held, expected, strict=True)) == 63
        distinguish([w[8:] for w in words] + [held])
    assert set(out) == {662994, 1728332}
    # Pigeonhole lag reduction. At most eight grants, eight contacts per pause.
    for r in range(1, 9):
        for j in range(65):
            a, b = r, j
            while not (a % 4 or b % 8):
                a //= 2
                b //= 2
            assert 1 <= a <= r and 0 <= b <= j and (a % 4 or b % 8)
    # For equality, d=2 would put all weight at 0 and M/2. That forces
    # a nonzero second moment, contradicting the existing lag-two witness.
    for m in (8, 9):
        assert (2 * Q(m, 2)).denominator == 1
        assert words[0][:8] != words[0][2:10]
    return out, constants(3), constants(4), (Q(8, 4), Q(9, 4))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
