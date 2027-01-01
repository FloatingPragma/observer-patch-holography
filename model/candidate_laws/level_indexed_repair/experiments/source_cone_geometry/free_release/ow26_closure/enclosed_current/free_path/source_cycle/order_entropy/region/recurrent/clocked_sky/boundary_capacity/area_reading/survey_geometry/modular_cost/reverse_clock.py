"""Read round trips in both directions on the 54 continuing banks."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rounds.py"))
HOMES, LEAVES, PORTS, PROGRAMS = [R[k] for k in ("A", "L", "P", "OPTIONS")]
X, Y = R["X"], R["Y"]
CHANGE = {(X, (33, 3)): 1, (X, (7, 3)): -1, (Y, (33, 0)): -1, (Y, (7, 0)): 1}


def trips(pair, v, u):
    """All v to u issues in the first round. Read through the next u to v issue."""

    def word(h):
        j = HOMES.index(h)
        return tuple(z % 8 for row in pair for z in bytes.fromhex(row[j]))

    def at(w, h, k, send):
        code = PORTS["doors" if send else "incoming"][str(h)].index(k)
        return [i for i, c in enumerate(w) if c == code + (0 if send else 3)]

    raw, remote = word(v), word(u)
    sent = at(raw, v, u, True)
    back = at(raw, v, u, False)
    arrived = at(remote, u, v, False)
    paid = at(remote, u, v, True)
    assert len(sent) == len(arrived) and len(back) == len(paid)
    result = []
    for j, i in enumerate(sent):
        if i >= len(pair[0][HOMES.index(v)]) // 2:
            break
        # Identify the same return independently by ordinal in each book.
        r = next(m for m, k in enumerate(back) if k > i)
        assert r == next(m for m, k in enumerate(paid) if k > arrived[j])
        duration = sum(z >= 3 for z in raw[i + 1 : back[r] + 1])
        wait = sum(z >= 3 for z in remote[arrived[j] + 1 : paid[r]])
        result.append((duration, wait, back[r] - i, paid[r] - arrived[j]))
    assert len(result) == 3 if v == 0 else len(result) in (1, 2)
    return tuple(result)


def check():
    raw = decompress(R["OUT"].read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    rows, paths = R["inspect"](raw)
    R["compare"](rows, paths)
    bits = R["missing"](rows, (33, 7))
    hub = {}
    histogram = Counter()
    first = Counter()
    products = Counter()
    net = Counter()
    leaves = 0
    for s, t, n in product(R["S"], PROGRAMS, PROGRAMS):
        pair = rows[s, t], rows[s, n]
        forward = {u: trips(pair, 0, u) for u in LEAVES}
        reverse = {u: trips(pair, u, 0) for u in LEAVES}
        hub[s, t, n] = forward
        x, y = CHANGE.get((s, t), 0), CHANGE.get((s, n), 0)
        for u in LEAVES:
            assert all(z[0] == 1 for z in reverse[u])
            a, b = [
                max(Fraction(wait, lag) for lag, wait, _, _ in part)
                for part in (forward[u], reverse[u])
            ]
            products[a * b] += 1
            for z in reverse[u]:
                leaves += 1
                net[u, z, 1] += x + y
                net[u, z, 2] += x * y
            for lag, wait, _, _ in forward[u]:
                histogram[u, lag, wait] += 1
        w = reverse[7][0][1]
        for j, k in enumerate((1, x + y, x * y)):
            first[j, w] += k
        if (s, t, n) == ((0, 2, 2, 0), (33, 3), (7, 0)):
            # This pair occurs successively in the native continuous record.
            assert PROGRAMS.index(n) == PROGRAMS.index(t) + 1
            assert forward[33][1] == (1, 2, 7, 5)
            assert reverse[33][1] == (1, 2, 1, 5)
            assert [
                tuple(z % 8 for r in pair for z in bytes.fromhex(r[i])) for i in (0, 2)
            ] == [
                tuple(map(int, "4041523012012" + "0415230512012")),
                tuple(map(int, "230123031" + "323031")),
            ]
    assert len(hub) == 1944 and leaves == 7776
    assert sum(histogram.values()) == 17496
    assert sum(products.values()) == 5832 and products[4] == 27 and max(products) == 4
    assert not any(net.values())
    for s in (X, Y):
        p, q = [t for k, t in CHANGE if k == s]
        for n in PROGRAMS:
            assert hub[s, p, n] == hub[s, q, n]
            assert hub[s, n, p] == hub[s, n, q]
    assert sum(weight * bits[k] for k, weight in CHANGE.items()) == -1
    assert first == Counter(
        {(0, 0): 798, (0, 1): 852, (0, 2): 294, (1, 0): -6, (1, 1): 6}
    )
    print("1944 round pairs, 17496 hub issues, 7776 leaf issues")
    print("All nine hub returns invariant, first question at 7 shifts mass by t")
    print("27 pairs of a leaf and program window force a gap-ratio product above four")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
