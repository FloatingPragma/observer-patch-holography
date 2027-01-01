"""Report registers for all 38 workers, from a triangular list of legal grants."""

from gzip import decompress
from hashlib import sha256
import json
from itertools import product
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reports.py"))
SITES = (0, 1, 2, 3, 5, 7, 14, 16, 26, 36)
SIZES = (162, 6, 240, 12, 240, 120, 48, 2, 6, 2)
ORIGINAL = (16, 0, 26, 36, 14)
D = 6480


def combine(a, b):
    if b == 0:
        return 1, 0
    x, y = combine(b, a % b)
    return y, x - (a // b) * y


def check(near, h, m):
    assert all(
        (3 * h[i] - sum(h[v] for v in row if v != 40)) % m == 0
        for i, row in enumerate(near)
    )


def readers(near):
    # Start from exact potentials, then check every resulting certificate
    # directly against the ordinary doors. All quantities here are integers.
    source = [[int(t * D) % D for t in row] for row in R["inverse"](near)]
    output = []
    for i, (station, size) in enumerate(zip(SITES, SIZES, strict=True)):
        h = [D * int(v == station) for v in range(38)]
        for q in source:
            if h[station] == 1:
                break
            x, y = combine(h[station], q[station])
            h = [x * a + y * b for a, b in zip(h, q, strict=True)]
        h = [a % D for a in h]
        check(near, h, D)
        assert h[station] == D // size
        assert all(h[v] == 0 for v in SITES[:i])
        output.append(h)
        for q in source:
            c, r = divmod(q[station], h[station])
            assert r == 0
            q[:] = [(b - c * a) % D for a, b in zip(h, q, strict=True)]
    assert prod(SIZES) == 92876046336000
    return output


def parity(near, sites):
    # Binary functions whose differences sum to zero at each worker.
    rows = [
        (1 << i) ^ sum(1 << v for v in links if v != 40) for i, links in enumerate(near)
    ]
    rows.extend(1 << s for s in sites)
    pivots = []
    for i in range(38):
        k = len(pivots)
        pos = next((j for j in range(k, len(rows)) if (rows[j] >> i) & 1), None)
        if pos is None:
            continue
        pivots.append(i)
        rows[k], rows[pos] = rows[pos], rows[k]
        for j in range(len(rows)):
            if j != k and (rows[j] >> i) & 1:
                rows[j] ^= rows[k]
    free = [i for i in range(38) if i not in pivots]
    for bits in product((0, 1), repeat=len(free)):
        h = [0] * 38
        for i, b in zip(free, bits, strict=True):
            h[i] = b
        for j, i in enumerate(pivots):
            h[i] = sum(h[v] for v in free if rows[j] >> v & 1) % 2
        check(near, h, 2)
        assert all(h[v] == 0 for v in sites)
        yield h


def local(near, h, m):
    # At worker i, reading for last door 2 is zero. Advancing to door
    # d adds h_i - h_payee(d), telescoping over matched payments.
    a = h + [0, 0, 0]
    return [
        ((a[i] - a[u]) % m, (a[w] - a[i]) % m, 0) for i, (u, _, w) in enumerate(near)
    ]


def read(table, last, m):
    return sum(r[d] for r, d in zip(table, last, strict=True)) % m


def translate(h, target):
    weights = []
    for j in reversed(range(len(SITES))):
        value = target[j] - sum(
            h[j][SITES[k]] * weights[k - j - 1] for k in range(j + 1, len(SITES))
        )
        x, r = divmod(value % D, h[j][SITES[j]])
        assert not r and 0 <= x < SIZES[j]
        weights.insert(0, x)
    return weights


P = [prod(SIZES[:i]) for i in range(len(SIZES) + 1)]


def buyer(t):
    assert 1 <= t < P[-1]
    return SITES[max(j for j, x in enumerate(P[:-1]) if t % x == 0)]


def amounts(t):
    assert 0 <= t < P[-1]
    return [t // p - t // q for p, q in zip(P[:-1], P[1:], strict=True)]


def advance(h, counts):
    return [
        sum(row[i] * v for i, v in zip(SITES, counts, strict=True)) % D for row in h
    ]


def skip(h, t):
    target = advance(h, amounts(t))
    counts = translate(h, target)
    assert advance(h, counts) == target
    return counts


def decode(h, delta):
    t = 0
    for j in reversed(range(len(SITES))):
        # Higher digits already determined, lower sites do not move row j.
        remaining = (delta[j] - advance(h, amounts(t))[j]) % D
        digit, rem = divmod(remaining, h[j][SITES[j]])
        assert rem == 0 and digit < SIZES[j]
        t += digit * P[j]
    assert advance(h, amounts(t)) == delta
    return t


def compare(tables, a, b):
    return [(read(r, b, D) - read(r, a, D)) % D for r in tables]


def witness(near):
    assert sum(1 for _ in parity(near, ())) == 1024
    assert sum(1 for _ in parity(near, SITES)) == 1
    active = [v for v in parity(near, ORIGINAL) if any(v)]
    assert len(active) == 31
    length, h = min((sum(any(row) for row in local(near, v, 2)), v) for v in active)
    assert length == 19 and [i for i, b in enumerate(h) if b] == [
        1,
        2,
        6,
        9,
        12,
        15,
        20,
        22,
        33,
        35,
    ]
    return h


def step(near, last, counts):
    for source, n in zip(SITES, counts, strict=True):
        for _ in range(n):
            _, last = R["trial"](near, last, source)
    return last


def measured(near, data, h, tables, bit, flag):
    tape = decompress((HERE / "schedule.json.gz").read_bytes())
    assert (
        sha256(tape).hexdigest()
        == "78b8c6eb286ffa7b0d2b7a699641e10d4655fd095a76a77b8265eeadb54b2a31"
    )
    for expected, (k, book, tests) in zip((0, 1, 32767), json.loads(tape), strict=True):
        assert expected == k
        initial = R["unpack"](data[96 * k + 8 : 96 * k + 16])
        assert len(set(book)) == len(book) == 974
        current = initial
        for t, raw in enumerate(book):
            if t:
                _, current = R["trial"](near, current, buyer(t))
            assert list(bytes.fromhex(raw)) == current
            assert decode(h, compare(tables, initial, current)) == t
            change = read(bit, initial, 2) ^ read(bit, current, 2)
            assert (
                change
                == sum(x * flag[v] for x, v in zip(amounts(t), SITES, strict=True)) % 2
            )
        assert [t for t, _, _ in tests] == P[1:-1] + [P[-1] - 1]
        for t, x, y in tests:
            before = step(near, initial, skip(h, t - 1))
            _, after = R["trial"](near, before, buyer(t))
            assert bytes(before).hex() == x and bytes(after).hex() == y
            assert after == step(near, initial, skip(h, t))
            assert decode(h, compare(tables, initial, after)) == t
    print("Three trains of 973 grants. Thirty comparisons with the bounded route.")


def main():
    near, data = R["load"]()
    h = readers(near)
    tables = [local(near, q, D) for q in h]
    flag = witness(near)
    bit = local(near, flag, 2)
    assert all(flag[u] == 0 for u in ORIGINAL)
    assert sum(SIZES) - len(SIZES) == 828
    for q, table in zip(h + [flag], tables + [bit], strict=True):
        for i, line in enumerate(near):
            for d, v in enumerate(line):
                m = 2 if q == flag else D
                assert (
                    table[i][d] - table[i][d - 1] - q[i] + (0 if v == 40 else q[v])
                ) % m == 0
    assert sum(flag) == 10 and prod(3 - 2 * sum(t) for t in bit) == 3**19
    odd = 0
    for first, (last, _), _ in R["rows"](data):
        value = read(bit, last, 2)
        assert value == read(bit, [(x - 1) % 3 for x in first], 2)
        odd += value
    assert odd == 16512
    print("Changed by no stock-four release. Odd on", odd, "of 32768 starts.")
    measured(near, data, h, tables, bit, flag)
    tested = 0
    for k, (_, (cold, _), (control, _)) in enumerate(R["rows"](data)):
        if k % 128:
            continue
        gap = compare(tables, cold, control)
        t = decode(h, gap)
        assert step(near, cold, skip(h, t)) == control
        assert step(near, control, translate(h, [(-z) % D for z in gap])) == cold
        for i in (*ORIGINAL, 1):
            _, after = R["trial"](near, cold, i)
            assert read(bit, cold, 2) ^ read(bit, after, 2) == flag[i]
        tested += 1
    print(
        tested,
        "pairs of recorded patterns reached in both directions by bounded purchases",
    )
    print("Periods", P)
    print("Reader increments", [q[i] for q, i in zip(h, SITES, strict=True)])
    print("Invariant reports", [(i, t) for i, t in enumerate(bit) if any(t)])
    assert tested == 256


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
