"""Check the complete Level 0 settlement and six issue responses per bank."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
RIM = range(32, 38)
N = 32768
PAIRS = list(combinations(RIM, 2))


def unpack(word):
    x = int.from_bytes(word, "little")
    doors = []
    for _ in range(38):
        x, d = divmod(x, 3)
        doors.append(d)
    assert x == 0
    return doors


def load():
    data = decompress((HERE / "books.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "9ef2265903ff4988b0988605b79af1b73e955cbce1e49f34943d038dd0c7666e"
    )
    assert len(data) == 114 + N * 96
    near = [tuple(data[i : i + 3]) for i in range(0, 114, 3)]
    assert [
        (i, d) for i, row in enumerate(near) for d, v in enumerate(row) if v == 40
    ] == [(i, 1) for i in RIM]
    assert all(
        len(set(row)) == 3 and all(v == 40 or i in near[v] for v in row)
        for i, row in enumerate(near)
    )
    return near, data[114:]


def rows(data):
    for i in range(0, len(data), 96):
        row = data[i : i + 96]
        yield (
            unpack(row[:8]),
            (unpack(row[8:16]), row[16:52]),
            (unpack(row[52:60]), row[60:96]),
        )


def scores(data):
    freq = [[0] * 6 for _ in range(2)]
    pair = [[0] * 15 for _ in range(2)]
    count = [[0] * 36 for _ in range(2)]
    for _, *banks in rows(data):
        for b, (last, reads) in enumerate(banks):
            for v in RIM:
                freq[b][v - 32] += last[v] == 1
            for j, (u, v) in enumerate(PAIRS):
                pair[b][j] += last[u] == last[v] == 1
            for j, z in enumerate(reads):
                count[b][j] += z
    result = {}
    for b in (0, 1):
        for j, (u, v) in enumerate(PAIRS):
            a, d = freq[b][u - 32], freq[b][v - 32]
            x, y = (count[b][6 * (p - 32) + q - 32] for p, q in ((u, v), (v, u)))
            joint = pair[b][j]
            cov = F(joint * N - a * d, N * N)
            pred = -F(x * y, 9 * N * N)
            result[b, u, v] = (a, d, joint, x, y, cov, pred)
    return result


def inverse(near):
    """Laplacian and exact inverse, eliminating along the positive diagonal."""
    a = [
        [F(3 * int(i == j) - int(j in row)) for j in range(38)]
        + [F(int(i == j)) for j in range(38)]
        for i, row in enumerate(near)
    ]
    det = 1
    for j, r in enumerate(a):
        det *= r[j]
        div = r[j]
        r[:] = [x / div for x in r]
        for k, v in enumerate(a):
            if k != j and v[j]:
                z = v[j]
                v[:] = [x - z * y for x, y in zip(v, r, strict=True)]
    assert det == 92876046336000
    return [r[38:] for r in a]


def rooted(near, last):
    reached = {40}
    for i in range(38):
        path = set()
        while i not in reached:
            assert i not in path
            path.add(i)
            i = near[i][last[i]]
        reached.update(path)


def trial(near, last, u):
    hand = last[:]
    payments = [0] * 38
    while u != 40:
        payments[u] += 1
        hand[u] = (hand[u] + 1) % 3
        u = near[u][hand[u]]
    return payments, hand


def opened(near, first, last, inv):
    """Check the complete odometer at settlement via the partial last turns."""
    need = [3] * 41
    for i, d in enumerate(first):
        r = (last[i] + 1 - d) % 3
        need[i] -= r
        for k in range(r):
            need[near[i][(d + k) % 3]] += 1
    for v in inv:
        count = sum(x * y for x, y in zip(v, need))
        assert count >= 6480 and count % 6480 == 0


def verify(near, data):
    green = inverse(near)
    den = 6480
    assert all((x * den).denominator == 1 for row in green for x in row)
    inv = [[int(den * x) for x in row] for row in green]
    assert all(green[i][i] == F(893, 1620) for i in RIM)
    for first, cold, control in rows(data):
        opened(near, first, cold[0], inv)
        for last, reads in (cold, control):
            rooted(near, last)
            for j, v in enumerate(RIM):
                counts, _ = trial(near, last, v)
                assert bytes(counts[32:]) == reads[6 * j : 6 * j + 6]
    return green


def main():
    near, data = load()
    green = verify(near, data)
    out = scores(data)
    print(
        "sample u v count_u count_v joint u_to_v v_to_u covariance prediction uniform_covariance"
    )
    for (b, u, v), row in out.items():
        a, d, joint, x, y, cov, pred = row
        truth = -(green[u][v] ** 2)
        assert pred < 0
        if not b:
            assert cov > pred
        else:
            assert cov < 0
        print(
            ("cold", "walk")[b],
            u,
            v,
            a,
            d,
            joint,
            x,
            y,
            *(f"{float(z):.7f}" for z in (cov, pred, truth)),
        )
    assert sum(out[0, u, v][-2] > 0 for u, v in PAIRS) == 9
    assert out[0, 32, 33][:5] == (24256, 24276, 18204, 9033, 9364)
    assert out[0, 32, 34][:5] == (24256, 24335, 18046, 7207, 8808)
    assert out[0, 32, 35][:5] == (24256, 24337, 17742, 8667, 20913)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
