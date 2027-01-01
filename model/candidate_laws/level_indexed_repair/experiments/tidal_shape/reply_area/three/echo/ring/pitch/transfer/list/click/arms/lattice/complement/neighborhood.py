"""All deterministic local readings of last payments on the complete six-worker panel."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forest.py"))
N = 320
ALL = (1 << N) - 1


def panel():
    expected = F["forecast"]()
    stops = F["D"]["records"]()
    for m, priority in product((59, 83), (False, True)):
        readings = F["read"](m, priority, stops)
        assert readings == expected
    return sorted(readings)


def masks(rows, width):
    # Read each width-letter word at all six positions. One bit per stopped copy.
    names = sorted(set(s[:width] for s in rows))
    blocks = [
        tuple(
            sum(1 << j for j, s in enumerate(rows) if (s + s)[i : i + width] == word)
            for i in range(6)
        )
        for word in names
    ]
    assert all(sum(column) == ALL for column in zip(*blocks, strict=True))
    return names, blocks


def cells(bits):
    # Position nearest the center is the low bit of the half-word index.
    if not bits:
        return [ALL]
    return [row & b for row in cells(bits[1:]) for b in (ALL ^ bits[0], bits[0])]


def reflected(bits, n):
    k = n // 2
    left, right = cells(bits[:k][::-1]), cells(bits[n - k : n])
    for center in (ALL ^ bits[k], bits[k]) if n % 2 else (ALL,):
        yield [[(x & y & center).bit_count() for y in right] for x in left]


def positive(a):
    # Symmetry and exact Schur complements, retaining zero pivots.
    if any(tuple(row) != col for row, col in zip(a, zip(*a))):
        return False
    while a:
        h = a[0]
        if h[0] < 0:
            return False
        if h[0] == 0:
            if any(h):
                return False
            a = [row[1:] for row in a[1:]]
        else:
            a = [
                [h[0] * x - row[0] * v for x, v in zip(row[1:], h[1:])] for row in a[1:]
            ]
    return True


def scan(rows, width):
    names, blocks = masks(rows, width)
    total = 1 << (len(names) - 1)
    passed = [total - 1, 0, 0, 0, 0, 0]
    x = (0,) * 6
    last = []
    for i in range(1, total):
        # Gray order visits every nonempty subset excluding the last word.
        j = (i & -i).bit_length() - 1
        x = tuple(a ^ b for a, b in zip(x, blocks[j]))
        p = x[0].bit_count()
        c = [N * (x[0] & y).bit_count() - p * p for y in x[:4]]
        if min(c) < 0 or c[0] * c[2] < c[1] ** 2 or c[1] * c[3] < c[2] ** 2:
            continue
        passed[1] += 1
        for n in range(3, 7):
            if not all(positive(a) for a in reflected(x, n)):
                break
            passed[n - 1] += 1
        if (width, n) in ((2, 3), (3, 6)):
            mask = i ^ (i >> 1)
            words = {w for k, w in enumerate(names) if mask >> k & 1}
            assert all(
                tuple((b >> t) & 1 for b in x)
                == tuple(int((s + s)[j : j + width] in words) for j in range(6))
                for t, s in enumerate(rows)
            )
            last.append((mask, p, c, tuple(reflected(x, n))))
    return passed, sorted(last)


def main():
    rows = panel()
    assert len(rows) == N and all(s[1:] + s[0] in rows for s in rows)
    pairs, early = scan(rows, 2)
    assert pairs == [127, 2, 0, 0, 0, 0]
    assert [u[0] for u in early] == [14, 100]
    for _, p, c, m in early:
        assert p == 110 and c == [23100, 2940, 380, 60]
        assert m[1] == [[32, 31], [31, 16]]
    triples, late = scan(rows, 3)
    assert triples == [1048575, 35291, 7087, 199, 2, 0]
    assert [u[0] for u in late] == [224861, 561455]
    for _, p, c, m in late:
        assert c == [24700, 3900, 1020, 380]
        (a,) = m
        i, j = (1, 4) if p == 190 else (6, 3)
        assert (a[i][i], a[i][j], a[j][i], a[j][j]) == (3, 5, 5, 3)
    print("Two workers", pairs)
    print("Three workers", triples)
    print(
        "Read one on", [w for i, w in enumerate(masks(rows, 3)[0]) if (224861 >> i) & 1]
    )
    return pairs, triples, early[0][-1][1], late[0][-1][0]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
