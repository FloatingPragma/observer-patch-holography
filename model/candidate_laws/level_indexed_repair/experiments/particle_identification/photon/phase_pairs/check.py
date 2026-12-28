"""Resolve each physical shutter comparison, then test the two-component bound."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from angular_aperture.read import decode  # noqa: E402


def read():
    source = HERE.parent / "three_apertures" / "books.json.gz"
    data = json.loads(gzip.decompress(source.read_bytes()))
    assert data["mouths"] == [2011, 2030, 2019]
    assert (data["source"], data["terminal"], data["last"], data["clock"]) == (
        1940,
        160,
        417,
        167,
    )

    def hit(key):
        send, receive = decode(data["books"][key], data["rosters"])
        assert receive[160] in ([167], [417, 167]) and send[167] == [160]
        return len(receive[160]) - 1

    assert not any(hit(f"dark/{m}") for m in range(8))
    labels = list(product(range(6), (1, -1)))
    rows = [[hit(f"{s}/{d}/{m}") for m in range(8)] for s, d in labels]
    assert sum(hit(f"{s}/{d}/released") for s, d in labels) == 4
    columns = [[line[1 << i] for line in rows] for i in range(3)]
    for i, c in enumerate(columns):
        assert [s for s, a in zip(labels, c) if a] == [(i + 2, -1)]
    # Each individual setting, including the 9 dark rows of the truth table.
    for line in rows:
        assert all(
            line[m] == sum(line[1 << i] for i in range(3) if m & (1 << i))
            for m in range(8)
        )
    # A fixed intensity pattern may have a different weight at each setting.
    # Its nonzero support must fit every setting where that weight is positive.
    allowed = []
    for mask in range(1, 8):
        count = sum(
            all(not (mask & 1 << i) or c[k] for i, c in enumerate(columns))
            for k in range(12)
        )
        if count:
            allowed.append((mask, count))
    assert allowed == [(1, 1), (2, 1), (4, 1)]
    return columns


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def determinant(m):
    return sum(
        m[0][i]
        * (
            m[1][(i + 1) % 3] * m[2][(i + 2) % 3]
            - m[2][(i + 1) % 3] * m[1][(i + 2) % 3]
        )
        for i in range(3)
    )


def contrast(columns):
    r = [[dot(a, b) for b in columns] for a in columns]
    assert r == [[int(i == j) for i in range(3)] for j in range(3)]
    q = F(1, len(columns[0]))
    assert q == F(1, 12)
    # In real coordinates (Re a, Im a, Re b, Im b), use rational pure
    # states with the same real overlaps. Both quadratures can be nonzero.
    pairs = [(1, 2), (2, 0), (0, 1)]

    def j(v):
        x, y, z, w = v
        return (-y, x, -w, z)

    for a, b, c in [(1, 0, 0), (F(1, 3), F(2, 3), F(2, 3))]:
        frame = [(1, 0, 0, 0), (0, a, b, c), (0, 0, 1, 0)]
        # Use an orthogonal reflection for the non-axis example.
        if b:
            v = (0, 1 - a, -b, -c)
            frame[2] = tuple(
                int(k == 2) - 2 * t * v[2] / dot(v, v) for k, t in enumerate(v)
            )
        assert [[dot(u, v) for v in frame] for u in frame] == r
        h = [dot(j(frame[u]), frame[v]) for u, v in pairs]
        assert dot(h, h) == 1 and max(x * x for x in h) >= F(1, 3)
        for (u, v), value in zip(pairs, h, strict=True):
            rates = []
            for sign in (-1, 1):
                out = tuple(
                    x + sign * y for x, y in zip(frame[u], j(frame[v]), strict=True)
                )
                rates.append(q * dot(out, out))
            assert rates[0] - rates[1] == 4 * q * value
    # Exact determinant identity on rational symmetric perturbations:
    # det(R+iK) = det R - h' R h, h=(K12,K20,K01).
    for x, y, z in product([F(-1, 10), F(0), F(1, 10)], repeat=3):
        g = [[1, x, y], [x, 1, z], [y, z, 1]]
        assert determinant(g) == 1 - x * x - y * y - z * z + 2 * x * y * z
        assert determinant(g) >= F(121, 125)
        for h in product((-1, 0, 1), repeat=3):
            e, f, g12 = h
            k = [[0, g12, -f], [-g12, 0, e], [f, -e, 0]]
            square = dot(h, [dot(row, h) for row in g])
            for t in (0, 1, -1, 2):
                combined = [[g[i][j] + t * k[i][j] for j in range(3)] for i in range(3)]
                assert determinant(combined) == determinant(g) + t * t * square
    assert (4 * q) ** 2 / 3 == F(1, 27)
    print(
        "96 route-specific observations. Disjoint singles, rank 3 after route resolution."
    )
    print(
        "Two fixed complex components predict a quarter-turn pair gap squared >= 1/27."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    contrast(read())
