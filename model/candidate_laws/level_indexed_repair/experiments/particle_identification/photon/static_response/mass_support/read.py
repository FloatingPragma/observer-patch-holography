"""Extract static modal gains from bilateral books and test positive spectral support."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parent / "read.py"))


def apply(matrix, vector):
    return tuple(sum(a * b for a, b in zip(row, vector, strict=True)) for row in matrix)


def gain(matrix, vector):
    image = apply(matrix, vector)
    value = F(
        sum(c * u for c, u in zip(vector, image, strict=True)),
        sum(c * c for c in vector),
    )
    assert image == tuple(value * c for c in vector)
    return value


def operator(paths, mount, n):
    # Each source independently commissions the working contacts and loss.
    measured = []
    for s in range(n):
        traffic = Counter(
            (u, v) for path in paths[f"{mount}/{s}"] for u, v in zip(path, path[1:])
        )
        rows = []
        loss = []
        for i in range(n):
            bonds = {v for (u, v), count in traffic.items() if count and u == i}
            (rim,) = bonds - set(range(n))
            inside = bonds - {rim}
            assert inside == {(i - 1) % n, (i + 1) % n}
            assert all(traffic[i, j] == traffic[i, rim] for j in inside)
            outward = traffic[i, rim]
            loss.append(F(outward - traffic[rim, i], outward))
            rows.append(
                tuple(
                    (len(inside) + loss[-1] if j == i else -int(j in inside))
                    for j in range(n)
                )
            )
        measured.append((tuple(rows), tuple(loss)))
    assert all(m == measured[0] for m in measured)
    return measured[0]


def cosine_sources(n):
    assert n == 6
    # Exact cos(2πj/6), via the cosine addition recurrence at π/3.
    cosine = [F(1), F(1, 2)]
    while len(cosine) < n:
        cosine.append(2 * cosine[1] * cosine[-1] - cosine[-2])
    for k in range(n // 2 + 1):
        yield tuple(cosine[k * j % n] for j in range(n))


def modal_reading(archive):
    paths, responses, _ = ORIGINAL["read_archive"](archive)
    tables = {}
    for mount, G in responses.items():
        n = len(G)
        A, loss = operator(paths, mount, n)
        columns = tuple(zip(*G))
        for j, column in enumerate(columns):
            assert apply(A, column) == tuple(int(j == i) for i in range(n))
        assert min(loss) > 0
        if len(set(loss)) > 1:
            # The measured matrix itself verifies the held nonuniform response.
            assert len(set(loss)) == 2 and any(
                A[i][j] for i in range(n) for j in range(i)
            )
            tables[mount] = (loss, None)
            continue
        gains = []
        for c in cosine_sources(n):
            x, g = gain(A, c), gain(G, c)
            # Includes the other vector in each two-dimensional Fourier eigenspace.
            shifted = (*c[1:], c[0])
            assert (gain(A, shifted), gain(G, shifted)) == (x, g)
            gains.append((x, g))
        assert len(set(x for x, _ in gains)) == 4
        for (x, g), (y, h) in combinations(gains, 2):
            assert 0 < x < y and g > 0 and y * h / (x * g) - 1 == 0
        tables[mount] = (loss, gains)
    return tables


def bound(x, y, D, s):
    assert 0 < x < y and s > 0 and D >= 0
    return min(F(1), D * x * (y + s) / ((y - x) * s))


def controls(table):
    gains = table["near"][1]
    (x, g), (y, h) = gains[0], gains[-1]
    s = F(2)
    # A common, equally weighted two-pole mixture; calibrate once at the first mode.
    coeff = g / (1 / x + 1 / (x + s))
    spectrum = ((F(0), coeff), (s, coeff))

    def transfer(z):
        return sum(w / (z + t) for t, w in spectrum)

    def discrepancy(lo, hi):
        return hi * transfer(hi) / (lo * transfer(lo)) - 1

    assert transfer(x) == g and y * transfer(y) > y * h
    assert coeff == F(3, 4) and y * transfer(y) == F(9, 7)
    for (lo, _), (hi, _) in combinations(gains, 2):
        nu_mass = (coeff / (lo + s)) / transfer(lo)
        assert nu_mass == bound(lo, hi, discrepancy(lo, hi), s)
    assert bound(x, y, discrepancy(x, y), s) == F(1, 4)
    eps = F(1, 100)
    assert bound(x, y, (1 + eps) / (1 - eps) - 1, s) == F(7, 396)
    for _, rows in table.values():
        for z, observed in rows or ():
            # A purely massive contribution fits each mode by changing its residue.
            residue = (z + s) / z
            assert residue / (z + s) == observed

            # Distinct dynamics with the same DC, distinguishable at Laplace frequency 1.
            def diffusive(freq):
                return 1 / (z + freq)

            def wave(freq):
                return 1 / (z + freq + freq * freq)

            assert diffusive(0) == wave(0) == observed
            assert diffusive(1) > wave(1)
    print(
        f"Two-pole control: yG(y)={y * transfer(y)}; reference-response mass fraction at t=2 is 1/4."
    )


def main():
    measured = modal_reading("books.json.gz")
    assert measured == modal_reading("small.json.gz")
    for mount, (loss, rows) in measured.items():
        if rows:
            print(
                mount,
                "loss",
                loss[0],
                "measured (x,G):",
                ", ".join(f"({x},{g})" for x, g in rows),
            )
        else:
            print(
                mount,
                "measured unequal losses",
                tuple(map(str, loss)),
                "and exact A G = I.",
            )
    controls(measured)


if __name__ == "__main__":
    assert __debug__
    main()
