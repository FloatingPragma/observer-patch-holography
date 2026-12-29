"""Reconstruct the measured ruler, grounded Green response and four-point geometry."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import acos, degrees, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def invert_columns(sites, near, ends):
    # Exact symmetric positive-definite grounded three-door Laplacian.
    a = [
        [Q(3 * int(u == v) - int(v in near[u])) for v in sites]
        + [Q(u == e) for e in ends]
        for u in sites
    ]
    n = len(sites)
    for j in range(n):
        pivot = a[j][j]
        assert pivot > 0
        a[j] = [x / pivot for x in a[j]]
        for i in range(n):
            if i != j and a[i][j]:
                mult = a[i][j]
                a[i] = [y - mult * x for y, x in zip(a[i], a[j], strict=True)]
    g = {e: {u: a[j][n + k] for j, u in enumerate(sites)} for k, e in enumerate(ends)}
    for e, column in g.items():
        for u in sites:
            assert 3 * column[u] - sum(column.get(v, 0) for v in near[u]) == int(u == e)
    return g


def geometry(h, e):
    def squared(a, b):
        return h[a, a] + h[b, b] - h[a, b] - h[b, a]

    # Verify that the six measured squared distances admit Euclidean chords.
    a, b, c, d = e
    other = (b, c, d)
    mat = [
        [(squared(a, u) + squared(a, v) - squared(u, v)) / 2 for v in other]
        for u in other
    ]
    for i in range(3):
        assert mat[i][i] > 0
        for k in range(i + 1, 3):
            f = mat[k][i] / mat[i][i]
            for j in range(i + 1, 3):
                mat[k][j] -= f * mat[i][j]
    incoming, outgoing = squared(a, b), squared(c, d)
    dot = (squared(a, d) + squared(b, c) - squared(a, c) - squared(b, d)) / 2
    cosine = float(dot) / sqrt(incoming * outgoing)
    assert dot * dot < incoming * outgoing
    return incoming, outgoing, dot, degrees(acos(cosine)), sqrt(2 * (1 - cosine))


def responses(row):
    near = {int(u): v for u, v in row["near"].items()}
    prior = {int(u): v for u, v in row["priority"].items()}
    stock = {int(u): x for u, x in row["stock"].items()}
    hand = {int(u): x for u, x in row["hand"].items()}
    sites = sorted(near)
    ends = row["ends"]
    dose = row["dose"]
    assert (
        set(prior)
        == set(stock)
        == set(sites) | {v for sides in near.values() for v in sides}
    )
    assert all(u in near[v] for u, sides in near.items() for v in sides if v in near)
    assert (
        dose == 384
        and len(set(ends)) == len(ends)
        and len(ends) >= 4
        and set(ends) <= set(sites)
    )

    def decode(raw, fund, commission=False):
        paid = Counter()
        received = Counter()
        debits = Counter()
        final = stock.copy()
        for u, count in fund.items():
            final[u] += count
        for site, text in raw.items():
            u = int(site)
            balance = stock[u] + fund.get(u, 0)
            for word in bytes.fromhex(text):
                k = word % 8
                if k < 3:
                    assert u in near and k == (hand[u] + debits[u]) % 3 and balance >= 2
                    v = near[u][k]
                    paid[u, v] += 1
                    debits[u] += 1
                    final[u] -= 1
                    final[v] += 1
                    balance -= 1
                else:
                    assert 3 <= k < 6
                    v = prior[u][k - 3]
                    received[v, u] += 1
                    balance += 1
        assert paid == received
        assert all(final[u] >= 0 for u in stock)
        if commission:
            assert all(paid[u, v] == 1 for u, sides in near.items() for v in sides)
        else:
            assert all(final[u] <= 1 for u in sites)
        return paid, debits, final

    decode(row["commissioning"], {u: 4 for u in sites}, True)
    g = invert_columns(sites, near, ends)
    blank, bd, bf = decode(row["rows"]["None"], {})
    measured = {}
    green = {}
    for s in ends:
        paid, dd, ff = decode(row["rows"][str(s)], {s: dose})
        # Ground all exterior receivers. Reconstruct the finite-dose correction
        # from final holdings and the actual incomplete three-door turns.
        residual = {u: -3 * (ff[u] - bf[u]) for u in sites}
        for u in sites:
            for v in near[u]:
                if v in near:
                    residual[v] += 3 * (paid[u, v] - blank[u, v]) - (dd[u] - bd[u])
        for e in ends:
            green[e, s] = g[e][s]
            measured[e, s] = Q(dd[e] - bd[e], 3 * dose)
            assert measured[e, s] == green[e, s] + sum(
                g[e][u] * residual[u] for u in sites
            ) / (3 * dose)
    return measured, green


def score(row):
    return tuple(geometry(h, row["ends"]) for h in responses(row))


def main():
    archive = load(HERE / "books.json.gz")
    parent = load(HERE.parent / "books.json.gz")
    assert set(archive) == {f"{port}/{w}" for port in (0, 2, 4) for w in (0, 1)}
    for key, row in sorted(archive.items()):
        assert row["key"] in parent["trials"]
        port, wide = map(int, key.split("/"))
        shot = parent["trials"][row["key"]]
        assert all(str(e) in shot["pages"] for e in row["ends"])
        assert row["ends"][:2] == [1922, 2038]
        for what, (a, b, dot, angle, bound) in zip(
            ("finite", "Green"), score(row), strict=True
        ):
            print(
                f"{port}/{wide} {what}: lengths {sqrt(a):.6f}, {sqrt(b):.6f}; "
                f"angle {angle:.6f} degrees; velocity-change bound {bound:.6f}."
            )
            assert dot <= 0 and dot**2 < a * b / 1_000_000


if __name__ == "__main__":
    assert __debug__
    main()
