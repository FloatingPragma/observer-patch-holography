"""Integer certificates for two 1477 pricing comparisons in PRICE_BOUNDS.md."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SCALE = 10**22
DIGITS = 10**8


def measure(links, body, columns, source):
    """Approximate one Green column, then check its residual entirely in integers."""
    z = [0] * (max(links) + 2)
    rows = [(u, *links[u], SCALE if u == source else 0) for u in sorted(body)]
    # Overrelaxation finds a candidate. Only the residual below certifies it.
    for _ in range(480):
        for u, a, b, c, rhs in rows:
            z[u] += 5 * (z[a] + z[b] + z[c] + rhs - 3 * z[u]) // 8
    error = sum(abs(3 * z[u] - z[a] - z[b] - z[c] - rhs) for u, a, b, c, rhs in rows)
    assert error < 7000
    weights = {key: sum(z[u] for u in reporters) for key, reporters in columns.items()}
    assert min(weights.values()) > error and abs(sum(weights.values()) - SCALE) <= error
    return weights, error


def compare(x, y, expected):
    a, ea = x
    b, eb = y
    lower = {k: Fraction(a[k] - ea, b[k] + eb) for k in a}
    upper = {k: Fraction(a[k] + ea, b[k] - eb) for k in a}
    left, right, low, high, variation = expected
    assert upper[left] < min(lower[k] for k in a if k != left)
    assert lower[right] > max(upper[k] for k in a if k != right)
    for k, prefix in ((left, low), (right, high)):
        assert prefix <= DIGITS * lower[k] <= DIGITS * upper[k] < prefix + 1
    # Ticket counts for compensating additions on Y and Z respectively.
    minus = {k: max(0, b[k] - a[k]) for k in a}
    plus = {k: max(0, a[k] - b[k]) for k in a}
    assert all(a[k] + minus[k] == b[k] + plus[k] for k in a)
    assert max(sum(minus.values()), sum(plus.values())) <= SCALE
    twice = sum(minus.values()) + sum(plus.values())
    assert 2 * SCALE * variation <= DIGITS * (twice - ea - eb)
    assert DIGITS * (twice + ea + eb) < 2 * SCALE * (variation + 1)


def check():
    # The signed transfer and phase census is checked separately in fourth_price.py.
    sink, links, _, inner, arrays, _ = run_path(str(HERE / "acquire_load.py"))[
        "setup"
    ]()
    assert sink == max(links) + 1
    assert all(u in links[v] for u in links for v in links[u] if v != sink)
    rim = {u for u in links if sink in links[u]}
    assert len(rim) == 326 and rim.isdisjoint(inner | arrays[9])
    for exits in (False, True):
        if exits:
            body = set(links)
            # Collection doors at one payer have identical harmonic coefficients.
            columns = {u: [u] * links[u].count(sink) for u in rim}
            assert sum(map(len, columns.values())) == 430
            jobs = (6305, 334, 71927047, 139816401, 10400261)
            donors = (1689, 6303, 45851145, 214876204, 23500891)
        else:
            body = set(links) - rim
            columns = {v: [u for u in links[v] if u in body] for v in rim}
            columns = {v: entries for v, entries in columns.items() if entries}
            assert len(columns) == 322
            jobs = (6305, 334, 69312329, 143507363, 11543353)
            donors = (1689, 6303, 43362385, 229290400, 25303803)
        queue = [1350]
        visited = set(queue)
        for u in queue:
            for v in links[u]:
                if v in body and v not in visited:
                    visited.add(v)
                    queue.append(v)
        assert visited == body
        for u, v, expected in ((1350, 1852, jobs), (1739, 1574, donors)):
            x = measure(links, body, columns, u)
            y = measure(links, body, columns, v)
            compare(x, y, expected)
            print("Exits" if exits else "Internal", u, v, "residuals", x[1], y[1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
