"""Any informative fixed report of a binary source. Compare the two zero-flux tags."""

import json
from itertools import product
from math import comb
from pathlib import Path

from flint import arb, arb_mat, ctx

from . import fixed_shapes as fixed

OUT = Path(__file__).with_suffix(".json")
BRACKETS = {
    4: ["-1.41", "-.931", ".214", ".27", ".374", ".484"],
    5: ["-.83", "-.598", "-.255", "-.165", ".68", "1.025"],
}
GRID = list(product(range(5), range(4)))


def basis(x, y):
    return [
        comb(4, i) * x**i * (1 - x) ** (4 - i) * comb(3, j) * y**j * (1 - y) ** (3 - j)
        for i, j in GRID
    ]


def coefficients(u, b, edge, mu, t):
    """Numerator and denominator of the normalized response on either two-point law."""
    q, e = 6 - b, 6 * b
    lo, hi = -arb(1) / 6, arb(1) / b
    m = lo + (hi - lo) * mu
    y, z = (lo, m + t * (hi - m)) if edge == 0 else (hi, m + t * (lo - m))
    v = t * (m - lo) * (hi - m)
    T = 3 + q * m - e * (m * m + 2 * v)
    w = y + z - m
    xyz = (1 + w * u) * (1 + y * u) * (1 + z * u)
    n = (e * m - 3 * u) * xyz + (u * u - q * u - e) * (
        m + 2 * y * z * u + w * y * z * u * u
    )
    return n.tolist() + (xyz * T).tolist()


def enclosure(u, b, n):
    # Bernstein interpolation is exact in degree (4,3). Subdivide both parameters.
    samples = [(arb(i) / 4, arb(j) / 3) for i, j in GRID]
    inv = arb_mat([basis(x, y) for x, y in samples]).inv()
    limits = [None] * 9
    for edge in range(2):
        for k, r in product(range(n), repeat=2):
            table = inv * arb_mat(
                [coefficients(u, b, edge, (x + k) / n, (y + r) / n) for x, y in samples]
            )
            for i, j in product(range(20), range(9)):
                assert table[i, 9 + j] > 0
                a = table[i, j] / table[i, 9 + j]
                limits[j] = a if limits[j] is None else limits[j].union(a)
    return limits


def bracket(panel, b, brackets, n):
    u, features = panel
    q, e = 6 - b, 6 * b
    # Uniform negative upper bound on the bracket in the third derivative.
    U, M = arb(6) / 5, arb(1) / min(6, b)
    assert all(abs(x) < U for x in u)
    C = abs(q) + e * M + arb(25) / 4
    assert U * (C + 2 * abs(q)) + 6 * U**2 + M * U * (C * U + 2 * U**2 + e) < 3 * e
    limits = enclosure(u, b, n)
    assert all(abs(x) < 2 for x in limits)
    d = [(1 / (1 - v / 6)).union(1 / (1 + v / b)) for v in u]
    for j, target in enumerate(brackets):
        s = (-1) ** j
        w = arb_mat(
            9,
            1,
            [
                ((s * (val - arb(target))).lower() * mass).lower()
                for val, mass in zip(limits, d, strict=True)
            ],
        )
        m = arb_mat(3, 3, (features * w).entries())
        order = range(j // 2, 3) if s > 0 else range(0, j // 2 + 1)
        for k in range(1, len(order) + 1):
            block = arb_mat([[m[a, c] for c in order[:k]] for a in order[:k]])
            assert block.det() > 0


def report():
    data = fixed.mg.source.read()
    assert data["frequency_cut"] == 12 and data["site_order"] == "ABCDEFGHI"
    assert list(map(float, data["source_rates"])) == [1 / 4, 5 / 12]
    eps, gain = "2e-10", "1e-8"
    cases = []
    with ctx.workprec(128):
        for tag, gap in [(4, [".058", ".191"]), (5, [".211", ".441"])]:
            (entry,) = [
                x for x in data["panels"] if x["tag"] == tag and x["initial_GH"] == 0
            ]
            panel = fixed.measured(data, entry, eps, gain)
            for b in (3, 12):
                bracket(panel, b, BRACKETS[tag], 4)
            x, X, y, Y, z, Z = map(arb, BRACKETS[tag])
            assert x < X < y < Y < z < Z
            lo = (y - X) / (Z - X)
            hi = (Y - x) / (z - x)
            assert lo > arb(gap[0]) and 1 - hi > arb(gap[0])
            assert hi < arb(gap[1]) or 1 - lo < arb(gap[1])
            cases.append(
                dict(tag=tag, normalized_root_brackets=BRACKETS[tag], gap_ratio=gap)
            )
    return dict(
        scope="All informative fixed reports of initial parity or of the binary preparation lottery.",
        source=fixed.mg.source.source_metric.OUT.name,
        manifest_sha256=data["manifest_sha256"],
        terminal_cut=12,
        initial_GH=0,
        probability_abs_error=eps,
        gain_abs_error=gain,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
