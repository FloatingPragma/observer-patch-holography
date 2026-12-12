"""Independent controls on the released rim responses and the spectral claim."""

from fractions import Fraction as Q
import json

from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint.gain import (
    read,
)


def test_measured_maxima():
    data = read.run()
    assert json.loads(json.dumps(data, default=str)) == json.loads(
        read.TARGET.read_bytes()
    )
    for row, best in zip(
        data["level202"], [Q(12, 13), Q(11, 12), Q(14, 19)], strict=True
    ):
        # Evaluate each actual current by a second, face-grouped quadratic form.
        a = row["measured_weight"]
        b = dict(row["neighbour_weights"])
        sides = row["sides"]
        for z, r in row["arms"]:
            sums = {
                k: sum(v for j, v in zip(sides, z, strict=True) if j == k) for k in b
            }
            assert all(
                9 * (v - y) == sum(z) / a + sums[k] / b[k]
                for k, v, y in zip(sides, z, r, strict=True)
            )
        assert row["observed_squared"] == best
        assert row["spectral_bounds"]["rim_squared"] < best
        assert row["spectral_bounds"]["relative_spread_lower"] > 0
        if len(row["arms"]) == 1:
            assert row["combined"] == row["arms"][0][0]
    assert [row["q_squared"] for row in data["level2"]] == [
        Q(191, 192),
        Q(159, 160),
        Q(153, 160),
    ]


def test_changed_weight_and_held_response():
    cols, counts, _ = read.survey.restore()
    home = 1
    _, edges, sides = read.circuit(cols, home)

    def responses(other):
        # A separate declared control doubles the opposite face of seam 0.
        weights = {j: Q(counts[j], 6) for j in sides}
        weights[sides[0]] *= other
        return [
            [
                int(j == k) - Q(1, 9) * (1 + int(a == b) / weights[a])
                for k, b in enumerate(sides)
            ]
            for j, a in enumerate(sides)
        ]

    first = responses(1)
    changed = responses(2)
    assert len(edges) == 6
    a, b = read.calibrate(sides, first)
    c, d = read.calibrate(sides, changed)
    assert a == c == 1 and d[sides[0]] == 2 * b[sides[0]]
    assert sum(d.values()) / (c + sum(d.values())) == Q(14, 15)


def test_one_line_control():
    # Two faces of weights 1 and 3 with three oppositely oriented shared edges.
    # The signed rim excites just one eigenvalue of the incidence form.
    k = [[Q(4, 3)] * 3 for _ in range(3)]
    x = [1, 1, 1]
    y = [sum(v * w for v, w in zip(row, x, strict=True)) for row in k]
    assert y == [4, 4, 4]
    g, m, j = sum(x), sum(y), Q(3, 4)
    assert m * j == g**2 and g / j == 4
    assert g**2 / m == j


def test_clock_lines():
    from model.candidate_laws.reciprocal_seam.openwave.row_28.operational_endpoint.gain import (
        lines,
    )

    data = lines.run()
    assert json.loads(json.dumps(data, default=str)) == json.loads(
        lines.OUT.read_bytes()
    )
    assert data["pairs"] == 8649
    assert not lines.nonsquare(Q(1, 4))
    # An interval containing the half-frequency must survive the gap test.
    assert not lines.separated(Q(499, 1000), Q(501, 1000), Q(1, 4))
    assert lines.nonsquare(Q(159, 160))
    assert lines.phase_map(Q(0)) == (0, 0)
