"""Cross-check the four ports using the three independent loop coordinates."""

from fractions import Fraction as Q
import json

from model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.line import (
    read,
)


def test_round_arc_and_gains():
    # cos(alpha) = 3/4. Both columns solve the exact equally spaced recurrence.
    a = [(1, 0), (0, 1)]
    for _ in range(2):
        a.append(tuple(Q(3, 2) * v - u for u, v in zip(a[-2], a[-1], strict=True)))
    assert read.ratio(a) == Q(9, 4)
    mixed = [
        (s * (p + q), s * (p - 2 * q))
        for s, (p, q) in zip([1, -3, Q(2, 7), 12], a, strict=True)
    ]
    assert read.ratio(mixed) == Q(9, 4)
    assert read.ratio([(p, p) for p, _ in a]) is None


def test_independent_fields():
    receipt = json.loads(read.HOME.read_bytes())
    assert read.run() == receipt
    # Columns start on the right and left rims. Use CᵀC with diagonal 6
    # and nearest-neighbour entries −1, with a reflecting initial half step.
    v = old = [(3, 0), (0, 0), (0, 3)]
    valid = []
    for item in receipt["delays"]:
        expected = [
            v[0],
            tuple(a - b for a, b in zip(v[0], v[1], strict=True)),
            tuple(a - b for a, b in zip(v[1], v[2], strict=True)),
            tuple(-a for a in v[2]),
        ]
        assert expected == [tuple(map(Q, p)) for p in item["rows"]]
        if "Lambda_d_squared" in item:
            valid.append(item["n"])
        old, v = (
            v,
            [
                tuple(
                    Q(
                        12 * v[j][k]
                        + sum(v[i][k] for i in range(3) if abs(i - j) == 1),
                        9,
                    )
                    - old[j][k]
                    for k in range(2)
                )
                for j in range(3)
            ],
        )
    assert valid == [9, 10, 11, 13, 14, 15, 16, 18, 20]
    assert receipt["delays"][1]["X"] == "4"
    assert Q(receipt["delays"][2]["X"]) == Q(3364, 225)
    assert max(Q(row["X"]) for row in receipt["delays"] if row["n"] in valid) < Q(
        377, 100
    )


def test_first_step_sensitivity():
    rows = [(1, 0), (Q(2, 3), Q(-1, 3)), (Q(1, 3), Q(-2, 3)), (0, -1)]
    assert read.ratio(rows) == 4
    for shift in [Q("1e-8"), Q("-1e-8"), Q("-6.216e-123")]:
        rows[1] = (Q(2, 3) + shift, Q(-1, 3))
        assert read.ratio(rows) == 4 + 6 * shift
