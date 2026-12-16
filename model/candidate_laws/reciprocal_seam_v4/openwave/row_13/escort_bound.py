"""A distant endpoint requires earlier outward support of the middle rank."""

import json
from pathlib import Path

from flint import acb, arb, ctx

from . import triple_packet as packet

OUT = Path(__file__).with_suffix(".json")
RADIUS = 145
RATES = (5, -27, -9, 15)
N = 10**6


def masks(times):
    error, near, far = arb("2e-22"), arb(".0003"), arb("1e-11")
    for b in RATES:
        v, defect = packet.mode(b, RADIUS, 221, times)
        assert defect < error
        for d in range(1, 2 * RADIUS + 1):
            assert abs(2 * (arb(7) * d * b / 216).sin()) > arb(".014")
        for width, upper in [(25, near), (70, far)]:
            assert (
                sum(abs(z) for i, z in enumerate(v) if abs(i - RADIUS) > width) < upper
            )

    # Column Gram at launch, then the row Gram on every intermediate cut.
    norm = (1 + 4 * RADIUS * 2 * error / arb(".014")).sqrt() + 8 * error
    eta = arb("1e-13")
    assert (4 * RADIUS + 1) * (norm**2 - 1) < eta
    e = 4 * (norm * far + eta)
    # One wall difference, one outside meeting, and one virtual advance.
    assert 2 * e + 4 * norm * error < arb("9e-11")
    cost = (norm * far) ** 2 + N * arb("9e-11") + 2 * (norm * near + eta)
    assert 2 * cost + 2 * N * eta < arb(".002")
    return {
        "template_radius": RADIUS,
        "slopes": list(RATES),
        "one_side_error_upper_billionths": int((cost * 10**9).ceil().unique_fmpz()),
    }


def single(times, slope):
    """Isolate the left rank at 220. Keep both walls and all electric waits."""
    x = [acb(int(k == 220)) for k in range(450)]
    g, b = arb.pi() / 4, arb(slope) / 108
    h = (g**2 + b**2 / 4).sqrt()
    p = packet.phase
    u = acb(h.cos(), b * h.sin() / (2 * h))
    t = acb(0, g * h.sin() / h)
    a, c = p(-g - b / 2), p(-g + b / 2)
    visits = [[j for j in range(4, 449) if times[j] == n] for n in range(7)]
    diagonal = [p(-b * (j - 220)) for j in range(450)]
    for n in range(840):
        for j in visits[n % 7]:
            left, right = x[j : j + 2]
            x[j] = a * (u * left + t * right)
            x[j + 1] = c * (t * left + u.conjugate() * right)
        x = [phase * y for phase, y in zip(diagonal, x, strict=True)]
    assert abs(sum(abs(y) ** 2 for y in x) - 1) < arb("1e-20")
    return int(
        (sum(abs(y) ** 2 for y in x[:101]) * 10**9 + arb(1) / 2).floor().unique_fmpz()
    )


def receipt():
    holders, times, manifest = packet.work_order.chart()
    with ctx.workdps(280):
        return dict(
            manifest=manifest,
            writes=N,
            holders={str(x): holders[x] for x in [100, 196, 220, 221, 222, 246, 342]},
            certificate=masks(times),
            left100_after840_billionths={"C": single(times, 5), "U": single(times, 0)},
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
