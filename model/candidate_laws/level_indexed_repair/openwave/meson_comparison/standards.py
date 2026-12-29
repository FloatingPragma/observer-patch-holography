"""Convert independently measured rest masses to two collinear track readings."""

from decimal import Decimal, localcontext
from itertools import product

D = Decimal
# MeV. Rounded design inputs from the Particle Data Group's 2025 listings.
PION = (D("139.57039"), D("0.00018"))
PROTON = (D("938.272088"), D("0.000001"))
KAON = (D("497.611"), D("0.013"))
LAMBDA = (D("1115.683"), D("0.006"))


def forward(parent, positive, negative):
    assert parent > positive + negative and min(positive, negative) > 0
    p = (
        (parent**2 - (positive + negative) ** 2)
        * (parent**2 - (positive - negative) ** 2)
    ).sqrt() / (2 * parent)
    # For collinear tracks use opposite momentum signs and a common parent.
    # Use the reciprocal form on the approaching track to avoid cancellation.
    x_plus = (((positive**2 + p**2).sqrt() + p) / positive) ** 2
    x_minus = (negative / ((negative**2 + p**2).sqrt() + p)) ** 2
    return p, x_plus, x_minus


def report(parent, positive, negative):
    with localcontext() as ctx:
        ctx.prec = 40
        result = forward(parent[0], positive[0], negative[0])
        variations = product(*[(v - e, v + e) for v, e in (parent, positive, negative)])
        corners = list(zip(*(forward(*args) for args in variations), strict=True))
        bounds = [(min(values), max(values)) for values in corners]
        assert all(lo <= x <= hi for x, (lo, hi) in zip(result, bounds, strict=True))
        # Predict the positive reading with the negative track and the mass ratio alone.
        b = result[2].sqrt()
        c = negative[0] / positive[0] * (1 / b - b)
        held = ((c + (c * c + 4).sqrt()) / 2) ** 2
        assert abs(held - result[1]) < D("1e-35")
        return result, bounds


if __name__ == "__main__":
    for title, args in (
        ("two pions", (KAON, PION, PION)),
        ("proton and pion", (LAMBDA, PROTON, PION)),
    ):
        central, corners = report(*args)
        print(title)
        for name, value, (low, high) in zip(
            ("p / MeV", "positive ratio", "negative ratio"),
            central,
            corners,
            strict=True,
        ):
            print(f"  {name}: {value:.8f} (mass-box extremes {low:.8f}, {high:.8f})")
