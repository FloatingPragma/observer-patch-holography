"""Exact finite costs for a shared leading stress and one proposed optical test."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SOURCE = OUT.with_name("nested_stress.json")
# Add one deposit unit beyond the two meter budgets.
E = F(".0000100001")
H = F(".0000700001")


def probes():
    panel = json.loads(SOURCE.read_bytes())
    assert panel["columns"][3:5] == ["middle_modular", "whole_modular"]
    assert panel["unit"] == 10**10
    return [
        tuple(F(v, panel["unit"]) for v in panel["differences"][name][3:5])
        for name in ("weak", "second")
    ]


def costs(k, first, second):
    """One-sided lower bounds on the maximum extra absolute error, in nats."""
    assert k >= 0
    m, w = first
    p, q = second
    return (k * (m - E) - w - H) / (1 + k), (q - H - k * (p + E)) / (1 + k)


def optical():
    # Outer sine b±.005, relative lapse g=N_outer/N_inner.
    lo, hi = F(".61"), F(".63")
    assert lo < F(".615") / F("1.005") < F(".625") / F(".995") < hi
    # q^3 <= (3π/4)*sqrt(1-3x²/5)/x³ at x>=lo.
    inner = F("2.092")
    outer = 1 / hi
    assert F(33, 14) ** 2 * (1 - F(3, 5) * lo**2) < (lo * inner) ** 6
    assert inner < F("2.10") and outer > F("1.58")
    return inner, outer


def read():
    first, second = probes()
    m, w = first
    p, q = second
    assert min(m, p) > E and min(w, q) > H
    k = (w + q) / (m + p)
    left, right = costs(k, first, second)
    assert left == right > F(".0001083")
    assert k * m > w and q > k * p
    hit, turn = optical()
    hit_floor = costs(hit**4, first, second)[1]
    turn_floor = costs(turn**4, first, second)[0]
    assert hit_floor > F(".0000018") and turn_floor > F(".000028")
    # Same launch setting in a geometry outside the shape bounds.
    x = F(".64")
    ratio3 = (1 + F(30, 19)) / (x**3 * (1 + F(30, 19) * x**16))
    assert F("2.14") ** 3 < ratio3 < F("2.15") ** 3
    return dict(
        nested_stress_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        allowances_nats=[str(E), str(H)],
        minimax_k=str(k),
        minimum_additional_error_nats=str(left),
        launch_sine=["0.615", "0.625"],
        outer_to_inner_lapse=["0.995", "1.005"],
        if_inner=dict(ratio_below=str(hit), second_cost_above_nats=str(hit_floor)),
        if_outer=dict(ratio_above=str(turn), uniform_cost_above_nats=str(turn_floor)),
        outside_shape_bound=dict(inner_areal_radius=str(x), volume_ratio=str(ratio3)),
        observed_terminal=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
