"""Resolve a uniform vacuum shift with the same three scalar caps."""

from math import asin, pi, sqrt
from hashlib import sha256
from pathlib import Path
import json

OUT = Path(__file__).with_suffix(".json")
SOURCE = Path(__file__).with_name("pressure_balance.json")


def moments(u, v):
    def primitive(r):
        q = sqrt(1 - r * r)
        return 1 / q, r / q - 1.5 * asin(r) + r * q / 2

    a, b = primitive(u)
    c, d = primitive(v)
    return c - a, (d - b) / (c - a)


def fit_shells(inner, outer, z, w):
    """Separate geometric constants. No observed pull enters this inversion."""
    vacuum = 6 * (inner - outer) / (w - z)
    return inner + vacuum * z / 6, vacuum


def modes(forward, reverse, third, cosine):
    mean = (forward + reverse) / 2
    mixed = (forward - reverse) / 4
    anisotropy = (mean + 2 * cosine * mixed - third) / (1 - cosine * cosine)
    return mean, mixed, anisotropy


def report():
    data = SOURCE.read_bytes()
    cases = json.loads(data)["cases"]
    (a, z), (b, w) = [moments(s["u"], s["v"]) for s in cases[0]["caps"]]
    assert 0 < z < 0.375**3 < w
    rows = []
    for trial in cases:
        y1, y2 = [r["weighted_entropy_difference"] for r in trial["caps"]]
        m, c = fit_shells(y1 / (4 * pi * a), y2 / (4 * pi * b), z, w)
        assert abs(4 * m - trial["energy"]) < 1e-9 and abs(c) < 1e-9
        rows.append(
            dict(
                pulse_width=trial["width"],
                energy=trial["energy"],
                required_eta_volume_changes=[y1, y2],
                required_eta_mu=trial["energy"] / 4,
                measured_null_area_slopes=None,
                measured_shell_responses=None,
            )
        )
    # Comparison metrics in units with the first mean set to one.
    # The rival has negative D at the outer rim despite the same inner mean.
    c = -32.0
    m = 1 + c * z / 6
    return dict(
        scope="Predictions for the existing compact scalar caps and an analytic vacuum-shift control.",
        source_sha256=sha256(data).hexdigest(),
        weighted_cubic_means=[z, w],
        required_ratio_outer_over_inner=b / a,
        pulses=rows,
        rival=dict(
            mu=m,
            constant=c,
            inner=m - c * z / 6,
            outer=m - c * w / 6,
            release_r2_at_half=m + c / 24,
        ),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
