"""Two strengths with one material calibration, using the same three observers."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from . import flat_strength as fs
from ..row_27 import tag_intervals

OUT = Path(__file__).with_suffix(".json")


def full_clock():
    """At full strength, bound the two-station signal spacing before sampling."""
    y = F(".52")
    assert F(".714") * y * 128 / 129 > (1 - y**2) / 2
    mu_low = F(".93") * (1 - y**2) / 2
    mu_high = F(".133")
    assert mu_low == F(".339264")
    q_low, q_high = F("1.121"), F("1.038")
    assert q_low**2 * (1 - mu_low) < 1 - mu_low / 2
    assert q_high**2 * (1 - mu_high) > 1 - mu_high / 2
    windows = []
    for d, drift, n in [(18, F(".178"), 20), (64, F("1.7"), 70)]:
        assert d * q_low - drift >= n
        assert d * q_high + drift <= n - 1
        windows.append(
            dict(
                send=d,
                drift_at_most=float(drift),
                zero_spacing_at_least=n,
                unit_spacing_at_most=n - 1,
            )
        )
    # Test the tolerance on both areal placements, clock gain and drift at once.
    delta = F(".08")
    assert (1 + delta) / 2048 < F(".00053")
    lo = (1 - 2 * mu_low / F("3.96")) / (1 - 2 * mu_low / F("2.02"))
    hi = (1 - 2 * mu_high / F("4.04")) / (1 - 2 * mu_high / F("1.98"))
    assert (18 * F(".999")) ** 2 * lo > (20 + delta) ** 2
    assert (18 * F("1.001")) ** 2 * hi < (19 - delta) ** 2
    return dict(
        tolerance_at_18=dict(
            max_radius_fraction_error=0.01,
            max_tick_gain_error=0.001,
            max_delay_change=float(delta),
            flat_interval=2048,
            zero_spacing_at_least=20,
            unit_spacing_at_most=19,
        ),
        zero_mu_above=float(mu_low),
        unit_mu_below=float(mu_high),
        zero_Q_above=float(q_low),
        unit_Q_below=float(q_high),
        windows=windows,
        measured_spacing=None,
    )


def bounds(cal, a, b):
    # Outward cover of frequencies, including both endpoint errors.
    e0, e1 = cal["relative_action_per_count"]
    cfg = cal["conditional_no_offset"]
    p0, p1 = cfg["flat_area_in_nats"]
    assert 0.1304 < 100 * e0 < 100 * e1 < 0.133
    assert 0.612 < p0 < p1 < 0.614
    assert cfg["active_over_proper_lower"] > 0.975
    assert cfg["J_upper"] < 0.0171
    assert cal["assumed_rate_error"] == 0.0001
    assert (
        0.147
        < (b - 0.0003) / (a + 0.0003) - 1
        < (b + 0.0003) / (a - 0.0003) - 1
        < 0.154
    )
    assert F(934, 1000) ** 2 * 1147 > 1000
    assert F(999, 1000) ** 2 * F(100154, 100000) < 1
    # M/E for short and full, respectively. L in (1, 5/2].
    j = F("3.14159") * F(".1304") / (F(".614") * F(".934"))
    assert j > F(".714")
    upper = 50 / (j * F(".975"))
    assert upper < 72
    assert F(".986") ** 2 < 1 - F(".614") * F(".154") / (F("1.154") * F("3.14159"))
    assert F(".133") / F(".986") < F(".135")
    lower = 100 * (1 - F(".135")) * 128 / 129
    assert lower > F("85.8")

    # Ratio J/D must increase even for an arbitrary common nonnegative offset.
    def h(k):
        return (1 + k) / (1 + k + k * k)

    assert h(F(".934")) / h(F(".999")) > F("1.033")
    # Q -> GM/R_flat via clocks at 2R_flat and 4R_flat.
    assert F(".975") * F(".001304") / F("2.5") > F(".0005")
    assert F(".93") ** 2 * F("1.154") < 1
    delta = 4 * F(".000002") / F(".0005")
    assert 72 * (1 + delta) / (1 - delta) < 75
    assert F("85.8") * (1 - delta) / (1 + delta) > 83
    return dict(
        zero_ratio_upper=72,
        unit_ratio_lower=85.8,
        shape_ratio_lower=1.033,
        clock_ratio_error=2e-6,
        zero_apparent_upper=75,
        unit_apparent_lower=83,
        full_strength_clock=full_clock(),
    )


def bracket(ir, t, flat, ratio, energy, n1, n2):
    """An exact family by continuity. Integrate only to illustrate one root."""
    from scipy.integrate import quad
    from scipy.optimize import brentq

    k = sqrt(1 - ratio * t * ir / (1 + ir * t))
    D = k**-3 - 1
    J = pi * 1.35 * energy * t / (k * flat)
    low = D * (n1 + 3) / 3
    h = D * (n2 + 3) / 3
    jl = low / (1 + low) + min(low * low / (4 * n1 + 2), low / (2 * n1 + 2))
    jh = h / (1 + h) + h * h / ((1 + h) * (4 * n2 + 2))
    assert jl + 1e-5 < J < jh - 1e-5
    z_log = ((1 + h) ** 2 - 1) / 2**37
    assert (2**20 + 3) * z_log / (1 - z_log) < 0.009
    assert (
        1.349
        < 1.35 * k * (1 + h / (n2 + 1))
        < 1.35 * k * (1 + low / (n1 + 1)) / (1 - z_log)
        < 1.36
    )

    def residual(w):
        def s(x):
            return (1 - w) * low * x**n1 + w * h * x**n2

        return (
            s(1) / (1 + s(1))
            + quad(lambda x: s(x) ** 2 / (2 * (1 + s(x))), 0, 1)[0]
            - J
        )

    w = brentq(residual, 0, 1)
    u = (1 - (1 + (1 - w) * low + w * h) ** -2) / 2
    mu = u * k
    return dict(
        fraction=t,
        k=k,
        required_J=J,
        powers=[n1, n2],
        bracket=[jl, jh],
        example_weight=w,
        u=u,
        GM_over_flat_radius=mu,
        outer_clock_ratio=sqrt((1 - mu / 2) / (1 - mu)),
    )


def read():
    paths = [fs.OUT, fs.finite_surplus.OUT, fs.prompt_balance.OUT, tag_intervals.OUT]
    data = [p.read_bytes() for p in paths]
    cal, s, beam, clock = map(json.loads, data)
    assert cal["source"] == s["source"] == beam["source"] == clock["source"]
    keys = ("reference", "uniform")
    a, b = [sum(beam["trials"][key]["pooled_A_B"]) / 2 for key in keys]
    r, v = [s[key]["repeat_16"] for key in keys]
    assert cal["fraction"] == 0.01
    for path, raw in zip(paths[1:3], data[1:3], strict=True):
        assert sha256(raw).hexdigest() == cal["inputs"][path.name]
    assert abs(0.99 * r + 0.01 * v - cal["repeat_at_16"]) < 1e-14
    assert abs(0.99 * a + 0.01 * b - cal["pooled_contrast"]) < 1e-14
    assert (128, 131) in [
        (row["send"], row["read"]) for row in clock["trials"]["uniform"]["second"]
    ]
    p = 2 * beam["per_contact_scale"] / a
    energy = 2 * pi * (r - v)
    examples = {}
    for name, flat, n in (("zero", p, (100, 400)), ("unit", pi * 1.35**2, (12, 14))):
        trials = [
            bracket(b / a - 1, t, flat, p / flat, energy, *powers)
            for t, powers in ((0.01, (8, 10)), (1, n))
        ]
        examples[name] = dict(
            area_offset=flat - p,
            G_tick=pi * 1.35**2 / flat,
            profiles=trials,
            mass_ratio=trials[1]["GM_over_flat_radius"]
            / trials[0]["GM_over_flat_radius"],
        )
    return dict(
        source=cal["source"],
        inputs={
            p.name: sha256(d).hexdigest() for p, d in zip(paths, data, strict=True)
        },
        repeats=[r, cal["repeat_at_16"], v],
        contrasts=[a, cal["pooled_contrast"], b],
        conditional=bounds(cal, a, b),
        synthetic_at_L_1p35=examples,
        measured_mass_ratio=None,
        measured_G=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
