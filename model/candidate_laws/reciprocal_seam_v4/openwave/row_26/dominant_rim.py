"""A shell stress test from the full 0–16–12 change, without outer stations."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from . import strength_sweep, lapse_volume, echo_energy
from ..row_27 import paired_lapse as pair

OUT = Path(__file__).with_suffix(".json")
D = F(".00004")
Z = 1 + F(".00000003353")
C = F("5.5")
K = 2**48
CORE = 1e-6


def mean(x):
    return (x + 1 / x) / 2


def face(h, c):
    return 1 / (2 * h) + (c - F(1, 2)) * h


def cap(h, c, slack):
    return c * Z / ((1 - D) * (face(h, c) - slack))


def energy(h, c, slack):
    return mean(cap(h, c, slack)) + 3 * D - h


def certify():
    """Outward endpoints, independent of the illustrative numerical profiles."""
    assert pair.D == 2**29 and F(18, pair.D - 9) < Z - 1
    assert F("3.14159") * F(".1304") / (F(".934") * F(".614")) > F(".7143")
    assert face(F(".185"), 3) ** 2 > 10 and Z / F(".185") < C and mean(C) < 3
    assert C * D / (1 - D) + (Z - 1) / D < F(".0011")
    assert 16 * (1 - D) * F(".001") / (9 * F(".72981")) > F(".00243")
    assert (1 - D) * F(".001") / (F(".05") * F(".72981")) > F(".0274")
    for c, s, h in [(3, F(".0011"), F(".2915")), (F("2.9"), F(".0031"), F(".3073"))]:
        assert face(h, c) > 2
        assert cap(h, c, s) + 3 * D * C < F("1.22895")
        # B<=1.35 and B'<=2.3 by f_c>=sqrt(2c-1) and h>=.2915.
        f = F("2.236") if c == 3 else F("2.190")
        assert f * f < 2 * c - 1 and c * Z / ((1 - D) * (f - s)) < F("1.35")
        assert c * Z * (1 / (2 * h * h) - c + F(1, 2)) / ((1 - D) * (f - s) ** 2) < F(
            "2.3"
        )
        assert (1 - 1 / F("1.35") ** 2) * F("2.3") / 2 < 1
        if c == 3:
            assert energy(h, c, s) < F(".72981") < F("1.022") * F(".7143")
            r = F(".315")
            assert energy(r, c, s) < F(".7143")
            y = 1 / cap(r, c, s)
            assert (y * y - r * r) / (1 - r * r) > F(".58") > 4800 * 3 * D
        else:
            assert energy(h, c, s) < F(".7143")
    return dict(
        rim_y_open=[0.2915, 0.315],
        minimum_active_mass_share=0.58,
        minimum_shell_density_relative_to_mean=4800,
        minimum_integrated_positive_tangential_excess_above_095=0.001,
        minimum_boosted_excess_fraction=0.00243,
        minimum_proper_energy_share_above_095=0.0274,
        flat_radius_upper_in_ticks=1.022,
        flat_nonflight_lower=1.956,
    )


def example(p, a, e, L, unit, t):
    """Enclose a continuous solution in a small rectangle, no shell fitting."""
    area = pi * L**2 if unit else p
    k = sqrt(1 - p / area * a * t / (1 + a * t))
    J = pi * L * t * e / (k * area)
    Y = k**3
    h = mean(Y) - J
    # Centers of existence intervals. No claim these exact centers solve both moments.
    Ylo, Yhi = Y - 1e-6, Y + 1e-6
    lo, hi = h - 2e-5, h + 2e-5
    assert 0.29 < lo < hi < Ylo < Yhi < 1
    assert (CORE**3 + 3 / (K + 3)) / 0.29**2 < 1e-6
    assert (1e-6 + CORE + 1 / (K + 1)) / (2 * 0.29**2) < 2e-5
    ar = (1 / lo - lo) / 2
    c = 2 if unit else 3
    assert K * (Ylo - hi) > ar and K * lo * (c * (Ylo - hi) - ar) > ar**2
    assert ar / (K * lo) < 2.5e-14
    # Optical distance in rim counts. All clocks differ by <.00002 at last read.
    length = L * k / Y
    assert 1.0011 < length < 1.371
    assert L * k * (1e-6 + CORE + 1 / (K + 1) + 3e-14) / 0.29**2 < 0.00004
    return dict(
        fraction=t,
        flat_radius=L,
        offset=area - p,
        k=k,
        J=J,
        plateau_interval=[Ylo, Yhi],
        rim_interval=[lo, hi],
        one_way_interval=[length - 0.00004, length + 0.00004],
        upper_tangential_fraction=(c - 1) / 2,
    )


def read():
    files = [strength_sweep.OUT, lapse_volume.OUT, echo_energy.OUT, pair.OUT]
    raw = [p.read_bytes() for p in files]
    series, vol, echo, clocks = [json.loads(b) for b in raw]
    assert series["source"] == vol["source"] == echo["source"] == clocks["source"]
    assert vol["if_long_contrast_gives_area"]["volume_ratio_lower"] > 1.22895
    assert echo["first_returns"] == dict(reference=[5, 5, 7], uniform=[5, 5, 7])
    assert clocks["sends"] == [0, pair.D] and clocks["trials"][0]["receptions"] == [
        3,
        pair.D + 3,
    ]
    assert (
        series["inputs"]["finite_surplus.json"]
        == clocks["inputs"]["finite_surplus.json"]
    )
    trial = pair.trial(1, pair.D)
    rates = {
        k: round(trial[k][-1][1], 5)
        for k in (
            "first_match",
            "second_after_hit",
            "second_after_miss",
            "second_match",
            "omitting_first_test",
        )
    }
    assert trial["receptions"] == [3, pair.D + 3]
    p = vol["if_only_ceiling_with_declared_reference_scale"]["assumed_eta_area"]
    e = echo["nominal_action_per_count"]
    a = series["contrasts"][2] / series["contrasts"][0] - 1
    return dict(
        source=series["source"],
        inputs={f.name: sha256(v).hexdigest() for f, v in zip(files, raw, strict=True)},
        sends=clocks["sends"],
        full_receptions=trial["receptions"],
        full_tag=rates,
        if_zero_offset_and_dominant_energy=certify(),
        controls=[
            example(p, a, e, L, unit, t)
            for unit, L in [(False, 1.001), (True, 1.001), (True, 1.35)]
            for t in [0.01, 1]
        ],
        measured_stress=None,
        measured_radius=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
