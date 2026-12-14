"""Direct colour comparison and independent checks on the candidate geometries."""

from math import ceil, exp, floor, sqrt

import numpy as np
from scipy.integrate import quad

from . import strength_sweep as s
from ...runner import check
import json

OUT = json.loads(s.OUT.read_bytes())


def test_same_issuer():
    check(s.read(), OUT)
    c = s.fs.patch_charge
    gates = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(gates)[0]))
    w = c.prepare()[1]
    for idx, t in enumerate([0, 0.01, 1]):
        rho = sum(
            b * x for b, x in zip(branches, (1 - t) * w + t * c.RANKS / 26, strict=True)
        )
        repeat = c.d.repeat(rho, gates[0])
        assert abs(repeat - OUT["repeats"][idx]) < 1e-12
        trial = s.tag_intervals.experiment(rho, gates)
        contrast = np.subtract(*trial["first_match"][-1][::-1]) * 1.5
        assert abs(contrast - OUT["contrasts"][idx]) < 1e-12
        event = trial["second"][-1]
        assert event["send"] == 128
        mat = np.diff(event["after_tag"]["second_match"], axis=1).ravel()
        assert max(abs(mat[:-1])) < 1e-12 and mat[-1] > 0.08
    assert OUT["measured_G"] is OUT["measured_mass_ratio"] is None


def test_integrated_density_and_times():
    for key, setting in OUT["synthetic_at_L_1p35"].items():
        for row in setting["profiles"]:
            a, b = row["powers"]
            w = row["example_weight"]
            assert 0 < w < 1
            k = row["k"]
            p = (k**-3 - 1) * (1 - w) * (a + 3) / 3
            q = (k**-3 - 1) * w * (b + 3) / 3

            def U(x):
                return 1 + p * x**a + q * x**b

            def source(x):
                # d[x(1−y²)/2]/dx weighted with the proper distance conversion.
                return (U(x) - 1 / U(x)) / 2 + (a * p * x**a + b * q * x**b) / U(x) ** 2

            assert abs(quad(source, 0, 1)[0] - row["required_J"]) < 1e-10
            assert abs(quad(lambda x: 3 * x * x * U(x), 0, 1)[0] * k**3 - 1) < 1e-11
            assert abs(quad(lambda x: source(x) / U(x), 0, 1)[0] - row["u"]) < 1e-10
            z = exp((U(1) ** 2 - 1) / 2**37)
            assert (2**20 + 3) * (z - 1) < 0.009
            if row["fraction"] == 0.01:
                assert U(1) < 1.01
                assert (2**29 + 3) * (z - 1) < 0.0001
                assert ceil((2**29 + 2) * z + 1.36 / 2) == 2**29 + 3
            for leg in [1.349 / 2, 1.36 / 2]:
                starts = [0, 63, 64, 65, 66, 128, 2**14, 2**20, 2, 3, 4]
                assert [ceil((n + 2 - n % 2) * z + leg) for n in starts] == [
                    3,
                    65,
                    67,
                    67,
                    69,
                    131,
                    2**14 + 3,
                    2**20 + 3,
                    5,
                    5,
                    7,
                ]
                assert ceil((1.165 + leg) / z) == 2
                assert 1 < 4 * z - 3 * leg < 2

        def invert(i, error):
            q = setting["profiles"][i]["outer_clock_ratio"] + error
            return (q * q - 1) / (q * q - 0.5)

        for e in [-2e-6, 0, 2e-6]:
            mass_ratio = invert(1, e) / invert(0, -e)
            if not e:
                assert abs(mass_ratio - setting["mass_ratio"]) < 1e-9
            if key == "zero":
                assert mass_ratio < 75
            else:
                assert mass_ratio > 83


def test_shape_control():
    # Allow all fixed outward-enhanced profiles in the proof. Try one power here.
    ratios = []
    for d in (0.001, 0.1):

        def U(x):
            return 1 + 5 * d * x**12

        j = quad(lambda x: 0.5 * (U(x) + 1 / U(x)), 0, 1)[0] - 1 / U(1)
        ratios.append(j / d)
    assert ratios[1] < ratios[0]
    # Both constructive examples escape by changing the normalized profile.
    for row in OUT["synthetic_at_L_1p35"].values():
        trials = row["profiles"]
        j_over_d = [p["required_J"] / (p["k"] ** -3 - 1) for p in trials]
        assert j_over_d[1] > 1.033 * j_over_d[0]


def test_full_strength_pulses():
    clock = OUT["conditional"]["full_strength_clock"]
    assert clock["measured_spacing"] is None
    # Positive root of y²+2(J/z)y−1=0, without rounding y to .52.
    j_over_z = 0.714 * 128 / 129
    y = sqrt(1 + j_over_z**2) - j_over_z
    mu = 0.93 * (1 - y**2) / 2
    q_min = sqrt((1 - mu / 2) / (1 - mu))
    q_max = sqrt((1 - 0.133 / 2) / (1 - 0.133))
    assert q_min > clock["zero_Q_above"]
    assert q_max < clock["unit_Q_below"]
    for window in clock["windows"]:
        d = window["send"]
        drift = window["drift_at_most"]
        # For arbitrary first-arrival phase these are the worst integer gaps.
        smallest = floor(d * q_min - drift)
        largest = ceil(d * q_max + drift)
        assert smallest >= window["zero_spacing_at_least"]
        assert largest <= window["unit_spacing_at_most"]
        assert smallest > largest

    # Large unmeasured changes in detector delay can hide the contrast.
    def bins(key, change):
        q = OUT["synthetic_at_L_1p35"][key]["profiles"][1]["outer_clock_ratio"]
        return ceil(0.5 + 18 * q + change) - ceil(0.5)

    assert bins("zero", 0) >= 20 > bins("unit", 0)
    assert bins("zero", -1.6) == bins("unit", 1.6) == 20


def test_stations_and_the_existing_centre_to_rim_control():
    from itertools import product
    from ..row_27.paired_lapse import trial

    clock = OUT["conditional"]["full_strength_clock"]
    cfg = clock["tolerance_at_18"]
    for key, gain, drift, rounding, sign in [
        ("zero", 0.999, -0.08, floor, 1),
        ("unit", 1.001, 0.08, ceil, -1),
    ]:
        m = clock[key + ("_mu_above" if sign == 1 else "_mu_below")]
        for a, b in product([1.98, 2.02], [3.96, 4.04]):
            q = sqrt((1 - 2 * m / b) / (1 - 2 * m / a))
            gap = rounding(18 * gain * q + drift)
            if sign == 1:
                assert gap >= cfg["zero_spacing_at_least"]
            else:
                assert gap <= cfg["unit_spacing_at_most"]
    # The existing central path must not be silently reused as the outer pair.
    for fraction, delay, mean in [(0, 2048, 0.495624577), (1, 18, 0.495932261)]:
        record = trial(fraction, delay)
        assert record["receptions"] == [3, delay + 3]
        assert abs(record["second_match"][-1][1] - mean) < 1e-8
    assert clock["measured_spacing"] is None
