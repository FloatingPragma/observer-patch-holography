import json
import itertools

import numpy as np
import pytest

from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import (
    actions,
)
from model.experiments.replay_comparison import check_replay

from . import __main__ as study, balance, native


def contains(interval, prediction):
    return interval[1] <= prediction <= interval[2]


def test_qpe_odd_work_and_fourier_kicks_match_independent_basis_evolution():
    for offset in (-2, 0, 2):
        for kick in range(-9, 10):
            p = balance.kick_probabilities(offset, kick)
            assert p[(offset + kick) % balance.ROTOR] == pytest.approx(1)
            clock = balance.clock_effect(offset + kick)
            assert clock[(offset + kick) ** 2] == pytest.approx(1)
        assert (offset + 2) ** 2 - (-offset + 2) ** 2 == 8 * offset
    v = np.array([1, 1j, 0]) / np.sqrt(2)
    assert native.negative(0, v, 1, v) == 0.5
    assert native.negative(0, v, 0, v) == pytest.approx(0)
    turns = actions()
    for sector in range(2):
        averaged = (
            sum(np.outer(g @ v, (g @ v).conj()) for g in (t[1 + sector] for t in turns))
            / 60
        )
        np.testing.assert_allclose(averaged, np.eye(3) / 3, atol=1e-12)


def test_reference_contacts_and_conjugation_for_all_source_words():
    for n in (1, 3):
        for word in itertools.product((0, 1), repeat=n):
            for host in itertools.product((0, 1), repeat=3):
                mu = sum(word) - n * sum(host) / 3
                h = sum(host) / 3
                arrangements = {
                    "distributed": 0,
                    "same_slot": n * n * h * (1 - h),
                    "fresh_slots": n * h * (1 - h) / 3,
                }
                if n == 3:
                    arrangements["without_replacement"] = 0
                for arm, v in arrangements.items():
                    counts = balance.impulse_law(word, host, arm)
                    conjugate = balance.impulse_law(
                        [1 - x for x in word], [1 - y for y in host], arm
                    )
                    assert sum(counts.values()) == pytest.approx(1)
                    assert sum(k * w / 3 for k, w in counts.items()) == pytest.approx(
                        mu
                    )
                    assert sum(
                        (k / 3 - mu) ** 2 * w for k, w in counts.items()
                    ) == pytest.approx(v)
                    for k, w in counts.items():
                        assert w == pytest.approx(conjugate.get(-k, 0))


def test_replay_and_every_public_detector_bank():
    receipt = json.loads((study.HERE / "results.json").read_bytes())
    def count_allowance(path):
        return int(
            ("force" in path and "counts" in path)
            or "joint_counts_bookplus_bookminus_same_bookminus_departed" in path
            or "minus_by_probe_sector" in path
        )

    affected_readouts = {
        "calibrated", "raw", "signed_booking", "signed_endpoint", "inferred_mark",
        "charge_against_axial",
    }

    def computed_tolerance(path):
        return 2.2e-5 if affected_readouts.intersection(path) else 1e-12

    # Opposite rounding can move one synthetic event between adjacent bins.
    # The signed inverse propagates this into the archived interval endpoints.
    check_replay(
        study.run(), receipt, count_allowance=count_allowance,
        computed_tolerance=computed_tolerance,
    )
    for lab in receipt["labs"]:
        for lot, arms in lab["force"].items():
            name, conjugate = lot.rsplit("_", 1)
            n = 3 if "triple" in name else 1
            mu = {
                "marked": 2 / 3,
                "clear": -1 / 3,
                "two_mark_triple": 1,
                "one_mark_triple": 0,
            }[name]
            mu = mu if conjugate == "matter" else -mu
            for arm, row in arms.items():
                q = 0 if arm == "off" else mu
                variance = {
                    "distributed": 0,
                    "off": 0,
                    "without_replacement": 0,
                    "same_slot": 2 * n * n / 9,
                    "fresh_slots": 2 * n / 27,
                }[arm]
                for bank in row["counts"].values():
                    assert sum(bank["momentum"].values()) == balance.SHOTS
                    assert all(
                        sum(h.values()) == balance.SHOTS
                        for h in bank["energy"].values()
                    )
                for field in ("momentum", "work_odd"):
                    assert contains(row["calibrated"][field], q)
                assert contains(row["calibrated"]["impulse_variance"], variance)
            if n == 1:
                bounds = [
                    arms[k]["calibrated"]["impulse_variance"]
                    for k in ("distributed", "fresh_slots", "same_slot")
                ]
                assert bounds[0][2] < bounds[1][1] < bounds[1][2] < bounds[2][1]
        for k in ("1", "2"):
            spatial = lab["spatial"][k]
            a = 1 if k == "1" else -1
            assert contains(
                spatial["quarter_cos"]["forward"]["calibrated"]["work_odd"], a
            )
            assert contains(
                spatial["quarter_cos"]["reverse"]["calibrated"]["work_odd"], -a
            )
            assert contains(
                spatial["quarter_cos"]["blind"]["calibrated"]["work_odd"], 0
            )
            assert spatial["quarter_cos"]["blind"]["calibrated"]["work_even"][1] > 0.98
            assert contains(
                lab["gateway_polarimeters"][k]["native_material_charge"],
                -1 / 3 if k == "1" else 2 / 3,
            )


def test_signed_native_response_and_simultaneous_return_energy():
    data = json.loads((study.HERE / "results.json").read_bytes())
    old = json.loads((study.rest.HERE / "results.json").read_bytes())
    for lab, matched in zip(data["labs"], old["runs"][-1]["labs"], strict=True):
        for p, primary in lab["weighed_ports"].items():
            assert sum(primary["enrollment"]) == balance.SHOTS
            gap = matched["ports"][p]["stationary"]["energy"]
            for name, s in (
                ("circular_positive", 1),
                ("axial", 0),
                ("circular_negative", -1),
            ):
                row = primary["stocks"][name]
                for o, target in (("aligned", s), ("scrambled", 0)):
                    assert contains(row[o]["signed_booking"], target)
                    assert contains(row[o]["signed_endpoint"], target)
                    assert all(
                        sum(b) == balance.SHOTS
                        for b in row[o][
                            "joint_counts_bookplus_bookminus_same_bookminus_departed"
                        ].values()
                    )
                    if o == "scrambled" and s:
                        assert (
                            max(abs(v) for v in row[o]["signed_booking"][1:]) < 0.0091
                        )
                for h, joined in primary["standing"][name]["hosts"].items():
                    assert contains(joined["signed_host_line"], s * gap)
                    for bank in joined["banks"].values():
                        assert bank["source_refusals"] > 0
                        assert (
                            sum(a[2] for a in bank["joint_momentum_phase"])
                            == balance.SHOTS
                        )
                        assert {a[0] for a in bank["joint_momentum_phase"]} == {
                            3 * (1 - int(h))
                        }
