"""Alternate checks for the profile, charge steps and false decay coincidence."""

from collections import defaultdict
import json
from pathlib import Path

import numpy as np
import pytest

from ...dynamics import RATE
from ...runner import check
from ..tie_code.study import prefix, signed
from . import profile, adjacent, conflict


def receipt(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


def test_balanced_distribution():
    r = profile.read()
    check(r, receipt(profile))
    for p, name in enumerate(("N", "P")):
        for n, row in enumerate(r["records"]["registered"]):
            for arm in (
                "signed",
                "equal",
                "equal_coherent",
                "cycle_plus",
                "cycle_minus",
                "cycle_mix",
            ):
                y = row[name][arm]
                np.testing.assert_allclose(sum(y["charges"]), p, atol=2e-12)
                np.testing.assert_allclose(
                    sum(y["charge_times_pass"]), p * y["three_pairs"], atol=2e-12
                )
                assert 0 <= y["three_pairs_and_no_gap"] <= y["three_pairs"] + 1e-12
            held = r["records"]["held"][n][name]
            np.testing.assert_allclose(
                held["equal"]["charges"], [p / 3] * 3, atol=2e-12
            )
            assert abs(held["signed"]["three_pairs"] - 1) < 2e-12
    assert r["records"]["registered"][2]["N"]["equal"]["charges"][1] < 0


@pytest.mark.parametrize("arm", ("signed", "equal_coherent"))
def test_sparse_signed(arm):
    data = receipt(profile)
    # Each alternative in an unobserved colour order interferes within a
    # placement only. Use independent per-word propagators and an empty seat.
    for p, name in enumerate(("N", "P")):
        launch = {w + (4 + p,): a for w, a in signed(p).items()}
        if arm == "equal_coherent":
            launch = {w: int(np.sign(a)) for w, a in launch.items()}
        norm = np.sqrt(sum(a * a for a in launch.values()))
        v = {(0,) + w: a / norm for w, a in launch.items()}
        for n, active in enumerate(((8, 4, 1), (9, 3, 7)), 1):
            v = {
                w: a * np.exp(-1j * sum(f * f for f in prefix(w)) / 108)
                for w, a in v.items()
                if a
            }
            for j in active:
                v = conflict.visit(v, j, "registered")
            charge = np.zeros(3)
            coeff = defaultdict(complex)
            for w, a in v.items():
                order = tuple(t for t in w if t)
                charge += abs(a) ** 2 * np.diff(prefix(order)[::3]) / 3
                if order in launch:
                    key = (w.index(0), tuple(t if t > 3 else 0 for t in order))
                    coeff[key] += a * np.sign(launch[order]) / np.sqrt(48)
            ref = data["records"]["registered"][n][name][arm]
            np.testing.assert_allclose(charge, ref["charges"], atol=2e-12, rtol=0)
            assert abs(conflict.norm(coeff) - ref["three_pairs"]) < 2e-12
            keep = sum(abs(a) ** 2 for (i, _), a in coeff.items() if i == 0)
            assert abs(keep - ref["three_pairs_and_no_gap"]) < 2e-12


def test_telescope():
    r = adjacent.read()
    check(r, receipt(adjacent))
    assert r["reference_step"] == -3
    for h in (-1, 0):
        for key, q in {"C": 1, "CCL": -1, "CCU": 2, "CCCL": 0}.items():
            for row in r["prices"][str(h)][key]:
                direct = row["added"] * ((h + q) ** 2 - h**2) / 108
                assert abs(row["phase"] - direct) < 1e-12
                assert row["gap_link"] - h == q
    # Every sector has exactly two uppers even after arbitrary rearrangements.
    assert r["offset_counts"]["N"]["all"] == r["offset_counts"]["P"]["all"] == [10, 2]


def test_neutral_false_positive():
    r = receipt(adjacent)
    # The only two-step route is 12 to 16 to 0. Both transfers have the
    # same magnitude of detuning since the neutral and vacuum have charge zero.
    omega = np.hypot(RATE, 9 / 216)
    expected = (RATE * np.sin(omega) / omega) ** 4
    seen = r["neutral_present"]
    absent = r["vacant"]
    for i in range(3):
        np.testing.assert_allclose(
            seen[i]["lower"], absent[i]["lower"], atol=1e-12, rtol=0
        )
    assert abs(seen[2]["negative_and_neutral"] - expected) < 1e-12
    assert all(x["negative_and_neutral"] == 0 for x in absent)
    assert abs(seen[3]["lower"][2] - absent[3]["lower"][2]) > 0.04


def test_zero_sum_equal_weights():
    # The equal mixture of the two cyclic preparations is the maximally
    # mixed doublet. Any orthonormal real basis of the plane gives it.
    rows = receipt(profile)["records"]["registered"]
    u = np.array([-1.0, 2.0, -1.0]) / np.sqrt(6)
    odd = np.array([1.0, 0.0, -1.0]) / np.sqrt(2)
    np.testing.assert_allclose(
        np.outer(u, u) + np.outer(odd, odd), np.eye(3) - np.ones((3, 3)) / 3
    )
    for p, name in enumerate(("N", "P")):
        source = {}
        for w, a in signed(p).items():
            i = w.index(4 + p) // 3
            amp = a / (-1, 2, -1)[i] * odd[i] / np.sqrt(27 * 48)
            if amp:
                source[w + (4 + p,)] = amp
        for n, active in enumerate(((7, 3), (8, 2, 6)), 1):
            source = {
                w: a * np.exp(-1j * sum(f * f for f in prefix(w)) / 108)
                for w, a in source.items()
                if a
            }
            for j in active:
                source = conflict.visit(source, j, "registered")
            centre = sum(
                abs(a) ** 2 * (prefix(w)[6] - prefix(w)[3]) / 3
                for w, a in source.items()
            )
            r = rows[n][name]
            expected = (centre + r["signed"]["charges"][1]) / 2
            assert abs(expected - r["cycle_mix"]["charges"][1]) < 2e-12
    assert all(
        rows[2]["N"][arm]["charges"][1] < 0
        for arm in ("cycle_minus", "cycle_plus", "equal_coherent")
    )
