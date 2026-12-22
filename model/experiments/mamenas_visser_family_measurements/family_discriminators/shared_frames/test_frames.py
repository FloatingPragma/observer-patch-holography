import json
from fractions import Fraction

import numpy as np

from . import __main__ as experiment
from . import orbits


def test_exact_rotations_and_gram_certificate():
    exact, rotations = orbits.oriented_group()
    grams = orbits.grams(exact)
    groups = [orbits.classes(matrix) for matrix in grams]
    assert [len(c) for c in groups] == [2, 3, 4, 4]
    assert grams[1][2][2] == grams[1][2][7] == grams[1][7][7] == Fraction(3, 32)
    distance = grams[2][2][2] + grams[2][7][7] - 2 * grams[2][2][7]
    assert distance == Fraction(2041, 81920)
    numerical, _, _ = experiment.source_tables(rotations, rotations[8], 27)
    for k, matrix in enumerate(grams, 1):
        np.testing.assert_allclose(
            np.mean(numerical**k, axis=2), np.array(matrix, float), atol=1e-13, rtol=0
        )
    # Confirm an actual coordinate cycle relates each of the permanent ties.
    labels = orbits.MODES
    for block in groups[-1]:
        for u in block:
            for v in block:
                assert (
                    abs(numerical[labels.index(u), labels.index(v)].max() - 1) < 2e-13
                )


def test_held_decisions_use_measured_standards_and_all_outcomes():
    data = json.loads((experiment.HERE / "results.json").read_bytes())
    for lab in data["labs"]:
        key = lab["source_key"]
        for arm, panels in lab["orbit"].items():
            for lot, bank in panels["held"].items():
                for k, compatible in enumerate(bank["compatible_by_depth"]):
                    if arm == "registered":
                        expected = [key[lot]]
                    else:
                        groups = data["exact_orbit_classes_by_depth"][
                            k if arm == "shared" else 0
                        ]
                        expected = next(g for g in groups if key[lot] in g)
                    assert compatible == expected
                for probe in bank["histograms"]:
                    for k, hist in enumerate(probe, 1):
                        assert len(hist) == k + 1 and sum(hist) == data["shots"]
        beacon = lab["beacon_held"]
        assert all(
            row["compatible"] == [key[lot]] for lot, row in beacon["attached"].items()
        )
        assert all(not row["compatible"] for row in beacon["independent"].values())
        assert sum(not row["compatible"] for row in beacon["cycled"].values()) == 2
        for name, lots in beacon.items():
            for lot, row in lots.items():
                assert np.all(
                    np.asarray(row["counts"]).sum(axis=(1, 2)) == data["shots"]
                )
                if name == "independent":
                    assert abs(row["ray_mean"] - 1 / 3) < data["signed_radius"]
        assert lab["wrong_sector_control"]["refused"] == data["shots"]


def test_two_rail_sign_product_and_independent_material_polarimeters():
    rng = np.random.default_rng(12)
    a, b = (rng.normal(size=9) + 1j * rng.normal(size=9) for _ in range(2))
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)
    product = np.kron(a, b).reshape(3, 3, 3, 3)
    # Exchanging the two left legs and the two right legs is the full pair exchange.
    swapped = np.swapaxes(np.swapaxes(product, 0, 2), 1, 3)
    np.testing.assert_allclose(
        np.vdot(product, swapped), abs(np.vdot(a, b)) ** 2, atol=1e-13
    )
    expectation = {
        "axis_axis": 1 / 3,
        "plus_plus": 0,
        "minus_minus": 0,
        "plus_minus": 1 / 3,
        "axis_plus": 0,
        "mixed_frames_plus_minus": 1 / 9,
    }
    data = json.loads((experiment.HERE / "results.json").read_bytes())
    for lab in data["labs"]:
        for source in lab["polarizations"].values():
            for kind, bank in source["banks"].items():
                assert all(sum(row) == data["trace_starts"] for row in bank["counts"])
                assert all(min(row) >= 0 for row in bank["counts"])
                fit, lo, hi = bank["mean_interval"]
                assert lo < expectation[kind] < hi and lo <= fit <= hi
                assert hi - lo < 0.025
