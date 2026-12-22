from hashlib import sha256
from itertools import combinations
import json

import numpy as np

from model.experiments.replay_comparison import check_replay

from . import __main__ as bench


def get():
    return json.loads((bench.HERE / "results.json").read_bytes())


def test_only_counted_singlet_spectra_enter_the_rectangles_and_the_dark_control_refuses():
    j = get()
    old = (bench.prior.HERE / "results.json").read_bytes()
    assert sha256(old).hexdigest() == j["source_sha256"]
    upstream = json.loads(old)["labs"]
    for lab, raw in zip(j["labs"], upstream, strict=True):
        table, extraction = bench.old_spectrum(raw)
        assert extraction == lab["original_count_only"]
        assert extraction["integer_zero"] == extraction["continuous_allows_zero"] == 225
        assert all(v["continuous"] is None for v in extraction["native"].values())
        assert (
            lab["cut"]["reader"]["status"] == "incompatible return"
            and lab["cut"]["spent"] == 0
        )
        for arm in lab["arms"].values():
            for key, cell in arm["cells"].items():
                assert table[key]["centre"] == cell["reference"]
                decoded = bench.decode(
                    cell["counts"], cell["reference"], cell["coarse"]
                )
                check_replay(decoded, cell["read"])
                assert decoded["status"] == "resolved"
                assert decoded["held_stop"] == 79
                assert (
                    min(
                        v["converted_fidelity_lower"]
                        for v in decoded["visits"].values()
                    )
                    > 0.96
                )
                for row in cell["counts"].values():
                    assert (np.array(row).sum(axis=2) == bench.SHOTS).all()


def test_each_changed_pair_contact_separates_and_admits_its_actual_splitting():
    j = get()
    expected = [0.0, 3.0, 0.5]
    physical = j["physical_difference_and_conservative_one_sigma_boxes"]
    assert abs(physical["rectangle"][0] - 11.48) < 1e-9
    for lab in j["labs"]:
        assert (
            lab["new_half_contact_coarse"]["decoded"]["identified_integer_lines"] == []
        )
        coarse = lab["original_count_only"]["named_old_continuous"]["bottom_over_charm"]
        assert coarse[1] < physical["bottom_over_charm"][0] < coarse[2]
        for (tag, arm), target in zip(lab["arms"].items(), expected, strict=True):
            out = arm["comparison"]
            assert out["rectangle"][1] <= target <= out["rectangle"][2]
            ratio = out["bottom_over_charm"]
            pdg = physical["bottom_over_charm"]
            assert max(ratio[1], pdg[1]) > min(ratio[2], pdg[2])
            bottom = out["bottom_MeV_using_charm"]
            assert max(bottom[1], physical["bottom"][1]) > min(
                bottom[2], physical["bottom"][2]
            )
        target = lab["target_nonadditivity_in_meter_units_from_charm"]
        assert 0.57 < target[1] < target[0] < target[2] < 0.594


def test_every_calibrated_rectangle_cancels_private_constituent_costs():
    rng = np.random.default_rng(8901)
    left, right = rng.normal(size=(2, 6))
    cells = 0.314 * (left[:, None] + right[None, :]) + 83.7
    gaps = []
    for i, j in combinations(range(6), 2):
        for a, b in combinations(range(6), 2):
            gaps.append(cells[i, a] - cells[i, b] - cells[j, a] + cells[j, b])
    np.testing.assert_allclose(gaps, 0.0, atol=6e-14)


def test_the_interferometer_phase_and_colour_have_independent_readouts():
    for delta in [-0.5, 0.27, 3.0]:
        psi = np.diag([1.0, np.exp(-1j * delta)]) @ bench.pulse(0.0)[:, 0]
        probabilities = [
            abs((bench.pulse(phi).conj().T @ psi)[1]) ** 2 for phi in (0.0, np.pi / 2)
        ]
        np.testing.assert_allclose(
            [1 - 2 * probabilities[0], 2 * probabilities[1] - 1],
            [np.cos(delta), np.sin(delta)],
            atol=1e-12,
        )
    lab = json.loads((bench.prior.HERE / "results.json").read_bytes())["labs"][0]
    for n in (1, 16, 79):
        eq = bench.colour_effects("FE", n, lab["bookings"], bench.FRAMES[1])
        np.testing.assert_allclose(eq[:, 1], 1.0, atol=2e-11)
        np.testing.assert_allclose(eq[:, 0].sum(), 1.0, atol=2e-11)
