from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import json

import numpy as np
import pytest

from model.candidate_laws.interval_echo.openwave.row_11_spectrum.conjugate_flight.measure import (
    LAW,
    seam_data,
)
from model.experiments.interval_echo_defect_catalogue.particle_search import study
from model.experiments.interval_echo_defect_catalogue.particle_search.port_resolution import compatible_shapes
from model.experiments.interval_echo_defect_catalogue.particle_search.shared_recoil import (
    common_zero,
)
from model.experiments.interval_echo_defect_catalogue.__main__ import species_lookup


@pytest.mark.parametrize(
    "word,opponent,needed",
    [
        ("221111111000", "112111211000", 3),
        ("211121201000", "112112021000", 4),
    ],
)
def test_hidden_orientation_lookup_preserves_ties_until_the_deciding_aperture(word, opponent, needed):
    labels = [r[0] for r in json.loads(study.CENSUS.read_bytes())["shapes"]]
    assert opponent in compatible_shapes(labels, word, needed - 1)
    assert compatible_shapes(labels, word, needed) == [word]


def test_each_conjugate_and_colour_channel_retains_its_observer_read():
    shortlist = json.loads(study.SHORTLIST.read_text())
    path = study.HERE.parent / "catalogue.json"
    for channel in shortlist["charge_channels"]:
        for name in (channel["label"], *channel["aliases"]):
            found = species_lookup(name, path)
            assert found["elementary_candidate"]["id"] == channel["family"]
            assert (
                found["selected_channel"]["SM_target_charge_in_e"] == channel["charge"]
            )
            assert found["selected_channel"]["observer_record"] == channel["record"]
            assert found["elementary_candidate"]["id"] in next(
                group["members"]
                for group in shortlist["group_tests"].values()
                if group["title"] == found["group_test"]["group"]
            )
    for name, direction in shortlist["gluon_basis"].items():
        found = species_lookup(name, path)
        assert (
            found["id"] == "pc-gluon" and found["selected_colour_current"] == direction
        )
        assert found["group_test"]["group"] == "Gauge bosons"


def test_common_recoil_offset_on_relativistic_lines_with_shifted_clock():
    # Both squared-energy increments equal 16: 3 -> 5 and 15/2 -> 17/2.
    physical = (Q(3), Q(5), Q(15, 2), Q(17, 2))
    for zero in (Q(0), Q(-11), Q(173, 5)):
        measured = [e - zero for e in physical]
        assert common_zero(*[(e, e) for e in measured]) == (zero, zero)
        boxes = [(e - Q(1, 1000), e + Q(1, 1000)) for e in measured]
        lo, hi = common_zero(*boxes)
        assert lo <= zero <= hi


@pytest.mark.parametrize("kappa", [4, 8])
def test_native_gate_and_every_small_ring_inventory(kappa):
    native, _ = seam_data(kappa)
    order = LAW.SRC
    identity = np.eye(len(order))
    swap = identity[:, [order.index((b, a)) for a, b in order]]
    cost = np.array([kappa * (a - b) ** 2 for a, b in order])
    np.testing.assert_allclose(
        native, np.diag(cost) + (identity - swap) / 2, atol=2e-14
    )
    for n in (3, 4, 5):
        by_inventory = defaultdict(list)
        for word in product(range(3), repeat=n):
            if sum(word) == n - 1:
                by_inventory[word.count(0), word.count(2)].append(word)
        bounds = study.ring_envelopes(n, kappa)
        for kind, words in by_inventory.items():
            index = {w: i for i, w in enumerate(words)}
            h = np.zeros((len(words), len(words)))
            lo, hi = [], []
            for i, word in enumerate(words):
                diagonal = unlike = 0
                for j in range(n):
                    k = (j + 1) % n
                    a, b = word[j], word[k]
                    column = order.index((a, b))
                    h[i, i] += native[column, column]
                    diagonal += kappa * (a - b) ** 2
                    if a != b:
                        changed = list(word)
                        changed[j], changed[k] = b, a
                        h[index[tuple(changed)], i] += native[
                            order.index((b, a)), column
                        ]
                        unlike += 1
                lo.append(diagonal)
                hi.append(diagonal + unlike)
            assert bounds[kind] == [len(words), min(lo), max(hi)]
            levels = np.linalg.eigvalsh(h)
            assert min(lo) - 1e-10 <= levels.min() <= levels.max() <= max(hi) + 1e-10


def test_selection_counts_include_both_exact_endpoints():
    values = [0, 1, 2, 4, 7, 9, 12]
    windows = {"equal": (Q(3), Q(3)), "band": (Q(3, 2), Q(4))}
    result = study.scan_levels(values, Q(3), windows)
    triples = [study.gap_ratio(list(map(Q, t))) for t in combinations(values, 3)]
    assert result["matches"] == {
        k: sum(lo <= v <= hi for v in triples) for k, (lo, hi) in windows.items()
    }


def test_signed_endpoint_counts_and_generation_ties():
    candidates = json.loads(study.SHORTLIST.read_bytes())["candidates"]
    counts = json.loads(study.WALL.read_bytes())["held"]
    endpoints = study.signed_endpoint_screen(counts, candidates)["endpoints"]
    for end, shift, ids in [
        ("positive", "-2", ["u", "c", "t"]),
        ("negative", "1", ["d", "s", "b"]),
    ]:
        assert endpoints[end]["compatible_particle_targets"] == ids
        for out, sign in zip(endpoints[end]["per_probe_sign"], (1, -1), strict=True):
            expected = counts["samples"][f"{shift}_{sign}"]["simultaneous_interval"]
            np.testing.assert_allclose(out, expected, atol=1e-10, rtol=0)
    dictionary = json.loads(study.DICTIONARY.read_bytes())
    result = study.screen_current_dictionary(dictionary, candidates)
    masks = result["fermion_masks"]
    for a, b, c, size in [
        ("u", "c", "t", 6),
        ("d", "s", "b", 6),
        ("e", "mu", "tau", 2),
        ("nue", "numu", "nutau", 1),
    ]:
        assert masks[a] == masks[b] == masks[c]
        assert len(masks[a]["particle"]) == len(masks[a]["conjugate"]) == size
        assert set(masks[a]["particle"]).isdisjoint(masks[a]["conjugate"])
    assert result["neutral_weak_singlet_masks"] == [0, 31]
    assert result["bosons_by_centre_class"]["0"] == ["B", "G", "W"]
    counts["samples"]["unit_1"]["counts"] = {
        axis: [0, 0, counts["shots"], 0] for axis in ("x", "y")
    }
    with pytest.raises(ValueError, match="do not resolve a phase"):
        study.signed_endpoint_screen(counts, candidates)


def test_boson_receiver_reductions_keep_reference_and_quiet_trials():
    photon = json.loads(study.PHOTON.read_bytes())
    board = next(b for b in photon["boards"] if b["side"] == 4)
    reduced = study.photon_receiver(photon)
    for got, original in zip(reduced, board["two_time_local_receiver"], strict=True):
        assert got["enrollments_per_sign"] == 2**49
        assert np.isclose(
            got["positive_minus_negative"],
            original["counts_positive_minus_negative"],
            rtol=1e-12,
            atol=1e-18,
        )
        assert np.isclose(
            got["standard_error"],
            original["standard_error_of_count_difference"],
            rtol=1e-12,
            atol=0,
        )
    assert abs(reduced[0]["positive_minus_negative"]) < reduced[0]["standard_error"]
    scalar = json.loads(study.SCALAR.read_bytes())
    held = next(row for row in scalar["lines"] if row["name"] == "held")
    actual = study.held_scalar_line(scalar)
    for field, fair in [("measured", False), ("fair_gain_control", True)]:
        original = next(
            e
            for e in held["estimates"]
            if e["orientation"] == "epsilon" and e["fair_gain"] == fair
        )
        np.testing.assert_allclose(actual[field], original["ratio"], rtol=0, atol=1e-12)
