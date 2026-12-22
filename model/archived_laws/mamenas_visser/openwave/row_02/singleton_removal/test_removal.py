"""Independent exact label-path and center-shift checks of the calorimeter."""

import gzip
import json

import numpy as np

from .measure import ARCHIVE, HERE, SHAPE, decode, instrument, outcome_law, sources


def labelled_tap(rung):
    if rung == 0:
        return [(0, 0, 0, 1.0)]
    return [
        (sign, store, rung - store, 0.25)
        for sign in (0, 1)
        for store in (0, rung)
    ]


def exact_labels(edge, mark, clear):
    rails, _ = instrument(edge, "native")
    clear_prob = abs(rails[0][0].conj().T @ clear) ** 2
    mark_prob = abs(rails[1][0].conj().T @ mark) ** 2
    dist = np.zeros(SHAPE)
    for i, visible in enumerate(clear_prob):
        for j, occupied in enumerate(mark_prob):
            for a, n, rest, w in labelled_tap(j):
                for b, m, final, z in labelled_tap(rest):
                    dist[:, :, i, a, n, b, m, final] += visible * occupied * w * z / 4
    return dist


def test_archived_sources_full_law_and_offset():
    data = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    total = 0
    for _, edge, mark, clear in sources(data):
        law = outcome_law(edge, mark, clear, "native", "raw")
        np.testing.assert_allclose(law, exact_labels(edge, mark, clear), atol=3e-13, rtol=0)
        shifted = outcome_law(edge, mark, clear, "native", "raw", marked_offset=1)
        np.testing.assert_allclose(law, shifted, atol=3e-13, rtol=0)
        total += 1
    assert total == 18


def test_means_and_changed_law_on_original_denominators():
    data = json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes()))
    receipt = decode(data)
    assert receipt == json.loads((HERE / "results.json").read_text())
    radius = receipt["simultaneous_99_native_mean_radius_upper"]
    for label, reference in [("raw_collected_mean", .75), ("raw_residual_mean", .25),
                             ("raw_total_mean", 1.), ("displaced_clear_rung_mean", 1.)]:
        assert all(abs(bound - reference) < radius for bound in receipt[label])
    assert receipt["changed_law_cold_positive_fraction"][0] > .005
    assert receipt["origin_loss_equal_ground_centers"][1] < -receipt["simultaneous_99_origin_loss_radius_upper"]
    assert receipt["origin_loss_one_unit_higher_marked_ground"][0] > receipt["simultaneous_99_origin_loss_radius_upper"]
