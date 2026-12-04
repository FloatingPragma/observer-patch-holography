"""Replay checks retain every booked input and exact observer record."""

import json
from math import inf, nan, nextafter

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.rim_capacity import (
    crossings,
    marked_material,
)


@pytest.mark.parametrize(
    "study,name,path,tolerance",
    [
        (crossings, "crossings.json", ("reference_controls", 1, "crossing_area"), 1e-14),
        (marked_material, "marked-material.json", ("contrast_gain_by_guard_load", 1, 2), 2e-16),
    ],
)
def test_platform_roundoff_and_changed_measurements(study, name, path, tolerance):
    replay = json.loads((study.HERE / name).read_bytes())
    parent = replay[path[0]][path[1]]
    value = parent[path[2]]
    parent[path[2]] = nextafter(value, inf)
    study.verify(replay)
    for changed in (value + 2 * tolerance, inf, nan):
        parent[path[2]] = changed
        with pytest.raises(ValueError):
            study.verify(replay)


@pytest.mark.parametrize(
    "path,change",
    [
        (("observed", "paths", "1", "paths"), 18),
        (("observed", "aperture_word_count"), 12.0),
        (("reference_controls", 0, "semiaxes", 0), True),
        (("equal_volume_round_balls", 1, "curvature"), nextafter(0.5, inf)),
        (("observed", "paths", "1", "equal_home_exit_fraction"), "10/24"),
        (("manifest_sha256", "level202-r3000"), "0" * 64),
    ],
)
def test_crossing_counts_types_inputs_and_source_commitment(path, change):
    replay = json.loads((crossings.HERE / "crossings.json").read_bytes())
    parent = replay
    for key in path[:-1]:
        parent = parent[key]
    parent[path[-1]] = change
    with pytest.raises(ValueError):
        crossings.verify(replay)


def test_material_exact_coefficients_threshold_shape_and_keys():
    path = marked_material.HERE / "marked-material.json"
    for field, change in (
        ("closed_bond_gain_abs_bound", nextafter(1e-13, inf)),
        ("response_coefficients_t0_t2_t4_t6_by_guard_load", [["0"] * 4] * 3),
        ("contrast_gain_by_guard_load", [[0.0] * 3]),
    ):
        replay = json.loads(path.read_bytes())
        replay[field] = change
        with pytest.raises(ValueError):
            marked_material.verify(replay)
    replay = json.loads(path.read_bytes())
    del replay["conditional_guard_profiles"][str(marked_material.PRIVATE)]["held"]
    with pytest.raises(ValueError):
        marked_material.verify(replay)


@pytest.mark.parametrize("corrupt", ["NaN", '1e-13, "closed_bond_gain_abs_bound": 1e-13'])
def test_ambiguous_or_nonfinite_saved_receipt(monkeypatch, corrupt):
    path = marked_material.HERE / "marked-material.json"
    original = path.read_text(encoding="utf-8")
    damaged = original.replace('"closed_bond_gain_abs_bound": 1e-13', f'"closed_bond_gain_abs_bound": {corrupt}')
    monkeypatch.setattr(type(path), "read_text", lambda self, encoding: damaged)
    with pytest.raises(ValueError):
        marked_material.verify(json.loads(original))
