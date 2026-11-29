"""Independent tests for active-mass inversion, the calibrated null, and geometry ambiguity."""
import json
from math import pi, sqrt

import numpy as np
import pytest

from model.experiments.mamenas_visser_family_measurements.assignments.gravity_mass.__main__ import (
    DUST, FACES, FILE, HERE, SEAM, SNAPSHOT, embedding, read, z_mass,
)


@pytest.fixture(scope="module")
def receipt():
    return read(FILE)


def test_exterior_inversion_and_unknown_physical_length():
    for mass in (-2., 0., 1/12, 19/132):
        z = sqrt((1-2*mass/2)/(1-2*mass/4))
        assert z_mass(z) == pytest.approx(mass, abs=1e-14)
        assert z_mass(z, 10., 20.) == pytest.approx(5*mass, abs=2e-14)
    with pytest.raises(ValueError):
        z_mass(1.5)


def test_held_area_and_exterior_records_on_same_dust(receipt):
    x = receipt["published_interval_echo_dust"]
    exposure = {"blank":0., "ordinary":1/12, "held":19/132, "half_collar_force":5/44,
                "blind_collar_work":19/132}
    for arm, mass in exposure.items():
        sizes = x["interior_area_inversions"][arm]
        error = []
        for n in (512, 2048, 8192):
            frames = sizes[str(n)]
            assert len({row["frame"] for row in frames}) == 10
            error.append(max(abs(o["area_mass_length"] - mass) for o in frames))
        if mass:
            assert error[0] / error[1] == pytest.approx(16, rel=.01)
            assert error[1] / error[2] == pytest.approx(16, rel=.01)
        assert error[-1] < 1.9e-8
    for arm, row in x["exterior_clock_inversions"].items():
        model = 19/132 if arm == "held" else (0. if arm == "blank" else 1/12)
        assert row["mass_length"] == pytest.approx(model, abs=3e-12)
        assert row["stamp_rounding_interval"][0] <= model <= row["stamp_rounding_interval"][1]
    assert abs(x["active_count_from_held_clock"] - 19/33) < 1e-11
    assert abs(x["active_count_from_held_area_after_coarse_ordinary_calibration"] - 19/33) < 5e-7
    blind = x["exterior_clock_inversions"]["light_alone_collar_blind"]
    assert blind["free_release_mass_length"] - blind["mass_length"] == pytest.approx(2/33, abs=1e-9)
    raw = read(DUST / "exterior_reader.json")
    for arm in ("blank", "ordinary", "held"):
        probes = raw["readouts"][arm]["released_clocks"]
        for date in ("1/16", "1/32"):
            assert probes["1"][date]["radius_ticks"] == probes["3"][date]["radius_ticks"]


def test_native_clock_material_and_rate_calibration(receipt):
    mv = receipt["native_MV_clock_material_comparison"]
    for row in mv:
        assert row["corrected_rate_interval"][0] < 1 < row["corrected_rate_interval"][1]
    on = {row["hand"]: row for row in mv if row["source_z_probability"] == .25}
    assert on["xy"]["A_over_B_interval"][0] > on["xz"]["A_over_B_interval"][1]
    assert on["xy"]["hypothetical_mass_length_interval"][1] < on["xz"]["hypothetical_mass_length_interval"][0]
    assert on["xy"]["applying_spherical_radii_2_4"] < -2.57


def test_native_clock_range_edges_and_polyhedral_volume(receipt):
    taps = read(SNAPSHOT)["cell"]
    v = receipt["native_MV_euclidean_radar_volume"]
    for arm, shape in v["observed"].items():
        coordinates = np.array(shape["vertices"])
        anchor = coordinates.mean(axis=0)
        # Independent tetrahedral-volume sum on all enrolled native faces.
        total = sum(abs(np.linalg.det(coordinates[list(f)] - anchor))/6 for f in FACES)
        assert total == pytest.approx(shape["volume"], abs=1e-12)
        assert abs(shape["solid_angle"] - 4*pi) < 1e-12
        for a, b in SEAM:
            bank = taps["source_chambers"][arm][f"{a}-{b}"]
            assert abs(np.linalg.norm(coordinates[a] - coordinates[b]) - bank["ticks"]/(2*bank["trials"])) < 1e-12
        assert shape["hull_face_set_matches"] is False and shape["hull_volume"] > shape["volume"]
    assert 0.24 < v["conditional_randomization"]["two_sided_p"] < 0.27
    lo, hi = v["homologous_volume_ratio_interval"]
    assert 0.976 < lo < 1 < hi < 1.024
    assert abs(v["observed_volume_difference"]) < .005
    assert v["observed"]["0.125"]["volume"] - v["hybrid_probe_substitution_volume"] > .1
    unit = embedding(np.ones(30))
    assert abs(unit["volume"] - 5*(3+sqrt(5))/12) < 1e-12
    assert unit["hull_face_set_matches"]


def test_same_measured_boundary_admits_distinct_bulk_volumes(receipt):
    v = receipt["native_MV_euclidean_radar_volume"]
    rows = v["same_measured_polyhedron_interior_metric"]["completions"]
    assert len({r["boundary_area"] for r in rows}) == 1
    assert rows[0]["proper_volume"] < rows[1]["proper_volume"] < rows[2]["proper_volume"]
    assert rows[1]["proper_volume"] == v["observed"]["0.125"]["volume"]
    screen = receipt["conformal_completions_of_same_screen"]
    assert {r["boundary_Ricci_scalar"] for r in screen} == {-12., 0., 12.}
    assert np.ptp([r["boundary_area"] for r in screen]) == 0
    assert receipt["native_interval_echo_flux_control"]["extra_flux_per_enclosed_rerouting"] == 0


def test_atlas_and_portable_source():
    a = read(HERE / "atlas.json")
    assert set(a) == {"lead","rows","finding"}
    assert all(len(row) == 2 and all(isinstance(s,str) for s in row) for row in a["rows"])
    frozen = json.loads(SNAPSHOT.read_text())["raw_sha256"]
    assert all(len(s) == 64 for s in frozen.values())
