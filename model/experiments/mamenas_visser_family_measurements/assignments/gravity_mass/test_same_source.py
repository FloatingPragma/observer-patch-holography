import hashlib
import json

import numpy as np
import pytest

from model.experiments.mamenas_visser_family_measurements.assignments.gravity_mass import same_source as meter
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere


@pytest.fixture(scope="module")
def experiment():
    return json.loads(meter.FILE.read_text())


def test_archive_word_and_orientation_formula(experiment):
    excerpt = json.loads(sphere.EXCERPT.read_text())
    archived = json.loads((rest.HERE / "results.json").read_text())
    assert experiment["source_file_sha256"] == hashlib.sha256(sphere.EXCERPT.read_bytes()).hexdigest()
    assert experiment["ports"] == archived["ports"] == [1, 2, 4, 10]
    for lab in experiment["labs"]:
        for mesh, panel in lab["meshes"].items():
            for port, row in panel["ports"].items():
                k, sector = int(port), row["sector"]
                assert sphere.first_word(excerpt)[k] == sector
                assert sphere.first_word(excerpt)[row["first_opposite_sector_neighbour"]] != sector
                unit, fired = rest.material(sphere.steps(excerpt), k, sector, panel["frozen_contrast"])
                axis, circular, _ = rest.modes(unit)
                assert row["fired_word"] == fired
                for name, v in (("xy", [1,1,0]), ("xz", [1,0,1])):
                    v = np.array(v) / np.sqrt(2)
                    exact = (3*abs(np.vdot(v, axis))**2 - 1) / 4
                    assert np.isclose(exact, (abs(np.vdot(v, axis))**2 - abs(np.vdot(v, circular[:,0]))**2)/2)
                    estimate = row["clocks"][name]["excess_minus_rate"]
                    assert estimate[1] <= exact <= estimate[2]


def test_held_anchor_ratios_and_opposite_sector_spacing(experiment):
    assert experiment["new_clock_banks"] + experiment["new_radar_banks"] + experiment["reused_phase_banks"] <= 512
    checks = 0
    for lab in experiment["labs"]:
        for mesh, panel in lab["meshes"].items():
            for port, row in panel["ports"].items():
                for name in ("xy", "xz"):
                    m = row["clocks"][name]
                    if port != "1":
                        assert not m["agrees_with_standing_ratio"]
                        assert not m["absolute_ratio_agrees"]
                        checks += 1
                    assert m["single_mesh64_agrees"] == (port == "1" and mesh == "64")
                for name, exact in (("opposite_sector",0.), ("axial_matched",.5)):
                    interval = row["clocks"][name]["excess_minus_rate"]
                    assert interval[1] <= exact <= interval[2]
                for reading in row["opposite_sector_two_mark_radar"].values():
                    lo, hi = reading["distance_interval"]
                    assert lo < 1 < hi
    assert checks == 24
