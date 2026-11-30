import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_08.conserved_readings import archive


@pytest.mark.parametrize("word", [-3, 8195, False, 3.0])
def test_unretained_sector_words_obey_the_same_twelve_port_alphabet(word):
    data, _ = archive.load()
    region = data["levels"]["12"]
    enrolled = {cell["cell"] for cell in region["cells"]}
    address = next(i for i in range(len(region["initial_words"])) if i not in enrolled)
    region["initial_words"][address] = word
    with pytest.raises(ValueError, match="twelve port bits"):
        archive.inventory(data, json.loads(archive.MANIFEST.read_bytes()))


def test_nonfinite_ray_cannot_return_a_polarization():
    rays = np.column_stack((archive.reference.X, archive.reference.Y))
    rays[1, 0] = np.nan
    with pytest.raises(ArithmeticError, match="polarization probability"):
        archive.polarizations(rays)


@pytest.mark.parametrize(("probability", "bit"), [(np.nan, 0), (np.inf, 1), (-0.1, 0), (1.1, 1)])
def test_invalid_probability_cannot_reproduce_a_reader_bit(probability, bit):
    with pytest.raises(ValueError, match="reader probability"):
        archive.compare_bits([bit], probability, 17, 0, [1])


@pytest.fixture(scope="module")
def comparison():
    return archive.run()


def test_complete_enrollments_and_released_reads(comparison):
    summary = comparison["summary"]
    assert [sum(c["level"] == level for c in comparison["cells"]) for level in (12, 13)] == [25, 25]
    assert summary["neighbor_cases"] == {
        "ordered_00": 616, "ordered_01": 295, "ordered_10": 278, "ordered_11": 311,
    }
    assert summary["checked_original_polarization_bits"] == 3600
    assert summary["checked_original_internal_comparison_signs"] == 3000
    assert summary["internal_bookings"] == 3000
    assert summary["local_gateway_visits"] == 1200
    for cell in comparison["cells"]:
        assert len({tuple(row["ports"]) for row in cell["edges"]}) == 30


def test_original_reader_and_sector_discrimination_keep_complements(comparison):
    maxima = np.zeros(2)
    for cell in comparison["cells"]:
        for row in cell["edges"]:
            unlike = row["sectors"][0] != row["sectors"][1]
            assert row["ordinary_ideal_sector_tv"] == int(unlike)
            assert row["retained_first_tv"] == 0
            ab = np.asarray(row["ordinary_original_polarization_banks"])
            ba = np.asarray(row["ordinary_reversed_polarization_banks"])
            assert ab.shape == ba.shape == (2, 2, 2)
            np.testing.assert_allclose(ab.sum(axis=(1, 2)), 1, atol=1e-14)
            np.testing.assert_allclose(ba.sum(axis=(1, 2)), 1, atol=1e-14)
            tv = np.abs(ab-ba).sum(axis=(1, 2))/2
            np.testing.assert_allclose(row["ordinary_polarization_tv_after_each_sweep"], tv)
            if not unlike:
                np.testing.assert_array_equal(tv, [0, 0])
            maxima = np.maximum(tv, maxima)
    np.testing.assert_allclose(maxima, [.99685955388165]*2, rtol=0, atol=1e-12)


def test_inventory_rejects_relabelled_parent_and_missing_seam_cohort():
    data, _ = archive.load()
    manifest = json.loads(archive.MANIFEST.read_bytes())
    digest = data["source_files"].pop("L12.internal2")
    with pytest.raises(ValueError, match="inventory"):
        archive.inventory(data, manifest)
    data["source_files"]["L12.internal2"] = digest
    data["levels"]["13"]["cells"].pop()
    with pytest.raises(ValueError, match="cohort"):
        archive.inventory(data, manifest)


def test_changed_recorded_gateway_click_is_detected():
    data, _ = archive.load()
    cell = data["levels"]["12"]["cells"][0]
    raw = bytearray.fromhex(cell["cell_bytes_hex"]["external2"])
    raw[0] ^= 0x10
    cell["cell_bytes_hex"]["external2"] = raw.hex()
    with pytest.raises(ValueError, match="polarization read"):
        archive.sweep_cuts(cell)


def test_invalid_incident_stock_cannot_generate_an_internal_sign(monkeypatch):
    data, _ = archive.load()
    monkeypatch.setattr(archive.reference, "X", np.full_like(archive.reference.X, np.nan))
    with pytest.raises(ArithmeticError, match="internal comparison probability"):
        archive.sweep_cuts(data["levels"]["12"]["cells"][0])


@pytest.mark.parametrize("sweep,byte,mask,tag", [("internal", 2, 1, 1), ("internal2", 3, 32, 221)])
def test_changed_comparison_fails_before_its_posting(sweep, byte, mask, tag):
    data, _ = archive.load()
    cell = data["levels"]["12"]["cells"][0]
    raw = bytearray.fromhex(cell["cell_bytes_hex"][sweep])
    raw[byte] ^= mask
    cell["cell_bytes_hex"][sweep] = raw.hex()
    with pytest.raises(ValueError, match=f"internal comparison sign differs at cell 0, tag {tag}$"):
        archive.sweep_cuts(cell)
