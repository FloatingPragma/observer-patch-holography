import json

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from . import __main__ as lab


def test_native_and_paper_response_and_face_identity():
    a, b, c = (0, 1, 2)
    for name, ranks in (
        ("registered", (6, 6)),
        ("paper", (12, 11)),
        ("traceless", (11, 11)),
    ):
        ds = lab.current(name)
        assert (lab.rank(ds), lab.rank(lab.public_generators(ds))) == ranks
        ab = (ds[a] + ds[b]) / 2
        bc = (ds[b] + ds[c]) / 2
        ca = (ds[c] + ds[a]) / 2
        np.testing.assert_allclose(ab + ca - bc, ds[a], atol=1e-14)
    _, v = mv.port_vectors()
    assert np.linalg.matrix_rank(v) == 3
    assert (
        lab.gauge_phase_control(lab.current("paper"), lab.current("traceless"))[
            "max_phase_adjusted_kraus_discrepancy"
        ]
        < 1e-12
    )


def test_rank_lower_and_reference_reads():
    results = json.loads((lab.HERE / "tangent.json").read_text())
    for x in results["panels"]:
        assert x["certified_minimum_tangent_rank"] == (
            6 if x["current"] == "registered" else 11
        )
    reference = json.loads((lab.HERE / "reference.json").read_text())
    for x in reference["panels"]:
        want = -mv.THETA / 12 if x["model"] == "paper" and x["sector"] == 0 else 0
        lo, hi = x["joint_interval"]
        assert lo < want < hi
        if want:
            assert hi < 0


def test_counted_polarization_and_multiplets():
    data = json.loads((lab.HERE / "results.json").read_text())
    assert data["carrier"]["multiplicity_1_3_3prime_5"] == [1] * 4
    assert sum(c["size"] for c in data["carrier"]["classes"]) == 60
    for reader in data["labs"]:
        for cl, row in zip(
            data["carrier"]["classes"], reader["fixed_address_returns"], strict=True
        ):
            lo, hi = row["joint_99pct_for_10_address_rates"]
            assert lo <= cl["fixed_addresses"] / 12 <= hi
        for group in reader["spin_panels"]["registered"]:
            assert all(
                x["joint_interval"][0] < 0 < x["joint_interval"][1] for x in group
            )
        y = next(
            x
            for x in reader["spin_panels"]["paper"][0]
            if x["linear_launch"] == 1 and x["ordered_circular_axes"] == [1, 2]
        )
        assert y["joint_interval"][0] > 0.14


def test_five_seam_spectral_comparison():
    data = json.loads((lab.HERE / "lines.json").read_text())
    for r in data["arms"]:
        assert r["positive_addressed_transitions"] == 12 * 31 * 2 * 3
        assert r["global_span"] < data["PDG_muon_over_electron"]
        assert r["greatest_span_one_common_word"] <= r["global_span"] + 1e-9
        for reader in r["independent_labs"]:
            lo, hi = reader["span_interval"]
            assert lo < r["global_span"] < hi
    assert data["arms"][1]["global_span"] < 10
