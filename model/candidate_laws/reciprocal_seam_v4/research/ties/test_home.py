"""Separate controls for the actual journal and the predicted shot variation."""

from model.candidate_laws.reciprocal_seam_v4.research.ties import home


def test_strict_opening_and_home_receipts():
    r = home.run()
    assert r["archived_observer_0"] == [
        dict(origin=1, load=2, version=2, supplier=3),
        dict(origin=3, load=0, version=1, supplier=3),
    ]
    assert r["archived_endpoints_shot_0"] == [
        dict(owner=i, settled_load=1, outward_change=0) for i in (1, 3)
    ]
    assert r["simulated_shot_1_outward_changes_1_3"] == [3, -3]
    assert (
        r["journal_sha256"]
        == "2c49ff1f22d1abb925fd3cb4db321ba4888d15e61bf02d286f6350aff5207db0"
    )
