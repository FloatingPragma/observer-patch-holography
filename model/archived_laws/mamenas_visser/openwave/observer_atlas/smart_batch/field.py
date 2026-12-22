"""Try to attach an independently ranged interior receiver to the original charge screen."""

import numpy as np

from model.executable_model import federation
from ...row_20.boundary_arrival import transfer as bench
from ...row_20.ranged_field.metrology import pulse
from .records import digest

SEEDS = (302001, 302003)


def acquire():
    prior = bench.HERE / "transfer.json"
    boards = []
    for level in range(3):
        board = federation(level)
        sites = bench.unit(bench.triangles(level).sum(axis=1))
        bench.angle_chart(
            board, level
        )  # Check that the survey incidence matches the booked seams.
        remote = int(np.argmin(sites @ sites[0]))
        reference = 12 * remote
        points = sites[np.arange(board.n) // 12]
        a, b = np.asarray(board.external).T
        # In this survey the ports of a cell share its owner's direction. Treating
        # even external links as straight segments gives their deepest penetration.
        seam_min = np.linalg.norm((points[a] + points[b]) / 2, axis=1)
        direct_mid = float(np.linalg.norm((points[0] + points[reference]) / 2))
        assert seam_min.min() > direct_mid
        station_rows = []
        for seed in SEEDS:
            rng = np.random.default_rng(np.random.SeedSequence([seed, level]))
            # The ray's distant end is enrolled as a positive relay challenge.
            # Inventory every documented end-point, keeping the cut and erasure bins.
            bank, _ = pulse(board, rng)
            private = np.asarray(bank["true_key_by_response_zero_one_erasure"])
            assert private[:, 0, 1].sum() == private[:, 1, 0].sum() == 0
            assert bank["cut_returns_erasures"] == [0, int(private[reference].sum())]
            route = [reference]
            while route[-1]:
                route.append(bank["parent"][route[-1]])
            assert bank["roundtrip_epochs"][reference] == 2 * (len(route) - 1)
            station_rows.append(
                {
                    "seed": seed,
                    "antipode_route": route[::-1],
                    "antipode_roundtrip_clock": bank["roundtrip_epochs"][reference],
                    "receiver_inventory": bank,
                }
            )
        boards.append(
            {
                "carrier": board.name,
                "registered_ports": board.n,
                "source": 0,
                "antipodal_reference": reference,
                "survey_radius_of_chord_midpoint": direct_mid,
                "minimum_survey_seam_chord_radius": float(seam_min.min()),
                "independently_ranged_interior_receivers": 0,
                "stations": station_rows,
            }
        )
    assert boards[-1]["antipodal_reference"] == 2496
    return {"prior_charge_work_sha256": digest(prior), "boards": boards}
