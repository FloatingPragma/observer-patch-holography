"""Count-only checks against disclosed, single-trial joint receiver records."""
import gzip
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_22.flux_work.geometry import geometry

HERE = Path(__file__).parent


def test_joint_endpoints_recovered_work_and_controls():
    result = json.loads((HERE / "results.json").read_bytes())
    g = geometry(0)
    pins = sorted(g["paths"].items())
    paths = [g["mask"](path) for _, path in pins]
    # One ordered pair of mobile sites, then a complete cold-receiver word per pin arm.
    dtype = np.dtype([("sites", "u1", 2), ("receiver", "<u4", len(pins))])
    raw = np.frombuffer(gzip.decompress((HERE / "records.bin.gz").read_bytes()), dtype=dtype)
    banks = raw.reshape(len(result["seed_by_station"]), len(result["stops"]), -1)
    assert banks.shape[-1] == result["starts_per_station"]
    for station, visits in zip(result["seed_by_station"], banks):
        for step, records in zip(result["stops"], visits):
            site_a, site_b = records["sites"].T
            assert np.all(site_a != site_b)
            baseline = records["receiver"][:, 0]
            # Compute the measured charge divergence by its thirty terminal link signs.
            vertex = np.zeros((len(baseline), g["n"]), np.uint8)
            for e, (u, v) in enumerate(g["edges"]):
                odd = (baseline >> e) & 1
                vertex[:, u] ^= odd.astype(np.uint8)
                vertex[:, v] ^= odd.astype(np.uint8)
            assert np.all(vertex.sum(axis=1) == 2)
            assert np.all(vertex[np.arange(len(records)), site_a] == 1)
            assert np.all(vertex[np.arange(len(records)), site_b] == 1)
            base_work = np.array([int(w).bit_count() for w in baseline])
            for d, path in pins:
                row = result["stations"][str(station)][str(step)][str(d)]
                received = records["receiver"][:, d]
                assert np.all((received ^ baseline) == paths[d])
                assert g["boundary"](paths[d]) == (1 ^ (1 << path[-1]))
                screened = ((site_a == 0) & (site_b == path[-1])) | ((site_b == 0) & (site_a == path[-1]))
                w = np.array([int(word).bit_count() for word in received])
                assert screened.sum() == row["both_pins_screened"]
                assert np.sum(screened & (w > 0)) == row["screened_with_receiver_still_positive"]
                assert np.mean(w - base_work) == row["paired_excess"]
                assert row["screen_interval"][0] <= row["exact_screen_probability"] <= row["screen_interval"][1]
                assert abs(row["paired_excess"] - row["exact_excess"]) <= 2*d*result["frequency_radius"] + 1e-12
                assert row["no_auxiliary_charge_work"] == d
                parked = result["stations"][str(station)]["0"][str(d)]["paired_excess"]
                assert row["parked_writer_excess"] == parked
