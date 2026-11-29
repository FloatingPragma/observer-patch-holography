"""Independent raw-record checks against event-level conservation and source sign."""

import gzip
import json
from pathlib import Path

import numpy as np


def test_deliveries_and_signed_pair_contrast():
    here = Path(__file__).resolve().parent
    raw = json.loads(gzip.decompress((here / "transport_counts.json.gz").read_bytes()))
    n = raw["offers_per_pair"]
    events = raw["events"]
    deposit = np.array([e[3] for e in events])
    assert all(
        incident == remaining + received for incident, _, remaining, received in events
    )
    scales = json.loads((here / "results.json").read_text())
    cell = json.loads((here.parent / "conditioned_equilibrium/cell.json").read_text())
    for lab, clock in zip(raw["labs"], scales, strict=True):
        gaps = (
            np.array(clock["calibrated_radian_ranges"])
            .mean(1)
            .reshape(30, 2)[cell["matched"]]
        )
        work = {}
        for arm in lab["tables"]:
            table = np.array(arm["joint"])
            assert table.shape == (6, 4, len(events), len(events))
            assert np.all(table.sum((1, 2, 3)) == n)
            if arm["arm"] in ("cold", "separate"):
                assert not table[:, :, deposit > 0, :].any()
                assert not table[:, :, :, deposit > 0].any()
                continue
            prod = 0.0
            for edge in range(6):
                for group in range(4):
                    left, right = divmod(group, 2)
                    prod += (
                        (deposit @ table[edge, group] @ deposit)
                        * gaps[edge, left]
                        * gaps[edge, right]
                        / (6 * n)
                    )
            work[arm["name"], arm["a"]] = prod
        assert (
            work["fixed_volume", -1 / 32]
            < work["ordinary", 0]
            < work["fixed_volume", 1 / 32]
        )
        assert abs(work["fair_sign", -1 / 32] - work["ordinary", 0]) < 1e-5
