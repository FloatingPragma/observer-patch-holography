"""Read the separated work and occupied inventory from the raw four-load records."""

import gzip
import json
from math import isclose
from pathlib import Path

import numpy as np

RECEIPT = Path(__file__).with_name("records.json.gz")


def test_raw_dials_and_local_switch_records():
    report = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    geometry = report["geometry"]
    assert geometry["owner_hops"] > 2 * geometry["layer_horizon"] + 1
    starts = report["starts_per_bank"]
    clear, marked = report["dial_clock_gaps"]
    dial = np.array([0, clear, 2 * clear, 0, marked, 2 * marked])
    energy = dial[:, None] + dial[None, :]
    shape = tuple(report["receiver_shapes"]["terminal"])
    for sample in report["station_records"]:
        for prep in sample["cohorts"].values():
            for load, bank in prep["loads"].items():
                before = np.zeros(6**4, dtype=np.int64)
                after = np.zeros(int(np.prod(shape)), dtype=np.int64)
                for j, n in bank["incoming_counts"]:
                    before[j] = n
                for j, n in bank["terminal_counts"]:
                    after[j] = n
                    _, _, a, c, b, d = np.unravel_index(j, shape)
                    assert int(a >= 3) + int(c >= 3) == int(load[0])
                    assert int(b >= 3) + int(d >= 3) == int(load[1])
                assert before.sum() == after.sum() == starts
                before = before.reshape((6,) * 4)
                after = after.reshape(shape)
                assert bank["switch_rungs_borrowed_and_recovered"] == [
                    int(after[1, :, ...].sum()),
                    int(after[:, 1, ...].sum()),
                ]
                for side, initial, final in (
                    ("A", before.sum(axis=(2, 3)), after.sum(axis=(0, 1, 4, 5))),
                    ("B", before.sum(axis=(0, 1)), after.sum(axis=(0, 1, 2, 3))),
                ):
                    meter = bank["local_dial_means"][side]
                    assert isclose((energy * initial).sum() / starts, meter["incoming"])
                    assert isclose((energy * final).sum() / starts, meter["outgoing"])
            lo, hi = prep["connected_work"][
                "final_mixed_with_independent_clock_calibration"
            ]
            assert lo <= 0 <= hi
    assert all(
        row["mixed_interval"][1] < 0 for row in report["shared_receiver_control"]
    )
