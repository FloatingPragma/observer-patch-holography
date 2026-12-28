"""Acquire both complete source menus and retain compact bilateral work counts."""

from argparse import ArgumentParser
from collections import defaultdict
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from shoot import DOSES, acquire  # noqa: E402
from read_resistance import GATES, RING, calibration, clearance, load, site_books  # noqa: E402


def collect():
    raw = acquire(((1502, range(16)), (1501, range(16))))
    original = load(HERE / "measured-books.json.gz")
    # These were separate acquisitions. Check every initial local word, door
    # and amount on their overlapping source settings before compression.
    assert all(raw[k] == arm for k, arm in original.items())
    ids, edges, *_ = calibration()
    compact = {}
    for key, arm in raw.items():
        seed, mask = map(int, key.split("/"))
        sites = site_books(seed, mask)
        output = {}
        for donor in RING + GATES:
            accum = defaultdict(bytearray)
            exposures = {}
            for amount in DOSES:
                shot = arm[str(donor)][str(amount)]
                paid = clearance(ids, edges, sites, shot, donor, amount, accum)
                # Each issuing word advances its door, each receiving word
                # identifies its sender in that home's own priority order.
                counters = {}
                for h in RING + GATES:
                    buckets = np.bincount(
                        np.frombuffer(accum[h], dtype=np.uint8) & 7, minlength=6
                    ).tolist()
                    assert len(buckets) == 6 and sum(buckets[:3]) == paid[h]
                    counters[str(h)] = buckets
                base = original[f"{seed}/0"][str(donor)][str(amount)]["issuesU16LE"]
                old = np.frombuffer(bytes.fromhex(base), dtype="<u2").astype(np.int32)
                new = np.frombuffer(
                    bytes.fromhex(shot["issuesU16LE"]), dtype="<u2"
                ).astype(np.int32)
                delta = new - old
                assert delta.min() >= -32768 and delta.max() < 32768
                exposures[str(amount)] = dict(
                    clockPorts=counters,
                    deltaIssuesI16LE=delta.astype("<i2").tobytes().hex(),
                )
            output[str(donor)] = exposures
        compact[key] = output
    return compact


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "panel-books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both complete source menus and all 1,152 twelve-observer exposures reproduced."
    )
