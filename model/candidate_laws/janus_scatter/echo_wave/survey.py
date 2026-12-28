"""Audit both arm controls and score the return experiment from delivered pages."""
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from ...janus.fields.transit.erasure import contacts
from .blind import correlate, crossing, infer
from .detector import opposite
from .return_path import paths
from .survey_sensor import Log, matched


def blocks(directory, n, first, count, size=32):
    dtype = np.dtype([("seed", ">u4"), ("digest", "u1", 32),
                      ("words", "u1", (3, 3*n, 48 if n == 20 else 102))])
    for start in range(first, first+count, size):
        block = np.frombuffer((directory / f"{start}-survey.bin").read_bytes(), dtype=dtype)
        if block["seed"].tolist() != list(range(start, start+size)):
            raise ValueError(f"Different panel at {start}")
        yield block


def collect(directory, n, first, wiring, *, small=False):
    data = []
    digest, packets = sha256(), sha256()
    for block in blocks(directory, n, first, 2 if small else 1024, 2 if small else 32):
        digest.update(block["digest"].tobytes())
        packets.update(block.tobytes())
        live, fixed, sham = matched(block["words"], wiring)
        if np.any(live.x != fixed.x):
            raise ValueError("Unmatched proposed launches")
        data.append((live, fixed, sham))
    logs = [Log(*(np.concatenate(column) for column in zip(*parts, strict=True)))
            for parts in zip(*data, strict=True)]
    return digest.hexdigest(), packets.hexdigest(), logs


def strips(log):
    return log.when, log.x, log.fresh[:, :, 3:5].copy()


def survey(directory, n, *, small=False):
    first = {20: 54100000, 80: 54200000}[n]
    wiring = opposite(contacts(n))
    if small:
        # Non-panel implementation check only. Two releases cannot identify a chart.
        _, _, logs = collect(directory, n, first-100, wiring, small=True)
        return [paths(wiring, *log) for log in logs]
    calibration, packets, (live, _, sham) = collect(directory, n, first, wiring)
    edge, low, high = infer(*strips(live))
    muted = correlate(*strips(sham))
    if not np.array_equal(edge, wiring):
        raise ValueError("Inferred chart disagrees with delivered packets")
    result = dict(n=n, calibration=calibration, edge=edge.tolist(), weakest=low,
                  strongest_other=high, sham_max=int(muted.max()),
                  sham_links=int((muted > len(sham.x)/(2*sqrt(5))).sum()))
    result["validation"], held, (live, fixed, sham) = collect(directory, n, first+1024, wiring)
    result["packets"] = [packets, held]
    result["active"] = crossing(edge, *strips(live))
    result["sham"] = crossing(edge, *strips(sham))
    for label, log in (("live_paths", live), ("fixed_paths", fixed)):
        result[label] = paths(edge, *log)
    return result


if __name__ == "__main__":
    for size in (20, 80):
        record = survey(Path(sys.argv[1]), size, small="--small" in sys.argv)
        print(json.dumps(record, separators=(",", ":")))
