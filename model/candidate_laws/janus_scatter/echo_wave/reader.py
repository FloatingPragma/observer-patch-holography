"""Audit matched contact words and retain integer score statistics only."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...janus.fields.transit.erasure import contacts
from .detector import clocks, opposite, scores, stopping, unpack, verdict


def batches(directory, level, literal, *, small=False):
    first, count, n, length = ((53800000, 2048, 20, 48), (53900000, 1024, 80, 102))[level]
    if small:
        first -= 100
        count = 2
    yield from paired_blocks(directory, first, count, n, length, literal)


def paired_blocks(directory, first, count, n, length, literal):
    dtype = np.dtype([("seed", ">u4"), ("digest", "u1", 32),
                      ("words", "u1", (2, 3*n, length))])
    for seed in range(first, first+count, 32):
        buf = (directory / f"{seed}-{int(literal)}.bin").read_bytes()
        rows = np.frombuffer(buf, dtype=dtype)
        if rows["seed"].tolist() != list(range(seed, seed+min(count, 32))):
            raise ValueError(f"Different panel at {seed}")
        yield rows


def summary(directory, level, literal, *, small=False):
    near = contacts(20*4**level)
    edge = opposite(near)
    digest = sha256()
    lag_four = 0
    values = [[], []]
    counts, decisions, stops, mismatches = [0, 0], [0, 0], [0, 0], 0
    for batch in batches(directory, level, literal, small=small):
        digest.update(batch["digest"].tobytes())
        paths = []
        for j in (0, 1):
            pages = unpack(batch["words"][:, j], edge)
            if j == 0:
                reference = pages
            elif (np.any(reference[:, :, 0] != pages[:, :, 0])
                  or np.any((reference ^ pages) & 2)):
                raise ValueError("Unmatched preparation or second signs")
            x = verdict(pages[:, :, 0])
            fresh = verdict(pages[:, edge, 1::3])
            scores_now = scores(x, fresh, edge)
            if not j and not literal:
                lag_four += int((x*fresh[:, :, 4]).sum())
            pairs, turns, marks, path = clocks(pages, edge, j == 0, literal)
            mark_hist, at_mark = stopping(scores_now, marks)
            paths.append(path)
            counts[j] += pairs
            decisions[j] += turns
            stops[j] += mark_hist
            values[j].append(np.column_stack((scores_now, at_mark)))
        mismatches += int(np.count_nonzero(paths[0] != paths[1]))
    if not literal and mismatches:
        raise ValueError("Echo changed the matched routes")
    out = []
    for j in (0, 1):
        a = np.concatenate(values[j])
        out.append(dict(reverse=j == 0, pairs=counts[j].tolist(),
                        steering=decisions[j].tolist(), marks=stops[j].tolist(),
                        sums=a.sum(axis=0).tolist(),
                        differences=((a[::2]-a[1::2])**2).sum(axis=0).tolist()))
    return dict(n=len(near), literal=literal, count=len(a), digest=digest.hexdigest(),
                different_routes=mismatches, arms=out, lag_four=lag_four if not literal else None)


if __name__ == "__main__":
    for raw in (True, False):
        for size in (0, 1):
            record = summary(Path(sys.argv[1]), size, raw, small="--small" in sys.argv)
            print(json.dumps(record, separators=(",", ":")))
