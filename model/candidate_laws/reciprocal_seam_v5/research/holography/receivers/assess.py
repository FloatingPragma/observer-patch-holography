"""Finite scope of a three-coordinate receipt chart and its seven-receiver extension."""

import argparse
import json
from pathlib import Path

import numpy as np

from .stream import HERE, PANEL, PIN, ROW, decode, digest, inputs

HASH = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"


def record(z):
    signs = [int(v[0]) for v in decode(np.array([z]))]
    c, b, packed = map(int, (z["c"], z["b"], z["reports"]))
    return {
        "key": int(z["k"]),
        "versions": [c, *[c - v for v in signs[:3]], b, b - signs[3], b - signs[4]],
        "load": packed & 3,
        "ports": [(packed >> (2 + 2 * k)) & 3 for k in range(7)],
    }


def census(p):
    assert __debug__ and digest(p) == HASH
    _pairs, d, rec = inputs()
    D = int(d[0, 4])
    assert D == 3728 and d[0, 5] == D - 1 and d[0, 6] == D + 1
    data = np.memmap(p, dtype=ROW, mode="r")
    counts = np.zeros((3, 8, 4), dtype=np.int64)
    errors = {}
    extrema = np.zeros((3, 8, 2), dtype=np.int32)
    extrema[:, :, 0] = D + 5
    examples = {}
    # For a given radius and first-supplier set, how many different B returns occur?
    width = rec[PANEL[4]]["productive_ticks"] + 1
    stop = rec[PANEL[0]]["productive_ticks"] + 1
    observed = np.zeros((stop, 8, (width + 7) // 8), dtype=np.uint8)
    low = np.full((stop, 8), width, np.int32)
    high = np.full((stop, 8), -1, np.int32)
    pair = []
    differing_ports = 0
    maxgap = 0
    shellcounts = np.zeros((stop, 8), dtype=np.int64)
    for start in range(0, len(data), 1 << 20):
        v = data[start : start + (1 << 20)]
        c = v["c"].astype(np.int32)
        b = v["b"].astype(np.int32)
        lags = decode(v)
        assert all(np.all(abs(z) == 1) for z in lags)
        assert np.all((c + D - b) % 2 == 0)
        a1, a2, a3, u, w = [(1 + z) // 2 for z in lags]
        mask = a1 + 2 * a2 + 4 * a3
        q = (c + D - b) // 2
        qm = q - 1 + u
        qp = q + w
        k = a1 + a2 + a3
        # This checks the entire local chart, including shells 0, 1 and 2.
        assert np.all((k > 0) == (c > 0)) and np.all(k <= c)
        assert np.all(qp <= c) and np.all(qm >= 0)
        assert np.all((qp <= D + 1) & (qm <= D - 1))
        # Withhold the first port of observer 0 entirely.
        port = np.where(a1, 0, np.where(a2, 1, np.where(a3, 2, 3)))
        assert np.array_equal((v["reports"] >> 2) & 3, port)
        shellcounts += np.bincount(c * 8 + mask, minlength=8 * stop).reshape(stop, 8)
        tier = (c > 4651).astype(np.int32) + (c > 9302)
        excess = qm - k
        too_low = excess < 0
        too_high = excess > D - 4
        universal = ~(too_low | too_high)
        if np.any(too_low):
            maxgap = max(maxgap, int(-min(excess)))
        count_idx = (tier * 8 + mask) * 4 + 2 * u + w
        counts += np.bincount(count_idx, minlength=96).reshape(3, 8, 4)
        for kind, f in [
            ("deficit", too_low),
            ("overshoot", too_high),
            ("centre_tie", k == 3),
            ("complement", c + b == D),
        ]:
            if kind not in examples and f.any():
                examples[kind] = record(v[f.argmax()])
        # Equal splitting among earlier suppliers, symmetric far-point calibration D/3.
        symmetric = 3 * q == np.minimum(3 * c, k * D)
        for name, f in {
            "all": c >= 0,
            "deficit": too_low,
            "overshoot": too_high,
            "unrestricted_sum": universal,
            "symmetric_B": symmetric,
            "local_nonunique": (c > k) & (k >= 2),
            "local_2d_fibre": (c > k) & (k == 3),
            "first_port_ablation": (port != 0) & (port != 3),
            "multiple_earliest": k >= 2,
        }.items():
            errors.setdefault(name, np.zeros(3, dtype=np.int64))
            errors[name] += np.bincount(tier[f], minlength=3)
        # Control swaps the local port order, retaining all counts.
        differing_ports += int(np.count_nonzero((a1 == 1) & (a2 == 1)))
        np.bitwise_or.at(observed, (c, mask, b >> 3), (1 << (b & 7)).astype(np.uint8))
        np.minimum.at(low, (c, mask), b)
        np.maximum.at(high, (c, mask), b)
        np.minimum.at(extrema[:, :, 0], (tier, mask), excess)
        np.maximum.at(extrema[:, :, 1], (tier, mask), excess)
        if not pair:
            # Match all four near arrivals, including load and local port, against distinct B.
            # The key is deliberately omitted from the predictor.
            s = (c << 13) | (mask << 10) | (v["reports"].astype(np.int32) & 1023)
            ix = np.lexsort((b, s))
            good = (s[ix[1:]] == s[ix[:-1]]) & (b[ix[1:]] != b[ix[:-1]])
            if np.any(good):
                j = np.flatnonzero(good)[0]
                z = ix[j]
                y = ix[np.searchsorted(s[ix], s[z], side="right") - 1]
                pair = [record(v[z]), record(v[y])]
    n = np.bitwise_count(observed).sum(axis=2, dtype=np.int64)
    assert np.array_equal(n > 0, shellcounts > 0)
    assert int(shellcounts.sum()) == len(data)
    assert int(counts.sum()) == len(data)
    assert len(pair) == 2 and pair[0]["versions"][4] != pair[1]["versions"][4]
    assert (
        pair[0]["versions"][:4] == pair[1]["versions"][:4]
        and pair[0]["load"] == pair[1]["load"]
        and pair[0]["ports"][:4] == pair[1]["ports"][:4]
    )

    def output_cell(a):
        r, m = map(int, np.unravel_index(a.argmax(), a.shape))
        return {
            "radius": r,
            "mask": m,
            "records": int(shellcounts[r, m]),
            "distinct_b": int(n[r, m]),
            "first": int(low[r, m]),
            "last": int(high[r, m]),
        }

    return {
        "manifest_sha256": PIN,
        "joined_sha256": HASH,
        "panel": list(PANEL),
        "distances": d.tolist(),
        "origins": len(data),
        "ranges": [[0, 4651], [4652, 9302], [9303, stop - 1]],
        "census": {k: u.tolist() for k, u in errors.items()},
        "totals": {k: int(u.sum()) for k, u in errors.items()},
        "counts_by_range_mask_far": counts.tolist(),
        "mask_counts": counts.sum(axis=(0, 2)).tolist(),
        "local_port_right": len(data),
        "port_swap_01_errors": differing_ports,
        "largest_deficit": maxgap,
        "examples": examples,
        "occupied_cells": int((n > 0).sum()),
        "ambiguous_cells": int((n > 1).sum()),
        "ambiguous_origins": int(shellcounts[n > 1].sum()),
        "largest_menu": output_cell(n),
        "largest_span": output_cell(high - low),
        "fixed_extra_bits": int(n.max() - 1).bit_length(),
        "collision": pair,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "survey.json")
    a = parser.parse_args()
    report = census(a.scratch)
    a.out.write_text(json.dumps(report, indent=2) + "\n")
    print(
        json.dumps(
            {
                k: v
                for k, v in report.items()
                if k not in ("distances", "counts_by_range_mask_far", "examples")
            },
            indent=2,
        )
    )
