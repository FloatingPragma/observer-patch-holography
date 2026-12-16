"""Full local chart, with independent supplier port check on v5 home reports."""

import argparse
import json
from itertools import tee
from pathlib import Path

import numpy as np

from .stream import DEFAULT, HERE, PANEL, PIN, decoder, inputs


def centre(folder):
    pairs, _, records = inputs()
    # The archive format's seven-input intersection uses four independent journals
    # here. Duplicate the first view in its three unused slots, with no new constraint.
    first, *others = [decoder.history(folder, records[k], pairs) for k in PANEL[:4]]
    c, *copies = tee(first, 4)
    masks = np.zeros(8, np.int64)
    by_radius = np.zeros(records[PANEL[0]]["productive_ticks"] + 1, dtype=np.int64)
    local_unique = 0
    swapped = 0
    for keys, t, readings in decoder.matched([c, *others, *copies]):
        r = t[0]
        assert all(np.array_equal(r, s) for s in t[4:])
        assert all(np.array_equal(readings[0] % 4, w % 4) for w in readings[1:4])
        p = np.array([r + 1 - v for v in t[1:4]])
        assert np.all((p == 0) | (p == 2))
        bits = p // 2
        k = bits.sum(axis=0)
        assert np.all(k <= r) and np.array_equal(k == 0, r == 0)
        # x = r*bits/k, computed with common denominator max(k,1).
        denom = np.maximum(1, k)
        x = r * bits
        assert np.array_equal(x.sum(axis=0), denom * r)
        for i in range(3):
            di = abs(x[i] - denom) + denom * r - x[i]
            assert np.array_equal(di, t[1 + i] * denom)
        winner = np.where(k > 0, bits.argmax(axis=0), 3)
        assert np.array_equal(winner, readings[0] // 4)
        assert np.array_equal(r == 0, keys == PANEL[0])
        swapped += int(np.count_nonzero(bits[0] & bits[1]))
        m = bits[0] + 2 * bits[1] + 4 * bits[2]
        masks += np.bincount(m, minlength=8)
        by_radius += np.bincount(r, minlength=len(by_radius))
        local_unique += int(np.count_nonzero((k < 2) | (k == r)))
    total = int(masks.sum())
    # The four stop versions are different. Check coverage against C's own histogram.
    n = 0
    full = np.zeros_like(by_radius)
    for _, t, _ in decoder.history(folder, records[PANEL[0]], pairs):
        n += len(t)
        full += np.bincount(t, minlength=len(full))
    assert int(by_radius.sum()) == total and n == records[PANEL[0]]["origins"]
    assert np.all(full >= by_radius)
    return {
        "manifest_sha256": PIN,
        "panel": list(PANEL[:4]),
        "stops": [records[k]["productive_ticks"] for k in PANEL[:4]],
        "home_entries": n,
        "shared": total,
        "held_port_agreements": total,
        "mask_counts": masks.tolist(),
        "nonnegative_unique": local_unique,
        "port_swap_01_errors": swapped,
        "incomplete_shells": [
            [int(i), int(by_radius[i]), int(full[i])]
            for i in np.flatnonzero(by_radius != full)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT)
    parser.add_argument("--out", type=Path, default=HERE / "near.json")
    a = parser.parse_args()
    report = centre(a.input)
    a.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))
