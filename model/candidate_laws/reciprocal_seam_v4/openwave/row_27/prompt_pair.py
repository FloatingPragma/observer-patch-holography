"""First sight of a new colour, its heralded return, and a two-write phase check."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import guide_balance as g

OUT = Path(__file__).with_suffix(".json")
NAMES = g.ALL
LAYERS = g.a.LAYERS


def earliest(start, sender, target):
    """Record the earliest reachable write and compulsory turns on the unique path."""
    turns = {sender: 0}
    now = start
    while target not in turns:
        for u, v in LAYERS[now % 4]:
            if u in turns and v not in turns:
                turns[v] = turns[u] + 1
                turns[u] += 1
            elif v in turns and u not in turns:
                turns[u] = turns[v] + 1
                turns[v] += 1
            else:
                for w in (u, v):
                    if w in turns:
                        turns[w] += 1
        now += 1
    return now, turns[target]


def count(sender, start, sweeps):
    """Open causal interval of matched continuing writes using prompt order only."""
    end = start + 4 * sweeps
    return sum(
        earliest(t, site, sender)[0] <= end
        for site in NAMES
        for t in range(max(start + 1, earliest(start, sender, site)[0]), end)
    )


def phase_rates():
    """At E7 read mark 2 after a phase applied to 2 at C5. Coefficients in units of 1/28."""
    unit = g.f.propagator(LAYERS, 5, 7)
    cases = np.concatenate([((np.eye(7) + 1) * 2)[None], 4 * g.directions()])
    out = {}
    for name, phase in (("quiet", 1), ("-i", -1j), ("+i", 1j), ("-1", -1)):
        a = unit[NAMES.index("E")].copy()
        a[NAMES.index("C")] *= phase
        out[name] = (a @ cases @ a.conj()).real.tolist()
    return out


def receipt():
    rows = {}
    for start in range(5, 9):
        for sender in NAMES:
            for target in NAMES:
                if sender == target:
                    continue
                hit, a = earliest(start, sender, target)
                back, b = earliest(hit, target, sender)
                rows[f"{sender}{start}-{target}"] = [hit, back, a, a + b]
    return {
        "manifest_sha256": g.f.archive.DIGEST,
        "addresses_A_to_G": g.f.archive.KEYS,
        "columns": ["hit", "return", "outward powers of 1/2", "joint powers of 1/2"],
        "probability_prefactor": "6/7",
        "phase_rates_28_times_reference_X_Y": phase_rates(),
        "open_intervals_at_5_length_4m_A_to_G": {
            str(m): [count(site, 5, m) for site in NAMES] for m in (1, 2, 3, 4, 6, 8)
        },
        "trips": rows,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
