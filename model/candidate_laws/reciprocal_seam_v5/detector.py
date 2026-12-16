"""Booked trials on stationary references, with a separate collar control cohort."""

import gzip
import json
from functools import cache
from hashlib import sha256

import numpy as np

from ..reciprocal_seam.coupled.spin_test.archive import choices, random_words
from ..reciprocal_seam_v4.source import RUNS, SEED


@cache
def table():
    """Read the shared signed chart, pulse probabilities and held pair correlations."""
    folder = RUNS.parent / "coupled"
    data = gzip.decompress((folder / "tables.bin.gz").read_bytes())
    if (
        sha256(data).hexdigest()
        != json.loads((folder / "table-contract.json").read_bytes())["tables_sha256"]
    ):
        raise ValueError("Detector charts do not match the table contract")
    layout = np.dtype(
        [
            ("magic", "S8"),
            ("frame", "u1", (12,) * 4),
            ("product", "u1", (60, 60)),
            ("inverse", "u1", 60),
            ("length", "u1", 120),
            ("permutation", "u1", (120, 12)),
            ("code", "<f8", (120, 157, 24, 2)),
            ("pair", "<f8", (120, 157, 3, 3, 2)),
        ]
    )
    return np.frombuffer(data, dtype=layout)[0]


def read(rows, graph, back, mouths):
    """Replay both booked arms and copies at the receiver and passive partner."""
    indices = np.flatnonzero(rows[:, 22] == 1)
    if not len(indices):
        return
    slot = rows[indices, 23]
    peer = graph[indices, slot]
    rev = back[indices, slot]
    tabs = table()
    triple = np.sort(mouths, axis=1)

    def frame(home, gate):
        return tabs["frame"][(*triple[home].T, mouths[home, gate])]

    def pick(stream, limit):
        return choices(SEED, indices, stream, limit).astype(int)

    def bit(stream, prob):
        return ((random_words(SEED, indices, stream) >> 11) * 2.0**-53 < prob).astype(
            int
        )

    a, b = frame(indices, slot), frame(peer, rev)
    product, inv = tabs["product"], tabs["inverse"]
    chart = np.where(indices < peer, 2 * product[inv[b], a], 2 * product[inv[a], b] + 1)
    outgoing, incoming = mouths[indices, slot], mouths[peer, rev]
    if not np.array_equal(tabs["permutation"][chart, outgoing], incoming):
        raise ValueError("Wrong pointed mouth transport")
    trial, blade = pick(32, 157), pick(33, 24)
    rows[indices, 24:31] = np.column_stack(
        [chart, outgoing, incoming, outgoing, incoming, trial, blade]
    )
    extra = np.where(trial == 0, 0, np.where(trial > 24, 2, np.where(trial % 2, 1, 11)))
    stage = 12 * tabs["length"][chart].astype(int)
    exposures = extra + 12 + stage
    rows[indices, 40:44] = (
        np.column_stack([exposures, exposures + stage]).astype("<u2").view("u1")
    )
    own, held = pick(52, 3), pick(53, 3)
    formed = rows[indices, 2] == 2
    weak = indices[formed]
    code = indices[~formed]
    rows[weak, 34] = (own + 4 * held)[formed]
    partner = graph[weak, rows[weak, 3]]
    bits = 0
    for arm in range(2):
        phase = (5 - np.sqrt(5)) / 2 * (exposures + arm * stage) * np.pi / 6
        for axis, offset in enumerate((np.cos(phase), np.sin(phase))):
            k = 2 * arm + axis
            bits = bits | (bit(34 + k, 1 / 6 + offset / (4 * np.sqrt(3))) << k)
        chance = np.where(blade >= 22, 0.5, tabs["code"][chart, trial, blade, arm])
        rows[code, 31 + arm] = bit(50 + arm, chance)[~formed]
        same_seam = slot == rows[indices, 3]
        corr = np.where(
            (own == 2) & (same_seam | (held == 2)),
            tabs["pair"][chart, trial, own, held, arm],
            0.0,
        )
        first = pick(54 + 2 * arm, 2)
        second = first ^ (1 - bit(55 + 2 * arm, (1 + corr) / 2))
        rows[weak, 35 + arm] = (first + 2 * second)[formed]
    rows[indices, 33] = bits
    # Matched coarse-reference control, outside the primary input reports.
    sign, copy = pick(58, 2), pick(59, 2)
    rows[indices, 44] = sign + 2 * copy + 4 * bit(60, np.where(copy, 0.5, 1 - sign))
    raw = np.where(formed, rows[indices, 35] & 1, rows[indices, 31])
    corrected = np.where(formed, rows[indices, 36] & 1, rows[indices, 32])
    rows[peer, 37 + rev] = np.where(formed, 16, 8) + 2 * raw + corrected
    rows[partner, 45] = rows[weak, 34] // 4
    rows[partner, 46] = ((rows[weak, 35] >> 1) & 1) | (rows[weak, 36] & 2)
