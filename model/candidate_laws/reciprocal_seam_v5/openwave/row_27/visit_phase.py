"""Local phase from paired position counts on the ten-home World experiment."""

import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.stationprobe import probe

OUT = Path(__file__).with_suffix(".json")
LINKS = ("CU", "UT", "TH", "HY")
BANKS = {"load+": (1, 0), "load-": (-1, 0), "transfer+": (0, 1), "transfer-": (0, -1)}
# (local appointment, initial HY turns). First three calibrate, last two check.
SETTINGS = ((3, 3), (3, 0), (3, 2), (3, 1), (4, 1))
N = 1 << 32
SEED = 202612171508
ERROR = sqrt(2 * log(2 * 4 * 4 * len(SETTINGS) * 4 / 1e-6) / N)


def laws(control="free"):
    """Axes are bank, link, visit-1, HY setting, before/after, analyzer, +/-."""
    occ, gates, _, _, layers = probe.hardware()
    columns = np.hstack([probe.radii.register(k)[0] for k in ("centre", "plus")])
    launch = occ[:, 8, None] * (occ[:, :8] @ columns)
    starts = [launch]
    for _ in range(3):
        starts.append(gates[8] @ starts[-1])
    state = np.hstack(starts)
    weights = np.stack([probe.weights(u / 16, t / 16)[:6] for u, t in BANKS.values()])
    out = np.empty((4, 4, 4, 4, 2, 2, 2))
    for age in range(4):
        for layer in layers:
            before = state
            edges = [probe.ORDER[k] for k in layer]
            for j in edges:
                state = gates[j] @ state
            for j in edges:
                if j < 5:
                    continue
                a, b = (probe.HOMES.index(h) for h in probe.EDGES[j])
                z = occ[:, a] - occ[:, b]
                score = np.array([z == 1, z == -1], dtype=float)
                gate = gates[j]
                # Controls affect only the terminal trial, never a later bank.
                if control == "free":
                    after = (state,)
                elif control == "double":
                    after = (gate @ state,)
                elif control == "copy":
                    after = tuple(
                        gate @ (before * (occ[:, a, None] == n)) for n in (0, 1)
                    )
                else:
                    raise ValueError(control)
                for end, inputs in enumerate(((before,), after)):
                    for analyzer in range(2):
                        prob = sum(
                            abs(gate @ x if analyzer else x) ** 2 for x in inputs
                        )
                        out[:, j - 5, age, :, end, analyzer] = np.einsum(
                            "bk,smk->bms", weights, (score @ prob).reshape(2, 4, 6)
                        )
    return out


def selected(data):
    return np.stack([data[:, :, n - 1, k] for n, k in SETTINGS], axis=2)


def signed(data):
    return data[..., 0] - data[..., 1]


def decode(means):
    """Use only recorded contrasts for one bank/link. No input phases or weights."""
    x = (means[1:, 0] - means[0, 0]).T
    y = (means[1:, 1] - means[0, 1]).T
    a = x[:, :2]
    f = np.linalg.solve(a.T, y[:, :2].T).T
    return f, np.linalg.svd(a, compute_uv=False)[1], y[:, 2:] - f @ x[:, 2:]


def report():
    reg = probe.prepare()
    rng = np.random.default_rng(SEED)
    rows = {}
    for bank, arm in zip(BANKS, selected(laws()), strict=True):
        rows[bank] = {}
        for name, block in zip(LINKS, arm, strict=True):
            rows[bank][name] = [
                rng.multinomial(N, [p, m, 1 - p - m])[:2].tolist()
                for p, m in block.reshape(-1, 2)
            ]
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": list(probe.HOMES),
        "seed": SEED,
        "starts_per_question": N,
        "visit_and_HY_turns": [list(s) for s in SETTINGS],
        "questions": ["before raw", "before turn", "after raw", "after turn"],
        "left_only_and_right_only": rows,
    }


def counts(receipt):
    data = receipt["left_only_and_right_only"]
    rows = [[data[bank][name] for name in LINKS] for bank in BANKS]
    return np.array(rows).reshape(4, 4, len(SETTINGS), 2, 2, 2)


if __name__ == "__main__":
    print(json.dumps(report(), separators=(",", ":")))
