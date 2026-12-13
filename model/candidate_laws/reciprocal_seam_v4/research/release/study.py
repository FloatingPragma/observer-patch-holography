"""The same strict opening under continuing full, partial and absent exchanges."""

import json

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam_v4.dynamics import Sector
from model.candidate_laws.reciprocal_seam_v4.runner import check_chart, repair_terms


def source():
    edges = [r["edge"] for r in check_chart()["contacts"]]
    s = Sector(edges, {0: 0, 12: 5, 16: 4}, (3, 3))
    v = np.zeros(len(s.words), complex)
    for arm in repair_terms(0, 6, 3):
        if arm.collar[0] == 0:
            v[s.words.index((0, arm.right, arm.left))] = float(arm.amplitude)
    v *= np.sqrt(2)
    # Three fresh preparations: ordinary, reversed relative phase and copied
    # location. For a copy sum the two incoherent columns at the terminal.
    return s, np.column_stack([v, abs(v), *np.diag(v)[abs(v) > 0]])


def trace(mode, horizon=314):
    s, v = source()
    price = np.exp(-1j * s.electric)
    contacts = (0, 0, 1) if mode == "extra_visit" else (0, 1)
    gates = []
    for k in contacts:
        if mode == "v4":
            gate = expm(-1j * s._generator((k,)))
        elif mode == "idle":
            gate = np.diag(price)
        elif mode in ("whole", "extra_visit", "split", "reverse"):
            # Same full exchange, varying only the placement of the field phase.
            sweep = np.eye(len(price))[s.swaps[k]]
            if mode == "split":
                half = np.exp(-0.5j * s.electric)
                gate = half[:, None] * sweep * half
            elif mode == "reverse":
                gate = sweep * price
            else:
                gate = price[:, None] * sweep
        else:
            raise ValueError(mode)
        gates.append(gate)
    # Compare the two orientations at the same occupied pair. On a tree the
    # electric update for an endpoint exchange is unique along the path.
    pairs = []
    for i, w in enumerate(s.words):
        a, b = w.index(4), w.index(5)
        if a < b:
            peers = sorted((s.owners[a], s.owners[b]))
            j = s.words.index(tuple(9 - x if x else 0 for x in w))
            pairs.append((i, j, peers != [0, 12]))
    rows = []
    for n in range(horizon + 1):
        odd = np.zeros(v.shape[1])
        adjacent = joined = 0.0
        for i, j, near in pairs:
            signed = abs(v[i] - v[j]) ** 2 / 2
            odd += signed
            if near:
                adjacent += abs(v[i, 0]) ** 2 + abs(v[j, 0]) ** 2
                joined += signed[0]
        rows.append([odd[0], odd[1], odd[2:].sum(), adjacent, joined])
        v = gates[n % len(gates)] @ v
    return np.array(rows)


def run():
    records = {}
    for mode in ("whole", "reverse", "split", "v4", "idle", "extra_visit"):
        rows = trace(mode)

        def first_below(limit):
            i = np.flatnonzero(rows[:, 0] < limit)
            return int(i[0]) if len(i) else None

        records[mode] = dict(
            first_below_94=first_below(0.94),
            first_below_half=first_below(0.5),
            minima={str(n): float(min(rows[: n + 1, 0])) for n in (13, 37, 131, 314)},
            terminal={
                str(n): rows[n].tolist() for n in (*range(7), 13, 14, 22, 37, 131, 314)
            },
        )
    return dict(
        columns=["odd", "flipped_odd", "copied_odd", "adjacent", "adjacent_odd"],
        last_count=314,
        predictions=records,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
