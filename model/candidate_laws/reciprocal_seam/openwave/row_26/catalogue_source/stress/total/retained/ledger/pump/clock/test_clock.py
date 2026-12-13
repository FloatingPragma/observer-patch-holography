"""Independent spectral controls for the four successive writes."""

from fractions import Fraction as Q
import json

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.clock import (
    read as r,
)


def contains(pair, x):
    a, b = map(Q, pair)
    assert float(a) < x < float(b)


def test_receipt():
    result = r.run()
    assert result == json.loads((r.HERE / "readings.json").read_text())
    assert Q(result["symmetric_outside"][0]) > 1039
    for y in result["outside_by_order"]:
        assert Q(y["any_swap_merge"][0]) > Q(result["clock_energy"][1]) * Q(31, 100)


def test_separate_rounds():
    # Two finite matrix controls. Neither is taken as the actual far exterior.
    data = json.loads((r.HERE / "readings.json").read_text())
    p, C, A = r.pump.chart()
    owners = set(
        json.loads((r.pump.ledger.HERE / "readings.json").read_text())["cut"]["owners"]
    )
    mask = np.array([t[0] in owners for t in p["taps"]])
    basis, _ = r.pump.circuits(p, C, owners)
    columns = np.array(basis, dtype=float)
    base, d = r.pump.drives(C, A)
    c = np.array(C, dtype=float)
    a = np.array(A.diagonal(), dtype=float).ravel()
    k = (c / a) @ c.T
    open_edges = np.array(
        [min(i, j) < 0 for i, j in zip(p["left"], p["right"], strict=True)]
    )
    for shift in [0.0, 0.25]:
        vals, v = np.linalg.eigh(k + shift * np.diag(open_edges.astype(float)))
        assert min(vals) > -1e-10 and max(vals) < 9
        x = np.maximum(vals, 1e-22) / 36
        f = np.arcsin(np.sqrt(x)) / np.sqrt(x * (1 - x))
        F = (v * f) @ v.T
        assert np.abs(F[mask][:, ~mask]).max() < 1 / 456
        for ij, band in data["circuit_cross_terms"].items():
            i, j = map(int, ij.split(","))
            contains(band, columns[:, i] @ F @ columns[:, j])
        for case in data["outside_by_order"]:
            for order in ("interior_first", "exterior_first"):
                E = np.zeros(c.shape[0])
                H = np.zeros(len(a))
                spent = [0.0, 0.0]
                for t, z in enumerate((0, 0, case["m"], case["n"])):
                    kick = np.array(base[t] + z * d, dtype=float).ravel()
                    for side in [0, 1] if order == "interior_first" else [1, 0]:
                        q = kick * (mask if side == 0 else ~mask)
                        spent[side] += q @ F @ (2 * E + q - c @ H / 3) / 36
                        E += q
                    H -= c.T @ E / a / 3
                    E += c @ H / 3
                contains(case[order], spent[1])
                contains(case["any_circuit_order"], spent[1])
                contains(data["clock_energy"], sum(spent))
                if order == "interior_first":
                    low = spent[1]
                else:
                    assert low < sum(spent) < spent[1]
                    fair = (spent[1] + low) / 2
                    contains(data["symmetric_outside"], fair)
                    contains(data["symmetric_inside"], sum(spent) - fair)


def test_alternating_single_swaps():
    # Merge the actual words, one swap at a time. Test both orders
    # of priority while preserving each side’s internal instruction list.
    from itertools import zip_longest

    u, C, A = r.pump.chart()
    p = json.loads((r.pump.HERE / "readings.json").read_text())
    data = json.loads((r.HERE / "readings.json").read_text())
    case = p["paths"][0]
    dirs = {}
    for i, t in enumerate(u["taps"]):
        dirs[t[0], t[3]] = i, 1
        dirs[t[3], t[0]] = i, -1
    b = r.pump.BASE
    cols = set(r.pump.r.MATCHED[0]) | {b + j for j in (1360, 1361, 1362)}
    stock = {
        i: 5
        if i == b + 1363
        else 1
        if i in cols
        else 6
        if i == r.pump.r.A
        else 0
        if i == r.pump.r.B
        else 4
        for i, _ in dirs
    }
    c = np.array(C, dtype=float)
    a = np.array(A.diagonal(), dtype=float).ravel()
    v, U = np.linalg.eigh((c / a) @ c.T)
    q = np.sqrt(np.maximum(v, 1e-20) / 36)
    F = (U * (np.arcsin(q) / (q * np.sqrt(1 - q * q)))) @ U.T
    for order in [1, -1]:
        E = np.zeros(len(c))
        H = np.zeros(len(a))
        work = [0.0, 0.0]
        for row in case["history"]:
            words = [[], []]
            for circuit, n in zip(p["circuits"], row["repetitions"], strict=True):
                side = int(not circuit["inside"])
                word = circuit["positive_exchanges"][:: 1 if n >= 0 else -1]
                words[side].extend([(side, x, y) for x, y in word] * abs(n))
            program = [
                turn
                for pair in zip_longest(*words)
                for turn in pair
                if turn is not None
            ]
            # To reverse timing only, keep each side's original word.
            seq = [side for side, x, y in program][::order]
            streams = [iter(w) for w in words]
            start = stock.copy()
            Z = F @ (2 * E - c @ H / 3)
            for side in seq:
                _, x, y = next(streams[side])
                s = r.pump.r.swap_term(stock[x], stock[y])
                stock[x], stock[y] = s.left, s.right
                if not s.flux:
                    continue
                i, sign = dirs[x, y]
                z = sign * s.flux
                work[side] += z * (Z[i] + F[i, i] * z) / 36
                E[i] += z
                Z += 2 * z * F[:, i]
            assert stock == start
            H -= c.T @ E / a / 3
            E += c @ H / 3
        contains(data["outside_by_order"][0]["any_swap_merge"], work[1])
        contains(data["clock_energy"], sum(work))
