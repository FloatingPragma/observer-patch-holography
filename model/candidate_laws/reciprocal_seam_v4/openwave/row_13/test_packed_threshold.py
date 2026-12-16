"""Independent endpoint replay, price enumeration and exact rounded-bank tests."""

from itertools import combinations, permutations
import json

import numpy as np
import sympy as sp

from . import packed_phase as native
from . import packed_threshold as trial


def record():
    return json.loads(trial.OUT.read_text())


def effect(row, ppm):
    p = row["free"]
    h = sp.diag(*[2 * x for x in p[:4]])
    for k, (i, j) in enumerate(combinations(range(4), 2)):
        m = p[i] + p[j]
        h[i, j] = 2 * p[4 + 2 * k] - m + sp.I * (m - 2 * p[5 + 2 * k])
        h[j, i] = sp.conjugate(h[i, j])
    witness = h - 2 * round((ppm + 0.02) * 10**6) * sp.eye(4)
    assert all(witness[:k, :k].det() > 0 for k in range(1, 5))
    return np.array(h, complex) / (2 * trial.UNIT)


def test_bounds_and_live_prices():
    spec = native.proof.inputs()
    data = record()
    assert data["guide"] == spec["guide"]
    assert data["rate_scale"] == trial.UNIT and data["price_scale"] == trial.proof.UNIT
    for side, minima in [("N", [17, 435, 118]), ("P", [0.6, 65, 420])]:
        rec = data[side]
        for key, ppm in zip(("floor", "screened", "exposed"), minima, strict=True):
            row = rec["observations"][key]
            effect(row, ppm)
            if key == "floor":
                bank = min(
                    a / b for a, b in zip(row["free"][:4], trial.COUNTS, strict=True)
                )
                assert bank > (6.61 if side == "N" else 0.321) * 1e6
        # Enumerate the two group words with the three central vacancies fixed.
        answer = {True: [], False: []}
        for body in set(permutations(spec["words"][side])):
            for k in (4, 5):
                if body[:k].count("C") != 3:
                    continue
                word = body[:k] + (".",) * 3 + body[k:]
                f = spec["entering"][side]
                fields = []
                for a in word:
                    f += {"C": 1, "U": 0, "D": -3, ".": 0}[a]
                    fields.append(f)
                assert f == 0
                answer[fields[5] == 0].append(sum(e * e for e in fields))
        for key, values in zip(("screened", "exposed"), answer.values(), strict=True):
            row = rec["observations"][key]
            assert (len(values), min(values), max(values)) == (
                row["layouts"],
                row["minimum"],
                row["maximum"],
            )
        lo = min(sum(rec["prices"], [])) / data["price_scale"]
        assert 37 == max(answer[True]) < lo < min(answer[False]) - 0.038
        assert min(answer[False]) == (47 if side == "N" else 46)
        assert min(rec["two_gap_low_reversals"]) > 10**6


def lowest(raw, signs, launch, layers, rec):
    """Diagonalize the actual A operator on each occupied orbit."""
    w, stride, codes, cuts = raw
    for j in range(4):
        start = launch[:, :, j]
        idx = np.argmax(np.linalg.norm(start, axis=1))
        images = []
        for k in layers[0]:
            swap = codes.searchsorted(
                codes + (w[:, k + 1] - w[:, k]) * (stride[k] - stride[k + 1])
            )
            ranks = np.sum(w[:, :k] == 1, axis=1)
            images.append((k, swap, ranks))
        support = {int(idx)}
        for k, swap, _ in images:
            support |= {int(swap[i]) for i in support}
        ids = sorted(support)
        eye = np.eye(5)
        h = np.diag(np.repeat((cuts[ids] ** 2).sum(1).astype(float), 5))
        for k, swap, ranks in images:
            h += 27 * np.pi * np.eye(len(h))
            for a, i in enumerate(ids):
                b = ids.index(swap[i])
                sign = signs[ranks[i]] if w[i, k] == w[i, k + 1] == 1 else eye
                h[5 * b : 5 * b + 5, 5 * a : 5 * a + 5] -= 27 * np.pi * sign
        eig, v = np.linalg.eigh(h)
        coordinates = v.T @ start[ids].ravel()
        active = abs(coordinates) > 1e-9
        expected = np.array(rec["prices"][j]) / trial.proof.UNIT
        np.testing.assert_allclose(
            np.unique(eig[active].round(8)), expected, atol=1e-8, rtol=0
        )
        if j == 1:
            low = np.zeros_like(start)
            select = abs(eig - expected[0]) < 1e-7
            low[ids] = (v[:, select] @ coordinates[select]).reshape(-1, 5)
    return low


def test_two_columns_against_native_motion():
    data = record()
    layers = native.schedule()
    for side in "NP":
        rec = data[side]
        raw, signs, launch = native.prepare(side)
        w, _, _, cuts = raw
        starts = np.argmax((abs(launch[:, :, :4]) ** 2).sum(1), axis=0)
        with trial.ctx.workprec(160):
            _, tools = trial.colour()
            lines, _ = trial.prices(raw, starts, tools[-1])
        assert lines == rec["prices"]
        det = launch[:, :, 0].sum(0)
        coeff = np.array([1, 1j, 1, -1j]) / 2
        y = np.stack(
            [launch[:, :, :4] @ coeff, lowest(raw, signs, launch, layers, rec)], axis=2
        )
        turns = [(np.eye(5) + 1j * s) / (1 + 1j) for s in signs]
        gates = [native.motion.gate(k, raw, turns) for k in range(11)]
        costs = (cuts**2).sum(1)
        phase = np.exp(-1j * costs / 108)[:, None, None]
        for t in range(data["stop"]):
            y *= phase
            for k in layers[t % 4]:
                gates[k](y)
        assert layers[data["stop"] % 4] == [5] and data["stop"] == 31
        assert costs.min() == (12 if side == "N" else 11)
        p = abs(det @ y) ** 2
        middle = (w[:, 5:7] == 0).all(1) & ((w[:, 7:] == 1).sum(1) == 3)
        wide = middle & ((w[:, 4] * w[:, 7]) == 0)
        ok = wide & (cuts[:, 5] == 0)
        for key, idx in {
            "floor": ok & (costs == costs.min()),
            "screened": ok,
            "exposed": wide & ~ok,
        }.items():
            row = rec["observations"][key]
            expected = (coeff.conj() @ effect(row, 0) @ coeff).real
            np.testing.assert_allclose(
                p[idx].sum(0), [expected, row["low"] / trial.UNIT], atol=5e-12, rtol=0
            )
        short = middle & ~wide
        price = rec["prices"][1][0] / data["price_scale"]
        flips = [
            short & (cuts[:, 5] == 0) & (costs > price),
            short & (cuts[:, 5] != 0) & (costs < price),
        ]
        np.testing.assert_allclose(
            [p[m, 1].sum() for m in flips],
            np.array(rec["two_gap_low_reversals"]) / trial.UNIT,
            atol=2e-12,
            rtol=0,
        )
