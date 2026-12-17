"""Time a relative phase on DB and AC independently of the reloaded label odds."""

import argparse
import json
from math import asin, atan2, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...scatter import load as ld
from ...scatter import path
from ...skyboost import filters
from .. import experiment, panel, uniform
from ..cone import dipole

HERE = Path(__file__).resolve().parent
SEED = 202612171543
N = 2**43
PHASE_N = 2**29
M = 256
TAIL = 33
ENCODE = "01h0011100h"
DECODE = filters.adjoint(ENCODE)
Y = np.array([[0, 0, 0], [0.42, 0.56, 0], [0.42, 0.56, 0.48], [0, 5 / sqrt(96), 0]])
TRANSFER = (6, 6, 5, 5, 2, 2)
check = ld.check


def active():
    """Run the prior native signals and the actual admission effects."""
    uniform.certify()
    uniform.hardware()
    passed, u = panel.observe(panel.settings()[0], False)
    check(passed, 1)
    check(u, [0.6, 0.8, 0])
    v, w, _ = panel.design()
    a = v @ u / 3
    mu = w @ (a * a)
    for y in Y:
        q = uniform.gate(y, v) * w / float(uniform.P)
        check(q.sum(), 1)
        for side in (1, -1):
            probs = dipole.joint(q @ a, q @ (a * a), mu, side).sum(axis=0)
            p = probs[0] + probs[1]
            check(p, 0.5 + side * (1 / 6 - (y @ u) ** 2) / (28 * 36))
            yield float(p)


def helper(cols, word, shift):
    """Empty-helper path on a two-neutral tree. The other excitation is parked."""
    occupancy, _, gates = ld.apparatus()
    for c in word:
        if c in "hj":
            cols = (1 - occupancy[:, shift + 2 + int(c == "j"), None]) * cols
        else:
            cols = gates[shift + int(c)] @ cols
    check(cols.conj().T @ cols, np.eye(cols.shape[1]) / 2)
    return cols * sqrt(2)


def prepare():
    occ = ld.apparatus()[0]
    initial = occ[:, :2] * occ[:, 7, None]
    code = helper(initial, ENCODE, 0)
    restore = helper(code, DECODE, 0)
    check(restore, initial)
    even_odd = []
    for j in range(2):
        phase = ld.walk(TRANSFER + (2, 2) * j) @ code
        end = helper(phase, ENCODE, 2)
        for i in range(2):
            h = ld.tensor([ld.PLUS, ld.MINUS][i], [ld.PLUS, ld.MINUS][j])
            check(abs(h @ end[:, i]), 1)
            even_odd.append(end[:, i])
    # ee, oe, eo, oo. Destination comparisons have private vacant helpers.
    pairs = np.array(even_odd).T
    for seats in ([0, 1, 6, 7], [2, 3, 4, 5]):
        word, _, minus = path.sky.analysis(0, "X")
        routed = sum((path.visit(seats[j], seats[j + 1]) for j in word), ())
        pairs = ld.walk(routed) @ pairs
        assert minus == [1, 3]
    labels = np.array([occ[:, [1, 7]].sum(axis=1), occ[:, [3, 5]].sum(axis=1)])
    check(labels @ abs(pairs) ** 2, [[0, 1, 0, 1], [0, 0, 1, 1]])
    return code, restore, np.array(even_odd).T


def beat(pairs):
    """Read two quadratures of the split single-odd arm."""
    occ, h, _ = ld.apparatus()
    simultaneous = h[0] + h[2]
    check(simultaneous @ pairs, pairs @ np.diag([0, 1, 1, 2]) * pi / 2)
    hold = expm(-1j * M * simultaneous)
    v = hold @ ld.walk(ld.MOVE) @ pairs[:, 1]
    z = (occ[:, 0] - occ[:, 1]) * (occ[:, 2] - occ[:, 3])
    ans = []
    for probe in (v, ld.walk((0,)) @ v):
        quad = []
        for after in (ld.walk((2,)), ld.walk(())):
            quad.append(float(np.sum(abs(after @ probe) ** 2 * z)))
        ans.append([quad[0], -quad[1]])
    check(ans, [[1, 0], [0, 1]])
    # Dephase the relative arm by a hidden fair identity or DB swap.
    moved = ld.walk((0, 0)) @ v
    for post in (ld.walk((2,)), ld.walk(())):
        check(z @ (abs(post @ v) ** 2 + abs(post @ moved) ** 2), 0)
    return [*ans, [0.0, 0.0]]


def fringe(cols, turns):
    """Rows are X,Y. Columns are blank, D. Single, double and empty AC all count."""
    occ = ld.apparatus()[0]
    out = ld.walk(TRANSFER + (2,) + (1,) * turns) @ cols
    count = occ[:, 2:6].sum(axis=1)
    banks = []
    for axis in "XY":
        word, yes, no = path.sky.analysis(2, axis)
        hist = abs(ld.walk(tuple(word)) @ out) ** 2
        probs = []
        for hits in (yes, no):
            probs.append(
                hist[(count == 1) & (occ[:, hits].sum(axis=1) == 1)].sum(axis=0)
            )
        probs.extend([hist[count == 0].sum(axis=0), hist[count == 2].sum(axis=0)])
        check(sum(probs), 1)
        banks.append(np.array(probs).T)
    return np.array(banks)


def exposures():
    code, restore, pairs = prepare()
    first = fringe(restore, 1)
    reverse = fringe(restore, 3)
    blind = fringe(code, 1)
    check(first[:, :, 0] - first[:, :, 1], [[-0.5, 0.5], [0.5, 0.5]])
    check(reverse[:, :, 0] - reverse[:, :, 1], [[0.5, -0.5], [0.5, 0.5]])
    check(blind[:, :, 0] - blind[:, :, 1], [[0, 0], [0.5, 0.5]])
    return beat(pairs), {"forward": first, "inverse": reverse, "unrotated": blind}


def draw(rng, reg, n, signal, heralds):
    # One matched opening per report, before source selection. Count the
    # first failure at each stage. Terminal probabilities are conditional.
    stock = reg["stock_then_HY_probability"]
    probs = [1 - stock]
    ok = stock
    for chance in heralds:
        probs.append(ok * (1 - chance))
        ok *= chance
    raw = np.r_[probs, ok * np.array(signal)]
    check(raw.sum(), 1)
    assert raw.min() >= -2e-11
    return rng.multinomial(n, np.round(np.maximum(raw, 0), 14)).tolist()


def bank(rng, reg, p, gates):
    # One admitted report on DB before testing the D/blank guard. No output
    # used to choose the probe word. A new independent balanced AC reference.
    accept = 1 - p / 2
    odd = p / 2 / accept
    q = np.array([1 - odd, odd])
    positions = np.kron([2 / 3, 1 / 3], q)
    result = {
        "pair": draw(rng, reg, N, positions, [accept, 0.75, 0.5, 0.5]),
        "H_rejected": [
            int(rng.negative_binomial(N, float(uniform.P))) for _ in range(7)
        ],
    }
    for word, v in gates.items():
        setting = [accept, 0.5] + ([0.5] if word != "unrotated" else [])
        result[word] = [draw(rng, reg, N, q @ mat, setting) for mat in v]
    return result


def angular(xy, n):
    x, y = xy
    # A simultaneous disk from signed means. A dephased probe admits no angle.
    e = sqrt(2 * TAIL / n) + 1e-10
    r = float(np.hypot(x, y))
    if r < 2 * e:
        return {"xy": xy, "error": e, "angle": None}
    return {"xy": xy, "error": e, "angle": [atan2(y, x), asin(sqrt(2) * e / r) + 1e-10]}


def split(rng, reg, controls):
    result = {}
    for key, probe in zip(("matched", "extra_DB", "erased"), controls, strict=True):
        rows = [
            draw(rng, reg, PHASE_N, [(1 + a) / 2, (1 - a) / 2], [0.5, 0.5])
            for a in probe
        ]
        x = np.array(rows)[:, -2:]
        counts = x.sum(axis=1)
        result[key] = dict(
            rows=rows, **angular(((x[:, 0] - x[:, 1]) / counts).tolist(), min(counts))
        )
    return result


def from_phase(fringe):
    # Common positive visibility drops out. Both endpoint signs are read.
    x, y = fringe["xy"]
    e = fringe["error"]
    assert y > e
    all_ratios = np.outer([x - e, x + e], [1 / (y - e), 1 / (y + e)])
    return 0.5 + 0.5 * np.array([all_ratios.min(), x / y, all_ratios.max()])


def infer(raw, angle):
    ee, oe, eo, oo = raw["pair"][-4:]
    n = ee + oe + eo + oo
    err = sqrt(TAIL / (2 * n)) + 1e-10
    t = np.array([-1.0, 0, 1.0])
    a = (oe + oo) / n
    b = (eo + oo) / n

    def gap(x):
        odds = x - t * err
        return np.log((1 - odds) / odds)

    source, ref = gap(a), gap(b)
    lag = source / ref[::-1] - 1
    bounds = M * np.outer(interval(angle), lag)
    result = {
        "odd_DB_AC": [a, b],
        "error": err,
        "gap": source,
        "anchor": ref,
        "beat_prediction": [bounds.min(), M * angle[0] * lag[1], bounds.max()],
    }
    for name in ("forward", "inverse", "unrotated"):
        bank = np.array(raw[name])[:, -4:]
        success = bank.sum(axis=1)
        xy = ((bank[:, 0] - bank[:, 1]) / success).tolist()
        result[name] = angular(xy, min(success))
        if name == "forward":
            z = from_phase(result[name])[::-1]
            result["contact_gap"] = np.log((1 - z) / z)
    return result


def interval(phase):
    return phase[0] + np.array([-1, 0, 1]) * phase[1]


def compare(banks, y):
    plus, minus = banks
    row = {"log_reloaded_ratio": np.log(minus["gap"] / plus["gap"][::-1])}
    for name in ("forward", "inverse", "unrotated"):
        a, b = [interval(r[name]["angle"]) for r in banks]
        row[name + "_phase_contrast"] = a - b[::-1]
    # Only a prediction under the round scalar calibration. No chart data
    # enter the detector, angle estimation or modular test.
    row["target_log_ratio"] = (
        -2 / (21 * 36 * pi) * sqrt(1 - y @ y) * (np.array([0.6, 0.8, 0]) @ y) ** 2
    )
    return row


def anchor(rng, reg):
    # D remains on DB, second stock moves to A. One simultaneous turn and AC Z,Y.
    occ, h, _ = ld.apparatus()
    initial = occ[:, 0] * occ[:, 7]
    probe = expm(-1j * (h[0] + h[2])) @ ld.walk(TRANSFER) @ initial
    quadratures = []
    for terminal in ((), (2, 2, 2)):
        x = (occ[:, 2] - occ[:, 3]) @ abs(ld.walk(terminal) @ probe) ** 2
        quadratures.append(float(x))
    check(quadratures, [0, 1])
    rows = [
        draw(rng, reg, PHASE_N, [(1 + x) / 2, (1 - x) / 2], []) for x in quadratures
    ]
    xx = np.array(rows)[:, -2:]
    n = xx.sum(axis=1)
    return dict(rows=rows, **angular(((xx[:, 0] - xx[:, 1]) / n).tolist(), min(n)))


def pilot(rng, y):
    v, w, _ = panel.design()
    q = uniform.gate(y, v) * w / float(uniform.P)
    z = q @ v
    check(z, 2 * y / 7)
    total = 2**37
    misses = rng.negative_binomial(total, float(uniform.P), size=3)
    pos = rng.binomial(total, np.round((1 + z) / 2, 14))
    x = 7 * (pos / total - 0.5)
    err = 7 * sqrt(TAIL / (2 * total)) + 1e-10
    rr = np.array(
        [
            np.linalg.norm(np.maximum(abs(x) - err, 0)),
            np.linalg.norm(x),
            np.linalg.norm(abs(x) + err),
        ]
    )
    return {
        "accepted": total,
        "rejected": misses,
        "positive": pos,
        "recovered": x,
        "width": err,
        "entropy": -0.5 * np.log1p(-((2 * rr / 7) ** 2)),
        "lapse": np.sqrt(1 - rr[::-1] ** 2),
    }


def blinded(rows, cal):
    def p(row):
        x = row["forward"]
        lam = from_phase(x)
        return 2 * lam / (1 + lam)

    proj = 1 / 6 - 504 * (p(rows[0])[::-1] - p(rows[1]))
    prod = np.outer(proj, cal["lapse"])
    return -2 / (21 * 36 * pi) * np.array([prod.max(), prod[1, 1], prod.min()])


def conditioned(rng, y):
    """Read another pilot on the same hidden setting as H. Keep the blank flag."""
    v, w, _ = panel.design()
    row = uniform.gate(y, v) * w / float(uniform.P)
    mu = panel.observe(panel.settings()[0], False)[1]
    T = 2**39
    table = []
    for sense in (1, -1):
        Ymean = (v @ mu / 3) ** 2
        p = 0.5 + sense * (w @ Ymean - Ymean) / 4
        columns = []
        for axis in range(3):
            q = (1 + v[:, axis]) / 2
            categories = row @ np.stack(
                [p * q, p * (1 - q), (1 - p) * q, (1 - p) * (1 - q)], axis=1
            )
            check(categories.sum(), 1)
            columns.append(rng.multinomial(T, np.round(categories, 14)))
        table.append(columns)
    records = np.asarray(table)
    blank = records[:, :, 2:]
    n = blank.sum(axis=2)
    z = (blank[:, :, 0] - blank[:, :, 1]) / n
    err = sqrt(6 * TAIL / n.min()) + 1e-10
    dual = np.cross(z[0], z[1])
    width = err * (np.linalg.norm(z, axis=1).sum() + err)
    return {
        "counts": records,
        "attempts_rejected": rng.negative_binomial(T, float(uniform.P), size=(2, 3)),
        "blank_signs": z,
        "vector_error": err,
        "cross": dual,
        "cross_error": width,
    }


def spectral(result):
    # A common conversion across drives with arbitrary re-identification
    # of the two-level axes can retain only the ratio of modular gaps.
    for key in ("near", "far", "node"):
        profile = result[key]["joint"]
        e = profile["vector_error"]
        r = np.linalg.norm(profile["blank_signs"], axis=1)
        t = r[:, None] + e * np.array([-1, 0, 1])
        assert t.min() > 0 and t.max() < 1
        gaps = 2 * np.arctanh(t)
        profile["log_gap_ratio"] = np.log(gaps[1] / gaps[0, ::-1])
        cross = max(0, np.linalg.norm(profile["cross"]) - profile["cross_error"])
        profile["minimum_axis_rotation"] = asin(cross / np.prod(r + e))
    # Hold near out. Allow unknown slope and additive offset. Usable
    # with the intervals inferred from contact and pilot data alone.
    A, B, C = [
        np.array(result[key]["blinded_log_ratio"]) for key in ("near", "far", "node")
    ]
    assert A.max() < B.min() and B.max() < C.min()
    c = (B - A[::-1]) / (C[::-1] - B)
    far, node = [result[key]["joint"]["log_gap_ratio"] for key in ("far", "node")]
    return [
        (far[None, :] + np.outer(c, far - node[::-1])).min(),
        (1 + c[1]) * far[1] - c[1] * node[1],
        (far[None, :] + np.outer(c, far - node[::-1])).max(),
    ]


def run():
    reg = ld.stock()
    assert reg["manifest"] == dipole.MANIFEST
    probes, gates = exposures()
    rng = np.random.default_rng(SEED)
    result = {
        "registration": reg,
        "seed": SEED,
        "trials": N,
        "probe_trials": PHASE_N,
        "hold": M,
        "tailexp": TAIL,
        "beat": split(rng, reg, probes),
    }
    ps = iter(active())
    for name, y in zip(("pole", "near", "far", "node"), Y, strict=True):
        raw = [bank(rng, reg, next(ps), gates) for _ in range(2)]
        result[name] = {"raw": raw, "y": y}
    result["one_turn"] = anchor(rng, reg)
    for label, y in zip(("pole", "near", "far", "node"), Y, strict=True):
        row = result[label]
        row["read"] = [infer(item, result["one_turn"]["angle"]) for item in row["raw"]]
        row.update(compare(row["read"], y))
        row["pilot"] = pilot(rng, y)
        row["blinded_log_ratio"] = blinded(row["read"], row["pilot"])
    for name, y in zip(("pole", "near", "far", "node"), Y, strict=True):
        result[name]["joint"] = conditioned(rng, y)
    result["near_extrapolated"] = spectral(result)
    return json.loads(json.dumps(result, default=lambda x: x.tolist(), allow_nan=False))


if __name__ == "__main__":
    opt = argparse.ArgumentParser()
    opt.add_argument("--write", action="store_true")
    flag = opt.parse_args().write
    data = run()
    dst = HERE / "beat.json"
    if flag:
        dst.write_text(json.dumps(data, indent=2) + "\n")
    else:
        experiment.replay(data, json.loads(dst.read_text()))
    print("Matched beat", data["beat"]["matched"]["angle"])
    for key in ("pole", "near", "far", "node"):
        print(key)
        for a in data[key]["read"]:
            print(a["gap"], a["contact_gap"], a["beat_prediction"])
        for k, v in data[key].items():
            if k not in ("read", "raw", "pilot", "joint"):
                print(k, v)
