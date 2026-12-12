"""Obtain the compressed matrices by integer counts over dressed words."""

import json
from pathlib import Path
from itertools import product
from fractions import Fraction as F
import numpy as np
from ..return_threshold import alternating as alt
from ..return_threshold.pulses import open_pick
from ...row_23.mobile_response.circuits import inputs

HERE = Path(__file__).resolve().parent
OTHER = HERE.parent / "return_threshold"
COMMON = np.array([[125, -1, 0], [-1, 126, -1], [0, -1, 125]])
EDGE = np.array([[6, 9, 9], [9, 9, 6]])
A = np.array([[27, 18, 27], [28, 37, 82]])
B = np.array([[9, 0, -9], [6, 15, 24]])


def contract(p):
    t = alt.Target(9, p)
    words, idx, h = alt.chamber(t, 0)
    f = alt.frame_matrix(t)
    q = np.array(alt.CHARGE_THIRDS)[np.array(words)]
    flux = np.cumsum(q, axis=1)
    assert (flux[:, -2] == 3 * p).all() and not np.any(flux[:, -1])
    assert np.array_equal(f.T @ f, 1296 * np.eye(3, dtype=int))
    assert np.all(np.count_nonzero(f, axis=1) <= 1)
    # Operate each adjacent bond by an actual dressed exchange.
    op = 72 * f
    active = np.flatnonzero(np.any(f, axis=1))
    assert len(active) == 3888
    for i in active:
        for j in range(8):
            word, field = alt.run(words[i], 0, [j])
            z = idx[word]
            assert field == flux[z].tolist()
            op[z] -= 9 * f[i]
    checks = (f * f).T
    squared = np.sum(flux**2, axis=1)
    assert np.array_equal(f.T @ op, 1296 * COMMON)
    assert np.array_equal(checks @ squared, 1296 * A[p])
    assert np.array_equal(checks @ flux.sum(axis=1), 1296 * B[p])
    np.testing.assert_allclose(
        18 * (h @ f), op + squared[:, None] * f, atol=1e-11, rtol=0
    )
    mismatch = []
    for k, j in enumerate((9, 8)):
        diff = np.zeros(len(f), dtype=int)
        for i in active:
            word, field = alt.run(words[i], 0, [j])
            diff[i] = int(word[9] != words[i][9])
            assert bool(diff[i]) == (field[j] != flux[i, j])
        assert np.array_equal(9 * checks @ diff, 1296 * EDGE[k])
        mismatch.append(diff)
    # Group charges in thirds and site charges in ninths.
    signed = (1 - 2 * p) * (3 * np.eye(3, dtype=int) - 1) + p
    assert np.array_equal(3 * checks @ q[:, :9], 1296 * np.repeat(signed, 3, axis=1))
    return (words, idx, f, active, op, flux, np.array(mismatch))


def transfer(arms):
    words, _, f, active, *_ = arms[0]
    _, index, g, *_ = arms[1]
    result = []
    for mirror in (False, True):
        plan = open_pick(0) + [9] + open_pick(5)
        if mirror:
            plan = [(7 - j) % 10 for j in plan]
        b = -2 if mirror else -1
        z = np.zeros((3, 3), dtype=int)
        hits = 0
        for i in active:
            w, field = alt.run(words[i], 0, plan)
            if w[-1] != 5 or field[-1] != b:
                continue
            restored, base = alt.run(w, b, plan[::-1])
            assert restored == words[i] and base[-1] == 0
            z += np.outer(g[index[w]], f[i])
            hits += 1
        assert np.array_equal(z, 288 * np.array([[0, 0, 1], [0, 0, 0], [1, 0, 0]]))
        result.append([b, plan, hits, z.tolist()])
    return result


def pencil(p, b, a, left, right):
    return COMMON + np.diag(
        a * (A[p] + 2 * b * B[p] + 10 * b * b) + np.array([left, right]) @ EDGE
    )


def estimate(arm, p, b, a, left, r):
    # Bound ||(1-P)HP||² by the max absolute row sum of a rational 3x3 Gram.
    _, _, f, _, op, flux, edge = arm
    diag = a * np.sum((flux + b) ** 2, axis=1) + 9 * np.array([left, r]) @ edge
    K = 2 * (op + f * diag[:, None])
    vals = 2 * pencil(p, b, a, left, r)
    assert (K == K.round()).all() and (vals == vals.round()).all()
    residual = K.astype(np.int64) - f @ vals.astype(np.int64)
    assert not np.any(f.T @ residual)
    gram = residual.T @ residual
    # Simultaneous station and triple checks. Either boundary swap that exits
    # changes the station. The two exit sets differ in flux on link 9.
    added = 36**3 * ((left * left) * EDGE[0] + (r * r) * EDGE[1])
    assert (added == added.round()).all()
    gram += np.diag(added.astype(np.int64))
    upper = F(int(abs(gram).sum(axis=1).max()), 36**4)
    assert upper < 2
    return str(upper)


def observe(arms, a, left, r):
    def read(p, b):
        e, v = np.linalg.eigh(pencil(p, b, a, left, r) / 18)
        return e[0], v[:, 0] * np.sign(v[0, 0])

    N, u = read(0, 0)
    groups = u**2 - 1 / 3
    assert groups[0] < 0 and groups[1] > 1 / 6 and groups[2] < 0
    price = []
    for b in (-1, -2):
        P, v = read(1, b)
        amplitude = 2 * (u[0] * v[2] + u[2] * v[0]) / 9
        assert amplitude > 0
        price.append([b, N - P, amplitude**2])
    assert max(x[1] for x in price) > 0.08 / 18
    # For |b|>1 the diagonal dominates that at the same sign and |b|=1.
    levels = [(read(0, b)[0], b, read(0, b)[1][1] ** 2 - 1 / 3) for b in (-1, 0, 1)]
    bottom = min(k[0] for k in levels)
    return dict(
        rate=a,
        left=left,
        right=r,
        neutral_groups=groups.round(9).tolist(),
        both_b_gain_weight=np.round(price, 10).tolist(),
        free_b_middle=[
            [b, round(float(q), 9)] for e, b, q in levels if e - bottom < 1e-10
        ],
        leakage_squared_upper=[
            estimate(arms[p], p, b, a, left, r) for p, b in [(0, 0), (1, -1), (1, -2)]
        ],
    )


def filter_reading(p, b, a, left, right):
    e, v = np.linalg.eigh(pencil(p, b, a, left, right) / 18)
    delay = np.pi / (e[1:] - e[0])
    assert max(delay) <= 36 * np.pi
    weights = np.prod((1 + np.exp(-1j * np.outer(e - e[0], delay))) / 2, axis=1)
    np.testing.assert_allclose(weights, [1, 0, 0], atol=1e-13)
    roots = np.exp(2j * np.pi * np.arange(3) / 3) / np.sqrt(3)
    launch = v.T @ roots
    assert abs(launch[0]) > 0.12
    out = v @ (weights * launch)
    prob = float(np.vdot(out, out).real)
    measured = abs(out) ** 2 / prob
    np.testing.assert_allclose(measured, v[:, 0] ** 2, atol=1e-13, rtol=0)
    one_action = v @ (np.exp(-1j * e) * launch)
    return dict(
        delays=delay.round(9).tolist(),
        success=round(prob, 10),
        middle_unfiltered=round(
            float((1 - 2 * p) * (abs(one_action[1]) ** 2 - 1 / 3) + p / 3), 10
        ),
        middle_selected=round(float((1 - 2 * p) * (measured[1] - 1 / 3) + p / 3), 10),
    )


def compare(values):
    blocks = json.loads((OTHER / "blocks.json").read_bytes())
    results = {}
    for k, t in [("stopped", 0), ("held_same_windings", 1)]:
        val = next(x for x in values if x["rate"] == 1 and x["left"] == x["right"] == t)
        _, gain, weight = val["both_b_gain_weight"][0]
        item = blocks[k]
        for p, b, label in [(0, 0, "neutral"), (1, -1, "positive")]:
            assert np.array_equal(3 * pencil(p, b, 1, t, t), item[label]["matrix_x54"])
        assert abs(item["transfer"]["ideal"]["release"] - gain) < 1e-9
        assert abs(item["transfer"]["selected"] - weight) < 1e-10
        results[k] = [filter_reading(p, b, 1, t, t) for p, b in [(0, 0), (1, -1)]]
    return results


def acquire():
    initial = inputs()
    prior = json.loads((OTHER / "readings.json").read_bytes())
    assert initial["manifest_sha256"] == prior["manifest_sha256"]
    assert initial["ring_sha256"] == prior["enrollment_sha256"]
    first = initial["paths"][-1][:-1]
    assert prior["rim"] == first[1:] + first[:1]
    arms = [contract(p) for p in (0, 1)]
    values = [
        observe(arms, a, left, r)
        for a, left, r in product([0.5, 1], [0, 0.5, 1], [0, 0.5, 1])
    ]
    assert any(min(x[1] for x in v["both_b_gain_weight"]) < 0 for v in values)
    assert any(v["free_b_middle"][0][1] < 0 for v in values)
    return dict(
        manifest=prior["manifest_sha256"],
        gates=prior["enrollment_sha256"],
        stations=prior["rim"],
        exchange=COMMON.tolist(),
        contact=EDGE.tolist(),
        squares=A.tolist(),
        sums=B.tolist(),
        transferred=transfer(arms),
        filters=compare(values),
        values=values,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(acquire(), indent=2))
