"""Finite mixtures of post-hit records for the seven-position comparison."""

import json
from hashlib import sha256
from math import pi

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx
from scipy.optimize import linprog

from . import dial_clock as d

c = d.c
FAST = (0, 0, 0, -2, 0, 1, 0)
TMIN = ("9.7095370575", "9.7095370576")
SIZE = 7
MODES = range(SIZE)
TEST = 10
LAST = 48
EPS = 1e-8


def forward():
    """Independent interval turn blocks, after the inversion has been fixed."""
    _, s, _, labels = c.w.apparatus()
    pos = (labels == 1).argmax(1)
    reps = [np.flatnonzero(pos == i)[0] for i in MODES]
    blocks = acb_mat(np.eye(7, dtype=int).tolist())
    for wait, parts in c.w.probe_rank.updates(s):
        for i, r in enumerate(reps):
            for j in MODES:
                blocks[i, j] *= wait[r]
        for part in parts:
            R = acb_mat(7, 7)
            for i, r in enumerate(reps):
                k, a, b = part[r]
                R[i, i] = a
                R[i, int(pos[k])] += b
            blocks = R * blocks
    z, v = blocks.eig(right=True)
    scale = [sum(abs(v[h, i]) ** 2 for h in MODES) for i in MODES]
    order = sorted(MODES, key=lambda i: abs(v[6, i]) ** 2 / scale[i], reverse=True)
    W = [[abs(v[h, i]) ** 2 / scale[i] for i in order] for h in MODES]
    assert all(W[6][i] > W[6][j] for i, j in d.PAIRS)
    theta = [(z[i] / z[order[0]]).arg() for i in order]
    second = blocks * blocks
    return W, theta, v, [abs(second[h, 6]) ** 2 for h in MODES]


def boxes(W, theta):
    """Global interval proof including every lift at or below ten."""
    X = arb_mat(W).transpose().inv().tolist()
    B = [[(max(W[h][i] / W[h][j] for h in MODES)).log() for j in MODES] for i in MODES]
    # With the first lift fixed to zero these bounds exclude |k| >= 7.
    T = arb(TEST)
    assert all(B[i][j] < 3.3 for i, j in d.PAIRS) and all(
        B[j][i] < 3.3 for i, j in d.PAIRS
    )
    assert 13 * arb.pi() > T * arb("3.3")
    cuts = 0
    branches = 0
    stats = {"excluded": 0, "positive": 0, "monotone": 0, "negative": 0}

    def check(a, left, right, kind, depth=0):
        assert depth < 70
        interval = left.union(right)
        E = [(u * interval).exp() for u in a]

        def value(row, terms):
            return sum(v * y for v, y in zip(row, terms, strict=True))

        if kind == "excluded":
            ok = any(value(row, E) < 0 for row in X)
        elif kind == "negative":
            ok = value(X[6], E) < 0
        elif kind == "monotone":
            ok = (
                all(value(row, E) > 0 for row in X[:6])
                and value(X[6], [a[i] * E[i] for i in MODES]) < 0
            )
        else:
            ok = all(value(row, E) > 0 for row in X)
        if ok:
            stats[kind] += 1
            return
        mid = (left + right) / 2
        check(a, left, mid, kind, depth + 1)
        check(a, mid, right, kind, depth + 1)

    fast = [2 * arb.pi() * k - t for k, t in zip(FAST, theta, strict=True)]
    lo, hi = map(arb, TMIN)
    check(fast, arb(0), 1 / hi, "positive")
    check(fast, 1 / hi, 1 / lo, "monotone")

    def extend(prefix, vals, upper):
        nonlocal cuts, branches
        i = len(prefix)
        if i == 7:
            branches += 1
            if prefix == FAST:
                check(vals, 1 / lo, upper, "negative")
            else:
                check(vals, 1 / T, upper, "excluded")
            return
        for k in range(-6, 7):
            x = 2 * arb.pi() * k - theta[i]
            bound = upper
            for j, y in enumerate(vals):
                assert x > y or x < y
                limit = (B[i][j] if x > y else B[j][i]) / abs(y - x)
                if bound is None or limit.upper() < bound:
                    bound = limit.upper()
            if bound < 1 / T:
                cuts += 1
            else:
                extend((*prefix, k), [*vals, x], bound)

    extend((0,), [arb(0)], None)
    assert stats["negative"] > 0
    return {
        "branches": branches,
        "pruned_prefixes": cuts,
        "interval_boxes": stats,
        "duration_bracket": list(TMIN),
        "lift": list(FAST),
    }


def response(W, phi, n, m):
    def amplitude(t):
        return W @ np.exp(1j * t * phi)

    return abs(amplitude(m + n) + (1j - 1) * amplitude(n) * amplitude(m)) ** 2


def decode(records, conditional, pilot):
    # Only folded angles, conditional yes/no rates and one signed pilot.
    best = min(records, key=lambda r: r["certificate"]["root_error"])
    e = best["certificate"]["root_error"]
    f = np.zeros((7, 7))
    for (i, j), angle in zip(d.PAIRS, best["angles"], strict=True):
        f[i, j] = f[j, i] = angle
    phi = f[0].copy()
    for i in range(2, 7):
        signs = [
            s for s in (-1, 1) if abs(d.fold(f[0, 1] - s * f[0, i]) - f[1, i]) <= 4 * e
        ]
        (sign,) = signs
        phi[i] *= sign
    offsets = np.arange(c.WAIT, c.WAIT + 2 * c.N)
    V = np.column_stack(
        [np.ones(len(offsets)), 2 * np.cos(np.outer(offsets, best["angles"]))]
    )
    left = np.linalg.pinv(V)
    W = []
    for hit, joint in conditional:
        values = left @ (joint / hit)
        packed = np.zeros((7, 7))
        for (i, j), prod in zip(d.PAIRS, values[1:], strict=True):
            packed[i, j] = packed[j, i] = prod
        np.fill_diagonal(packed, 1.0)
        weights = np.exp(np.log(packed).sum(axis=1) / 5)
        W.append(weights / weights.sum())
    W = np.array(W)
    hypotheses = [response(W, s * phi, 1, 1)[-1] for s in (1, -1)]
    (pick,) = [i for i, x in enumerate(hypotheses) if abs(x - pilot) < 1e-6]
    return (
        W,
        (-1) ** pick * phi,
        {
            "pilot_observed": pilot,
            "pilot_alternatives": hypotheses,
            "holder_for_angles": best["receiver"],
        },
    )


def plan(phi):
    # One delay lottery killing all off-diagonal entries. The optimum is
    # certified independently using a right inverse and a separating row.
    grid = np.arange(LAST + 1)
    freq = np.array([abs(d.fold(phi[i] - phi[j])) for i, j in d.PAIRS])
    E = np.exp(1j * np.outer(freq, grid))
    M = np.vstack([np.ones(len(grid)), E.real, E.imag])
    n = len(grid)
    fit = linprog(
        np.r_[np.zeros(n), -1],
        A_eq=np.c_[M, np.zeros(43)],
        b_eq=np.eye(43)[0],
        A_ub=np.c_[-np.eye(n), np.ones(n)],
        b_ub=np.zeros(n),
    )
    dual = linprog(
        np.r_[np.zeros(42), -1],
        A_ub=np.c_[-M[1:, :-1].T, np.ones(n - 1)],
        b_ub=np.zeros(n - 1),
        bounds=(-1, 1),
    )
    assert fit.success and dual.success
    return fit.x[:-1], dual.x[:-1]


def certify_plan(theta, q, witness):
    freq = [abs((theta[i] - theta[j]).cos().acos()) for i, j in d.PAIRS]
    M = arb_mat(
        [[1] * (LAST + 1)]
        + [[(t * n).cos() for n in range(LAST + 1)] for t in freq]
        + [[(t * n).sin() for n in range(LAST + 1)] for t in freq]
    )
    v = arb_mat(q[:, None].tolist())
    rhs = arb_mat([[int(i == 0)] for i in range(43)])
    corrected = v + M.transpose() * (M * M.transpose()).solve(rhs - M * v)
    min_weight = min(corrected[i, 0].lower() for i in range(LAST + 1))
    assert min_weight > arb(".00024")
    dist = sum(abs(corrected[i, 0] - v[i, 0]) for i in range(LAST + 1))
    assert dist < arb(".00000001")
    mass = sum(v[i, 0] for i in range(LAST + 1))
    assert sum(abs(corrected[i, 0] - v[i, 0] / mass) for i in range(LAST + 1)) < arb(
        "5e-10"
    )
    margin = min(
        sum(M[i + 1, n] * arb(float(witness[i])) for i in range(42)).lower()
        for n in range(LAST)
    )
    assert margin > arb(".000012")
    return {
        "last": LAST,
        "positive_floor": 0.00024,
        "separation": 0.000012,
        "correction_l1": 1e-8,
        "weights": q.tolist(),
        "dual": witness.tolist(),
    }


def prepare(W, phi, t=TEST, lift=FAST):
    scores = np.exp((2 * pi * np.array(lift) - phi) / t)
    r = scores / scores.sum()
    p = np.linalg.solve(W.T, r)
    return p / p.sum(), r


def kicked(W, phi, r, lag=3):
    a = W @ np.exp(1j * lag * phi)
    b = W @ (r * np.exp(1j * lag * phi))
    return (1 + 2 * abs(a) ** 2) * (W @ r) + 2 * ((1j - 1) * a * b.conj()).real


def controls(p, q):
    _, _, start, labels = c.w.apparatus()
    U = c.taps.native_period()
    flags = labels == 1
    visitor = start @ np.ones(20) / np.sqrt(20)
    Y = (U @ (U @ visitor))[:, None] * flags
    success = np.linalg.norm(Y, axis=0) ** 2
    Y = Y / np.linalg.norm(Y, axis=0)

    def pulse(n, m):
        z = np.linalg.matrix_power(U, n) @ Y
        z = np.linalg.matrix_power(U, m) @ (z * np.where(flags, 1j, 1))
        return np.sum(abs(z) ** 2 * flags, axis=0)

    if p is None:
        return float(pulse(1, 1)[-1])
    p = p * success
    p /= p.sum()
    scheduled = []
    columns = []
    Z = Y
    for n in range(LAST + 24):
        scheduled.append(flags.T @ (abs(Z) ** 2 @ p))
        if n <= LAST:
            columns.append(Z * np.sqrt(p * q[n]))
        Z = U @ Z
    ensemble = np.hstack(columns)
    delayed = np.linalg.matrix_power(U, 3)
    signs = np.array(
        [
            np.linalg.norm(
                (delayed @ (ensemble * np.where(mask[:, None], 1j, 1)))[mask]
            )
            ** 2
            for mask in flags.T
        ]
    )

    def read(n):
        return q @ np.array(scheduled[n : n + LAST + 1])

    return pulse(2, 3), pulse(1, 1), np.array([read(n) for n in (0, 1, 19, 23)]), signs


def generate(mounted=False):
    source, panels = d.inputs(mounted)
    dial = json.loads((c.w.HERE / "dial_clock.json").read_text())
    assert source == dial["source"]
    for panel, previous in zip(panels, dial["reports"], strict=True):
        series, hit, joint = panel[2]
        packed = np.r_[series, hit, joint].astype("<i8").tobytes()
        if sha256(packed).hexdigest() != previous["survey_digest"]:
            # The last rounded decimal can depend on the BLAS build.
            fresh = d.calibrate(series, hit, joint)
            for key in ("angles", "hit_gaps", "release_gaps", "hit_rate"):
                np.testing.assert_allclose(fresh[key], previous[key], atol=2e-8, rtol=0)
    W, theta, observed = decode(
        dial["reports"], [panel[2][1:] for panel in panels], controls(None, None)
    )
    q, witness = plan(theta)
    p, r = prepare(W, theta)
    hit = np.array([panel[2][1] / c.SCALE for panel in panels])
    proposal = p / hit
    rate = 1 / proposal.sum()
    proposal *= rate
    with ctx.workprec(140):
        law, phases, vectors, actual_hit = forward()
        assert all(abs(phases[i] - float(theta[i])) < arb("1e-12") for i in MODES)
        assert all(
            abs(law[h][i] - float(W[h, i])) < arb("1e-10") for h in MODES for i in MODES
        )
        certificate = boxes(law, phases)
        stationarity = certify_plan(phases, q, witness)
        E = [
            ((k * 2 * arb.pi() - a) / TEST).exp()
            for k, a in zip(FAST, phases, strict=True)
        ]
        exact = arb_mat(law).transpose().solve(arb_mat([[v / sum(E)] for v in E]))
        assert all(v / sum(E) > arb(".0493") for v in E)
        raw = [arb(float(proposal[h])) * actual_hit[h] for h in MODES]
        assert sum(abs(exact[i, 0] - raw[i] / sum(raw)) for i in MODES) < arb("5e-10")
        assert all(abs(exact[i, 0] - float(p[i])) < arb("1e-8") for i in MODES)
        assert all(
            abs(
                sum(
                    vectors[h, i].conjugate() * exact[h, 0] * vectors[h, j]
                    for h in MODES
                )
            )
            > 0
            for i, j in d.PAIRS
        )
    # Predict delayed, signed local returns from the prepared modular law.
    modular = -TEST * np.log(W.T @ p)
    actual, other, terminal, signed = controls(proposal, q)
    kicked_prediction = kicked(W, modular, r)
    assert max(abs(kicked_prediction - signed)) < EPS
    prediction = response(W, modular, 2, 3)
    pilot_held = response(W, modular, 1, 1)[0:6]
    assert max(abs(prediction - actual)) < EPS
    assert max(abs(pilot_held - other[0:6])) < EPS
    assert np.max(abs(terminal - W @ r)) < EPS
    return {
        "source": source,
        "scope": "Coherent symmetric visitor. Computed probabilities. Conditional hit resets, independent finite wait, signed +i presence pulse as supplied apparatus.",
        "data": observed,
        "hit_profiles": W.tolist(),
        "phase": theta.tolist(),
        "global": certificate,
        "delay": stationarity,
        "example": {
            "duration": TEST,
            "normalized_lottery_trace_norm_bound": 1e-9,
            "return_operator_error_for_unit_ball": 4.1e-7,
            "hit_lottery": p.tolist(),
            "proposed_detector": proposal.tolist(),
            "acceptance": float(rate),
            "mode_weights": r.tolist(),
            "stationary": (W @ r).tolist(),
            "readings": terminal.tolist(),
            "kicked_prediction": kicked_prediction.tolist(),
            "kicked_held": signed.tolist(),
            "kicked_opposite": kicked(W, -modular, r).tolist(),
            "forecast_23": prediction.tolist(),
            "held_23": actual.tolist(),
            "forecast_11": pilot_held.tolist(),
            "held_11": other[0:6].tolist(),
            "opposite_23": response(W, -modular, 2, 3).tolist(),
            "uniform_max_error": float(np.max(abs(terminal - 1 / 7))),
        },
        "duration_20_lottery": prepare(W, theta, 20)[0].tolist(),
        "other_lift_100_lottery": prepare(W, theta, 100, [0] * 7)[0].tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(generate(), allow_nan=False, indent=1))
