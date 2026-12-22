"""Infer the crossed strength from 3 alone, then predict a triplet reading at 9."""

import json
from math import asin, pi, sin, sqrt
import numpy as np

from ...chime import ports
from ...unison_reply import front, packet
from .. import cross, cross_read, payment, predict
from ..recoil.read import AXIS, BASIS, D, T
from . import acquire as run

A = ports.Q[5] - ports.Q[1]
B = ports.P[1] - ports.P[5]
d = np.linalg.norm(A) / sqrt(2)
a = np.linalg.norm(A @ D - D * np.vdot(D, A @ D))
TRACE_COST = np.linalg.norm(A + B) ** 2 / 10
TOL = 1e-10
EDGES = [0, 2, 3, 6, 27]
RINGS = [0, 1, 7, 10]


def plus(x, m):
    y = m @ x - x * np.vdot(x, m @ x)
    return (x + 1j * y / np.linalg.norm(y)) / sqrt(2)


AT3, AT9 = plus(D, A), plus(T, B)


def kick(p, q, e):
    """Local spectral formula, independent of the stored detector sampler."""
    vals, v = np.linalg.eigh(ports.H[p] - ports.H[q])
    return (v * np.exp(1j * vals * e / 3)) @ v.conj().T


def returning(p, q, e, *, last=True):
    x = kick(p, q, e).conj().T @ T
    if last:
        x = ports.pulse(q, e / 3) @ x
    return float(abs(np.vdot(AT9, x)) ** 2 / 2)


def forward(p, q, e):
    return float((1 + (q - p) / 4 * a / d * sin(2 * d * e / 3)) / 4)


def invert(p, q, prob):
    if {p, q} != {1, 5}:
        raise ValueError("need a crossed pair")
    e = 3 * asin((4 * prob - 1) * (q - p) / 4 * d / a) / (2 * d)
    # Roundoff in forward followed by asin can move an endpoint a few ulps.
    if not abs(e) <= 0.5 + 8 * np.spacing(0.5):
        raise ValueError("outside calibrated branch")
    return float(np.clip(e, -0.5, 0.5))


def cost_floor(prob):
    """Any two-level generator with the given preparation and coherent time."""
    return 9 / 5 * (asin(sqrt(2 * prob)) - pi / 4) ** 2


def infer(q, at3, eps):
    # Deliberately no j, offers, loop data, 9 outcomes or random streams.
    p = 6 - q
    band = [at3[0] - eps, at3[1] + eps]
    lo, hi = sorted(invert(p, q, x) for x in band)
    mid, delta = (lo + hi) / 2, (hi - lo) / 2
    if lo * hi <= 0:
        raise ValueError("no resolved sign")

    def forecast(left):
        # Each exponential has norm-one derivative bound in its own angle.
        y = returning(left, q, mid)
        width = (1 + int(left != q)) * delta / 3
        return [y - width, y + width]

    return dict(
        eta=[lo, hi],
        K=sorted(float(TRACE_COST * x * x) for x in (lo, hi)),
        floor=min(cost_floor(x) for x in band),
        crossed=forecast(p),
        matched=forecast(q),
    )


def equal(x, y):
    if not np.allclose(x, y, rtol=0, atol=TOL):
        raise ValueError("changed response or preparation")


def audit(arm, p, q, j, ref):
    i, t, h = arm
    if i != ref[0] or not np.array_equal(t["lab"], ref[1]["lab"]):
        raise ValueError("different paths")
    if list(np.flatnonzero(h[1])[[2, 4]]) != [3, 9] or not h[1, 12]:
        raise ValueError("detector positions")
    for k in range(2):
        for site in np.flatnonzero(h[k]):
            ray = {3: AT3, 9: AT9}.get(site, AXIS) if k else AXIS
            equal(t["view"][k, site], ray)
    turns = np.sign(ref[1]["lo"] - ref[1]["hi"]) * 2 * pi
    z = j * pi / 6
    turns[0, 1 if p == 1 else 4] += -z if p == 1 else z
    turns[0, 23 if q == 1 else 26] += z if q == 1 else -z
    equal((t["lo"] - t["hi"]) / sqrt(12), turns)
    return (
        np.r_[
            h[0],
            t["lo"][0, EDGES],
            t["hi"][0, EDGES],
            t["close"][0, EDGES],
            t["rate"][0, RINGS].ravel(),
            t["lo"][1, 2],
            t["hi"][1, 2],
        ],
        (t["lo"][1, 2] + t["hi"][1, 2]) / 12 + 1 / 12,
    )


def confirm_geometry(arm, p, q, j):
    # Independent full path audit once per identical input class. This check is
    # separate from the inverse estimator below.
    i, t, _ = arm
    gains = cross_read.gains(arm)
    equal(gains[:, 2], [0, 1])
    equal(gains[:, 6], [0, -1])
    mesh = front.field.layout(i)
    if sorted(set(i["faces"][2]) | set(i["faces"][3])) != RINGS:
        raise ValueError("ring map")
    if list(np.flatnonzero(np.isin(mesh.pair, [2, 3]).any(axis=1))) != EDGES:
        raise ValueError("edge map")
    dirs = predict.directions((i, t, None))
    before, after, end = payment.passage(arm)
    e = 2 * sin(j * pi / 6) / 5
    U = kick(p, q, e)
    V = ports.pulse(q, e / 3)
    equal(dirs[12], BASIS)
    equal(dirs[3], U @ BASIS)
    for origin, L in ((15, U), (8, U.conj().T)):
        equal(before[origin], BASIS)
        equal(after[origin], L @ BASIS)
    equal(end, V @ U.conj().T @ BASIS)
    equal(abs(np.vdot(AT3, dirs[3][:, 1])) ** 2 / 2, forward(p, q, e))
    equal(abs(np.vdot(AT9, end[:, 0])) ** 2 / 2, returning(p, q, e))


def collect():
    ref = cross.calibration()[2]
    data = {name: [] for name in run.SERIES}
    intervals = {name: np.array([[0.0, 1.0], [0.0, 1.0]]) for name in run.SCANS}
    partners = {}
    checks = set()
    max_error = 0.0
    for p, q, j, k, probe, arm in run.load():
        key = p, q, j
        if key not in checks:
            confirm_geometry(arm, p, q, j)
            checks.add(key)
        local, w = audit(arm, p, q, j, ref)
        pair = q, j, k
        if p == 1:
            partners[pair] = local
        else:
            past = partners.pop(pair)
            equal(local, past)
            max_error = max(max_error, float(abs(local - past).max()))
        signs = arm[2][1, [3, 9]]
        if k < run.N:
            if probe is not None or len(data[key]) != k:
                raise ValueError("unexpected index")
            data[key].append([*(signs > 0), w])
        else:
            b = intervals[key]
            if not np.array_equal(b.mean(axis=1), probe):
                raise ValueError("changed bisection")
            b[[0, 1], (signs < 0).astype(int)] = probe
    if partners or len(checks) != len(run.SCANS):
        raise ValueError("missing partner")
    return {key: np.array(x) for key, x in data.items()}, intervals, max_error


def estimate(x, target, n, calibrated=None):
    x = np.array(x)
    y = float(x.mean())
    se = float(x.std(ddof=1) / sqrt(len(x))) if calibrated is None else calibrated
    return dict(
        n=len(x),
        mean=y,
        se=se,
        prediction=float(target),
        excludes_zero=abs(y) > n * se,
        agrees=bool(abs(y - target) <= n * se),
    )


def samples(rows):
    predicted = []
    by_orientation = {1: [], -1: []}
    deltas = []
    weights = []
    counts = []
    for q in (1, 5):
        p = 6 - q
        for j in (-3, 3):
            s = (q - p) // 4 * (j // 3)
            crossrow, base = (rows[left, q, j] for left in (p, q))
            delta = s * (crossrow[:, :2] - base[:, :2])
            deltas.extend(delta)
            by_orientation[s].extend(crossrow[:, 0])
            weights.extend(crossrow[:, 2])
            e = 2 * sin(j * pi / 6) / 5
            predicted.append(
                [s * (f(p, q, e) - f(q, q, e)) for f in (forward, returning)]
            )
            counts.append(
                dict(
                    q=q,
                    j=j,
                    crossed=crossrow[:, :2].sum(0).astype(int).tolist(),
                    matched=base[:, :2].sum(0).astype(int).tolist(),
                    changes=np.abs(delta).sum(0).astype(int).tolist(),
                )
            )
    # Each pair shares errors. The groups with s=+1 and -1 use independent streams.
    diff = np.array(by_orientation[1]) - np.array(by_orientation[-1])
    means = np.mean(predicted, axis=0)
    shifts = np.array(deltas)
    return dict(
        counts=counts,
        at3=estimate(shifts[:, 0], means[0], 4),
        at9=estimate(shifts[:, 1], means[1], 4),
        independent3=estimate(diff, 2 * means[0], 3),
        work=estimate(weights, 1 / 12, 3, sqrt(3 / len(weights)) / 6),
    )


def overlaps(x, y, eps=0):
    return bool(max(x[0] - eps, y[0]) <= min(x[1] + eps, y[1]) + 1e-9)


def check_scans(brackets, eps):
    rows = []
    for q in (1, 5):
        p = 6 - q
        for j in (-3, -1, 1, 3):
            crossed = brackets[p, q, j]
            matched = brackets[q, q, j]
            est = infer(q, crossed[0], eps)
            ok = [
                overlaps(x[1], est[key], eps)
                for x, key in ((crossed, "crossed"), (matched, "matched"))
            ]
            # Compare removing the final q turn, using the same inferred strength.
            lo, hi = est["eta"]
            missing = []
            for left, x in ((p, crossed), (q, matched)):
                value = returning(left, q, (lo + hi) / 2, last=False)
                radius = (hi - lo) / 6 if left != q else 0.0
                missing.append(overlaps(x[1], [value - radius, value + radius], eps))
            true_e = 2 * sin(j * pi / 6) / 5
            rows.append(
                dict(
                    q=q,
                    j=j,
                    crossed=crossed.tolist(),
                    matched=matched.tolist(),
                    inference=est,
                    overlaps=ok,
                    omit_last=missing,
                    input_consistent=bool(lo - 1e-9 <= true_e <= hi + 1e-9),
                    matched_at3=overlaps(matched[0], [0.25, 0.25], eps),
                )
            )
    return rows


def report():
    data, brackets, err = collect()
    n = sum(map(len, data.values())) + len(brackets) * run.STEPS
    return dict(
        receipt=packet.digest(run.BOOK),
        settlements=n,
        writes=2 * n,
        receiver_checks=20 * n,
        local_discrepancy=err,
        samples=samples(data),
        scans=check_scans(brackets, 0.0),
        allowance=check_scans(brackets, 0.001),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
