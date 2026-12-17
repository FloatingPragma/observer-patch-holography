"""Two independent appointments from receiver trits on the Level 2 guide.

The decoder is given a repeated traversal of all four contacts, once each,
the charge rule and sharp or signed launches. It has no itinerary, rotation,
electric price, epoch, position or field input. Single and paired samples
are disjoint.
"""

import json
from itertools import pairwise, permutations
from math import acos, asin, log, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm_frechet, schur

from . import end_history as h
from . import registration as reg

COUNTS = reg.HERE / "end_sample.json"
EPS = 1e-10
RISK = 0.01
EVENTS = 1024
T = 24
SINGLE = 3 * (T + 1)
START = h.PAIRS.index((0, 4))
COST = np.array(
    [sum((int(i <= k) - 3 * int(j <= k)) ** 2 for k in range(4)) for i, j in h.PAIRS]
)
BASE = np.diag(COST - 18.5)


def rank_word(side, row):
    # First arrival witnesses the descents along the path. Departure gives a
    # uniform lower bound on all unequal swaps on the principal branch.
    if side == 0:
        if row[5] <= EPS:
            raise ValueError("No end traversal")
        path = [3, 2, 1, 0]
        first = 1
    else:
        path = list(range(4))
        floor = (4 * (1 - row[5] - EPS) / pi**2) ** 4
        if floor <= 2 * EPS:
            raise ValueError("No crossing floor")
        first = next((j for j in range(1, 5) if row[3 * j + 1] > floor / 2), None)
    orders = []
    for order in permutations(range(4)):
        gates = list(map(order.index, path))
        if 1 + sum(i > j for i, j in pairwise(gates)) == first:
            orders.append(order)
    if len(orders) != 1:
        raise ValueError("Unknown word")
    return orders[0]


def bounds(side, raw, controls):
    x = raw[5]
    a, b = controls[:, 5]
    if side == 0:
        lo = a + b - 2 * EPS
        hi = a + b + 2 * EPS
        p = ((x - EPS) / hi, (x + EPS) / lo)
        d = (1 - 2 * (a + EPS) / lo, 1 - 2 * (a - EPS) / hi)
    else:
        p = (1 - x - EPS, 1 - x + EPS)
        d = (a - b - 2 * EPS, a - b + 2 * EPS)
    if not (0 < p[0] <= p[1] < 0.5 and 0 < d[0] <= d[1] < 1):
        raise ValueError("Pulse contrast")

    def end(q, v):
        c = acos(v / (2 * sqrt(q)))
        f = c / sin(c)
        # sin(c)^2-q = 1-q-v^2/(4q) has no interior turning point
        # on the measured box, by the following check against 2*q=v.
        return np.array([sqrt(q) * f, 2 * f * sqrt(1 - q - v * v / (4 * q)) / 3])

    assert 2 * p[1] < d[0] or 2 * p[0] > d[1]
    low = acos(d[1] / (2 * sqrt(p[0])))
    high = acos(d[0] / (2 * sqrt(p[1])))
    c = np.array([end(q, v) for q in p for v in d])
    # Account for opposing monotonicities without using their cancellation.
    l = c.min(axis=0) * min(1, low / sin(low) / (high / sin(high))) - 1e-12
    u = c.max(axis=0) * max(1, high / sin(high) / (low / sin(low))) + 1e-12
    return p, d, (l + u) / 2, float(max(u - l) / 2)


def operation(order, z):
    # An irrelevant common phase is removed on each contact.
    W = np.eye(20, dtype=complex)
    diff = np.zeros((2, 20, 20), complex)
    for k in order:
        perm = list(range(5))
        perm[k], perm[k + 1] = k + 1, k
        B = -np.eye(20)[[h.PAIRS.index((perm[i], perm[j])) for i, j in h.PAIRS]]
        M = -1j * (z[0] * B + z[1] * BASE)
        v, vg = expm_frechet(M, -1j * B)
        vc = expm_frechet(M, -1j * BASE, compute_expm=False)
        diff = v @ diff + np.array([vg, vc]) @ W
        W = v @ W
    return W, diff


def calibration(order, site, z):
    U, dU = operation(order, z)
    mask = h.span.masks(site)[2]
    a = U[:, START]
    b = U @ a
    da = dU[:, :, START]
    db = dU @ a + da @ U.T
    f = np.array([(abs(v) ** 2) @ mask for v in (a, b)])
    j = np.array([2 * np.real(d @ (v.conj() * mask)) for v, d in ((a, da), (b, db))])
    return f, j


def refine(side, order, z, r, row):
    y = row[[5, 8]]
    trials = [z, z * np.array([1, -1])]
    miss = [
        abs(calibration(order, side, a)[0][1] - y[1]) - 2 * 8 * 18.5 * r - 2 * EPS
        for a in trials
    ]
    if not min(miss) <= 0 < max(miss):
        raise ValueError("Unresolved electric sign")
    z = trials[int(np.argmin(miss))]
    gap = max(miss)
    for _ in range(2):
        x, j = calibration(order, side, z)
        step = np.linalg.inv(j)
        z = z + step @ (y - x)
        r = (
            np.linalg.norm(step, ord=np.inf)
            * (EPS + 1e-12 + 1e-8 * r + 2 * (8 * 18.5 * r) ** 2)
            + 1e-13
        )
    if max(abs(calibration(order, side, z)[0] - y)) > 2 * 8 * 18.5 * r + 2 * EPS:
        raise ValueError("Inconsistent calibration")
    return z, float(r), float(gap)


def labels(single, delta, origin):
    # All tags include a fresh history of two consecutive trit questions.
    # Use the reference's 25 singles. The matching horizon is 0..23.
    out = {}
    gaps = []
    for key, v in single.items():
        losses = [max(abs(single[origin][i : i + 2] - v[:2]).ravel()) for i in range(T)]
        if not min(losses) <= 2 * delta < sorted(losses)[1]:
            raise ValueError("Ambiguous trit")
        out[key] = int(np.argmin(losses))
        gaps.append(sorted(losses)[1])
    if len(set(out.values())) != len(out):
        raise ValueError("Repeated mark")
    return out, float(min(gaps))


def spectrum(U, du):
    a, v = schur(U, output="complex")
    z = np.diag(a)
    w = abs(v[START]) ** 2
    perm = np.argsort(-w)
    w, z, v = w[perm], z[perm], v[:, perm]
    assert np.linalg.norm(U @ v - v * z) < 1e-11
    sep = abs(z[:, None] - z[None, :] + 4 * np.eye(20)).min(axis=1)
    assert min(sep) > 2 * du
    err = du / (sep - du)
    assert w[0] - err[0] > w[1] + err[1] and w[1] - err[1] > max(w[2:] + err[2:])
    gap = np.array([log((w[0] + i * err[0]) / (w[1] - i * err[1])) for i in (-1, 1)])
    theta = float(np.angle(z[0] / z[1]))
    rad = 4 * asin(du / 2)
    step = [(theta - rad) / gap[1], (theta + rad) / gap[0]]
    assert w[2] - err[2] > max(w[3:] + err[3:])
    lo, hi = [log((w[0] + i * err[0]) / (w[2] - i * err[2])) for i in (-1, 1)]
    third = abs(
        np.angle(
            z[0] / z[2] * np.exp(-1j * (theta * log(w[0] / w[2]) / log(w[0] / w[1])))
        )
    )
    return (
        v,
        theta,
        rad,
        gap,
        step,
        sqrt(2) * (err[0] + err[1]),
        float(third - rad - (step[1] * hi - step[0] * lo)),
    )


def coherence(site, U, v, du, basis_error, records, copies):
    a = h.analysis(site, U, T)[SINGLE:]
    dual = np.linalg.pinv(a)
    q = h.matrix_element(dual, v[:, 0], v[:, 1])
    residual = abs(q @ a - h.matrix_element(np.eye(400), v[:, 0], v[:, 1])).sum() * 2
    assert residual < 1e-9
    # Each trial reports one of nine outcomes, including misses.
    width = [np.linalg.norm(np.ptp(x.reshape(-1, 9), axis=1)) for x in [q.real, q.imag]]
    sampling = np.linalg.norm(width) * sqrt(log(2 * EVENTS / RISK) / (2 * copies))
    systematic = basis_error + residual + 2 * T * du * abs(q).sum() + 1e-9
    return (
        {key: q @ v0 for key, v0 in records.items()},
        float(sampling),
        float(systematic),
    )


def beat(values, err, theta, rad, gap, origin):
    phases = {}
    times = {}
    ids = {}
    z0 = values[origin]
    for name, v in values.items():
        beta = float(np.angle(v / z0))
        if min(abs(v), abs(z0)) <= err:
            raise ValueError("No phase")
        e = asin(err / abs(v)) + asin(err / abs(z0))
        candidates = [
            j
            for j in range(T)
            if abs(np.angle(np.exp(1j * (j * theta - beta)))) <= e + j * rad
        ]
        if len(candidates) != 1:
            raise ValueError("Phase alias")
        n = candidates[0]
        unwrapped = beta + 2 * pi * round((n * theta - beta) / (2 * pi))
        phases[name] = [beta, e]
        ids[name] = n
        times[name] = (
            [(unwrapped - e) / gap[1], (unwrapped + e) / gap[0]] if n else [0.0, 0.0]
        )
    if len(set(ids.values())) != len(ids):
        raise ValueError("Repeated phase")
    return ids, phases, times


def anchored(records, decoder, *args):
    # The only release metadata is that one of these marks is the release.
    answers = []
    for name in records:
        try:
            answers.append(decoder(records, *args, name))
        except ValueError:
            continue
    if len(answers) != 1:
        raise ValueError("Ambiguous origin")
    return answers[0]


def panel(side, calibration_data, scale, raw, copies):
    # Calibration uses a separate, named sharp release.
    row = np.array(calibration_data["marks"]["0"][:15]) / scale
    controls = np.array(calibration_data["phase_controls"])[:, :6] / scale
    order = rank_word(side, row)
    p, d, z0, r0 = bounds(side, row, controls)
    z, r, sign = refine(side, order, z0, r0, row)
    U, _ = operation(order, z)
    du = 4 * 18.5 * r + 1e-10
    v, theta, rad, gap, step, err, third = spectrum(U, du)
    records = {k: np.asarray(x) / copies for k, x in raw.items()}
    for counts in records.values():
        for hist in (
            counts[:SINGLE].reshape(T + 1, 3),
            counts[SINGLE:].reshape(T * (T + 1) // 2, 9),
        ):
            if np.min(hist) < 0 or not np.all(hist.sum(axis=1) == 1):
                raise ValueError("Missing outcomes")
    singles = {k: x[:SINGLE].reshape(-1, 3) for k, x in records.items()}
    pairs = {k: x[SINGLE:] for k, x in records.items()}
    shot = sqrt(log(2 * EVENTS / RISK) / (2 * copies))
    appoint, wrong = anchored(singles, labels, shot)
    values, noise, sys = coherence(side, U, v, du, err, pairs, copies)
    ids, phases, times = anchored(values, beat, noise + sys, theta, rad, gap)
    if ids != appoint:
        raise ValueError("Clock disagreement")
    tags = sorted(ids, key=ids.get)
    intervals = [[(ids[b] - ids[a]) * u for u in step] for a, b in pairwise(tags)]
    # At each non-origin mark, the shift used only the first two
    # single questions. The last one is disjoint from both clocks.
    held = []
    for k in tags[1:]:
        wait = ids[k] + T
        trial = np.linalg.matrix_power(U, wait)[:, START]
        prob = h.span.masks(side) @ abs(trial) ** 2
        error = float(max(abs(prob - singles[k][-1])))
        allowance = shot + 2 * wait * du + 1e-10
        if error > allowance:
            raise ValueError("Held late trit")
        held.append(
            {
                "mark": k,
                "cycles_from_release": wait,
                "prediction": prob.tolist(),
                "observed": singles[k][-1].tolist(),
                "residual": error,
                "allowance": allowance,
            }
        )
    return {
        "order": list(order),
        "first_probability": list(p),
        "quadrature": list(d),
        "first_estimate": z0.tolist(),
        "initial_radius": r0,
        "wrong_sign_gap": sign,
        "exchange": float(z[0]),
        "electric": float(z[1]),
        "radius": r,
        "unitary_error": du,
        "beat": theta,
        "beat_radius": rad,
        "reference_log_ratio": gap.tolist(),
        "per_local_cycle": step,
        "third_mismatch_floor": third,
        "single_radius": shot,
        "nearest_wrong_single": wrong,
        "pair_radius": noise,
        "pair_systematic": sys,
        "phase": phases,
        "paired_times": times,
        "marks": ids,
        "codes": tags,
        "intervals": intervals,
        "held": held,
        "velocity_multiplier": [1 / step[1], 1 / step[0]],
    }


def field_match(panels, source):
    # Held electric observations are opened after both local inversions.
    from . import tap_join as field

    records = json.loads(field.INPUT.read_bytes())
    assert records["source"] == source and records[
        "material_records_sha256"
    ] == reg.digest(h.INPUT)
    comp = field.tap_address.component(2)
    out = {}
    for meter in records["readings"]:
        home = str(meter["home"])
        dates = field.infer(meter, comp, records["precision"], records["charge"])[
            "field_writes"
        ]
        panel = panels[home]
        k, m, *hold = panel["codes"]
        rate = (dates[m] - dates[k]) / panel["marks"][m]
        if rate <= 0 or not all(
            dates[j] - dates[k] == rate * panel["marks"][j] for j in hold
        ):
            raise ValueError("Field cadence")
        out[home] = {
            "writes": dates,
            "rate": rate,
            "per_field_write": [t / rate for t in panel["per_local_cycle"]],
        }
    return out


def make():
    pilot = json.loads(h.INPUT.read_bytes())
    raw = json.loads(COUNTS.read_bytes())
    assert pilot["source"] == raw["source"]
    panels = {}
    for site, name in ((0, "152"), (4, "153")):
        panels[name] = panel(
            site,
            pilot["homes"][name],
            pilot["scale"],
            raw["counts"][name],
            raw["copies_per_setting"],
        )
    a, b = panels.values()
    if sorted(a["marks"].values()) != sorted(b["marks"].values()):
        raise ValueError("Distinct appointments")
    return {
        "source": pilot["source"],
        "sha256": {p.name: reg.digest(p) for p in (h.INPUT, COUNTS)},
        "scope": "Independent local estimates from calibrated trits and sampled pairs. No ruler, field or itinerary enters.",
        "failure_bound": RISK,
        "receivers": panels,
        "matched": [list(v) for v in zip(a["codes"], b["codes"], strict=True)],
        "field_sha256": reg.digest(reg.HERE / "tap_join_records.json"),
        "field": field_match(panels, raw["source"]),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
