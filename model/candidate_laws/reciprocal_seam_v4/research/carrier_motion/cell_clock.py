"""Clock from terminal charge records of one leaf. Geometry and gates
are hidden from read(). Only the follow-up uses the registered guide.
"""

import json
from hashlib import sha256
from math import asin, log, sqrt

import numpy as np
from scipy.linalg import hankel, svd

from . import axis_tapes as taps
from . import axis_words as w

N = 512
D = 43
WAIT = 24
LIMIT = 23
SCALE = 10**13
EPS = 3e-12
MARKS = (0, 1, 2, 3, 4, 5, 6, 7, 9, 12, 15, 18, 19, 20, 21, 22, 23)
SELECT = 19
FUTURE = 1200
SEED = 1671235


def raw(mounted=False):
    source, _, start, labels = w.apparatus(mounted)
    U = taps.native_period()
    y = start @ np.ones(20) / sqrt(20)
    slots = (labels == 1) / sqrt(20)
    assert np.linalg.norm(y - slots[:, 6]) < 1e-13
    assert np.linalg.norm(U @ slots - slots @ (slots.T @ U @ slots)) < 1e-13
    # Both visitor presence choices of a leaf at visit one are retained.
    following = U @ y
    a = np.column_stack(
        [
            y,
            *[following * (labels[:, k] == 1) for k in w.HOMES],
            *[following * (labels[:, k] != 1) for k in w.HOMES],
        ]
    )
    table = []
    assert FUTURE >= WAIT + 2 * N + LIMIT
    for _ in range(FUTURE + 1):
        table.append((labels == 1).T @ abs(a) ** 2)
        a = U @ a
    table = np.rint(np.array(table) * SCALE).astype(np.int64)
    rng = np.random.default_rng(SEED)
    out = []
    for i, k in enumerate(w.HOMES):
        tags = list(map(str, rng.choice(10000, len(MARKS), replace=False)))
        truth = dict(zip(tags, MARKS, strict=True))
        rng.shuffle(tags)
        hit = table[:, k, 0]
        branch = table[:, k, 1 + i]
        miss = table[:, k, 3 + i]
        local = {m: hit[WAIT + truth[m] : WAIT + truth[m] + 2 * N] for m in tags}
        # This pair measurement is separate from all appointment copies.
        anchor = None if k == 6 else (int(hit[1]), branch[WAIT : WAIT + 2 * N])
        history = np.linalg.matrix_power(U, SELECT) @ y[:, None]
        mask = labels[:, k, None] == 1
        observed = []
        for _ in range(SELECT, LIMIT + 1):
            observed.append(round(SCALE * np.linalg.norm(history * mask) ** 2))
            history = U @ np.hstack([history * mask, history * ~mask])
        out.append(
            (
                local,
                anchor,
                truth,
                hit[SELECT : LIMIT + 1],
                observed,
                int(hit[FUTURE]),
                int(branch[SELECT - 1] + miss[SELECT - 1]),
            )
        )
    return source, out


def pencil(seq):
    # The actual seven-line support gives rank at most 43. An empirical
    # lower bound forces all lines to be present and distinct.
    H = hankel(seq[:N], seq[N - 1 : -1])
    K = hankel(seq[1 : N + 1], seq[N:])
    q, s, b = svd(H, full_matrices=False)
    q, b = q[:, :D], b[:D].T
    x, y = q.T @ H @ b, q.T @ K @ b
    B = np.linalg.solve(x.T, y.T).T
    z, R = np.linalg.eig(B)
    cond = float(np.linalg.cond(R))
    norm = float(np.linalg.norm(B, 2))
    small = float(np.linalg.svd(x, compute_uv=False)[-1])
    loss = 2 * N * EPS
    if small <= loss or s[D] > loss:
        raise ValueError("Seven-line rank")
    e = cond * ((1 + norm) * loss / (small - loss) + 1e-11)
    if min(abs(z)) < 1 - e or max(abs(z)) > 1 + e:
        raise ValueError("Nonunitary record")
    z = z / abs(z)
    e *= 2
    dist = float(abs(z[:, None] - z[None, :] + 4 * np.eye(D)).min())
    if dist <= 2 * e:
        raise ValueError("Unresolved beats")
    V = z[None, :] ** np.arange(2 * N)[:, None]
    inv = np.linalg.pinv(V)
    angle = np.angle(z)
    selected = np.flatnonzero(angle > 2 * e)
    assert len(selected) == 21
    proof = {
        "singular_lower": small,
        "condition": cond,
        "operator_norm": norm,
        "root_error": e,
        "min_gap": dist,
    }
    return z, inv, selected, proof


def read(series, reset):
    keys = list(series)
    rates = np.array([series[k] for k in keys]) / SCALE
    z, inv, pos, cert = pencil(rates[0])
    e = cert["root_error"]
    norm = np.linalg.norm(inv, 2)
    assert (
        np.linalg.norm(inv @ (z[None, :] ** np.arange(2 * N)[:, None]) - np.eye(D))
        < 1e-11
    )

    def error(delta):
        return float(
            norm * (sqrt(2 * N) * delta + e * np.linalg.norm(np.arange(2 * N))) + 1e-10
        )

    err = error(EPS)
    allc = rates @ inv.T
    c = abs(allc[0, pos])
    if reset is None:
        lo, hi = c - err, c + err
    else:
        hit, joint = reset
        p = hit / SCALE
        if p < 0.1:
            raise ValueError("Weak anchor")
        q = abs((inv @ (joint / hit))[pos])
        rad = error(2 * EPS / p)
        if min(q) <= rad or min(c) <= err:
            raise ValueError("No local return")
        lo, hi = (c - err) ** 2 / (q + rad), (c + err) ** 2 / (q - rad)
    i, j = np.argsort(-(lo + hi))[:2]
    if not (lo[i] > hi[j] and lo[j] > max(np.delete(hi, [i, j]))):
        raise ValueError("Ambiguous leading pair")
    # The two largest products use the same largest release weight.
    # The remaining side can only be the folded sum or difference.
    freq = np.angle(z[pos])
    ae = 2 * asin(e / 2)
    candidates = [
        k
        for k in range(len(freq))
        if k not in (i, j)
        and min(
            abs(abs(np.angle(np.exp(1j * (freq[i] + s * freq[j])))) - freq[k])
            for s in (-1, 1)
        )
        <= 3 * ae
    ]
    if len(candidates) != 1:
        raise ValueError("Unresolved frequency triangle")
    k = candidates[0]
    if lo[j] <= hi[k]:
        raise ValueError("Unresolved log gap")
    gap = [log(lo[j] / hi[k]), log(hi[j] / lo[k])]
    theta = freq[i]
    duration = [(theta - ae) / gap[1], (theta + ae) / gap[0]]
    phases = allc[:, pos[i]]
    if min(abs(phases)) <= err:
        raise ValueError("Hidden clock")
    phase_radius = 2 * asin(err / min(abs(phases))) + LIMIT * ae
    matches = []
    margins = []
    for h, ref in enumerate(phases):
        tests = abs(
            np.angle(
                (phases / ref)[:, None] * np.exp(-1j * theta * np.arange(LIMIT + 1))
            )
        )
        if np.all((tests <= phase_radius).sum(axis=1) == 1):
            picks = tests.argmin(axis=1)
            if len(set(picks)) == len(keys):
                matches.append((h, dict(zip(keys, map(int, picks), strict=True))))
        margins.append(float(max(tests.min(axis=1))))
    if len(matches) != 1:
        raise ValueError("Unknown origin")
    origin, dates = matches[0]

    # Extrapolate from the release coefficients on either side of the window.
    def forecast(day):
        n = day - WAIT
        return {
            "visit": day,
            "prediction": float((allc[origin] @ (z**n)).real),
            "allowance": float(sqrt(D) * err + abs(n) * e + EPS),
        }

    other_gap = [log(lo[i] / hi[k]), log(hi[i] / lo[k])]
    other_time = [(freq[j] - ae) / other_gap[1], (freq[j] + ae) / other_gap[0]]
    wrong_sign = [
        (2 * np.pi - freq[j] - ae) / other_gap[1],
        (2 * np.pi - freq[j] + ae) / other_gap[0],
    ]
    return {
        "calibration": cert,
        "coefficient_error": err,
        "leading_product": [lo[i], hi[i]],
        "second_product": [lo[j], hi[j]],
        "opposite_product": [lo[k], hi[k]],
        "phase_per_visit": theta,
        "phase_radius": phase_radius,
        "nearest_wrong_origin": sorted(margins)[1],
        "log_ratio": gap,
        "modular_per_visit": duration,
        "other_pair": other_time,
        "other_pair_reversed": wrong_sign,
        "dates": dates,
        "held": [forecast(day) for day in [*range(SELECT, LIMIT + 1), FUTURE]],
    }


def make():
    source, panels = raw()
    results = []
    for home, (series, reset, truth, y, monitored, later, changed) in zip(
        w.HOMES, panels, strict=True
    ):
        report = read(series, reset)
        assert report["dates"] == truth
        for proposal, observation in zip(report["held"], [*y, later], strict=True):
            proposal["terminal_hit"] = float(observation / SCALE)
            assert (
                abs(proposal["prediction"] - proposal["terminal_hit"])
                <= proposal["allowance"]
            )
        report.update(
            {
                "receiver": source["holders"][home],
                "from_19_monitored": [val / SCALE for val in monitored],
                "intermediate_measured": changed / SCALE,
                "history_digest": sha256(
                    np.stack(list(series.values())).astype("<i8").tobytes()
                ).hexdigest(),
            }
        )
        results.append(report)
    common = [
        max(x["modular_per_visit"][0] for x in results),
        min(x["modular_per_visit"][1] for x in results),
    ]
    assert common[0] < common[1]
    ids = [{v: k for k, v in x["dates"].items()} for x in results]
    return {
        "source": json.loads(json.dumps(source)),
        "sampling": "Simulated terminal expectations on coherent symmetric neutral letters. No finite-shot claim.",
        "window": [WAIT, WAIT + 2 * N - 1],
        "response_radius": EPS,
        "receivers": results,
        "common_duration": common,
        "matched": [[m, ids[0][m], ids[1][m]] for m in sorted(ids[0])],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
