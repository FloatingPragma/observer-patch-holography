"""Read one trial at a time. Priority and detector uniforms are never read as results."""

import json
from math import log, pi, sqrt
from itertools import product

import numpy as np
from scipy.stats import chi2

from .. import packet
from . import clock, meters, reserve, run


def predictions(k, s, b, j):
    return {
        name: float(clock.theory(k, s, **opts)[b, j])
        for name, opts in dict(
            native={},
            off=dict(polarity=0),
            reverse=dict(polarity=-1),
            skip=dict(extra_turns=-1),
            erased=dict(dephase=True),
        ).items()
    }


def held():
    rows = {}
    for key, setting, arm in reserve.load():
        panel, k, s, b, j = setting
        # Only five edges enter the prediction. The sixth is checked afterwards.
        r = meters.weigh(*meters.sample(arm))
        probs = predictions(k, r["five_sign"], b, j)
        meters.certify(arm, setting)
        rows[key] = dict(
            measured=r,
            predicted=probs,
            setting=list(setting),
            plus=int(arm[2][-1, 9] > 0),
        )
    count = len(rows)
    right = {name: 0 for name in ("work", "five", "local", "opening", "close", "both")}
    total = 0.0
    for row in rows.values():
        r = row["measured"]
        s = row["setting"][2]
        right["five"] += int(r["five_sign"] == s)
        right["local"] += int(r["local_sign"] == s)
        right["work"] += int(r["active"] == (s != 0))
        total += r["edge_square"]
        for sensor in ("opening", "close", "both"):
            a, b = r[sensor]["interval"]
            right[sensor] += int(a <= s * s / 2 <= b)
    return dict(
        n=count,
        correct=right,
        chi_square=total,
        limits=chi2.ppf([0.005, 0.995], count).tolist(),
        scores=evidence(list(rows.values())),
        rows=rows,
    )


def tail(p, a, b, actual):
    """Post hoc CDF bracket. Floor each log likelihood to units of 1/2000."""
    scale = 2000
    u = np.floor(scale * a).astype(int)
    v = np.floor(scale * b).astype(int)
    dist = np.ones(1)
    start = 0
    for pr, x, y in zip(p, u, v):
        jump = abs(x - y)
        start += min(x, y)
        new = np.zeros(len(dist) + jump)
        new[x - min(x, y) : x - min(x, y) + len(dist)] += pr * dist
        new[y - min(x, y) : y - min(x, y) + len(dist)] += (1 - pr) * dist
        dist = new

    def cdf(t):
        idx = np.arange(len(dist)) + start
        return [
            float(dist[idx + len(p) <= scale * t].sum()),
            float(dist[idx <= scale * t].sum()),
        ]

    lo, hi = cdf(log(100))
    return dict(below_observed=cdf(actual), above_gate=[1 - hi, 1 - lo])


def evidence(rows):
    y = np.array([r["plus"] for r in rows])
    vectors = {
        k: np.array([r["predicted"][k] for r in rows]) for k in rows[0]["predicted"]
    }
    p = vectors.pop("native")
    out = {}
    for name, q in vectors.items():
        a = np.log(p / q)
        b = np.log((1 - p) / (1 - q))
        ll = float(np.where(y, a, b).sum())
        out[name] = dict(
            llr=ll,
            expected=float((p * a + (1 - p) * b).sum()),
            sd=float(np.sqrt((p * (1 - p) * (a - b) ** 2).sum())),
        )
        if name == "skip" and len(y) == 48:
            out[name]["retrospective"] = tail(p, a, b, ll)
    return dict(
        plus=int(y.sum()), expected=float(p.sum()), trials=len(y), alternatives=out
    )


def principal(row, bound):
    """Allowed common charge-even shifts, in units of a low reference write."""
    angle = np.array(row["even"])
    error = np.array(row["even_error"])
    frequencies = 2 * clock.GAPS * pi / 6
    ranges = [
        range(
            -int(np.ceil((f * bound + abs(y) + r) / (2 * pi))),
            int(np.ceil((f * bound + abs(y) + r) / (2 * pi))) + 1,
        )
        for f, y, r in zip(frequencies, angle, error)
    ]
    result = []
    for pair in product(*ranges):
        c = 2 * pi * np.array(pair) - angle
        low = max(-bound, float(max((c - error) / frequencies)))
        high = min(bound, float(min((c + error) / frequencies)))
        if low <= high:
            result.append(dict(cycles=list(pair), interval=[low, high]))
    return result


def timing(quiet):
    rows = {}
    centers = []
    for k, p in quiet.items():
        r = clock.analyze(p, k)
        r["angle_intervals_60"] = principal(r, 60.0)
        rows[str(k)] = r
        if k in (3, 8):
            f = clock.fringe(p)
            centers.append((f[[0, 2]] - f[1]).copy().view(float))
    m = np.vstack(centers) * 256
    if (m != np.rint(m)).any():
        raise ValueError("off grid")
    return dict(
        angles=rows,
        held_out=clock.extrapolate(rows),
        rank_matrix=m.astype(int).tolist(),
    )


def baseline():
    quiet = {k: np.empty((3, 2, 4)) for k in run.WAITS}
    background = np.empty((3, 4))
    selected = {}
    rows = []
    max_miss = 0.0
    count = 0
    for setting, trials in run.load():
        panel, k, s, b, j = setting
        count += len(trials)
        initial = trials[0][2]
        if not (b or j):
            selected.setdefault((panel, k), {})[s] = initial
        a, c = 0.0, 1.0
        probe = 0
        shots = []
        for u, shot, arm in trials:
            meters.certify(arm, setting)
            i, t, h = arm
            if any(
                not np.array_equal(t[col], initial[1][col]) for col in t if col != "lab"
            ):
                raise ValueError("changed analogue data at fixed preparation")
            moves = (
                np.flatnonzero((t["lab"] != initial[1]["lab"]).any((1, 2))) + 1
            ).tolist()
            if shot is None and (i != initial[0] or moves):
                raise ValueError("changed contacts in a subdivision")
            # Fresh hand streams may change the ranking after the first read.
            # certify checks every signed transfer, including the held vacancy,
            # and all controlled rotation magnitudes through to detection.
            if moves and moves != [2]:
                raise ValueError("unexpected contact change")
            plus = int(h[-1, 9] > 0)
            if shot is not None:
                shots.append(shot)
                rows.append(
                    dict(
                        setting=list(setting),
                        shot=shot,
                        changed_orders=moves,
                        changed_words=i != initial[0],
                        plus=plus,
                        predicted=predictions(k, s, b, j),
                    )
                )
                continue
            if (
                u != (a + c) / 2
                or not np.array_equal(h[:-1], initial[2][:-1])
                or not np.array_equal(np.delete(h[-1], 9), np.delete(initial[2][-1], 9))
            ):
                raise ValueError("invalid subdivision")
            probe += 1
            if plus:
                a = u
            else:
                c = u
        if probe != 8 or shots != (list(range(4)) if k == 8 else []):
            raise ValueError("unexpected sample")
        m = (a + c) / 2
        if panel == "quiet":
            quiet[k][s + 1, b, j] = m
            max_miss = max(max_miss, abs(m - predictions(k, s, b, j)["native"]))
        else:
            background[s + 1, j] = m
    comparisons = {}
    for (panel, k), arms in selected.items():
        comparisons[panel + str(k)] = dict(
            paired=meters.compare(arms),
            estimates={
                str(s): meters.weigh(*meters.sample(r)) for s, r in arms.items()
            },
        )
    f = clock.fringe(background)
    e = sqrt(2) / 256
    shift = np.angle(f * f[1].conj())
    delta = np.angle(np.exp(1j * (shift + np.arange(-1, 2) * 10 / 18)))
    bounds = np.arcsin(e / abs(f))
    return dict(
        total=count,
        receipt=packet.digest(run.BOOK),
        probabilities={str(k): p.tolist() for k, p in quiet.items()},
        max_miss=max_miss,
        clock=timing(quiet),
        meters=comparisons,
        background=dict(
            p=background.tolist(),
            F=clock.real4(f),
            shift=shift.tolist(),
            discrepancy=delta.tolist(),
            limit=(bounds + bounds[1]).tolist(),
        ),
        fresh=evidence(rows),
        outcomes=rows,
    )


def report():
    return dict(
        calibration=baseline(),
        reserve_receipt=packet.digest(reserve.BOOK),
        reserve=held(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
