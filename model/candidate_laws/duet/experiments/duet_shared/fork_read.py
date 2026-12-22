"""Check the frozen two-sign forecast, keeping paired clocks on actual returns."""

from collections import defaultdict
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import binom

from . import echo_clocks, flight, fork_clock as clock, fork_trial as trial

HOME = (0, 1, 2, 3, 4)
AWAY = (6, 10, 11, 15, 16)


def local(rows, h):
    """At the stop, retain only the participant's own questions and ticks."""
    seen = ticks = face = 0
    for row in rows:
        if h not in row[3]:
            continue
        seen += 1
        kind, actor, answer, _ = row[6][row[3].index(h)]
        assert kind == "readiness" and actor == h
        if answer == "ready":
            ticks += 1
            face += tuple(row[3]) == (AWAY if h == 6 else HOME)
    return seen, ticks, face


def read(rows):
    # The two local counters have matched endpoints only on an immediate return.
    last = rows[-1]
    assert 6 in last[3]
    target = -1 if last[-1] == "released" else next(h for h in last[3] if h != 6)
    assert target in (-1, 0, 15, 16)
    n, t, u = local(rows, 6)
    answer = dict(target=target, questions=n, ticks=t)
    if target == 0:
        _, r, v = local(rows, 0)
        answer.update(home=r, delta=r - t, face0=v, face6=u, paired=v - u)
    return answer


def exact_tail(y, n, interval):
    # Equal-tailed exact binomial p-value maximized over the calibrated interval.
    lo, hi = interval
    p = max(lo, min(hi, y / n))
    return float(min(1.0, 2 * binom.cdf(y, n, p), 2 * binom.sf(y - 1, n, p)))


def estimate(rows, key, denominator=None):
    a = np.array([r[key] for r in rows])
    b = np.array([r[denominator] if denominator else 1 for r in rows])
    value = a.sum() / b.sum()
    se = (
        float((a - value * b).std(ddof=1) * sqrt(len(rows)) / b.sum())
        if len(rows) > 1
        else None
    )
    return [float(value), se]


def compare(samples, panel):
    cells = {}
    failed = []
    total = 0.0
    gain = 0.0
    impossible = unchanged = no_face = 0
    for (code, sign), group in samples.items():
        fit = panel["groups"][code]
        target = fit["answers"][str(sign)]
        theta = target["odds"]
        n = len(group)
        counts = [sum(r["target"] == k for r in group) for k in (0, 15, 16, -1)]
        obs = [counts[0], sum(counts[1:3]), counts[-1]]
        miss = sum(y for y, p in zip(obs, theta, strict=True) if p == 0)
        impossible += miss
        wrong = fit["answers"][str(-sign)]["odds"]
        unchanged += sum(y for y, p in zip(obs, wrong, strict=True) if p == 0)
        no_face += obs[2]
        q = theta[0]
        if 0 < q < 1:
            total += (obs[0] - n * q) ** 2 / (n * q * (1 - q))
        pv = exact_tail(obs[0], n, target["returns"])
        if pv < 0.04 / 32 or miss:
            failed.append([code, sign])
        for y, p in zip(obs, theta, strict=True):
            if y and p:
                gain += y * log(p)
        cells[f"{code}{sign:+}"] = dict(
            counts=counts,
            ticks=estimate(group, "ticks"),
            forecast=target["ticks"],
            pvalue=pv,
            miss=miss,
        )
    # Strong descriptive comparator. Fit three probabilities per sign
    # directly on held data, ignoring only the anonymous code.
    for sign in (-1, 1):
        a = np.array(
            [v["counts"] for k, v in cells.items() if k.endswith(f"{sign:+}")]
        ).sum(axis=0)
        gain -= sum(y * log(y / sum(a)) for y in [a[0], a[1] + a[2], a[3]] if y)
    return dict(
        cells=cells,
        failed=failed,
        impossible=impossible,
        chi2=float(total) if not impossible else None,
        gain=float(gain) if not impossible else None,
        no_flip_misses=unchanged,
        missed_releases=no_face,
    )


def shape(route, sign):
    """Calibration settings use tau=+1. Reversing tau reverses the preferred sign."""
    a, b, c = route
    if b == 6:
        return 2, 0
    if a == 6:
        return (2, 0) if sign == -1 else (1, int(c in (5, 7)))
    return 1, 0


def clocks(samples, panel, paths):
    errors = []
    grouped = defaultdict(list)
    by_route = defaultdict(list)
    for code, (a, b, c) in paths.items():
        (km, fm), (kp, fp) = [shape((a, b, c), s) for s in (-1, 1)]
        if panel["groups"][code]["choice"] != [km, kp, fp - fm]:
            errors.append(code)
        for sign in (-1, 1):
            rows = samples[code, sign]
            grouped[shape((a, b, c), -sign)].extend(rows)
            by_route[trial.ROUTES.index((a, b, c)) // 2].extend(rows)
    counts = {}
    for (k, f), rows in grouped.items():
        returns = [r for r in rows if r["target"] == 0]
        moments = (
            {
                key: estimate(returns, key)
                for key in ("ticks", "home", "delta", "face0", "face6", "paired")
            }
            if returns
            else {}
        )
        p = echo_clocks.P
        h = k + f * 25 * p**3 / 13
        moments["predicted"] = dict(
            ticks=165 / (13 * p * h), delta=(k - 1) / h, face=25 / (13 * p * h)
        )
        counts[f"{k},{f}"] = dict(
            n=len(rows),
            returned=len(returns),
            rate=estimate(rows, "ticks", "questions"),
            matched=moments,
        )
    return dict(
        wrong_settings=errors,
        observations=counts,
        average_forward=[
            sum(r["target"] > 0 for r in by_route[i]) / len(by_route[i])
            for i in range(4)
        ],
    )


def score(root):
    folder = root / "held"
    forecast = json.loads((root / "forecast.json").read_bytes())
    assert forecast["sha256"] == trial.digest(root / "calibration/manifest.json")
    assert forecast["reader"] == trial.digest(Path(clock.__file__))
    panels = defaultdict(lambda: defaultdict(list))
    paths = {}
    for r in clock.cases(folder):
        rows = clock.packet(folder, r)
        panels[r["law"]][r["code"], r["sign"]].append(read(rows[r["booked"] :]))
        assert paths.setdefault(r["code"], tuple(r["route"])) == tuple(r["route"])
    return {
        law: compare(panels[law], p) | clocks(panels[law], p, paths)
        for law, p in forecast["panels"].items()
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    print(json.dumps(score(Path(sys.argv[1]))))
