"""Validate both legs against delivered contacts. Blind decisions use home 1 only."""

import json
from functools import lru_cache
import numpy as np
from scipy.stats import binom

from ...unison_loom import balance
from ...unison_reply import front, packet
from ..exchange import bearing_runs, depth
from . import runs

SEND = 1
LOCAL = [0, 1, 5]
OUT = np.array([1, -1, 1])
CORNERS = [0, 5, 1]
NAMES = runs.SITES
LAGS = {4: 1, 14: 2, 11: 3}
TOL = 1e-8


def local(t):
    """Only the local real-valued channels in the plan, one copy each."""
    rate = t["rate"][1 : runs.END, CORNERS]
    e = t["close"][1 : runs.END, LOCAL] * OUT
    m = (t["lo"][2 : runs.END + 1, LOCAL] + t["hi"][2 : runs.END + 1, LOCAL]) * OUT / 2
    return np.column_stack((rate[:, :, 1], rate[:, :, 3], e, m))


@lru_cache(maxsize=1)
def calibration():
    # Fixed from an older record independent of the new site choices.
    _, (i, t, h) = next(bearing_runs.load())
    d = balance.design(i)[0]
    np.testing.assert_array_equal(i["faces"][SEND], CORNERS)
    np.testing.assert_array_equal(d[SEND, LOCAL], OUT)
    np.testing.assert_array_equal(np.flatnonzero(d[SEND]), LOCAL)
    return d, balance.loops(i, d)


@lru_cache(maxsize=None)
def template(site, gate, s, mode="both"):
    d, c = calibration()
    e = np.zeros(len(c))
    e[0] = s
    u = e / 3
    out = []
    choice = None
    for k in range(2, runs.END + 1):
        v = u @ c
        if k == gate and mode != "off":
            _, a, b = runs.OPTIONS[site]
            diff = d[site, a] * e[a] - d[site, b] * e[b] - 0.001
            choice = a if mode == "A" or (mode == "both" and diff > 0) else b
            e[choice] -= d[site, choice]
        e -= c @ depth.force(v)
        u += e / 3
        direction = e[LOCAL] * OUT
        out.append(
            np.r_[
                3 * np.sin(v[CORNERS] / 3),
                -2 * np.sin(v[CORNERS] / 2),
                direction,
                direction,
            ]
        )
    return np.array(out), choice


def scores(x, s):
    # No site, opportunity, posterior contact words, settings or source ID.
    return np.array(
        [[-np.sum((x - template(j, k, s)[0]) ** 2) / 6 for j in NAMES] for k in (5, 6)]
    )


def verify(i, t, h, site, g, s, mode):
    w = front._words(i)
    f = front._gains(front.field.layout(i), w, t["lab"])
    _, a, b = runs.OPTIONS[site]
    d, _ = calibration()
    if len(h) <= runs.END or i["stop_flags"][-1] != 0:
        raise ValueError("stopped before release")
    np.testing.assert_array_equal(i["faces"][1], CORNERS)
    np.testing.assert_array_equal(balance.design(i)[0], d)
    np.testing.assert_allclose(
        abs(t["lo"][0] - t["hi"][0]), 2 * np.pi * np.sqrt(12), rtol=0, atol=1e-12
    )
    expected = template(site, g, s, mode)[1]
    control = (
        a if mode == "A" or (mode == "both" and s == 1 and g >= 2 + LAGS[site]) else b
    )
    if expected != control:
        raise ValueError("choice prediction")
    wanted = np.zeros_like(f[: runs.END])
    wanted[0, 0] = s
    wanted[g - 1, expected] = -d[site, expected]
    np.testing.assert_array_equal(f[: runs.END], wanted)
    peers = [sum(runs.PAIRS[j]) - site for j in (a, b)]
    if set(peers) & {1, 2} or h[g - 2, site] or h[g - 2, peers].any():
        raise ValueError("contact sign")
    z = t["close"][g - 2, [a, b]] * d[site, [a, b]]
    visits = list(t["lab"][g - 1, site])
    rank = [visits.index(j) for j in peers]
    if (z[0] > z[1]) != (rank[0] < rank[1]):
        raise ValueError("wrong local priority")
    return dict(choice=expected, contrast=float(z[0] - z[1]))


def paired(arms):
    summaries = []
    residual = 0.0
    for site in NAMES:
        _, a, b = runs.OPTIONS[site]
        for g in range(2, 7):
            for s in (-1, 0, 1):
                t, hit = arms[site, g, s, "both"]
                trial = arms[site, g, s, "A"][0]
                other = arms[site, g, s, "B"][0]
                selected = trial if hit["choice"] == a else other
                np.testing.assert_allclose(local(t), local(selected), rtol=0, atol=TOL)
                delta = trial["close"][: runs.END, 0] - other["close"][: runs.END, 0]
                measured = local(trial) - local(other)
                forecast = template(site, g, s, "A")[0] - template(site, g, s, "B")[0]
                residual = max(residual, float(np.max(abs(measured - forecast))))
                first = int(np.flatnonzero(abs(delta) > TOL)[0]) + 1
                if first - g != LAGS[site]:
                    raise ValueError("different return time")
                summaries.append(
                    dict(
                        site=site,
                        opportunity=g,
                        sign=s,
                        **hit,
                        first=first,
                        shift=float(delta[first - 1]),
                        largest_prior=float(max(abs(delta[: first - 1]))),
                    )
                )
    if residual > TOL:
        raise ValueError("calibration")
    return summaries, residual


def gains(x, site, g, s):
    mu, chosen = template(site, g, s)
    reverse = "B" if chosen == runs.OPTIONS[site][1] else "A"
    alts = [
        template(site, g, s, "off")[0],
        template(site, g, s, reverse)[0],
        template(site, g - 1, s)[0],
        template(site, g + 1, s)[0],
    ]
    return [(np.sum((x - p) ** 2) - np.sum((x - mu) ** 2)) / 6 for p in alts]


def report():
    controls = {}
    terms = []
    table = np.zeros((3, 3), int)
    both = np.zeros((6, 6), int)
    trial = []
    writes = 0
    # Read the pulse polarity from home 1's own first encounter.
    # In blind arms location and gate do not enter the six likelihoods.
    for (name, n, site, g, s, mode), (key, (i, t, h)) in zip(
        runs.cases(), runs.load(), strict=True
    ):
        if name != key:
            raise ValueError("wrong case")
        writes += len(h)
        source = int(front._words(i)[0, 1, 0])
        outward = source // 3 % 3 - source // 27
        if t["lab"][0, 1, 0] != 2 or outward != s:
            raise ValueError("source")
        if n:
            x = local(t)
            likelihood = scores(x, outward)
            row = NAMES.index(site)
            called = int(np.argmax(likelihood[g - 5]))
            pair = int(np.argmax(likelihood))
            table[row, called] += 1
            both[row + 3 * (g - 5), pair] += 1
            terms.append(gains(x, site, g, outward))
            trial.append([site, g, s, NAMES[called], NAMES[pair % 3], 5 + pair // 3])
        check = verify(i, t, h, site, g, s, mode)
        if not n:
            controls[site, g, s, mode] = t, check
    data, err = paired(controls)
    rows = json.loads(runs.BOOK.read_bytes())["cases"]

    def results(a):
        right = int(np.trace(a))
        return dict(
            n=int(a.sum()),
            correct=right,
            counts=a.tolist(),
            tail=float(binom.sf(right - 1, a.sum(), 1 / len(a))),
        )

    return dict(
        receipt=packet.digest(runs.BOOK),
        runs=len(rows),
        unique=len({v["seals"][1]["active_sha256"] for v in rows.values()}),
        writes=writes,
        seals=20 * len(rows),
        max_error=err,
        known_gate=results(table),
        unknown_gate=results(both),
        log_vs=dict(
            zip(
                ("silent", "other", "early", "late"),
                np.sum(terms, axis=0).tolist(),
                strict=True,
            )
        ),
        controls=data,
        trials=trial,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
