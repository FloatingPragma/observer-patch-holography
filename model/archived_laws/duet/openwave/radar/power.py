"""Read stored work from motion and ready counts, keeping every missed return."""

from copy import deepcopy
from itertools import product
import json
from math import acosh, cosh, exp, fsum, log, prod, sqrt
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.free_age import price_calibration
from model.candidate_laws.duet.openwave.radar import width
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import release as lab

OUT = Path(__file__).with_suffix(".json")
K = 13 / 250
JOINT = 2 * K
INDEX = tuple((d - ell, ell) for d in range(5) for ell in range(d + 1))


def near(actual, expected, atol=3e-12):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=atol)


def local_wait(sim, home, n):
    """A witness for n waits, conditional on any next questions of this home."""
    clone = deepcopy(sim)
    op = event(clone, (0, 1), 0, "reserve")
    p = 1.0
    for _ in range(n):
        key = tuple(int(i == home) for i in (0, 1))
        record, answers = clone.compare(op, Branch(key))
        assert record["outcome"] == "waiting"
        p *= answers[home]["probabilities"][1]
    return float(p)


def replies(sim, op):
    # Traverse even the unused work and phase replies, retaining every outcome.
    todo = [()]
    while todo:
        prefix = todo.pop()
        rng = Branch(prefix)
        after = deepcopy(sim)
        record, answers = after.compare(op, rng)
        seq = tuple(rng.indices)
        for i in range(len(prefix), len(seq)):
            for k, p in enumerate(answers[i]["probabilities"]):
                if p > 0 and k != seq[i]:
                    todo.append(seq[:i] + (k,))
        prob = prod(r["probabilities"][k] for r, k in zip(answers, seq, strict=True))
        yield seq, record, prob, after


def panel(sim):
    """Conditional on a released crossing, calculate actual unscaled probabilities."""
    denom = sum(
        n for op, n in width.SLOTS.items() if {0, 1}.intersection(sim.actors(op))
    )
    assert denom == 250
    expected = sim.load[1]
    assert expected != 1 and sim.load[0] == 1
    out = {}

    def walk(s, k, weight):
        pending = 0.0
        repeat = None
        for choice in (0, 1):
            op = event(s, (0, 1), choice)
            address = width.SLOTS[op] / denom
            near(address, K)
            total = 0.0
            for seq, record, p, after in replies(s, op):
                total += p
                if record["outcome"] == "odd" and after.load[0] != 1:
                    assert list(after.load[:2]) == [expected, 1]
                    for ell in range(5 - k):
                        out[k, ell] = out.get(
                            (k, ell), 0.0
                        ) + weight * address * p * local_wait(after, 0, ell)
                elif seq[1] == 1 and k < 4:
                    assert record["outcome"] == "waiting"
                    # These prefixes preserve both rays up to an overall phase.
                    assert record["before"] == record["after"]
                    near(abs(np.sum(after.hands[:2] * s.hands[:2].conj(), axis=1)), 1.0)
                    pending += weight * address * p
                    repeat = after
            near(total, 1)
        if pending:
            walk(repeat, k + 1, pending)

    walk(sim, 0, 1.0)
    return dict(
        events=[out[key] for key in INDEX],
        survival=[local_wait(sim, 1, k) for k in range(1, 6)],
    )


def read(events, z):
    """Six joint event probabilities, no prices, signs, source labels or T data."""
    m, r, s, f, g, h = [
        x / JOINT**k for x, (k, _) in zip(events[:6], INDEX[:6], strict=True)
    ]
    N = m - r - s + g
    assert N > 0
    Q = fsum(
        [
            (1 - z) ** 2 * m,
            2 * z * (1 - z) * r,
            -2 * (1 - z) * s,
            z * z * f,
            -2 * z * g,
            h,
        ]
    )
    ratio = Q / (2 * z * N)
    assert ratio >= -1e-12
    return dict(
        numerator=Q,
        normalizer=2 * z * N,
        signal=ratio,
        work=(acosh(1 + max(ratio, 0)) / (-2 * log(z))) ** 2,
    )


def spread(events, z, signal):
    # Square the polynomial (u-za)^2 - 2z signal a u in x=1-a, y=1-u.
    M = {key: x / JOINT ** key[0] for key, x in zip(INDEX, events, strict=True)}
    c = 2 * z * signal
    coef = {
        (0, 0): (1 - z) ** 2 - c,
        (1, 0): 2 * z * (1 - z) + c,
        (0, 1): -2 * (1 - z) + c,
        (2, 0): z * z,
        (1, 1): -2 * z - c,
        (0, 2): 1.0,
    }
    return fsum(
        v * w * M[i + j, k + ell]
        for (i, k), v in coef.items()
        for (j, ell), w in coef.items()
    )


def split_control(mixtures, z, beta, upper):
    # Compare a changed payment grid allowing a half writer with blank and unit
    # openings mixed so the six-reading scalar alone cannot distinguish them.
    a = upper * z**3
    u = z * a * exp(beta / 2)
    hypothetical = [
        K * a * a * (JOINT * (1 - a)) ** k * (1 - u) ** ell for k, ell in INDEX
    ]
    half = read(hypothetical, z)
    near(half["work"], 0.25)
    near(spread(hypothetical, z, half["signal"]), 0.0)
    written, blank = mixtures["written"], mixtures["blank"]
    s = half["signal"]
    v = (s - blank["signal"]) * blank["normalizer"]
    w = v / (v + (written["signal"] - s) * written["normalizer"])
    assert 0 < w < 1
    events = np.average(
        [written["events"], blank["events"]], weights=[w, 1 - w], axis=0
    )
    fake = read(events, z)
    near(fake["signal"], s)
    residual = spread(events, z, s)
    assert residual > 1e-8
    return dict(
        half_signal=s, unit_fraction=w, apparent_work=fake["work"], residual=residual
    )


def moment_decode(survival):
    # Only use the first three probabilities to fit the two-point distribution.
    f, g, h = survival[:3]
    m = 1 - f
    n = 1 - 2 * f + g
    p = 1 - 3 * f + 3 * g - h
    spread = n - m * m
    assert spread > 1e-6
    S = (p - m * n) / spread
    P = S * m - n
    gap = sqrt(S * S - 4 * P)
    low, high = (S - gap) / 2, (S + gap) / 2
    w = (high - m) / gap
    assert 0 < low < high < 1 and 0 < w < 1
    near([w * (1 - low) ** k + (1 - w) * (1 - high) ** k for k in (4, 5)], survival[3:])
    return m, n, p, P


def mix(rows, weights):
    near(sum(weights), 1.0)
    assert min(weights) > 0
    return {
        k: np.average([r[k] for r in rows], weights=weights, axis=0).tolist()
        for k in ("events", "survival")
    }


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cal = price_calibration.verify()["calibration"]
    z = cal["upper"] / cal["upper_floor"]
    beta = -2 * log(z)
    near(beta, cal["slope"])
    cases = {}

    def add(label, sim, record):
        actual = panel(sim)
        fit = read(actual["events"], z)
        near(fit["work"], record["source"], 1e-10)
        near(fit["signal"], cosh(beta * sqrt(record["source"])) - 1)
        assert label not in cases
        cases[label] = {**record, **actual}
        return actual

    comparisons = []
    for r in (9, 10):
        for e in (-1, 1):
            written = []
            mimics = []
            for t in (1, -1):
                for group, name, r0, e0 in (
                    (written, "written", r, e),
                    (mimics, "blank", r + 2 * e * t, 0),
                ):
                    row = add(f"{name}_{r}_{e}_{t}", *lab.prepared(r0, e0, t))
                    group.append(row)
                near(written[-1]["survival"], mimics[-1]["survival"])
                near(written[-1]["events"][0], mimics[-1]["events"][0])
            a, b = (1 - row["survival"][0] for row in written)
            blind = b**2.5 / (a**2.5 + b**2.5)
            for name, w in (("fair", 0.5), ("unequal", 0.25), ("blind", blind)):
                x, y = [mix(g, [w, 1 - w]) for g in (written, mimics)]
                m, n, p, P = moment_decode(x["survival"])
                observed, control = [d["events"][0] - d["events"][2] for d in (x, y)]
                near(x["events"][0], K * n)
                near(observed, K * z * sqrt(P) * n)
                near(control, K * z * p)
                if name == "blind":
                    near(observed, control)
                elif name == "fair":
                    assert control > observed
                else:
                    assert abs(control - observed) > 1e-5
                fits = [read(d["events"], z) for d in (x, y)]
                near([q["work"] for q in fits], [1, 0], 1e-10)
                comparisons.append(
                    dict(
                        r=r,
                        e=e,
                        prior=name,
                        weight=w,
                        first=m,
                        reverse=K * n,
                        signed_joint=observed,
                        blank_joint=control,
                        signals=[q["signal"] for q in fits],
                    )
                )
    for r, n, d, t in product((40, 48), (1, 2), (-1, 1), (-1, 1)):
        add(f"loop_{n}_{r}_{d}_{t}", *lab.winding(r, n, d, t))
    mixtures = {}
    for label in ("written", "blank", "loop_1", "loop_2"):
        rows = [row for key, row in cases.items() if key.startswith(label)]
        assert len(rows) == 8
        pm = np.arange(1, 9, dtype=float)
        pm /= pm.sum()
        data = mix(rows, pm)
        result = read(data["events"], z)
        near(result["work"], rows[0]["source"], 1e-10)
        residual = spread(data["events"], z, result["signal"])
        near(residual, 0.0, 2e-15)
        mixtures[label] = dict(events=data["events"], residual=residual, **result)
    m, r, s = mixtures["blank"]["events"][:3]
    inferred = (m - s) / (m - r / JOINT)
    near(inferred, z)
    unit = mixtures["written"]["signal"]
    near(mixtures["loop_2"]["signal"], 4 * unit + 2 * unit**2)
    return dict(
        z=z,
        blank_z=inferred,
        split=split_control(mixtures, z, beta, cal["upper"]),
        order=[list(pair) for pair in INDEX],
        cases=cases,
        comparisons=comparisons,
        mixtures=mixtures,
    )


def verify():
    actual = collect()
    saved = json.loads(OUT.read_text())
    if not same(actual, saved):
        raise ValueError("Return and source results changed")
    # Some individual branch probabilities are below the common absolute tolerance.
    for label, row in actual["cases"].items():
        for key in ("word", "events", "survival"):
            np.testing.assert_allclose(
                row[key], saved["cases"][label][key], atol=0, rtol=2e-10
            )
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
