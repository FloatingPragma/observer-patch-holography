"""Measured change during the matched waits and clocks using that exposure."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from ..cycles import prices
from . import clock, pairs
from .delivery import HERE, ROOTS, open_copy

GROUPS = {"single": "0", "positive": "1", "negative": "-1", "all": "all"}
MULTIPLIERS = [1.0, 0.5, 0.25, -0.5, -1.0]
POINT = float(np.log(24000))
Z = float(norm.isf(0.01 / (2 * 48)))


def interval(weights, readings, variance, expected):
    """Lower bound on sum of squared changes over all turn-edge incidences."""
    value = float(np.sum(weights * readings))
    se = float(np.sqrt(variance * np.sum(weights**2)))
    low, high = value - Z * se, value + Z * se
    return dict(
        estimate=value,
        se=se,
        interval=[low, high],
        squared_floor=max(0.0, low, -high) ** 2 / expected if expected else 0.0,
    )


def panel(d, keep, ctx, Y, Zobs, B):
    levels = ctx["levels"]
    labels = np.arange(len(levels))
    start = d["first"] - 1
    rows, turns = np.nonzero(
        keep[:, None] & (start[:, None] <= labels) & (labels < d["t"][:, None])
    )
    begin = start[rows, None]
    sides = ctx["sides"][d["i"][rows]]
    middle = turns < d["t"][rows] - 1
    assert not ctx["gains"][turns[middle, None], sides[middle]].any()
    v = levels[turns[:, None], sides] - levels[begin, sides]
    energy = (v * v).mean(axis=1)
    exposure = energy / (1 + energy)
    np.testing.assert_allclose(
        np.bincount(rows, weights=exposure, minlength=len(keep)),
        d["exposure"] * keep,
        rtol=1e-12,
        atol=1e-12,
    )
    expected = float(np.sum(v * v))
    b = np.zeros_like(levels)
    np.add.at(b, (turns[:, None], sides), v)
    np.add.at(b, (begin, sides), -v)
    np.testing.assert_allclose(np.sum(b, axis=0), 0, rtol=0, atol=1e-11)
    # For a single difference the prefix sum of b equals -v
    # on precisely [first,r), hence the sign of the loop kick.
    loop = b.cumsum(axis=0)[:-1] @ B
    return dict(
        intervals=int(keep.sum()),
        turns=len(turns),
        expected=expected,
        max_exposure=float(np.max(exposure, initial=0)),
        opening=interval(b, Y, 3, expected),
        loop=interval(loop, Zobs[:-1], 39 / 25, expected),
    )


def measure(info, tape, hands, reference):
    ctx = {}
    d, mask = pairs.forecasts(info, tape, flux=ctx)
    np.testing.assert_array_equal(abs(hands[: len(mask)]), mask)
    d["sign"] = hands[d["t"] - 1, d["j"]]
    for key in ("first", "t", "i", "j", "q", "sign"):
        np.testing.assert_array_equal(d[key], reference[key])
    np.testing.assert_allclose(d["p"][:, :3], reference["p"][:, :3], rtol=0, atol=1e-11)
    alt, _ = pairs.forecasts(info, tape, perturb=True, flux={})
    perturbation = float(np.max(abs(d["p"] - alt["p"])))
    assert perturbation < 1e-9
    clocks = clock.compare(d)
    meters = {}
    Y = (tape["lo"][: len(mask)] + tape["hi"][: len(mask)]) / 2
    rates = tape["rate"][: len(mask)]
    Zobs = (2 * rates[:, :, 1] - 3 * rates[:, :, 3]) / 5
    B = prices.kick_matrix(ctx["layout"])
    for key, group in GROUPS.items():
        # Frozen and half-rate controls were already scored by clock.py.
        clocks[key]["log_ratio"] = clocks[key]["log_ratio"][2:]
        keep = np.ones(len(d["q"]), bool) if group == "all" else d["q"] == int(group)
        meters[key] = panel(d, keep, ctx, Y, Zobs, B)
        assert meters[key]["turns"] == clocks[key]["waits"]
    return dict(clock=clocks, meters=meters, perturbation=perturbation)


def check(row, audit):
    for key, group in GROUPS.items():
        ref = audit[group]
        result = row["meters"][key]
        values = {
            name: result[name]
            for name in ("intervals", "turns", "expected", "max_exposure")
        }
        values.update(
            y_se=result["opening"]["se"],
            loop=result["loop"]["estimate"],
            loop_se=result["loop"]["se"],
        )
        for name, value in values.items():
            np.testing.assert_allclose(value, ref[name], atol=1e-8, rtol=0)


def run(runs, audit_path=None):
    plan = sha256((HERE / "FLUX_PLAN.md").read_bytes()).hexdigest()
    if audit_path is not None:
        audit = json.loads(audit_path.read_bytes())
        assert audit["plan"] == plan
    raw = (HERE / "records.json").read_bytes()
    records = json.loads(raw)["histories"]
    histories = {}
    for name in ROOTS:
        info, tape, hands, digest = open_copy(runs / ("shuttle-L3-" + name), 0)
        assert digest == records[name]["manifest"]
        row = measure(info, tape, hands, clock.load(name))
        if audit_path is not None:
            check(row, audit["histories"][name])
        histories[name] = dict(manifest=digest, **row)
        print(
            name,
            row["clock"]["common"],
            row["meters"]["all"],
            file=sys.stderr,
            flush=True,
        )
        del info, tape, hands
    return dict(
        plan=plan,
        records=sha256(raw).hexdigest(),
        multipliers=MULTIPLIERS,
        point=POINT,
        continuous=clock.CUTOFF,
        meter=Z,
        histories=histories,
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
