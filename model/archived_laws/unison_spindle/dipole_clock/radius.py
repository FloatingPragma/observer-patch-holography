"""Which radii survive the independent electric reports? Native angular detector."""

import json
import numpy as np
from scipy.stats import norm

from ...unison_loom import moment_map
from .. import clock_trial, trial_booking
from ..causal_clock import records, placement
from . import flight
from .read import HERE

PIN = "6260b5654c46b1b8a000a73e067b4a7a0816c572796a6f81653bb583193f63ea"
DEGREES = tuple(range(1, 7))


def receipts(folder="neutral", pin=PIN):
    root = HERE / folder
    if trial_booking.digest(root / "manifest.json") != pin:
        raise ValueError("changed archive")
    for key, row in json.loads((root / "manifest.json").read_bytes()).items():
        info, tape, signs = clock_trial.read(root, key, row)
        *_, coverage = placement.inspect(root / "records" / key, row)
        if sum(coverage["histogram"].values()) != 320:
            raise ValueError("missing seals")
        yield key, info, tape, coverage


def last_pair(info, Q):
    loads = Q + np.asarray(info["initial_loads"]) - 1
    if loads.any(axis=1)[-1] or loads.sum(1).any():
        raise ValueError("wrong net load")
    tail = np.flatnonzero(abs(loads).sum(1) == 2)
    if not np.array_equal(tail, np.arange(len(Q) - 1 - len(tail), len(Q) - 1)):
        raise ValueError("interrupted last pair")
    return tail, loads[tail]


def measurements(info, tape, tail):
    m, tab, D, Q, U, *_ = flight.ledger(info)
    opening = (tape["lo"] + tape["hi"]) / 2
    # Keep only common labels in the paired comparison.
    if tail:
        t, S = last_pair(info, Q)
    else:
        t = np.arange(len(Q) - 1)
        S = Q[t]
    results = {}
    for ell in DEGREES:
        Y = moment_map.basis(U, ell) / np.sqrt(2 * ell + 1)
        if not np.allclose(np.linalg.norm(Y, axis=1), 1.0, atol=1.0e-12, rtol=0):
            raise ArithmeticError("addition theorem")
        forecast = S @ Y
        w = forecast.copy()
        if tail and len(t):
            w -= w.mean(0)
        mask = w @ (D.T @ Y).T
        results[str(ell)] = dict(
            close=float((mask * tape["close"][t]).sum()),
            next_open=float((mask * opening[t + 1]).sum()),
            var=float(3 * (mask * mask).sum()),
            prediction=float((w * forecast).sum()),
            support=float(np.linalg.norm(w, axis=1) @ abs(S).sum(1)),
        )
    return dict(labels=len(t), start=int(t[0] + 1) if len(t) else None, meters=results)


def summarize(rows, cut):
    summary = {}
    for ell in DEGREES:
        a, b, v, p, r = [
            sum(row["meters"][str(ell)][k] for row in rows)
            for k in ("close", "next_open", "var", "prediction", "support")
        ]
        if r < 1.0e-10:
            summary[str(ell)] = None
            continue
        y = (a + b) / 2
        sd = np.sqrt(v / 2)
        summary[str(ell)] = dict(
            value=y,
            se=sd,
            unit=p,
            zero_z=y / sd,
            unit_z=(y - p) / sd,
            diff_z=(a - b) / (2 * sd),
            support=r,
            radius=(max(0, y - cut * sd) / r) ** (1 / ell),
        )
    return summary


def panel(tail):
    cases = {}
    raw = receipts() if tail else records.receipts()
    for key, info, y, *extra in raw:
        row = cases[key] = measurements(info, y, tail)
        if tail:
            row["coverage"] = extra[0]
        print(key, row["labels"], flush=True)
    groups = (
        {"neutral": list(cases)}
        if tail
        else {"originals": list(cases)[:4], "replicas": list(cases)[4:]}
    )
    cut = norm.isf(0.01 / (len(cases) + len(groups)) / 6)
    for row in cases.values():
        row["scores"] = summarize([row], cut)
    return dict(
        cut=cut,
        cases=cases,
        pools={
            g: summarize([cases[k] for k in subset], cut)
            for g, subset in groups.items()
        },
    )


if __name__ == "__main__":
    result = dict(
        manifests=records.PINS,
        neutral_pin=PIN,
        archived=panel(False),
        fresh=panel(True),
    )
    (HERE / "radius.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    for group in ("archived", "fresh"):
        for name, summary in result[group]["pools"].items():
            print(
                name,
                [
                    (k, round(float(x["zero_z"]), 2), round(float(x["radius"]), 3))
                    for k, x in summary.items()
                ],
            )
