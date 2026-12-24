"""Reserved early labels. Independent of the last-pair readings given the choices."""

import argparse
import json
import numpy as np
from scipy.stats import norm

from . import flight, paths, radius
from .read import HERE, estimate

CUT = float(norm.isf(0.01 / 27))
KINDS = ("ordered", "local", "directed")


def design(info):
    m, tab, D, Q, U, *_ = flight.ledger(info)
    t, _ = radius.last_pair(info, Q)
    n = int(t[0]) if len(t) else len(Q) - 1
    H = Q[:n] @ U
    W = np.rint(flight.UNIT * (H - H.mean(0))).astype(np.int64)
    W[-1] -= W.sum(0)
    A = Q[:n].T @ W
    rows = dict(
        ordered=paths.budgets(m, tab, "swaps"),
        local=flight.inequalities(m, tab, "swaps"),
        directed=flight.inequalities(m, tab, "directed"),
    )
    return (
        m.pair,
        rows,
        A,
        (W / flight.UNIT) @ (D.T @ U).T,
        float((A * U).sum() / flight.UNIT),
    )


def limits(info, where, make):
    pair, rows, A, w, unit = design(info)
    if make:
        data = {k: flight.solve(A, pair, rows[k])["proof"] for k in KINDS}
        where.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    saved = json.loads(where.read_bytes())
    checks = {k: flight.bound(A, pair, rows[k], saved[k]) for k in KINDS}
    return w, unit, checks


def evaluate(w, unit, checks, tape):
    n = len(w)
    a = estimate(w, tape["close"][:n])
    b = estimate(w, (tape["lo"][1 : n + 1] + tape["hi"][1 : n + 1]) / 2)
    return dict(
        labels=n,
        close=a["y"],
        next_open=b["y"],
        var=a["var"] / 2,
        unit=unit,
        checks=checks,
    )


def combine(rows):
    a, b, v, p = [
        sum(r[k] for r in rows) for k in ("close", "next_open", "var", "unit")
    ]
    y = (a + b) / 2
    sd = np.sqrt(v)
    low = y - CUT * sd
    result = dict(
        close=a,
        next_open=b,
        se_single=np.sqrt(2 * v),
        diff_z=(a - b) / (2 * sd),
        value=y,
        se=sd,
        lower=low,
        unit=p,
        unit_z=(y - p) / sd,
    )
    for kind in KINDS:
        c = [r["checks"][kind] for r in rows]
        fixed, slope = [
            sum(t[k] / t["scale"] for t in c) for k in ("intercept", "slope")
        ]
        top = fixed + slope * flight.V / flight.UNIT
        result[kind] = dict(
            upper=top,
            z=(y - top) / sd,
            gain_low=low / top,
            speed_low=(low - fixed) / slope,
            intercept=fixed,
            slope=slope,
        )
    return result


def run(make):
    folder = HERE / "early"
    if make:
        folder.mkdir(exist_ok=False)
    cases = {}
    for key, info, tape, *_ in radius.receipts():
        w, p, c = limits(info, folder / (key + ".json"), make)
        cases[key] = evaluate(w, p, c, tape)
        print(key, len(w), flush=True)
    return dict(
        manifest=radius.PIN,
        cut=CUT,
        cases=cases,
        individual={k: combine([row]) for k, row in cases.items()},
        pool=combine(list(cases.values())),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    result = run(parser.parse_args().generate)
    (HERE / "early.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(result["pool"])
