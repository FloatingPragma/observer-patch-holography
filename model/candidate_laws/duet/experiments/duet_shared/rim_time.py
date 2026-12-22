"""Two local clocks, one distribution of reunion directions at a given discount."""

import argparse
from collections import defaultdict
from functools import lru_cache
import json
from math import asin, exp, log, sqrt

from pathlib import Path
import numpy as np
from scipy.stats import binomtest

from model.candidate_laws.duet import candidate as duet

from . import candidate, rim_field as field, rim_score

READY = exp((sqrt(5) - 3) / 32)
C = np.array([39, 15])
DISCOUNT = 0.2


@lru_cache(maxsize=6)
def transform(shared, t):
    """E[discount^count] at each receiving address, with the undiscounted mean count."""
    h, b = field.system(1.0 if shared else exp(-1 / 32))
    y = np.linalg.solve(h + t * np.eye(len(h)), b)
    u = np.linalg.solve(h, np.ones(len(h)))
    rows = {}
    for k, (i, j) in enumerate(field.P):
        s = int(field.distances()[i, j])
        values = [u[k], y[k].sum()]
        if s != 5:
            x = field.cosines((i, j))
            values.extend((y[k] @ x, y[k] @ field.second(x)))
        np.testing.assert_allclose(
            values, rows.setdefault(s, np.array(values)), rtol=0, atol=2e-13
        )
    return rows


def panel(name, s, values):
    a = np.array(values)
    shared = name == candidate.NAME
    pred = transform(shared, DISCOUNT)[s]
    n = len(values)
    counts = a[:, :2].astype(int).sum(axis=0)
    # Conditional on the total number of marks. Test names are load, face.
    test = binomtest(counts[0], sum(counts), 13 / 18)
    row = dict(
        n=n,
        marks=counts.tolist(),
        p=float(test.pvalue),
        expected_counts=(pred[0] * C / READY).tolist(),
        prediction=pred[1:].tolist(),
        wrong_face=float(transform(shared, DISCOUNT * 15 / 39)[s][2]),
        radius=(
            np.array([1.0, 2.0, 1.5]) * sqrt(log(2 * 30 / 0.05) / (2 * n))
        ).tolist(),
    )
    for k, key in enumerate(("load", "face")):
        clock = a[:, k]
        x = (1 - DISCOUNT * READY / C[k]) ** clock
        measures = np.column_stack((clock, x, x * a[:, 2], x * a[:, 3]))
        row[key] = dict(
            mean=measures.mean(axis=0).tolist(),
            se=(measures.std(axis=0, ddof=1) / sqrt(n)).tolist(),
        )
    return row


def increments(k):
    def elapsed(s):
        x = sqrt(k * field.SQUARES[s])
        return (1 - asin(x) * sqrt(1 - x * x) / x) / (2 * k)

    return (elapsed(2) - elapsed(3)) / (elapsed(1) - elapsed(2))


def contrasts(panels):
    rows = [panels[f"{duet.NAME}/{s}"] for s in (1, 2, 3)]
    result = {}
    for h in ("load", "face"):
        means = np.array([r[h]["mean"][0] for r in rows])
        errors = np.array([r[h]["se"][0] for r in rows])
        result[h] = {}
        for name, t in (
            ("payments", 5 / 8),
            ("raw", increments(field.RAW)),
            ("centred", increments(1)),
        ):
            a = np.array([t, -1 - t, 1.0])
            result[h][name] = [float(a @ means), float(np.linalg.norm(a * errors))]
    return result


def score(reports):
    data = defaultdict(list)
    for p in reports.values():
        for name, pair, target, clocks in p["records"]:
            s = int(field.distances()[tuple(pair)])
            data[name, s].append((*clocks, *field.signal(pair, target)))
    panels = {f"{law}/{s}": panel(law, s, a) for (law, s), a in sorted(data.items())}
    return dict(
        panels=panels, contrasts=contrasts(panels) if "deeper" in reports else {}
    )


def compare(base, adjacent_only):
    return score(rim_score.records(base, adjacent_only))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--adjacent-only", action="store_true")
    args = p.parse_args()
    print(json.dumps(compare(args.base, args.adjacent_only), indent=2, allow_nan=False))
