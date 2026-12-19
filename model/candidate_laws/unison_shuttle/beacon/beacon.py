"""Independent initial-offer and current filters for actual held Shuttle readings."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import chi2, norm

from . import drive
from .drive import HERE, FIRST, LAST, VARIANTS

ALPHA = 0.01 / 1372
Z = norm.isf(ALPHA / 2)
GROUPS = [(0, 0), (1, 1), (2, 3), (4, 7), (8, 11), (12, 999)]
WINDOWS = [(1, 4), (5, 8), (9, 16), (17, 32), (33, 64), (65, 128), (129, 188)]


def test(y, forecasts):
    eps = (y - forecasts["recorded"]) / np.sqrt(3)
    power = float(np.sum(eps * eps))
    tail = float(2 * min(chi2.cdf(power, eps.size), chi2.sf(power, eps.size)))
    row = dict(power=power, tail=tail, tests={})
    for key in forecasts:
        if key == "recorded":
            continue
        w = (forecasts["recorded"] - forecasts[key]) / np.sqrt(3)
        strength = float(np.linalg.norm(w.ravel()))
        if strength:
            z = float(np.sum(w * eps) / strength)
            row["tests"][key] = [strength, z, z + strength]
        else:
            row["tests"][key] = [0, None, None]
    return row


def cone_check(pred, addresses, edge, variants=VARIANTS, length=LAST - FIRST):
    _, edges, rings, _, _ = addresses
    clocks = np.arange(1, length + 1)[:, None]
    out = {}
    for key in variants[1:]:
        # Omitted and delayed act first at 562. Advanced acts first at 561.
        shift = int(key == "advance")
        for k, r in enumerate([edges, rings]):
            first = r + (2 if k == 0 else 1) - shift
            if k == 0:
                first[edge] = 1 - shift
            changed = pred[key][k] != pred["recorded"][k]
            if k == 1:
                changed = changed.any(axis=2)
            if np.any(changed & (clocks < first)):
                raise ValueError("change outside the dependency bound")
            out[key + str(k)] = int(np.count_nonzero((clocks < first)))
    return out


def compare(predictions, outcomes, addresses, edge):
    checks = [cone_check(pred, addresses, edge) for pred in predictions]
    assert checks[0] == checks[1]
    rows = []
    for k, instrument in enumerate(("electric", "loop")):
        radial = addresses[k + 1]
        groups = [(r, (r <= radial) & (radial <= end)) for r, end in GROUPS] + [
            ("home", addresses[k + 3])
        ]
        for r, use in groups:
            if not np.any(use):
                continue
            for a, b in WINDOWS:
                region = (slice(a - 1, b), use)
                y = outcomes[k][region]
                f = [
                    {key: values[k][region] for key, values in pred.items()}
                    for pred in predictions
                ]
                gap = {
                    key: float(
                        np.linalg.norm((f[0][key] - f[1][key]).ravel()) / np.sqrt(3)
                    )
                    for key in VARIANTS
                }
                rows.append(
                    dict(
                        instrument=instrument,
                        ring=r,
                        window=[a, b],
                        count=y.size,
                        native=test(y, f[0]),
                        independent=test(y, f[1]),
                        gap=gap,
                    )
                )
    return dict(limit=float(Z), alpha=ALPHA, cone_checks=checks[0], rows=rows)


def run(root):
    predictions = []
    for receiver in (0, 1279):
        source, measured = drive.extract(root, receiver)
        if receiver == 0:
            inputs = drive.digest(source)
            addresses = drive.addresses(source[0], source[3])
            outputs = measured
        else:
            assert drive.digest(source) == inputs
            for x, y in zip(measured, outputs, strict=True):
                np.testing.assert_array_equal(x, y)
        predictions.append(drive.forecasts(source, receiver != 0))
    return dict(
        plan=sha256((HERE / "BEACON_PLAN.md").read_bytes()).hexdigest(),
        manifest=drive.SURVEY,
        inputs=inputs,
        **compare(predictions, outputs, addresses, source[3]),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
