"""Run all preassigned phase bounds on the two matched panels."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from . import certificate, records, pairs

# Per conditional probability, including rounding of the nominal reference.
TOLERANCE = 1e-7
ALPHA = 0.01 / 36


def score(terms, signs, stages, law, tolerance):
    spec = certificate.Spectrum(stages)
    design = certificate.Design(spec, terms, certificate.angles(stages, law), ALPHA)
    limits = {}
    diagnostics = []
    for label, field, offset, g in spec.targets():
        witness = design.prepare(offset, g, tolerance)
        diagnostics.append((witness.residual, witness.leakage))
        limits.setdefault(label, {})[field] = witness.bound(signs)
    return dict(
        bounds=limits,
        max_residual=max(x for x, _ in diagnostics),
        max_leakage=max(y for _, y in diagnostics),
    )


def measure(data, errors):
    counts = {}
    keys = records.panel.KEYS + records.replay.KEYS
    if set(np.unique(data["booking"])) != set(keys) or len(set(keys)) != len(keys):
        raise ValueError("incomplete or overlapping panels")
    if errors.shape != (len(data["terms"]),) or not np.all(errors >= 0):
        raise ValueError("invalid second reader")
    # Pay for the largest amplitude discrepancy, uniformly over phases.
    # The collapsed reader reports the worst of nine individual coefficients.
    delta = max(9 * float(data["max_difference"]), float(errors.max()))
    if not (0 <= data["max_difference"] and delta < 1e-5):
        raise ArithmeticError("independent calculation disagrees")
    tolerance = TOLERANCE + 2 * delta + delta**2
    for labels in (records.panel.KEYS, records.replay.KEYS):
        mask = np.isin(data["booking"], labels)
        counts[labels[0]] = dict(
            bookings=len(labels),
            trials=int(mask.sum()),
            marks=np.bincount(data["mark"][mask] + 1, minlength=3).tolist(),
            plus={law: int(data[law][mask].sum()) for law in records.LAWS},
        )
    tests = {}
    for stages in (3, 4):
        terms = data["terms"]
        if stages == 3:
            terms = records.reduce_terms(terms)
        tests[str(stages)] = {
            law: score(terms, data[law], stages, law, tolerance) for law in records.LAWS
        }
    return dict(
        counts=counts,
        trials=len(terms),
        max_difference=float(data["max_difference"]),
        max_four_sum=float(errors.max()),
        tolerance=tolerance,
        alpha=36 * ALPHA,
        tests=tests,
        reciprocal=pairs.experiment(data, tolerance),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("panel", type=Path)
    cli.add_argument("errors", type=Path)
    opt = cli.parse_args()
    with np.load(opt.panel, allow_pickle=False) as data:
        print(
            json.dumps(
                measure(dict(data), np.load(opt.errors, allow_pickle=False)),
                indent=2,
                allow_nan=False,
            )
        )
