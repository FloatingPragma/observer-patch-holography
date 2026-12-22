"""Public phase counts and read-only replay for Mamenas–Visser OpenWave comparisons."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from .row_02.acquisition import analyzers, histogram, mode_frame, projector


def signed_error(shots, comparisons):
    """Two-sided simultaneous 99% Hoeffding radius for outcomes in [-1, 1]."""
    return math.sqrt(2 * math.log(2 * comparisons / 0.01) / shots) + 1e-12


def signed(bank):
    counts = bank["draws"]
    return (counts[0] - counts[1]) / sum(counts)


def angle_read(banks, comparisons):
    """Principal phase and an interval in the local unwrapped chart."""
    z = complex(signed(banks["X"]), signed(banks["Y"]))
    error = math.sqrt(2) * signed_error(sum(banks["X"]["draws"]), comparisons)
    if abs(z) <= error:
        raise ValueError("unresolved quadrature phase")
    radius = math.asin(error / abs(z))
    theta = math.atan2(z.imag, z.real)
    return [theta - radius, theta + radius]


def material_hand(edge, sector, contrast, visits, rng, shots, *, reference_contrast=None):
    """Local axial/circular Ramsey preparation; a fresh bank for either analyzer."""
    axis_setting = contrast if reference_contrast is None else reference_contrast
    axial, circular = mode_frame(edge, sector, axis_setting)
    density = projector((axial + circular) / math.sqrt(2))
    service = law.seam_kraus(edge, contrast)
    for _ in range(visits):
        density = law.channel(service, density)
    return {
        name: histogram(rng, [law.probability(density, e) for e in analyzers(axial, circular, name)], shots)
        for name in ("X", "Y")
    }


def run_cli(source, run):
    parser = argparse.ArgumentParser(description=run.__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true", help="regenerate in memory and compare")
    modes.add_argument("--write", action="store_true", help="write the computed record")
    args = parser.parse_args()
    path = Path(source).with_name("results.json")

    def plain(value):
        if isinstance(value, dict):
            return {k: plain(v) for k, v in value.items()}
        if isinstance(value, (list, tuple)):
            return [plain(v) for v in value]
        if isinstance(value, (np.floating, float)):
            # Retain much more precision than the count intervals; canonicalize negative zero.
            return round(float(value), 12) or 0.0
        if isinstance(value, np.integer):
            return int(value)
        return value

    record = plain(run())
    payload = json.dumps(record, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.check:
        if path.read_text(encoding="utf-8") != payload:
            raise SystemExit(f"changed results: {path}")
        print(f"{path.parent.name}: reproduced {path.name}")
    elif args.write:
        path.write_text(payload, encoding="utf-8")
    else:
        print(json.dumps(record["summary"], indent=2, ensure_ascii=False))
