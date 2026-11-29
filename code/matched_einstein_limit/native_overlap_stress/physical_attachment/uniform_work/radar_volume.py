"""Registered tetrahedral volume gradient on the same parked source."""

import argparse
import hashlib
import json
from pathlib import Path

import sympy as sp
from mpmath import iv

from matched_einstein_limit.native_overlap_stress.physical_attachment import (
    regional_records as prior,
)
from matched_einstein_limit.source_implication.full_algebra import certificate as cert
from matched_einstein_limit.source_implication.full_algebra import enclosure
from matched_einstein_limit.source_implication.full_algebra.native_precision import (
    exact_effects,
)
from . import experiment as work

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]


def run():
    iv.dps = 50
    nums, unit, error = exact_effects()
    effects = cert.rational_effects(nums, unit)
    error = sp.Rational(error)
    x, _, _, _, radius = prior.front.inputs()
    radius += sp.Rational("1e-12")
    sym = iv.mpf([-1, 1])
    means = []
    widths = []
    for panel in effects:
        avg = sum(h.trace() for h in panel) / 8
        centered = [h - avg * sp.eye(4) for h in panel]
        norm = iv.sqrt(cert.ri(sum(cert.inner(h, h) for h in centered))) + iv.sqrt(
            8
        ) * cert.ri(error)
        means.append(
            cert.ri(sum(cert.inner(a, h) for a, h in zip(x, panel, strict=True)))
        )
        widths.append(cert.ri(error) + cert.ri(radius) * norm)
    point = enclosure.geometry_jet(means)[1]
    box = enclosure.geometry_jet(
        [a + sym * w for a, w in zip(means, widths, strict=True)]
    )[1]
    gradients = [
        g + sym * sum(abs(h) * w for h, w in zip(row, widths, strict=True))
        for g, row in zip(point.g, box.h, strict=True)
    ]
    axes = work.axes()
    directions = [[-sp.eye(4) / 4, sp.eye(4) / 4]]
    labels = ["parity_energy"]
    for b in (0, 1):
        for a in range(1, 16):
            own = [sp.zeros(4), sp.zeros(4)]
            own[b] = axes[a]
            directions.append(own)
            labels.append(f"{b}/{a}")
    values = []
    for d in directions:
        jac = [
            cert.ri(sum(cert.inner(h, a) for h, a in zip(panel, d, strict=True)))
            + sym * cert.ri(2 * error)
            for panel in effects
        ]
        values.append(
            prior.bounds(sum(g * p for g, p in zip(gradients, jac, strict=True)))
        )
    paths = [
        Path(__file__),
        Path(work.__file__),
        Path(exact_effects.__code__.co_filename),
        Path(cert.__file__),
        Path(enclosure.__file__),
        Path(prior.front.__file__),
    ]
    return dict(
        scope="Derivative of the declared six-unit-deadline four-station projected radar tetrahedron on the same parked source; not asserted to be proper geodesic volume.",
        coordinate_order=labels,
        derivative_intervals=values,
        volume_interval=prior.bounds(
            point.v
            + sym * sum(abs(g) * w for g, w in zip(gradients, widths, strict=True))
        ),
        exact_range_effect_operator_error=str(error),
        source_HS_radius=str(radius),
        source_hashes={
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in paths
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write:
        result = run()
        (HERE / "volume.json").write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = json.loads((HERE / "volume.json").read_text())
        assert all(
            hashlib.sha256((ROOT / p).read_bytes()).hexdigest() == h
            for p, h in result["source_hashes"].items()
        )
    print("Same-source registered radar volume gradient bound verified")


if __name__ == "__main__":
    main()
