"""Reconstruct the transverse electric direction and bound its long-wave error on the screen."""

import argparse
from copy import deepcopy
from fractions import Fraction
import json
from math import acos, pi, sqrt
from pathlib import Path

import numpy as np

from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256, require
from .finite_pulse import STEP, edge, sides
from .spatial_carrier import NEIGHBORS, camera_charts, magnetic_records, prepare_wave, source
from .wave_clock import neutral_range


OUT = Path(__file__).with_name("screen-field.json")
AXES = ((1, 0), (0, 1), (1, -1))


def local_transfer(chart):
    """Measure seven single-circuit preparations before combining their linear responses."""
    origin = min(chart.interiors()[1])
    center = chart.faces[origin]
    offsets = [(0, 0), *NEIGHBORS]
    sources = [(origin[0]+u, origin[1]+v) for u, v in offsets]
    meters = []
    for du, dv in AXES:
        facing = {edge(a, b) for a, b in sides(chart.faces[origin[0]+du, origin[1]+dv])}
        seam, = [e for e in sides(center) if edge(*e) in facing]
        meters.append(seam)
    parked, stocks, routes, refs = source(chart)
    index = tuple(chart.faces).index(origin)
    blank = next(magnetic_records(deepcopy(parked), chart, 1))[index]
    columns = []
    for addr in sources:
        field = prepare_wave(chart, parked, stocks, routes, {addr: 1})
        electric = [field.read(*seam)-parked.read(*seam) for seam in meters]
        require(all(field.read(b, a)-parked.read(b, a) == -v for (a, b), v in zip(meters, electric, strict=True)),
                "Opposite ends disagree on an electric reading")
        magnetic = next(magnetic_records(field, chart, 1))[index] - blank
        values = [*electric, magnetic]
        require(all(Fraction(v).denominator == 1 for v in values), "Nonintegral unit-circuit response")
        columns.append(list(map(int, values)))
    measured = np.array(columns).T
    expected = [[3*((r == (0, 0)) - (r == a)) for r in offsets] for a in AXES]
    require(measured.tolist() == [*expected, [-6, *([1]*6)]], "Local transfer or orientation differs")
    return {"origin_uv": list(origin), "origin_rim": list(center), "charge_references": refs,
            "receiver_seams": meters, "source_offsets": offsets, "signed_transfer_rows": measured.tolist()}


def reconstructed(k, record, q):
    """Combine measured impulse records at one Fourier phase of the regular comparison."""
    a = np.array(AXES)
    inputs = np.exp(1j*(np.asarray(record["source_offsets"]) @ k))
    *electric, magnetic = np.asarray(record["signed_transfer_rows"]) @ inputs
    # A seam on the oriented rim lies halfway between the two adjacent face centers.
    mid = 1j*np.exp(-0.5j*(a @ k))*electric/3
    require(np.max(np.abs(mid.imag)) < 1e-12 and abs(magnetic.imag) < 1e-12, "Unpaired face phases")
    gradient = np.linalg.solve(q, a.T @ mid.real)
    tangent_vector = np.array([-gradient[1], gradient[0]])
    r = sqrt(k @ q @ k)
    require(0 < r <= 1, "The finite error bound uses 0 < R <= 1")
    longitudinal = abs(k @ tangent_vector)/(r*sqrt(tangent_vector @ np.linalg.solve(q, tangent_vector)))
    omega = acos(1 + float(STEP)**2*magnetic.real/2)
    frequency_loss = 1 - omega/(float(STEP)*r)
    relative_gradient_error = sqrt((gradient-k) @ q @ (gradient-k))/r
    return r, frequency_loss, longitudinal, relative_gradient_error


def result():
    camera, charts = camera_charts()
    record = local_transfer(charts["archived_enrollment"])
    _, covariance, _ = neutral_range()
    q = np.asarray(covariance.tolist(), dtype=float)*4.5
    axes = np.array(AXES)
    require(np.array_equal(q, axes.T @ axes), "The independent material range differs from the face frame")
    panels = []
    for p in range(-4, 5):
        for s in range(-4, 5):
            coords = np.array([p, s])
            k = (pi/24)*coords
            if not (0 < k @ q @ k <= 1):
                continue
            r, loss, longitudinal, field_error = reconstructed(k, record, q)
            tol = 2e-13
            require(-tol <= loss <= r*r/24 + tol and field_error <= r*r/24 + tol
                    and longitudinal <= r*r/(24-r*r) + tol, "Finite transverse or dispersion bound failed")
            panels.append((p, s, loss, longitudinal, field_error))
    # Report summary extrema; the integer grid, algorithm and exact transfer determine every reading.
    maxima = {}
    for col, key in enumerate(("relative_frequency_loss", "longitudinal_fraction", "relative_gradient_error"), 2):
        maxima[key] = round(max(row[col] for row in panels), 10)
    return {"aperture_sha256": APERTURE_SHA256, "manifest_sha256": camera["manifest_sha256"],
            "local_transfer": record, "range_calibration": "Q = (9/2) times the neutral two-contact covariance",
            "domain": "R squared = k^T Q k, 0 < R <= 1; regular translated screen",
            "relative_phase_frequency_error_bound": "R^2/24",
            "relative_gradient_error_bound": "R^2/24", "longitudinal_fraction_bound": "R^2/(24-R^2)",
            "grid": {"integer_components": [-4, 4], "phase_unit": "pi/24", "admitted": len(panels),
                     "maximum_over_admitted": maxima}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = result()
    if args.verify:
        require(matches(OUT, record), "Different transverse screen field records")
        print("Verified the measured screen response and finite long-wave error bounds.")
    else:
        print(json.dumps(record, indent=2))
