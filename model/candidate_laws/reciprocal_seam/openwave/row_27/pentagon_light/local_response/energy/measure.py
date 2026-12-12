"""Predict the seam shares of the vacuum energy from the existing six pulse records."""

import argparse
from hashlib import sha256
import json
from math import exp
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import diags

from .. import response as pulse

HERE = Path(__file__).resolve().parent


def infer(counts):
    """The product (1−cos 2θ)(cos 2jθ−1) uses the adjacent moments."""
    c = np.vstack((counts[0], (counts[1::2] + counts[2::2]) / 2)) / pulse.DIVISIONS
    differences = (c[1:-1] - c[0]) - ((c[2:] + c[:-2]) / 2 - c[1])
    return (9 / 4) * pulse.weights()[:-1] @ differences


def bounds():
    omitted = 8 * 200 / 3 * exp(-((pulse.ORDERS - 1) ** 2) / (pulse.MAX_POWER + 1))
    analytic = (27 / 8) * (pulse.bounds()["series_per_norm"] + omitted)
    counter = (9 / 4) * (400 / 3) * 3 / (2 * pulse.DIVISIONS)
    return analytic, counter


def direct(det, edges):
    """Use a separate positive-mode sum on the same chart."""
    h = det.ch.C @ diags(1 / np.sqrt(det.ch.area()))
    lam, U = eigh((h.T @ h).toarray())
    pulse.require(
        abs(lam[0]) < 1e-9 and lam[1] > 0.01 and lam[-1] < 9 + 1e-9, "Spectral interval"
    )
    lam = lam[1:]
    energy = np.sqrt(lam * (1 - lam / 36)) / 2
    keys = [det.idx[tuple(sorted(e))] for e in edges]
    # Columns are normalized electric modes restricted to the six seams.
    projections = (h[keys] @ U[:, 1:]) / np.sqrt(lam)
    return (projections**2) @ energy, energy.sum()


def run():
    receipt = json.loads((HERE.parent / "readings.json").read_text())
    det = pulse.Detector(pulse.Survey(4))
    edges, counts = pulse.collect(det)
    digest = sha256(counts.astype("<i8").tobytes()).hexdigest()
    pulse.require(
        digest == receipt["counter_sha256"]
        and det.digests == receipt["collider_sha256"],
        "Different launches",
    )
    pulse.require([list(e) for e in edges] == receipt["seams"], "Different stations")
    pulse.require(pulse.verify(det.ch) == receipt["certificate"], "Different gap")
    prediction = infer(counts[:, :6])
    ideal, rounding = bounds()
    held, total = direct(det, edges)
    pulse.require(max(abs(prediction - held)) < ideal + rounding, "Held energy changed")
    book = json.loads(
        (HERE.parents[3] / "row_26/vacuum_release/energy/energy.json").read_text()
    )
    level = next(v for v in book["spheres"] if v["level"] == 4)
    pulse.require(abs(total - level["total_energy"]) < 5e-6, "Total disagreement")
    pulse.require(
        level["archive_sha256"] == receipt["archive_sha256"]
        and book["manifest_sha256"] == receipt["manifest_sha256"],
        "Release mismatch",
    )
    return dict(
        manifest_sha256=receipt["manifest_sha256"],
        archive_sha256=receipt["archive_sha256"],
        counter_sha256=digest,
        face=pulse.FACE,
        last_harmonic=pulse.ORDERS - 1,
        analytic_error=float(f"{ideal:.10g}"),
        counter_error=rounding,
        readings=[
            dict(seam=e, pulse=round(float(a), 12), direct=round(float(b), 12))
            for e, a, b in zip(edges, prediction, held, strict=True)
        ],
        six_pulse_sum=round(float(sum(prediction)), 11),
        whole_chart_mode_sum=round(float(total), 8),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    serialized = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().verify:
        pulse.require(
            serialized == (HERE / "energy.json").read_text(), "Energy replay differs"
        )
        print("Verified all six seam energies and the independent chart total.")
    else:
        print(serialized, end="")
