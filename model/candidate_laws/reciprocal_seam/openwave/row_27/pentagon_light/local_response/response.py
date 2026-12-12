"""Infer a held six-site recoil from local pulse histories at face 9."""

import argparse
from functools import lru_cache
from hashlib import sha256
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np

from .....electric import swap_term
from ....row_26.vacuum_release.sphere import Survey
from ..atlas import Q, rim, require
from ..detector import Detector
from .gap import verify

HERE = Path(__file__).resolve().parent
MAX_POWER = 30_000
ORDERS = 1120
DIVISIONS = 10**10
FACE = 9
KAPPA = 18


@lru_cache
def weights():
    """Positive binomial samples, corrected to have exact zero DC gain.
    Store the coefficients of cos(2*j*theta)-1 for j=1,...,ORDERS."""
    modes = np.arange(1, ORDERS + 1, dtype=float)
    coeff = np.zeros(ORDERS)
    a = 1.0
    total = 1.0
    for m in range(1, MAX_POWER + 2):
        a *= (2 * m - 1) / (2 * m)
        j = modes[:m]
        w = 2 * a * np.cumprod((m + 1 - j) / (m + j))
        if m <= MAX_POWER:
            coeff[:m] += a * w
            total += a
        else:
            coeff[:m] -= total * w
    require(total < 200, "Insufficient coefficient bound")
    return coeff / 3


def cost(counts):
    """Cosine moments from two successive signed electric readings."""
    pairs = (counts[2::2] + counts[1::2]) / 2
    return weights() @ ((pairs - counts[0]) / DIVISIONS)


def collect(det):
    """The subtracted response to a unit exchange at each edge.
    Read the source edge and one neighboring edge on each copy."""
    edges = rim(det.s, FACE)
    keys = [det.idx[tuple(sorted(e))] for e in edges]
    sense = np.array([1 if i < j else -1 for i, j in edges])
    j = np.arange(6)
    source = swap_term(0, 1, Q(5, 11))
    q = source.flux - Q(5, 11)
    require((source.left, source.right, q) == (1, 0, 1), "Uncalibrated color transfer")
    E = np.zeros((det.ch.S, 6))
    B = np.zeros((det.ch.F, 6))
    E[keys, j] = sense * int(q)
    counts = np.empty((2 * ORDERS + 1, 12), np.int64)
    for n in range(2 * ORDERS + 1):
        read = E[keys] * sense[:, None]
        require(np.max(abs(read - read.T)) < 1e-10, "Nonreciprocal impulse")
        counts[n] = np.rint(DIVISIONS * np.r_[read[j, j], read[(j + 1) % 6, j]]).astype(
            np.int64
        )
        if n < 2 * ORDERS:
            det.step.step(E, B)
    return edges, counts


def predict(s, edges, counts):
    q = cost(counts)
    one, cross = q[:6], q[6:]
    adj = one + np.roll(one, -1)
    two = adj + 2 * cross
    require(min(two) > 0 and min(one) > 0, "Bad cost")
    # Each neighboring pair shares the owner at the first edge's head.
    # Measure offsets with triangulated positions, independently of the
    # other calculation's packet ordering.
    axes = np.array(
        [(s.coords[i][0] / 2, (s.coords[i][1] - 12) * sqrt(3) / 6) for _, i in edges]
    )
    require(abs(axes.sum()) < 1e-12, "No centroid")

    def acceleration(q, costs):
        alpha = q * q / (4 * KAPPA)
        overlap = np.exp(-alpha * costs)
        return -float(axes[:, 1] @ (overlap - overlap[0])) / 12

    tags = {}
    for charge in (0, 1, -3):
        tags[str(charge)] = dict(
            inward=acceleration(charge, two), ignoring_cross=acceleration(charge, adj)
        )
    return one, two, tags


def bounds():
    gamma = (1 - 0.01 / 18) ** 2
    tail = gamma ** (MAX_POWER + 1) * (200 + 1 / (1 - gamma)) / 3
    harmonic = 8 * 200 * exp(-(ORDERS**2) / (MAX_POWER + 1)) / 3
    # Per unit squared launch norm. A two-link autocorrelation is the
    # sum of four counter records, each within half a division.
    analytic = 2 * (tail + harmonic)
    readout = 2 * 200 / 3 * 2 / DIVISIONS
    require(analytic + readout < 3e-8, "Filter resolution changed")
    return dict(
        series_per_norm=tail,
        frequency_per_norm=harmonic,
        two_link_ideal_error=analytic,
        two_link_counter_error=readout,
    )


def run():
    s = Survey(4)
    det = Detector(s)
    cert = verify(det.ch)
    edges, data = collect(det)
    one, two, tags = predict(s, edges, data)
    # Open the other instrument only after constructing the prediction.
    book = json.loads(
        (HERE.parents[2] / "row_26/vacuum_release/cone/measurements.json").read_text()
    )
    sphere = next(row for row in book["spheres"] if row["level"] == 4)
    row = next(r for r in sphere["readings"] if r["face"] == FACE)
    for i, (_, owner) in enumerate(edges):
        j = row["packet"].index(owner)
        # The shared corner identifies the two-hop path up to reversal.
        require(abs(row["costs_two"][j] - two[i]) < 3.1e-8, "Two-hop response")
        before = edges[i][0]
        k = row["packet"].index(before)
        edge = j if (j - k) % 6 == 1 else k
        require(abs(row["costs_one"][edge] - one[i]) < 3.1e-8, "One-hop response")
    for q, t in tags.items():
        t["held"] = row["tags"][q]["inward"]
        require(abs(t["held"] - t["inward"]) < 2e-9, "Recoil mismatch")
        if q != "0":
            require(abs(t["held"] - t["ignoring_cross"]) > 1e-7, "Cross control failed")

    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return list(map(clean, x))
        return float(f"{x:.10g}") if isinstance(x, float) else x

    return clean(
        dict(
            manifest_sha256=sphere["manifest_sha256"],
            archive_sha256=sphere["archive_sha256"],
            collider_sha256=det.digests,
            face=FACE,
            seams=edges,
            series_degree=MAX_POWER + 1,
            last=2 * ORDERS,
            divisions=DIVISIONS,
            certificate=cert,
            bounds=bounds(),
            counter_rows=len(data),
            counter_sha256=sha256(data.astype("<i8").tobytes()).hexdigest(),
            examples={
                str(i): data[i].tolist() for i in (0, 1, 2, 8, 32, 128, 512, 2 * ORDERS)
            },
            costs_one=one.tolist(),
            costs_two=two.tolist(),
            tags=tags,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--counts", action="store_true")
    args = cli.parse_args()
    if args.counts:
        _, data = collect(Detector(Survey(4)))
        print(json.dumps(data.tolist()))
    else:
        result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
        if args.verify:
            require(result == (HERE / "readings.json").read_text(), "Changed response")
            print(
                "Verified spectral floor, pulse-transfer costs and held accelerations."
            )
        else:
            print(result, end="")
