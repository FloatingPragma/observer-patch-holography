"""Use a v4 visit as a phase reader after a coherent, parked c1 comparison."""

from cmath import phase
from functools import cache
from hashlib import sha256
import json
from math import asin, cos, hypot, log, sin, sqrt
from pathlib import Path

import numpy as np

from ....reciprocal_seam.openwave.row_02.coherent_reference import measure as book
from ...dynamics import PHASE_DENOMINATOR, Sector
from ...research.free_records.box import cli
from ..rest_reference import coherent_cost as source

N = 2**31
SEED = 2026121393
# 2 fields, 4 settings, 3 holds, 2 readouts. Each score lies in [-1,1].
EPS = sqrt(2 * log(96 / 0.01) / N) + 1e-10
PAD = 1e-10


@cache
def apparatus():
    """Extract the signed, two-coin block of the actual booked completion."""
    j = book.echo()
    write = {}
    for op, _, _, *row in book.columns():
        if op == "repair":
            write.setdefault(tuple(row[:-1]), 49 + len(write))
    ids = [7 * book.D + book.V]
    for coin in (0, 1):
        ids.extend(
            (write[(book.L, book.U, 0, coin, 2)], write[(book.U, book.L, 3, coin, 2)])
        )
    assert all((a in ids) == (b in ids) for a, b in j.todok())
    block = np.asarray(j.extract(ids, ids), float)
    assert np.array_equal(block[:, 0], [0, -0.5, 0.5, -0.5, 0.5])
    return block


def joint(sector: Sector, n, k, *, rates=(0.0, 0.0), collar=0.0, bias=0.0, copy=False):
    """All r, middle flags, terminal b,s,m. No v4 call ever takes a double."""
    j = apparatus()
    w, d = rates
    b, s, m = np.array([[1, 0, 0, 0, 0], [0, 1, 0, 1, 0], [0, 0, 1, 0, 1]], bool)
    # A prepared single isolated link has no internal faces.
    f = sector.fluxes[0][0]
    field = f + 3 * m
    hold = np.exp(
        -1j
        * (
            n * (field**2 / PHASE_DENOMINATOR + d * b + (2 * w + collar) * (~b))
            + bias * (~b)
        )
    )
    read = np.column_stack([sector.evolve(k, v) for v in np.eye(2)])
    bins = np.zeros((2, 2, 3))
    for i, initial in enumerate((s, m)):
        parked = j.T @ (initial * j[:, 0])
        for flag, masks in enumerate(((b, s) if copy else (b | s,), (m,))):
            for mask in masks:
                final = j @ (hold * mask * parked)
                # Blank is read first. On the complementary outcome the two
                # coins remain private and each carries the signed v4 writes.
                bins[i, flag, 0] += abs(final[0]) ** 2
                for pair in final[1:].reshape(2, 2):
                    bins[i, flag, 1:] += abs(read @ pair) ** 2
    assert abs(bins.sum() - 1) < 1e-12
    return bins


def score(bins):
    return float(np.einsum("ijk,i,k->", bins, [1, -1], [0, 1, -1]))


def sample(rng, bins):
    p = np.array([bins[:, :, 0].sum(), bins[0, :, 1].sum() + bins[1, :, 2].sum()])
    zero, plus = np.round(p, 12)
    a, b, c = rng.multinomial(N, [zero, plus, 1 - zero - plus])
    return [int(a), int(b), int(c)]


def rate(bank):
    if len(bank) != 3 or sum(bank) != N or min(bank) < 0:
        raise ValueError("Retain all attempts including blank")
    return (bank[1] - bank[2]) / N


def coefficients(calibration):
    p, q = [source.bounds(calibration[t]["flip"]) for t in ("first", "second")]
    if q[0] <= 0:
        raise ValueError("Unresolved sine response")
    alpha = [1 - 2 * u for u in p]
    beta = [sqrt(u) for u in q]
    return alpha, beta


def decode(banks, calibration):
    """Circular error using the sharp calibrations with b positive."""
    alpha, beta = coefficients(calibration)
    c, d = map(rate, banks)
    y = [
        2 * (v - a * u) / b
        for a in alpha
        for b in beta
        for u in (c - EPS, c + EPS)
        for v in (d - EPS, d + EPS)
    ]
    z = complex(2 * c, (min(y) + max(y)) / 2)
    radius = hypot(2 * EPS, (max(y) - min(y)) / 2) + PAD
    if abs(z) <= radius or abs(abs(z) - 1) > radius:
        return None
    return dict(angle=phase(z), error=asin(min(1, radius / abs(z))) + PAD)


def compare(rng, sector, calibration, options):
    banks = [
        [sample(rng, joint(sector, n, k, **options)) for k in (0, 1)] for n in (0, 1, 3)
    ]
    a, b = [decode(row, calibration) for row in banks[:2]]
    fit = None
    if a and b:
        theta = 3 * b["angle"] - 2 * a["angle"]
        error = 3 * b["error"] + 2 * a["error"]
        predicted = []
        for left, right in (([1, 1], [0, 0]), coefficients(calibration)):
            x, y = sum(left) / 2, sum(right) / 2
            central = (x * cos(theta) + y * sin(theta)) / 2
            radius = (hypot(x, y) * error + hypot(x - left[0], y - right[0])) / 2 + PAD
            predicted.append([central - radius, central + radius])
        fit = dict(
            radians=b["angle"] - a["angle"],
            error=b["error"] + a["error"],
            predicted_third=predicted,
        )
    return dict(counts=banks, fit=fit)


def read(mounted=False):
    path = Path(source.__file__).with_suffix(".json")
    data = json.loads(path.read_bytes())
    root = (
        source.MOUNT
        if mounted
        else source.HERE.parent / "slice202/receipts/level202-r13952"
    )
    assert (
        sha256((root / "manifest.json").read_bytes()).hexdigest()
        == data["manifest_sha256"]
        == source.PIN
    )
    assert data["trials_per_bank"] == source.N and data["error"] == source.EPS
    rng = np.random.default_rng(SEED)
    fields = []
    plant = 1 / 36
    for calibration in data["cases"]:
        f = calibration["f"]
        sector, _ = source.prepare(data["owners"], f)
        options = dict(
            parked={},
            positive=dict(rates=(plant / 2, 0), bias=0.37),
            negative=dict(rates=(0, plant), bias=0.37),
            copied=dict(rates=(plant / 2, 0), copy=True),
        )
        cases = {k: compare(rng, sector, calibration, v) for k, v in options.items()}
        for n in (0, 1, 3):
            for k in (0, 1):
                original = joint(sector, n, k, rates=(plant / 2, 0))
                for control in (dict(collar=plant), dict(rates=(plant / 2 + 0.5, 1))):
                    assert (
                        np.max(abs(original - joint(sector, n, k, **control))) < 1e-13
                    )
        fields.append(
            dict(
                f=f,
                cases=cases,
                example_bins=joint(sector, 1, 1, rates=(plant / 2, 0)).tolist(),
            )
        )
    return dict(
        run=data["run"],
        manifest_sha256=source.PIN,
        owners=data["owners"],
        calibration_sha256=sha256(path.read_bytes()).hexdigest(),
        seed=SEED,
        attempts=N,
        error=EPS,
        plant=plant,
        holds=[0, 1, 3],
        counts=["blank", "positive", "negative"],
        fields=fields,
        independent_material_rate=None,
        absolute_single_price=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
