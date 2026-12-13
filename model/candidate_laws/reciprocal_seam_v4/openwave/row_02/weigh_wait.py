"""Distinguish an extra contact price from a common cost per continuing count."""

from hashlib import sha256
from itertools import product
import json
from math import acos, pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from ...runner import check
from . import guide, one_calibration as calibration, staggered, tomography

PAD = 1e-10


def arcs(fit, f, end, sign):
    """Two possible principal intervals per setting and sign, for these data."""
    (p, q), beta, d = calibration.parameters(fit, f)
    a, b = 1 - q, 1 - p
    y, z = guide.bounds(end)
    ratios = [
        n / den
        for n, den in product(
            (a * a + p * p * a - z, b * b + q * q * b - y),
            (2 * p * a**1.5, 2 * q * b**1.5),
        )
    ]
    if not -1 < min(ratios) <= max(ratios) < 1:
        raise ValueError("Unresolved endpoint angle")
    angle = [acos(max(ratios)), acos(min(ratios))]
    prices = [g + 1.5 * sign * (t + v) for g, t, v in product(fit["exchange"], beta, d)]
    out = []
    for direction in (1, -1):
        choices = [direction * x - k for x, k in product(angle, prices)]
        lo, hi = min(choices) - PAD, max(choices) + PAD
        if not -pi < lo <= hi < pi:
            raise ValueError("Unwrap the endpoint interval")
        out.append([lo, hi])
    return out


def overlap(fit, ends, sign):
    left, right = [arcs(fit, f, ends[str(f)], sign) for f in (-1, 0)]
    return [
        [max(a, c), min(b, d)]
        for (a, b), (c, d) in product(left, right)
        if max(a, c) <= min(b, d)
    ]


def sweep(sector, positions, g, slope, extra, common=0):
    """Calculate the proposed comparison on the recorded contacts in path order."""
    eye = np.eye(len(positions))
    u = eye
    field = np.diag(slope * (positions % 2) + common)
    for layer in sector.layers:
        lap = sum(eye - eye[sector.swaps[k]] for k in layer)
        active = np.diag(lap.diagonal())
        u = expm(-1j * (field + g * lap + extra * active)) @ u
    order = np.argsort(positions)
    return u[np.ix_(order, order)]


def prediction(sector, positions, fit, sign, window):
    # At f=-1, drop the common electric phase. The price difference is 3χ.
    intervals = (fit["exchange"], fit["absolute_chi"], window)
    g, chi, delta = [sum(x) / 2 for x in intervals]
    dg, dc, dl = [(b - a) / 2 for a, b in intervals]
    u = sweep(sector, positions, g, sign * 3 * chi, delta)
    p = float(abs(u[0, 0] + u[0, 1]) ** 2 / 2)
    return calibration.interval(p, len(sector.layers) * (2 * dg + 3 * dc + dl) + PAD)


def read(mounted=False):
    raw = [
        Path(m.__file__).with_suffix(".json").read_bytes()
        for m in (staggered, tomography)
    ]
    sharp, coherent = map(json.loads, raw)
    if mounted:
        check(staggered.read(True), sharp)
        check(tomography.read(True), coherent)
    info, links = staggered.wiring(mounted)
    for key in ("release", "manifest_sha256", "archive_sha256", "seed"):
        assert info[key] == sharp[key] == coherent[key]
    assert sharp["path"] == coherent["path"] == list(staggered.PATH)
    assert sharp["origin"] == 40 and sharp["stops"][:2] == [1, 2]
    assert sharp["local_counts_per_sweep"] == 6 and sharp["trials"] == guide.TRIALS
    assert (
        coherent["sampling_seed"] == tomography.SEED
        and coherent["trials"] == tomography.TRIALS
    )
    assert coherent["stops"] == [6, 12] and staggered.PATH[:2] == (0, 4)
    home = sharp["panels"]["-1"]["home"][:2]
    fit = calibration.calibration(home)
    ends = {k: sharp["panels"][k]["end_return_2"] for k in ("-1", "0")}
    s, pos, _ = staggered.book(links, -1)
    assert len(s.layers) == 6
    # Regenerate the first bank. The earlier receipt omitted the individual pair counts.
    rng = np.random.default_rng(tomography.SEED)
    counts = tomography.collect(tomography.banks(tomography.native(s, pos)), rng)
    j = staggered.START
    assert counts[:, j, j].tolist() == coherent["panels"]["-1"]["sharp_returns"]
    hits = int(counts[0, 0, tomography.N])
    measured = calibration.interval(hits / tomography.TRIALS, tomography.RADIUS)
    alternatives = []
    for sign in (1, -1):
        for window in overlap(fit, ends, sign):
            expected = prediction(s, pos, fit, sign, window)
            alternatives.append(
                dict(
                    sign=sign,
                    active_minus_wait=window,
                    expected=expected,
                    compatible=calibration.match([measured], [expected])[0],
                )
            )
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        input_sha256=[sha256(x).hexdigest() for x in raw],
        home=home,
        ends=ends,
        sharp_radius=guide.RADIUS,
        fit=fit,
        launch=[0, 4],
        receiver=0,
        stop=6,
        sampling_seed=tomography.SEED,
        hits=hits,
        trials=tomography.TRIALS,
        measured=measured,
        alternatives=alternatives,
        common_price=None,
        rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
