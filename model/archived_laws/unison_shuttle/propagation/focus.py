"""Matched changes of measured flux and the conditional area-weighted focusing bound."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm

from .. import records
from ..cycles import paths, prices
from ..circulation import neighbor, replicate
from . import bands, held, local, read

Z = norm.isf(0.01 / 36)


def bound(x, w):
    # Coefficients of the original electric meters, including shared endpoints.
    coeff = -np.diff(
        w, axis=0, prepend=np.zeros_like(w[:1]), append=np.zeros_like(w[:1])
    )
    np.testing.assert_allclose(coeff.sum(0), 0, atol=1e-10)
    used = w != 0
    slots = int(used.sum() * 2 - (used[1:] & used[:-1]).sum())
    b = float(np.sum(coeff**2))
    val = float(np.sum(x * coeff))
    se = np.sqrt(3 * b)
    limit = max(0.0, abs(val) - Z * se)
    sq = limit**2 / b if b else 0.0
    return dict(
        edges=int(used.sum()),
        apertures=slots,
        contrast=val,
        se=se,
        absolute_lower=limit,
        norm=b,
        squared_flux=sq,
        focus=2 * sq / 3,
        per_aperture=2 * sq / (3 * slots) if slots else None,
    )


def arrange(info, tape):
    mesh, _, _, a, b, new = paths.arrangements(info, tape["lab"])
    f = new - a
    busy = np.zeros((len(a), len(info["faces"])), bool)
    # A home stays at one iff every one of its words has before=after=1.
    sides = mesh.pair.T
    for idx, (x, y) in enumerate(zip(sides[0], sides[1], strict=True)):
        busy[:, x] |= (a[:, idx] != 1) | (f[:, idx] != 0)
        busy[:, y] |= (b[:, idx] != 1) | (f[:, idx] != 0)
    mask = ~(busy[:, sides[0]] | busy[:, sides[1]])
    return prices.kick_matrix(mesh), f, a + b, mask


def score(info, tape):
    if "seed" in info:
        raise ValueError("sealed records required")
    kick, f, total, quiet = arrange(info, tape)
    C, eig, projection = bands.project(kick)
    if eig[63] - eig[62] < 1e-7:
        raise ValueError("split angular group")
    P = projection[:, :63]
    predictions = local.predict(tape["rate"], (C.T @ tape["close"].T).T, (C.T @ f.T).T)
    p = -(kick @ predictions["full"].T).T
    q = -(kick @ predictions["memory"].T).T
    x = (tape["lo"][128:] + tape["hi"][128:]) / 2
    idle = quiet[128:-1]
    a, b = f[128:-1], total[128:-1]
    assert not np.any(a[idle])
    return dict(
        all=bound(x, p),
        quiet=bound(x, p * idle),
        memory=bound(x, q * idle),
        positive=bound(x, (p + a) * ((b == 3) & (a != 0))),
        negative=bound(x, (p + a) * ((b == 1) & (a != 0))),
        smooth=bound(x, (p @ P) @ P.T),
    )


def run(first, second, third):
    out = dict(plan=records.booking.digest(read.HERE / "FOCUS_PLAN.md"), cutoff=Z)
    for name, root, get in (
        ("long", first, lambda r: neighbor.delivered(r)[:2]),
        ("short", second, lambda r: replicate.open_inbox(r, 0)[:2]),
        ("held", third, lambda r: held.inbox(r, 0)),
    ):
        out[name + "_digest"] = records.booking.digest(root / "manifest.json")
        out[name] = score(*get(root))
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
