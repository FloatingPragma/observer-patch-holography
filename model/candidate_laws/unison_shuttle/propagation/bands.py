"""Compare the frozen one-step rule on the reserved L3 at ten angular resolutions."""

import json
from pathlib import Path
import sys

import numpy as np

from . import held, local, read
from .. import records

ALPHA = 0.01 / 100
CUTS = (0.25, 0.5, 1, 2, 4, 6, 8)


def project(kick):
    # Work directly in the stored ring orientation. Flipping corner
    # signs only conjugates the Gram matrix, leaving edge spaces unchanged.
    C = kick.multiply(np.bincount(kick.indices) / 2).tocsr()
    eig, U = np.linalg.eigh((C.T @ C).toarray())
    if abs(eig[0]) > 1e-10 or eig[1] < 1e-8:
        raise ValueError("wrong cycle dimension")
    P = (C @ U[:, 1:]) / np.sqrt(eig[1:])
    np.testing.assert_allclose(P.T @ P, np.eye(P.shape[1]), atol=1e-11)
    return C, eig[1:], P


def compare(info, tape, alpha=ALPHA):
    if info["passes"] < 130:
        return dict(last=info["passes"] - 1, panels=[])
    kick, low, f, *_ = read.geometry(info, tape)
    C, eig, P = project(kick)
    np.testing.assert_allclose(P[:, :15] @ (P[:, :15].T @ low), low, atol=1e-10)
    raw = tape["rate"]
    start = local.START
    forecast = local.predict(raw, (C.T @ tape["close"].T).T, (C.T @ f.T).T)
    opening = (tape["lo"][start:] + tape["hi"][start:]) / 2
    electric = np.diff(opening, axis=0) - f[start:-1]
    z = raw[start:-1] @ [0, 0.4, 0, -0.6]
    B = P.T @ kick
    mag = -z @ B.T
    elec = electric @ P
    models = {k: -v @ B.T for k, v in forecast.items()}
    panels = []
    for bound in ("all", 15, 3, *CUTS):
        n = (
            len(eig)
            if bound == "all"
            else (bound if bound in (15, 3) else int(np.sum(eig <= bound + 1e-10)))
        )
        row = dict(
            rank="all" if bound == "all" else n,
            cutoff=bound,
            highest=eig[n - 1],
            comparisons=[],
        )
        for a, b in local.PAIRS:
            result = local.contrast(
                models[a][:, :n],
                models[b][:, :n],
                mag[:, :n],
                elec[:, :n],
                B[:n],
                alpha,
            )
            row["comparisons"].append(dict(first=a, second=b, **result))
        panels.append(row)
    return dict(first=start + 1, last=len(raw) - 1, panels=panels)


def run(root):
    info, tape = held.inbox(root, 0)
    return dict(
        manifest=records.booking.digest(root / "manifest.json"),
        alpha=ALPHA,
        reading=compare(info, tape),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
