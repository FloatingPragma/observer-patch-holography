"""Minimum thickness in a calibrated static dipole chart on retained closes."""

from hashlib import sha256
import json

import numpy as np
from scipy.stats import chi2

from . import moment, radial, speed
from .survey import HERE, SEEDS, load

CUTOFF = float(np.sqrt(chi2.isf(0.01 / 10, 3)))


def width(q, points, y, cov):
    # The centered time design is selected without opening means.
    design = moment.centered(q @ points)
    if np.linalg.matrix_rank(design) != 3 or not (q.sum(1) == 0).all():
        raise ValueError("requires a neutral history with three contrasts")
    t = np.linalg.qr(design, mode="reduced")[0]
    chol = np.linalg.cholesky(cov)
    measured = np.linalg.solve(chol, (t.T @ moment.centered(y)).T).T
    smallest = float(np.linalg.svd(measured, compute_uv=False)[-1])
    a = t.T @ q
    r = np.linalg.norm(a, axis=0)
    use = r > 0
    frame = a[:, use] / np.sqrt(r[use])
    bound = float(np.sqrt(r.sum() * np.linalg.eigvalsh(frame @ frame.T)[-1]))
    noise = float(np.sqrt(np.linalg.eigvalsh(cov)[0]))
    return dict(
        retained=len(q),
        occupied=int(np.count_nonzero(np.any(q != 0, axis=0))),
        smallest=smallest,
        bound=bound,
        noise=noise,
        width=2 * max(0.0, smallest - CUTOFF) * noise / bound,
    )


def run():
    raw = (HERE / "speed.json").read_bytes()
    report = json.loads(raw)
    result = {}
    for seed in SEEDS:
        parent, q, _ = load(seed)
        basis, cov, y = moment.archived(seed)
        arcs = radial.graph(parent)
        U = basis[:, :3]
        table = {}
        for name, rows in zip(("all", "pair"), moment.split(q, parent), strict=True):
            keep, *_ = speed.select(q, rows, arcs, U)
            entry = report["histories"][seed][name]
            assert len(keep) == entry["used"]
            remaining = max(0.0, entry["contrast"] / entry["se"] - report["cutoff"])
            table[name] = dict(
                **width(q[keep], U, y[keep, :3], cov[:3, :3]),
                squared_signal=3 * remaining**2,
                conditional_focus=2 * remaining**2,
            )
        result[seed] = table
    return dict(
        plan=sha256((HERE / "WIDTH_PLAN.md").read_bytes()).hexdigest(),
        speed=sha256(raw).hexdigest(),
        cutoff=CUTOFF,
        histories=result,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
