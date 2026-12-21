"""Two tests of the same shift from deliveries. No simulation replay."""

import numpy as np
from scipy.special import ndtri
from ..unison import observer
from ..unison_loom.balance import observations
from ..unison_loom.circuit_work.measure import read
from ..unison_loom.circuit_work.opening import require, chart
from .law import PERIOD


def shifts(sample, booking):
    seed, direction, n, run = booking
    report = read(sample, n, direction, run)
    walk = report["four"]
    sd = np.hypot(walk["se"], walk["prediction_se"])
    # The walk predictor uses only the two loop traces and the signed gains.
    delta = (walk["prediction"] - walk["reading"]) / PERIOD
    margin = float(-ndtri(0.025) * sd / PERIOD)
    aliases = list(range(int(np.ceil(delta - margin)), int(np.floor(delta + margin)) + 1))
    # A separate, simultaneous test uses local meters on every edge.
    log, tape, signs, receipt = observer.delivered(*sample, who=40, corner_bundle=True)
    require(report["receipts"][0]["active_sha256"] == receipt["active_sha256"], "inbox")
    D, _, gain, _, _, _, opening, closing, z, B = observations(log, tape, signs)
    residual = opening + gain - z @ B.T - closing
    error = np.sqrt(6 + (39 / 25) * (B * B).sum(1))
    band = -ndtri(0.025 / residual.size)
    require(np.max(band * error) < PERIOD / 2, "ambiguous resolution")
    k = np.rint(residual / PERIOD).astype(int)
    worst = float(np.max(abs(residual - k * PERIOD) / error))
    require(worst <= band and not (k @ D.T).any(), "unresolved winding")
    r = chart(log["ballots"])[-1] * direction
    shift = int(k[:n].sum(0) @ r)
    times = np.flatnonzero(k.any(1))
    return (
        dict(
            seed=seed,
            run=run,
            writes=log["passes"],
            home40=receipt,
            receipts=report["receipts"],
            opening_loops=walk["prediction"],
            reading=walk["reading"],
            error=float(sd),
            walk_set=aliases,
            shift=shift,
            first=int(times[0]) if len(times) else None,
            contacts=int(np.count_nonzero(k)),
            worst=worst,
            critical=float(band),
        ),
        k,
    )
