"""Score the forecast frozen before measuring the ordinary detectors."""

import json
from math import sqrt
import numpy as np

from ...unison_reply import packet
from .. import predict
from . import clocks, compare, native as run


def report():
    forecast = json.loads((run.HERE / "clock_read.json").read_bytes())
    if forecast["receipt"] != packet.digest(clocks.BOOK):
        raise ValueError("unrecognized reference")
    arms = {
        key.split("-")[0]: arm for key, arm in clocks.load() if key.endswith("-0-0")
    }
    data = {route: [] for route in arms}
    brackets = {route: np.array([[0.0, 1.0], [0.0, 1.0]]) for route in arms}
    cases = json.loads(run.BOOK.read_bytes())["cases"]
    for key, (i, t, h) in run.load():
        route, k = key.split("-")
        j, u, y = arms[route]
        if j != i or set(t) != set(u):
            raise ValueError("path change")
        for label in t:
            if label != "view":
                compare.equal(t[label], u[label])
        compare.equal(h[0], y[0])
        compare.equal(np.flatnonzero(h[1]), [6, 12, 13, 17])
        for r, s in zip(t["view"], h, strict=True):
            for site in np.flatnonzero(s):
                compare.equal(r[site], predict.native(site))
        probe = cases[key]["probe"]
        signs = h[1, [6, 13]]
        if int(k) < run.N:
            if probe is not None or int(k) != len(data[route]):
                raise ValueError("trial order")
            data[route].append(signs > 0)
        else:
            b = brackets[route]
            if not np.array_equal(probe, b.mean(axis=1)):
                raise ValueError("threshold order")
            b[[0, 1], (signs < 0).astype(int)] = probe
    scored = {}
    for route in arms:
        assessed = []
        for j, label in enumerate(("even", "odd")):
            lo, hi = forecast["calibrated"]["routes"][route][j][label]
            m = (lo + hi) / 2
            se = sqrt(m * (1 - m) / run.N)
            x = np.array(data[route])[:, j]
            band = brackets[route][j]
            compare.equal(band[1] - band[0], 2**-18)
            assessed.append(
                dict(
                    site=[6, 13][j],
                    predicted=[lo, hi],
                    threshold=band.tolist(),
                    overlap=bool(lo - 1e-10 <= band[1] and hi + 1e-10 >= band[0]),
                    plus=int(x.sum()),
                    n=len(x),
                    observed=float(x.mean()),
                    se=se,
                    agrees=bool(lo - 3 * se <= x.mean() <= hi + 3 * se),
                )
            )
        scored[route] = assessed
    a, b = [np.array(data[route])[:, 0] for route in ("short", "long")]
    diff = float(a.mean() - b.mean())
    se = float(sqrt((a.var(ddof=1) + b.var(ddof=1)) / run.N))
    return dict(
        forecast=packet.digest(run.HERE / "clock_read.json"),
        receipt=packet.digest(run.BOOK),
        settlements=len(cases),
        routes=scored,
        independent_drop=diff,
        drop_se=se,
        resolved=diff > 3 * se,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
