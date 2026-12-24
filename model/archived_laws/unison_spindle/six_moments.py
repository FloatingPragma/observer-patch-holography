"""Two moments of each signed return, with complete shared meter covariance."""

import json
import numpy as np

from . import six_stations as run
from .clock import HERE

T = np.arange(1.0, 33.0)


def moments(p, y, links):
    # [sum, first moment about the midpoint] with identical time weights per detector.
    values = []
    w = np.zeros((len(links), 2, len(T), 6, 3, 4))
    for h, (i, j) in enumerate(links):
        slots = slice(1, 3) if (i, j) in run.TEST else slice(0, 1 if i >= 4 else 3)
        corners = p["faces"][i, slots]
        a = run.axis(p["actual"][32:64, corners], p["bounce"][i, j, 32][:, slots]) / len(corners)
        w[h, 0, :, i, slots] = a
        w[h, 1, :, i, slots] = a * (T - 16.5)[:, None, None]
        v = (a * y[32:64, corners]).sum(axis=(1, 2))
        values.append([float(v.sum()), float(v @ (T - 16.5))])
    z = w.reshape(2 * len(links), -1)
    return dict(values=values, cov=(3 * z @ z.T).tolist())


def collect():
    out = {}
    for part, key, info, tape in run.histories():
        if info["passes"] < 64:
            continue
        print(key, flush=True)
        p = run.settings(info, tape["lo"][0] - tape["hi"][0], part == "fit", timing=True)
        y = tape["rate"]
        masked = y.copy()
        masked[:, p["faces"][4:, 1:].ravel()] = np.nan
        links = moments(p, masked, run.OTHER)
        if links != moments(p, y, run.OTHER) or not np.isfinite(links["values"]).all():
            raise ValueError("held response needed")
        out[key] = dict(group=part, angles=p["angle"].tolist(), other=links)
        if part == "check":
            out[key]["held"] = moments(p, y, run.TEST)
    return out


if __name__ == "__main__":
    (HERE / "six_moments.json").write_text(
        json.dumps(collect(), allow_nan=False, separators=(",", ":")) + "\n"
    )
