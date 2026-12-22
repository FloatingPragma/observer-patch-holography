"""Two calibration tests on active Unison pointer reports delivered to home zero."""

import argparse
import json
from pathlib import Path
from statistics import NormalDist

import numpy as np

from ...chime import memory
from .. import observer

RESULT = Path(__file__).with_name("gain.json")
RADIUS = 35.77
WINDOWS = ((29, 34), (63, 68))
TILTS = (0, 1, -1)
S = 1 / 12
Q = NormalDist().inv_cdf(1 - 0.05 / (2 * len(WINDOWS) * len(TILTS)))


def boundary_score(y, z, r):
    """Exact N(0,1) pivot for an opening-to-previous-close gain ratio."""
    u = y[1:] - r * z[:-1]
    v = z[:-1] + r * y[1:]
    return float(np.sum(u * v) / np.sqrt((1 + r * r) * np.sum(v * v) / S))


def matching(edges, area):
    """Pick regular, mutually disjoint corner pairs by the public edge order."""
    used = set()
    selected = []
    for i, (u, v) in enumerate(edges):
        if u in used or v in used or area[u] != 1 or area[v] != 1:
            continue
        selected.append(i)
        used.update((u, v))
    return np.array(selected, dtype=int)


def panel(log, data):
    if log["level"] != 3 or log["passes"] < WINDOWS[-1][1]:
        raise ValueError("requires complete level-three active windows")
    edges, area, _, _ = memory.chart(log)
    y = (data["lo"] + data["hi"]) / 2
    z = data["close"]
    sel = matching(edges, area)
    p = memory.differences(data["rate"], edges[sel], area)
    # Weights depend only on reports known to their origins at the previous write.
    lengths = np.linalg.norm(p[:-1], axis=1)
    if np.any(lengths == 0):
        raise ValueError("zero predictor")
    weights = p[:-1] / lengths[:, None]
    readings = np.stack(
        [
            np.arange(2, len(p) + 1),
            np.sum(weights * (z[1:, sel] - y[1:, sel]), axis=1),
            np.sum(weights * p[1:], axis=1),
        ]
    )
    return dict(
        adjacent_pairs=int(y[1:].size),
        regular_matching=len(sel),
        split_variance=float(np.mean(((data["lo"] - data["hi"]) / 2) ** 2)),
        boundary=[
            dict(ratio=float(r), score=boundary_score(y, z, r))
            for r in np.exp(np.array(TILTS) / RADIUS)
        ],
    ), readings


def infer(readings, window, tilt):
    """Invert a Gaussian contrast for h(t) = c exp(tilt * (t - 48.5)/R)."""
    t, drift, rate = readings
    keep = (t >= window[0]) & (t <= window[1])
    n = int(keep.sum())
    f = np.exp(tilt * (t[keep] - 48.5) / RADIUS)
    d, b = float(drift[keep].sum()), float((rate[keep] * f).sum())
    c0 = n * (2 / S + S)
    c2 = float(np.sum(f**2) / S)
    # (d-c*b)^2 <= Q^2 (c0 + c^2 c2).
    a, m, k = b * b - Q * Q * c2, d * b, d * d - Q * Q * c0
    if a <= 0 or m * m < a * k:
        raise ValueError("confidence set is not a bounded interval")
    delta = np.sqrt(m * m - a * k)
    return dict(
        window=list(window),
        tilt=tilt,
        count=n,
        drift_sum=d,
        weighted_rate_sum=b,
        variance_constant=c0,
        variance_quadratic=c2,
        estimate=d / b,
        score_at_one_third=(d - b / 3) / np.sqrt(c0 + c2 / 9),
        interval=[(m - delta) / a, (m + delta) / a],
    )


def audit():
    by_seed = {}
    tables = []
    for folder, seed in [(3, "1804"), ("repeat", "2804"), ("prospective", "3804")]:
        log, data, _, receipt = observer.receive(folder, who=0)
        checks, readings = panel(log, data)
        by_seed[seed] = dict(receipt=receipt, **checks)
        tables.append(readings)
    joined = np.concatenate(tables, axis=1)
    fits = []
    for tilt in TILTS:
        parts = [infer(joined, w, tilt) for w in WINDOWS]
        lower = max(p["interval"][0] for p in parts)
        upper = min(p["interval"][1] for p in parts)
        fits.append(
            dict(
                tilt=tilt,
                windows=parts,
                common=[lower, upper] if lower <= upper else [],
            )
        )
    return dict(
        radius_in_writes=RADIUS, by_seed=by_seed, timing_critical_value=Q, timing=fits
    )


if __name__ == "__main__":
    from .compare import verify

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    results = audit()
    if parser.parse_args().write:
        RESULT.write_text(json.dumps(results, allow_nan=False, indent=2) + "\n")
    else:
        verify(json.loads(RESULT.read_text()), results)
    print([(row["tilt"], row["common"]) for row in results["timing"]])
