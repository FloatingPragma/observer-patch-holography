"""Cross-pair sign contrasts and a conditional seven-observer echo test."""

import json
from hashlib import sha256
from math import acosh

import numpy as np

from ....openwave.row_28 import ray_clocks as rays

LABELS = ("C", "+X", "-X", "+Y", "-Y", "+Z", "-Z")
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"


def contrasts(rows, panel):
    x, y, z = [panel(rows[i]) for i in "xyz"]
    return x[0], np.stack([(m[1]-m[2])/2 for m in (x, y, z)], axis=-1)


def fit(rows, pair):
    """Use only the sign rates at one pair and the three-axis calibration at 24."""
    def signs(row):
        return np.array(row["pairs"][pair]["signs"])

    base, matrix = contrasts(rows, signs)
    minimum = np.linalg.svd(matrix, compute_uv=False)[-1]
    if minimum <= np.sqrt(24)*1e-7:
        raise ValueError("Three response directions unresolved")
    center, direct = contrasts(rows, lambda r: np.array(r["sign24"]))
    arms, checks = [], {}
    for trial in ("x", "y", "z", "twin", "shift"):
        row = rows[trial]
        y = signs(row)-base
        h = np.linalg.lstsq(matrix, y.T, rcond=None)[0].T
        if trial in ("x", "y", "z"):
            arms.extend(h[1:])
        else:
            prediction = center+h @ direct
            checks[trial] = dict(coefficients=h, prediction=prediction,
                                 observed=row["sign24"],
                                 residual=np.max(abs(y-h @ matrix.T)))
    # These factors are supplied by the calibration of the three launch pairs.
    radius = .6*np.vstack((np.zeros(3), arms))
    return dict(minimum=minimum, checks=checks, radii=radius)


def distances(radii):
    """Conditional on the ray interpretation and exact frame calibration."""
    u = np.asarray(radii)
    if u.shape != (7, 3) or not np.all(np.linalg.norm(u, axis=1) < 1):
        raise ValueError("Seven subunit launch vectors required")
    norm = np.sqrt(1-np.sum(u*u, axis=1))
    result = np.zeros((7, 7))
    for i, j in zip(*np.triu_indices(7, 1), strict=True):
        result[i, j] = result[j, i] = acosh((1-u[i] @ u[j])/(norm[i]*norm[j]))
    return result


def plane_test(returns, relative):
    """Test a necessary obstruction using all 42 directed round trips."""
    a = np.asarray(returns, float)
    if (a.shape != (7, 7) or not np.all(np.isfinite(a)) or np.any(a.diagonal())
            or not np.all(a[~np.eye(7, dtype=bool)] > 0) or not 0 <= relative < 1):
        raise ValueError("Need every delay-corrected return with positive time")
    # Use the C-to-X radius as unit. Each quotient stays on one clock.
    ratio = (1+relative)/(1-relative)
    r = a[0, 1:]/a[0, 1]
    low, high = r/ratio, r*ratio
    low[0] = high[0] = 1.
    error = np.maximum(abs(low-1), abs(high-1))
    radial = np.max(error)
    same_radius = radial <= .01
    cross, opposite = [], []
    for i, j in zip(*np.triu_indices(6, 1), strict=True):
        # Both endpoints estimate the same distance. Reject incompatible reports.
        def interval(k, l):
            v = a[k+1, l+1]/a[k+1, 0]
            return low[k]*v/ratio, high[k]*v*ratio

        x, y = interval(i, j), interval(j, i)
        lo, hi = max(x[0], y[0]), min(x[1], y[1])
        if lo > hi+1e-12:
            raise ValueError("Incompatible reciprocal distances")
        # Project onto the common circle by changing each radius to one.
        shift = error[i]+error[j]+1e-12
        group = opposite if i//2 == j//2 else cross
        group.append((lo-shift, hi+shift))
    shortest = min(v[0] for v in cross)
    longest = max(v[1] for v in cross)
    far = min(v[0] for v in opposite)
    return dict(radial_error=radial, other=[shortest, longest], opposite=far,
                excludes_plane=same_radius and shortest >= 1.4 and longest <= 1.52 and far >= 1.9)


def replay():
    raw = rays.OUT.read_bytes()
    receipt = json.loads(raw)
    if (receipt["manifest_sha256"] != PIN or sha256(rays.h.MANIFEST.read_bytes()).hexdigest() != PIN
            or receipt["group"] != 4077605815):
        raise ValueError("Different preparation or release")
    output = {}
    for pair in ("02", "45"):
        trial = fit(receipt["rows"], pair)
        d = distances(trial["radii"])
        output[pair] = dict(**trial, forecast=d, synthetic=plane_test(2*d, .002))
    return dict(manifest_sha256=PIN, input_sha256=sha256(raw).hexdigest(),
                labels=LABELS, pairs=output, measured_echo=receipt["measured_echo"])


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2, default=lambda x: x.tolist()))
