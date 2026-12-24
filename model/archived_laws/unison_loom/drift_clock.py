"""An electric drift clock from consecutive pairs of delivered loop readings."""

from hashlib import sha256
import json
from math import log, sqrt

import numpy as np
from scipy.ndimage import convolve1d
from scipy.special import logsumexp

from . import balance, clock_fit, clock_routes, step
from .latency import packet
from .law import HERE, BOOKINGS

GRID = 96
TOP = 2/3
BET = .2
ERROR = .05/3
SLACK = 1.e-6


def pairs(key):
    info, tape, _, gain, opening, closing, *_ = packet(key)
    C = balance.loops(info, balance.design(info)[0])
    if not np.all(np.sum(abs(C), axis=1) == 2):
        raise ValueError("the shared-noise bound needs two rings per seam")
    trace = tape["rate"][:, :, 2]+1j*tape["rate"][:, :, 3]
    return (trace[1:]*trace[:-1].conj(), gain[:-1]@C,
            closing[:-1]@C, opening[1:]@C)


def prior(values):
    return np.vstack([np.zeros_like(values[:1]), values[:-1]])


def contrasts(product, gain, selector):
    """Two directions chosen without the test meter or loop angles."""
    smoothed = convolve1d(selector, np.array([1., 2., 3., 2., 1.])/9, axis=0, mode="nearest")
    weights = np.array([smoothed+.5*gain, smoothed-prior(smoothed)+gain])
    raw = weights*product
    norm = np.sqrt((abs(raw)**2).sum(axis=1, keepdims=True)/2)
    return BET*raw/np.where(norm > 0, norm, 1.)


def menu(x, y):
    return np.stack((x, -x, -y, x-y))


def factors(v):
    """Sum over rings only after forming the whole time series score per ring."""
    return .5*(v-np.log(np.cosh(v))).sum(axis=1)


def role(product, gain, meter, selector, grid):
    """At each grid point use the current and preceding measurements separately."""
    a = contrasts(product, gain, selector)
    b = prior(meter)
    out = np.zeros((4, len(grid), len(grid)))
    # Cross the two frequency tables in batches of rings to limit memory.
    for start in range(0, product.shape[1], 12):
        rings = slice(start, start+12)
        now = np.exp(.5j*meter[:, rings].T[:, :, None]*grid)
        past = np.exp(.5j*b[:, rings].T[:, :, None]*grid)
        terms = [(now.transpose(0, 2, 1) @ (w[:, rings].T[:, :, None]*past)).imag
                 for w in a]
        out += factors(menu(*terms))
    # Bound the sum of pure second derivatives from above for interpolation.
    u = menu(*a)
    curvature = np.array([(abs(u)*c**2/4).sum(axis=(1, 2)) for c in (meter, b)])
    return out, curvature


def surface(data, n=GRID):
    product, gain, c, o = data
    grid = np.linspace(0., TOP, n+1)
    results = [role(product, gain, x, y, grid) for x, y in ((c, o), (o, c))]
    return np.concatenate([r[0] for r in results]), np.hstack([r[1] for r in results])


def mixture(scores):
    return logsumexp(scores, axis=0)-log(len(scores))


def lower_cells(scores, curvature):
    """A lower bound for each log factor on each closed square."""
    width = TOP/(scores.shape[-1]-1)
    n = scores.shape[-1]-1
    corners = [scores[:, i:i+n, j:j+n]
               for i in (0, 1) for j in (0, 1)]
    penalty = curvature.sum(axis=0)*width**2/8
    return mixture(np.minimum.reduce(corners)-penalty[:, None, None])-SLACK


def limits(scores, curvature, alpha=ERROR):
    """Outer projections on x,y >= 0 with x+y <= 2/3."""
    n = scores.shape[-1]-1
    lower = lower_cells(scores, curvature)
    i, j = np.indices(lower.shape)
    # Cells with i+j=n only touch the triangle at vertices also in other cells.
    keep = (i+j < n) & (lower < -log(alpha))
    if not keep.any():
        raise ValueError("whole domain excluded")
    x, y = np.nonzero(keep)
    def span(index):
        return [float(TOP*index.min()/n), float(TOP*min(index.max()+1, n)/n)]
    # At zero the delayed fraction is undefined. Retain the full range there.
    total = x+y
    fraction = (y+1)/(total+1)
    # Restrict to the axis of immediate responses for the separate prompt test.
    axis = np.minimum(scores[:, :-1, 0], scores[:, 1:, 0])
    axis_low = mixture(axis-curvature[0, :, None]*(TOP/n)**2/8)-SLACK
    accepted = np.flatnonzero(axis_low < -log(alpha))
    return dict(present=span(x), preceding=span(y),
                drift=[float(TOP*total.min()/n), float(TOP*min(total.max()+2, n)/n)],
                delayed_fraction_upper=float(fraction.max()),
                immediate=span(accepted) if len(accepted) else None,
                half_or_more_lower=float(lower[(j >= i) & (i+j < n)].min()),
                full_delay_lower=float(lower[0].min()),
                interpolation_max=float(curvature.sum(axis=0).max()*(TOP/n)**2/8))


def summarize(panels):
    scores = sum(u for u, _ in panels)
    curvature = sum(v for _, v in panels)
    grid = mixture(scores)
    n = scores.shape[-1]-1
    return dict(outer=limits(scores, curvature),
                point_log_e={name: float(grid[x, y]) for name, x, y in [
                    ("zero", 0, 0), ("half", n//4, 0), ("specified", n//2, 0),
                    ("double", n, 0), ("split", n//4, n//4), ("delayed", 0, n//2)]},
                separate=[float(mixture(v)[n//2, 0]) for v in np.split(scores, 2)],
                drift_alone=limits(scores, curvature, .05))


def calibrate(keys, logs, hand, drift, ref):
    """Simultaneous comparison with the measured kick and unevolved hand records."""
    field = step.interval(sum(logs[k] for k in keys), ERROR)
    sign = clock_fit.fit(np.concatenate([hand[k] for k in keys]), ref, alpha=ERROR)
    a, b = field["interval"]
    c, d = drift
    if a <= 0 or c <= 0:
        raise ValueError("unresolved field period")
    low, high = sqrt(a*c), sqrt(b*d)
    angles = sign["outer_radians"]
    return dict(kick=[a, b], signs=sign["count"], phase=angles, step=[low, high],
                phase_per_step=[[x/high, y/low] for x, y in angles])


def run():
    manifest = (HERE/"manifest.json").read_bytes().replace(b"\r\n", b"\n")
    keys = [f"L{level}-{seed}" for level, seed in BOOKINGS]
    panels, counts, logs, hand = {}, {}, {}, {}
    man = json.loads(manifest)
    for key in keys:
        data = pairs(key)
        panels[key] = surface(data)
        counts[key] = list(data[0].shape)
        _, _, _, j, o, c, z, B = packet(key)
        logs[key] = step.product(j, o, c, z, B)
        hand[key] = clock_fit.observations(key, man, independent=True, stop=len(o))
    longest = max(keys, key=lambda k: counts[k][0])
    result = {}
    ref = clock_fit.fit(np.concatenate([hand[k] for k in keys if k.startswith("L1")]))["theta"]
    for name in ("L1", "L2", "shorter"):
        which = [k for k in keys if k.startswith(name)
                 or (name == "shorter" and k.startswith("L2") and k != longest)]
        result[name] = summarize([panels[k] for k in which])
        if name != "L1":
            drift = result[name]["outer"]["immediate"]
            result[name]["joint"] = calibrate(which, logs, hand, drift, ref)
    routes = clock_routes.range_test(result)
    return dict(manifest_sha256=sha256(manifest).hexdigest(), counts=counts, omit=longest,
                hand_reference=ref, routes=routes,
                grid=GRID, alpha=ERROR, bet=BET, **result)


if __name__ == "__main__":
    result = run()
    (HERE/"drift_clock.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(result["L2"])
