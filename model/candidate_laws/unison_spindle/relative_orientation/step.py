"""An electric-phase independent step measurement from the first two reports."""

from math import factorial
import numpy as np
from numpy.polynomial import chebyshev as cheb
from scipy.optimize import brentq
from scipy.stats import ncx2

from model.candidate_laws.chime import ports
from model.candidate_laws.unison_loom import connection, reader
from model.candidate_laws.unison_spindle.separated_charge import measure

NODES = 48
ROOTS = cheb.chebpts1(NODES) / 2
PROBE = np.array([-0.5, -1 / 9, 0.0, 1 / 9, 0.5])
NUMERICAL = 1.0e-7
LIPSCHITZ = 28.8
CELLS = 100000


def group_by_slope(grid, u, g):
    slope = np.empty(grid.corners)
    delta = -(u @ g)
    for corners, ids, reverse in grid.rings:
        w = u[ids]
        d = delta[ids]
        for x in (w, d):
            x[reverse] = reader.adjoint(x[reverse])
        p, q = w[:, 0], d[:, 0]
        for j in range(1, ids.shape[1]):
            p, q = w[:, j] @ p, d[:, j] @ p + w[:, j] @ q
        t = p.trace(axis1=-2, axis2=-1)
        slope[corners] = 2 * (t.conj() * q.trace(axis1=-2, axis2=-1)).real
    return slope >= 0


def curve(grid, u, g, steps):
    value, v = np.linalg.eigh(-1j * g)
    value -= 0.5 * (value[:, 0:1] + value[:, -1:])
    if abs(value).max() > 2.4 + 1e-10:
        raise ValueError("outside generator bound")
    phase = np.exp(-1j * steps[:, None, None] * value)
    turns = ((u @ v)[None] * phase[:, :, None, :]) @ reader.adjoint(v)
    out = np.empty((len(steps), grid.corners))
    for corners, ids, reverse in grid.rings:
        if ids.shape[1] not in (5, 6):
            raise ValueError("wrong ring size")
        p = np.eye(u.shape[-1])
        for edges, flags in zip(ids.T, reverse.T, strict=True):
            a = turns[:, edges]
            a[:, flags] = reader.adjoint(a[:, flags])
            p = a @ p
        out[:, corners] = abs(p.trace(axis1=-1, axis2=-2)) ** 2
    return out


def direct(info, port, opening):
    """Use the native force and full blocks instead of the decoder gradient."""
    mesh = connection.Mesh(info)
    u = connection.turns(port, opening)
    g = mesh.force(u)
    values = []
    for s in PROBE:
        full = mesh.loops(u @ connection.drift(-3 * s * g))
        signals = connection.channels(full)
        values.append(signals[:, ::2] ** 2 + signals[:, 1::2] ** 2)
    return np.stack(values)


def limits(n, total):
    """Equal-tailed inversion for mean squared noiseless magnitude."""
    if n <= 0:
        raise ValueError("empty group")

    def endpoint(p):
        def excess(x):
            return ncx2.cdf(total / 3, 2 * n, n * x / 3) - p

        if excess(0) < 0:
            return 0.0 if p > 0.5 else -1.0
        hi = max(1.0, total / n)
        while excess(hi) > 0:
            hi *= 2
        return brentq(excess, 0, hi, xtol=1.0e-12)

    return endpoint(0.9995), endpoint(0.0005)


def intervals(mask):
    change = np.flatnonzero(np.diff(np.r_[False, mask, False].astype(int)))
    return [
        [int(a) / CELLS - 0.5, int(b) / CELLS - 0.5] for a, b in change.reshape(-1, 2)
    ]


def assess(n, total, moments, width):
    lo, hi = limits(n, total)
    poly = cheb.chebfit(2 * ROOTS, moments[:NODES] / n, NODES - 1)
    probes = moments[NODES:] / n
    if np.max(abs(cheb.chebval(2 * PROBE, poly) - probes)) > NUMERICAL:
        raise ArithmeticError("interpolation misses a direct check")
    x = (np.arange(CELLS) + 0.5) / CELLS - 0.5
    y = cheb.chebval(2 * x, poly)
    pad = 2 * width**2 * (LIPSCHITZ / 4) ** NODES / factorial(NODES) + NUMERICAL
    pad += LIPSCHITZ * width**2 / (2 * CELLS)
    ok = (y >= lo - pad) & (y <= hi + pad)
    details = dict(
        n=n,
        source_interval=[lo, hi],
        values=probes.tolist(),
        retained=intervals(ok),
        zero=bool(lo - NUMERICAL <= probes[2] <= hi + NUMERICAL),
        native=bool(lo - NUMERICAL <= probes[3] <= hi + NUMERICAL),
    )
    return ok, details


def measure_step(panel):
    points = np.r_[ROOTS, PROBE]
    stats = {w: [[0, 0.0, np.zeros(len(points))] for _ in range(2)] for w in (3, 2)}
    omitted = []
    comparisons = 0
    worst = 0.0
    for key, info, tape, _, _ in measure.matched(panel):
        if info["passes"] < 2:
            omitted.append(key)
            continue
        grid = reader.layout(info)
        opening = tape["lo"][0] - tape["hi"][0]
        u = reader.pulses(ports.H[grid.port], opening / np.sqrt(12))
        _, g = reader.loops_and_gradient(grid, u)
        check = direct(info, grid.port, opening)
        for column, (w, block) in enumerate(((3, slice(3)), (2, slice(3, 5)))):
            v, f = u[:, block, block], g[:, block, block]
            positive = group_by_slope(grid, v, f)
            prediction = curve(grid, v, f, points)
            err = abs(check[:, :, column] - prediction[NODES:]).max()
            if not np.isfinite(err) or err > NUMERICAL:
                raise ArithmeticError("different field predictions")
            worst = max(worst, float(err))
            square = (tape["rate"][1, :, 2 * column : 2 * column + 2] ** 2).sum(axis=1)
            for record, sel in zip(stats[w], (~positive, positive), strict=True):
                record[0] += int(sel.sum())
                record[1] += float(square[sel].sum())
                record[2] += prediction[:, sel].sum(axis=1)
        comparisons += 1
    common = np.ones(CELLS, dtype=bool)
    result = dict(used=comparisons, omitted=omitted, worst=worst)
    for w in stats:
        mask = np.ones(CELLS, dtype=bool)
        detail = {}
        for name, record in zip(("falling", "rising"), stats[w], strict=True):
            group, detail[name] = assess(*record, w)
            mask &= group
        result[str(w)] = dict(groups=detail, retained=intervals(mask))
        common &= mask
    result["common"] = intervals(common)
    return result
