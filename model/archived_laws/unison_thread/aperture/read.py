"""Measure the charge-even cost on the rings touching recorded hand paths."""

import json
from pathlib import Path

import numpy as np
from scipy import linalg, optimize, stats

from ...chime import ports
from ...unison_loom import connection
from ..passage import phase, read as passage, settle
from . import archive

HERE = Path(__file__).parent
TAIL = float(stats.norm.sf(5))


def aperture(info, rows):
    """Union at each opening of corners of all homes visited through release."""
    faces = np.asarray(info["faces"])
    out = np.zeros((info["passes"], faces.max() + 1), bool)
    for row in rows:
        final = row["t"]
        if not 1 <= final <= len(out) or len(row["closes"]) != final + 1:
            raise ValueError("incomplete path")
        for t, _, home, *_ in row["events"]:
            if not 1 <= t <= final:
                raise ValueError("event outside path")
            out[t - 1, faces[home]] = True
        for t, home in enumerate(row["closes"][1:]):
            out[t, faces[home]] = True
    return out


def rings(info):
    """One circulation column per corner, with the native link orientation."""
    mesh = connection.Mesh(info)
    signs = np.zeros((len(mesh.ends), mesh.size))
    for corner, edges, reverse in mesh.rings:
        signs[edges, corner[:, None]] = np.where(reverse, -1.0, 1.0)
    div = np.zeros((len(info["faces"]), mesh.size))
    np.add.at(div, mesh.ends[:, 0], signs)
    np.add.at(div, mesh.ends[:, 1], -signs)
    if np.any(div) or np.any(abs(signs).sum(axis=1) != 2):
        raise ValueError("noncirculating ring")
    return signs


def components(c, enabled, meters):
    """Project selected rings. A complete set has a single redundant column."""
    if not np.any(enabled):
        return 0, 0.0, 0.0
    mask = enabled.copy()
    if mask.all():
        mask[-1] = False
    cols = c[:, mask]
    rows = np.any(cols != 0, axis=1)
    block = cols[rows]
    y = meters[rows]
    observations = block.T @ y
    root = linalg.cholesky(block.T @ block, lower=True)
    whitened = linalg.solve_triangular(root, observations, lower=True)
    square = float(whitened @ whitened)
    # Independent orthonormalization of seam directions, ignoring ring sizes.
    q, r = linalg.qr(block, mode="economic")
    if np.min(abs(np.diag(r))) < 1.0e-10:
        raise ValueError("unexpected dependence")
    direct = q.T @ y
    return len(observations), square, abs(float(direct @ direct) - square)


def opening(info, tape):
    """Reference for both real traces at the first opening from its contrasts."""
    from ...unison_weave.law import setup

    axes = setup(info)[-1]
    z = np.sqrt(connection.S) * (tape["lo"][0] - tape["hi"][0]) / 2
    c = np.expm1(1j * z)[:, None, None]
    links = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
    return connection.channels(connection.Mesh(info).loops(links))[:, [0, 2]]


def potential(real, weights, mask):
    w = np.broadcast_to(weights, mask.shape)[mask]
    loss = 1.0 - real[mask].sum(axis=-1) / 5
    return [int(len(w)), float(w.sum()), float(6 * (w @ w) / 25), float(w @ loss)]


def sample(info, tape, real):
    from ..passage import meter_check

    rows = passage.select(info, tape["lab"])
    chosen = aperture(info, rows)[1:]
    union = chosen.any(axis=0)
    c = rings(info)
    weights = 6 / abs(c).sum(axis=0)
    y = (tape["lo"] + tape["hi"]) / 2
    n, blank, error = components(c, union, y[0])
    residual = real[0, union] - opening(info, tape)[union]
    pieces = [components(c, stamp, yy) for stamp, yy in zip(chosen, y[1:], strict=True)]
    rank = int(sum(a for a, _, _ in pieces))
    local = float(sum(b for _, b, _ in pieces))
    error = max(error, max(gap for _, _, gap in pieces))
    # Use a second basis for the total. Subtracting the local projection
    # leaves the orthogonal complement within circulation.
    _, modes = meter_check._modes(tuple(map(tuple, info["faces"])))
    power = float(np.sum(y[1:] ** 2))
    transverse = power - float(np.sum((y[1:] @ modes) ** 2))
    df = (c.shape[1] - 1) * len(chosen)
    if not rank <= df or transverse < local - 1.0e-7 or error > 1.0e-7:
        raise ArithmeticError("inconsistent aperture")
    return dict(
        paths=len(rows),
        check=error,
        electric=dict(
            marked=[rank, local],
            rest=[df - rank, transverse - local],
            transverse=[df, transverse],
            all_seams=[int(y[1:].size), power],
        ),
        loops=dict(
            marked=potential(real[1:], weights, chosen),
            rest=potential(real[1:], weights, ~chosen),
        ),
        blank=dict(
            electric=[n, blank],
            loops=[int(residual.size), float(np.sum(residual**2))],
        ),
    )


def _limits(df, value):
    """Confidence set for noncentrality. Tail at zero is the central law."""

    def solve(cdf):
        def tail(lam):
            if lam == 0:
                return (stats.chi2.cdf if cdf else stats.chi2.sf)(value, df)
            return (stats.ncx2.cdf if cdf else stats.ncx2.sf)(value, df, lam)

        if cdf and tail(0) <= TAIL:
            return None
        if not cdf and tail(0) >= TAIL:
            return 0.0
        end = float(2 * (value + df) + 100)
        return optimize.brentq(lambda lam: tail(lam) - TAIL, 0.0, end)

    upper = solve(True)
    if upper is None:
        raise ArithmeticError("empty noncentral interval")
    return solve(False), upper


def kinetic(df, square):
    n = int(df)
    q = square / 3
    lo, hi = _limits(n, q)
    return dict(
        rank=n,
        chi2=float(q),
        cost=float((q - df) / 4),
        interval=[lo / 4, hi / 4],
        per_direction=[lo / (4 * n), hi / (4 * n)],
        above_zero=bool(lo > 0),
    )


def loop_cost(count, weight, variance, value):
    se = float(np.sqrt(variance))
    return dict(
        corners=int(count),
        weight=float(weight),
        cost=float(value),
        se=se,
        interval=[float(value - 5 * se), float(value + 5 * se)],
        above_zero=bool(value > 5 * se),
        average=float(value / weight),
        average_se=float(se / weight),
    )


def blank_test(df, square):
    q = square / 3
    p = 2 * min(stats.chi2.cdf(q, df), stats.chi2.sf(q, df))
    return dict(rank=int(df), chi2=float(q), two_sided=float(p), flag=bool(p < 0.005))


def summarize(group):
    def combine(name, fn):
        return {
            k: fn(*np.sum([r[name][k] for r in group], axis=0)) for k in group[0][name]
        }

    electric = combine("electric", kinetic)
    loops = combine("loops", loop_cost)
    blank = combine("blank", blank_test)
    a, b = loops["marked"], loops["rest"]
    change = a["average"] - b["average"]
    se = float(np.hypot(a["average_se"], b["average_se"]))
    return dict(
        paths=sum(r["paths"] for r in group),
        max_projection_error=max(r["check"] for r in group),
        electric=electric,
        loops=loops,
        blank=blank,
        comparison=dict(
            electric_larger=electric["marked"]["per_direction"][0]
            > electric["rest"]["per_direction"][1],
            electric_smaller=electric["marked"]["per_direction"][1]
            < electric["rest"]["per_direction"][0],
            loop_difference=change,
            loop_se=se,
            loop_z=change / se,
        ),
    )


def report():
    data = {k: sample(*archive.receive(k)) for k in settle.cases(phase.ROOT, True)}
    return dict(
        manifest=archive.PIN,
        plan=archive.PLAN,
        extras=settle.digest(archive.ROOT / "hashes.json"),
        panels={
            level: summarize([row for k, row in data.items() if k.startswith(level)])
            for level in ("L3", "L2")
        },
        starts={k: summarize([row]) for k, row in data.items()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
