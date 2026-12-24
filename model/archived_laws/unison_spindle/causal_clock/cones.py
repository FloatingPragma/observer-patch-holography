"""Test clocks by causal scheduling, with an arbitrary time offset per home."""

from fractions import Fraction
import json

import numpy as np

from ...chime import ports
from ...unison_loom import balance, connection as cn, reader
from .. import overlap_clock
from . import records as rec

HERE = rec.HERE


def paths(mesh):
    """All within-write precedence paths, as allowed by the two local slots."""
    reach = np.eye(mesh.n, dtype=bool)
    for group in mesh.visits:
        i, j = mesh.pair[group].T
        reach[i] = reach[j] = reach[i] | reach[j]
    return np.nonzero(reach.T)


def points(increment):
    return np.vstack((np.zeros(increment.shape[1]), np.cumsum(increment, axis=0)))


def tight(source, target, power):
    clock = points(power)
    weights = clock[:-1, source] - clock[1:, target]
    return weights.max(0), weights.argmax(0)


def certificate(n, source, target, w):
    """Maximum average over cycles. Return a matching walk and vertex potential."""
    dp = np.zeros((n + 1, n))
    for t in range(n):
        dp[t + 1].fill(-np.inf)
        np.maximum.at(dp[t + 1], target, dp[t, source] + w)
    rate = np.min((dp[-1] - dp[:-1]) / np.arange(n, 0, -1)[:, None], axis=0).max()
    off = (dp[:-1] - np.arange(n)[:, None] * rate).max(0)
    slack = off[target] - off[source] + rate - w
    if slack.min() < -1.0e-8:
        raise ArithmeticError("failed upper certificate")
    # A tight cycle supplies the matching lower certificate.
    near = np.flatnonzero(slack < 1.0e-8)
    adj = [[] for _ in range(n)]
    for edge in near:
        adj[source[edge]].append(int(edge))
    visited = set()
    active = {}

    def find(v, trail):
        if v in active:
            return trail[active[v] :]
        if v in visited:
            return None
        active[v] = len(trail)
        for e in adj[v]:
            cycle = find(target[e], trail + [e])
            if cycle:
                return cycle
        visited.add(v)
        del active[v]
        return None

    for i in range(n):
        cycle = find(i, [])
        if cycle:
            if abs(w[cycle].mean() - rate) > 1.0e-8:
                raise ArithmeticError("failed lower certificate")
            return float(rate), off, cycle
    raise ArithmeticError("no cycle")


def schedule(mesh, periods, offset, step):
    """Direct forward construction: each contact occupies a positive time step."""
    t = points(periods) + offset
    cursor = t[:-1].copy()
    for group in mesh.visits:
        i, j = mesh.pair[group].T
        start = np.maximum(cursor[:, i], cursor[:, j])
        cursor[:, i] = cursor[:, j] = start + step
    return float((t[1:] - cursor).min())


def test_clock(mesh, source, target, power, exact=False):
    """Period = 1 + b power. b=1 for the already exponentiated period excess."""
    w, when = tight(source, target, power)
    r, off, cycle = certificate(mesh.n, source, target, w)
    if r <= 0:
        limit = None
        factor = 1.0
    else:
        limit = 1 / r
        factor = 0.99 * limit

    def check(gain):
        margin = 1 - gain * r
        if margin <= 1.0e-8:
            return None
        step = margin / (2 * len(mesh.visits))
        spare = schedule(mesh, 1 + gain * power, gain * off, step)
        if spare < margin / 2 - 1.0e-7:
            raise ArithmeticError("bad forward schedule")
        return dict(factor=gain, duration=step, slack=spare)

    ratio = None
    if exact:
        # Integer witness and potential. No floating point rounding in this decision.
        weight = int(w[cycle].sum())
        count = len(cycle)
        z = np.rint(count * off).astype(np.int64)
        if np.any(
            z[target] - z[source] + weight < count * w.astype(np.int64)
        ) or not np.array_equal(w, w.astype(int)):
            raise ArithmeticError("integer check")
        ratio = str(Fraction(count, weight)) if weight > 0 else None
    return dict(
        mean=r,
        limit=limit,
        rational=ratio,
        cycle=[
            [int(source[e]), int(target[e]), int(when[e]) + 1, float(w[e])]
            for e in cycle
        ],
        offset=off.round(10).tolist(),
        unit=check(1.0),
        below=check(factor),
    )


def imposed(info, mesh, first, J):
    """Full nonlinear calibrated mean from public first settings and the signed ledger."""
    conn = cn.Mesh(info)
    if not np.array_equal(conn.ends, mesh.pair):
        raise ValueError("wrong incidence")
    theta = np.sqrt(cn.S) * first / 2
    a = np.expm1(1j * theta)[:, None, None]
    u = np.eye(5) + a * ports.P[mesh.port] + a.conj() * ports.Q[mesh.port]
    e = np.zeros_like(u)
    impulses = []
    for gain in J:
        before = cn.central(e)
        u, e = conn.step(u, e, gain)
        impulses.append(cn.central(e) - before)
    return np.array(impulses)


def survey(info, tape):
    mesh = reader.layout(info)
    i, j = paths(mesh)
    words = rec.words(info, mesh)
    J = words[:, :, 2] - words[:, :, 0]
    settings = tape["lo"] - tape["hi"]
    impulse = imposed(info, mesh, settings[0], J)
    home_edges = abs(balance.design(info)[0]).T
    charge = J**2 @ home_edges
    power = impulse**2 @ home_edges
    short = overlap_clock.prepare(info, settings[: min(info["passes"], 52)])[-1]
    error = float(abs(short - power[: len(short)]).max())
    if error > 1.0e-4:
        raise ArithmeticError("early replay disagreement")
    report = dict(depth=len(mesh.visits), arcs=len(i), early_error=error)
    for label, p in [
        ("transfer", charge),
        ("electric", power),
        ("endpoint", np.expm1(power / 48)),
        ("endpoint10", np.expm1(10 * power / 48)),
    ]:
        report[label] = test_clock(mesh, i, j, p, label == "transfer")
    # A uniform period still has to admit positive contact durations.
    report["uniform"] = schedule(
        mesh, np.ones_like(charge), np.zeros(mesh.n), 0.5 / len(mesh.visits)
    )
    return report


def report():
    out = {}
    for k, info, tape, h, diff in rec.receipts():
        row = out[k] = survey(info, tape)
        print(
            k,
            row["transfer"]["rational"],
            *[round(row[c]["mean"], 4) for c in ("electric", "endpoint", "endpoint10")],
            row["early_error"],
            flush=True,
        )
    return dict(manifests=rec.PINS, results=out)


if __name__ == "__main__":
    (HERE / "cones.json").write_text(
        json.dumps(report(), allow_nan=False, separators=(",", ":")) + "\n"
    )
