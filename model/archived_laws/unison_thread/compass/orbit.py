"""Test triplet advances under arbitrary setting-independent relative block phases."""

from math import log
import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy

from ...chime import ports, sphere
from ...unison_loom.connection import Mesh
from ...unison_spindle.law import RATIO
from ..passage import audit
from ..turnaround import forecast

RIVALS = ("stopped", "moving", "cost")
PAD = 1e-7


def tag(info, tape, rows):
    # Count all hands entering a pass on a discrepancy, not just tested releases.
    ends = Mesh(info).ends
    codes = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    uses = []
    for t, lab in enumerate(tape["lab"]):
        uses.append(audit._paths(ends, lab, codes[:, t].astype(int))[1])
    assigned = set()
    out = []
    for row in rows:
        marked = []
        for t, e, i, j, _, _, c, _ in row["events"]:
            a, b = c // 27, c // 9 % 3
            if abs(a - b) == 2:
                break
            if 1 < t and b == 1 and uses[t - 1][e] == 1:
                if a == 1 or (t, e) in assigned:
                    raise ValueError("invalid exposure")
                assigned.add((t, e))
                marked.append([t, e])
        if (
            not set(map(tuple, row["markers"])).issubset(map(tuple, marked))
            or not marked
        ):
            raise ValueError("lost marker")
        out.append(dict(row, reply=marked))
    return out


def orbit(row, seq, tape, q):
    """Each cyclic assignment in canonical order, with four triplet histories."""
    raw = np.array(
        [abs(tape["lo"][t - 1, e] - tape["hi"][t - 1, e]) for t, e in row["reply"]]
    ) / np.sqrt(12)
    n = len(raw)
    if len(np.unique(raw)) != n:
        raise ValueError("tied marker")
    first = int(np.argmin(raw))
    canonical = np.roll(raw, -first)
    # Start the first list at its smallest magnitude. Row k is its kth right shift.
    mag = canonical[np.subtract.outer(np.arange(n), np.arange(n)) % n]
    v = np.broadcast_to(forecast.field.RESET, (4, n, 5)).copy()
    axis = np.outer(ports.N[1], ports.N[1])
    t = marker = 0
    for kind, gate, param in seq:
        if kind == "free":
            t += 1
            step = np.array(
                [1.0, 0.0, float(t not in row["movement"]), 1.0 / (1.0 + 10 * q[t - 1])]
            )
            z = np.exp(-1j * np.pi / 6 * step)
            tri = v[:, :, :3]
            tri[:] = (tri @ axis) + (tri @ (np.eye(3) - axis)) * z[:, None, None]
            # Keep the doublet advance unchanged. A path-dependent extra phase
            # can absorb any alternative doublet advance fixed across the orbit.
            v[:, :, 3:] *= np.exp(-1j * np.pi / 6 * RATIO)
        elif kind == "reply":
            port, sign = param
            x = np.expm1(1j * sign * mag[marker])[:, None, None]
            u = np.eye(5) + x * ports.P[port] + x.conj() * ports.Q[port]
            np.testing.assert_allclose(u[first], gate, atol=1e-11, rtol=0)
            v = np.einsum("kij,bkj->bki", u, v)
            marker += 1
        else:
            v = v @ gate.T
    if t != row["t"] or marker != n:
        raise ValueError("wrong clock or pulse count")
    a, b = v[:, :, 0], (-1j if row["j"] % 2 else 1) * v[:, :, 3]
    middle = (abs(a) ** 2 + abs(b) ** 2) / 2
    fringe = a * b.conj()
    terms = np.stack([middle, fringe.real, -fringe.imag], axis=-1)
    return terms, first


def reference(table):
    return table[:, 0] + table[:, 1]


def proposal(p, table):
    """Approximate the least favourable phase mixture. Validity does not use optimality."""
    a, b = table[:, 0], table[:, 1:]

    def objective(h):
        y = a + b @ h
        z = np.clip(y, 1e-10, 1 - 1e-10)
        loss = -np.mean(xlogy(p, z) + xlogy(1 - p, 1 - z)) + 100 * np.sum((y - z) ** 2)
        grad = b.T @ ((z - p) / (z * (1 - z) * len(z)) + 200 * (y - z))
        return loss, grad

    result = minimize(
        objective,
        np.zeros(2),
        jac=True,
        method="SLSQP",
        constraints=[dict(type="ineq", fun=lambda u: 1 - u @ u, jac=lambda u: -2 * u)],
        options=dict(ftol=1e-12, maxiter=80),
    )
    h = result.x
    if not np.isfinite(h).all():
        raise ArithmeticError("invalid mixture")
    return h / max(1.0, np.linalg.norm(h))


def normalize(weights, table):
    # Columns of weights are (-,+). Bound the mean for all disk points at once.
    delta = weights[:, 1] - weights[:, 0]
    center = np.mean(weights[:, 0] + delta * table[:, 0])
    vector = (delta[:, None] * table[:, 1:]).mean(axis=0)
    return float(center + np.linalg.norm(vector) + PAD * (1 + abs(delta).mean()))


def factors(p, table):
    h = proposal(p, table)
    q = table[:, 0] + table[:, 1:] @ h
    probabilities = np.stack([1 - p, p], axis=1)
    denominator = np.stack([1 - q, q], axis=1)
    raw = np.maximum(probabilities - PAD, 1e-12) / np.maximum(denominator + PAD, PAD)
    upper = normalize(raw, table)
    answer = raw / upper
    expected = float((probabilities * np.log(answer)).sum() / len(p))
    if not np.isfinite(answer).all() or np.any(answer <= 0):
        raise ArithmeticError("invalid weights")
    return answer, expected, h, upper


def record(table, index):
    p = reference(table[0])
    if not np.all((p >= 0) & (p <= 1)):
        raise ValueError("invalid nominal forecast")
    report = {}
    for name, other in zip(RIVALS, table[1:], strict=True):
        factor, expected, h, upper = factors(p, other)
        fixed = reference(other)[index]
        report[name] = dict(
            weight=factor[index].tolist(),
            mean_log=expected,
            mixture=h.tolist(),
            norm=upper,
            fixed=float(fixed),
        )
    return dict(unit=float(p[index]), positions=len(p), index=index, rivals=report)


def realised(report, sign):
    return {
        r: log(item["weight"][int(sign == 1)]) for r, item in report["rivals"].items()
    }
