"""Local flow inferred from paired records. No simulation state in this reader."""

import json
from math import log

import numpy as np

from ..reader import field, ports
from . import cross
from .matched import differences, groups, norm

H = field.H


def inner(e, g):
    return (e.conj() * g).real.sum(axis=(1, 2)) / 5


def components(mesh, link, velocity):
    """dV_a/dt split among the moving edges of each loop, from the product rule."""
    term = np.zeros((mesh.corners, len(mesh.pair)))
    derivative = link @ velocity
    for corners, ids, reverse in mesh.rings:
        seq = link[ids]
        dv = derivative[ids]
        for a in (seq, dv):
            a[reverse] = field.adjoint(a[reverse])
        prefix = [np.eye(5)]
        m = ids.shape[1]
        for i in range(m):
            prefix.append(seq[:, i] @ prefix[i])
        suffix = np.eye(5)
        for i in reversed(range(m)):
            product = suffix @ dv[:, i] @ prefix[i]
            term[corners, ids[:, i]] = (
                -6 * product.trace(axis1=1, axis2=2).real / (5 * m)
            )
            suffix = suffix @ seq[:, i]
    return term


def integrate(mesh, link, velocity, order):
    """Independent interior evaluations of the derivative. No endpoint subtraction."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    total = np.zeros(mesh.corners)
    for x, w in zip(nodes, weights, strict=True):
        during = link @ field.drift((1 + x) * velocity / 2)
        total += H * w * components(mesh, during, velocity).sum(1) / 2
    return total


def solve(mesh, packet):
    link = field.pulses(ports.H[mesh.port], cross.standard(packet))
    e = np.zeros_like(link)
    for g in packet["gain"][:2]:
        _, b = field.loops_and_gradient(mesh, link)
        e += g[:, None, None] * field.Y - H * b
        link = link @ field.drift(e)
    _, b = field.loops_and_gradient(mesh, link)
    j = packet["gain"][2, :, None, None] * field.Y
    after = e + j - H * b
    later = link @ field.drift(after)
    _, next_b = field.loops_and_gradient(mesh, later)
    k = (inner(after, after) - inner(e, e)) / 2
    q = -H * (inner(after, next_b) - inner(e, b)) / 2
    w = inner((e + after) / 2, j)
    flux = H * (components(mesh, link, after) + components(mesh, later, after)) / 2
    low = integrate(mesh, link, after, 8)
    high = integrate(mesh, link, after, 12)
    return dict(
        edge=norm(k + q - w + flux.sum(0)),
        quadrature=norm(high - low),
        change=high,
        flux=flux.sum(1),
        remainder=high - flux.sum(1),
        kinetic=k.sum(),
        correction=q.sum(),
        work=w.sum(),
    )


def measured(r, weight):
    opening = (r["lo"] + r["hi"]) / 2
    gain = r["gain"][2].astype(float)
    v = r["rate"][3] - r["rate"][2]
    return dict(
        loop=-(v[:, 0] + v[:, 2]) * weight / 5,
        electric=((r["close"][2] ** 2 - opening[2] ** 2) / 12).sum(),
        via_open=((opening[3] ** 2 - opening[2] ** 2) / 12).sum(),
        work_closing=gain @ (opening[2] + r["close"][2]) / 12,
        work_opening=gain @ (opening[2] + opening[3]) / 12,
    )


def collect(mesh, weight, panel):
    readings = []
    for record in panel:
        readings.append(dict(**solve(mesh, record), **measured(record, weight)))
    return {name: np.stack([p[name] for p in readings]) for name in readings[0]}


def pair(rows, cuts):
    def diff(k):
        return differences(rows[k], cuts)

    w = diff("work")
    electric = diff("kinetic")
    slope = -w[0] - w[1] / 2
    return dict(
        max_edge_error=float(max(rows["edge"])),
        order_error=float(max(rows["quadrature"])),
        max_ring_error=norm(diff("loop") - diff("change")),
        max_electric_error=max(
            norm(electric - diff(k)) for k in ("electric", "via_open")
        ),
        work_model=w.tolist(),
        work_closing=diff("work_closing").tolist(),
        work_opening=diff("work_opening").tolist(),
        corrected=(electric + diff("correction") + diff("loop").sum(1)).tolist(),
        remainder=diff("remainder").sum(1).tolist(),
        entropy_per_work=-log(2) / slope,
    )


def mixed(rows, reference):
    def cut(k):
        x = rows[k] - reference[k]
        return x[1] - x[3]

    loop = cut("loop")
    q = cut("correction")
    h = cut("electric") + q + loop.sum()
    residual = cut("remainder")
    return dict(
        measured_wilson=loop.sum(),
        measured_electric=cut("electric"),
        inferred_correction=q,
        corrected=h,
        work=cut("work"),
        measured_work=cut("work_closing"),
        flux=cut("flux").sum(),
        predicted_error=residual.sum(),
        error_on_151=residual[151],
        error_outside_151=norm(np.delete(residual, 151)),
        max_ring_residual=norm(loop - cut("flux") - residual),
        balance_residual=abs(h - residual.sum() - cut("work")),
    )


def report():
    raw = list(cross.run.read())
    mesh, _, c, _, _ = cross.geometry(json.loads(raw[0]["header"].item()))
    weight = 6 / abs(c).sum(1)
    cuts = groups(np.array([r["word"][2, 105, -1] for r in raw[:8]]))
    ref = collect(mesh, weight, raw[:8])
    output = [dict(d=0, balanced=pair(ref, cuts))]
    for i, row in enumerate(cross.report()["rows"], 1):
        if row["eligible"]:
            vals = collect(mesh, weight, raw[8 * i : 8 * (i + 1)])
            output.append(
                dict(d=row["d"], balanced=pair(vals, cuts), mixed=mixed(vals, ref))
            )
    return output


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
