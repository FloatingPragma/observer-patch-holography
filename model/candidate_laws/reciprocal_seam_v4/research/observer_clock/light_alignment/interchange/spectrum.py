"""Work for the stationary two-charge experiment with the same live fork."""

from dataclasses import replace
import json

import numpy as np
from scipy.sparse.linalg import eigsh

from ..joint_price import bath, supplier
from ..lift import paths
from . import release


def second(booking, negative, gap=.024):
    """Exclude the ground vector of a cheaper six-site operator times its vacuum."""
    if not 0 < gap < min(booking.theta):
        raise ValueError("An oscillator is below the comparison gap")
    adjacency = np.roll(np.eye(6), 1, axis=1)
    if negative:
        adjacency[5, 0] = -1
    penalty = (gap/(1-gap/booking.theta)) @ booking.shift**2
    op = np.diag(booking.static-penalty)+bath.G*(2*np.eye(6)-adjacency-adjacency.T)
    vals = np.linalg.eigvalsh(op)
    return float(min(vals[1], vals[0]+gap))


def directions(booking):
    force = bath.cost(booking)[1] @ (2*booking.positions[:, :2]-1)
    # Include the static displacements and responses on both sides of the
    # position splitting. All omitted directions enter the final residual.
    span = [force]+[force/(booking.theta[:, None]+a) for a in (0., .04, 1.)]
    frame, r = np.linalg.qr(np.column_stack(span))
    if min(abs(r.diagonal())) < 1e-12:
        raise ValueError("Check the number of transverse directions")
    return frame


def floor_weight(alpha, trial, frame, operators, cap, angle):
    """Bound the success rate for the actual held HB launch in the moving chart."""
    creation = sum(a*op.T for a, op in zip(frame.T @ alpha, operators, strict=True))
    part = np.zeros_like(trial)
    part[0] = np.exp(-.5*(alpha @ alpha))
    overlap = trial @ part
    for i in range(1, cap+1):
        part = (creation @ part)/i
        overlap += trial @ part
    return float(max(0., abs(overlap)-np.sqrt(2)*angle)**2)


def line(booking, negative, cap=4):
    centred = replace(booking, shift=booking.shift-booking.shift.mean(axis=1, keepdims=True))
    frame = directions(centred)
    solver = release.contact(centred, frame, cap, negative)
    h = solver.matrix
    _, vec = eigsh(h, k=1, which="SA", v0=np.ones(h.shape[0]), tol=1e-13)
    y = vec[:, 0]/np.linalg.norm(vec[:, 0])
    energy = float(y @ (h @ y))
    state = y.reshape(6, -1)
    residual = float(np.hypot(np.linalg.norm(h @ y-energy*y), solver.leak(state)))
    bound = second(centred, negative)
    if energy >= bound:
        raise ValueError("The second line is unresolved")
    angle = residual/(bound-energy)
    loss = residual*angle
    weight = floor_weight(-centred.shift[:, 0], state[0], frame, solver.ops, cap, angle)
    base = booking.static[0]
    scan = supplier.scan(energy-loss-base, energy-base, bound-base, weight)
    return dict(interval=[energy-loss, energy], second=bound, residual=residual,
                angle=angle, debit=scan)


def report(book):
    results = []
    for side, (b, receipt) in enumerate(release.setups(book)):
        neg = line(b, True)
        pos = line(b, False)
        gap = np.array(neg["debit"]["price"])-np.array(pos["debit"]["price"])[::-1]
        results.append(dict(root=book.tips[side][0], held=receipt, negative=neg, positive=pos,
                            difference=gap.tolist()))
    return dict(manifest_sha256=bath.source.waves.step.PIN, banks=results)


if __name__ == "__main__":
    graph, _ = paths.prepare()
    print(json.dumps(report(graph), indent=2, allow_nan=False))
