"""Ball checks for the three possible placements of Spindle's turn."""
import json

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np
from scipy.linalg import qr

from ..unison_loom import exchange_calibration as ec
from . import rank, split_clock as sc

LIMIT = 6


def witness(rows, terms):
    """Choose a square minor without looking at sign values."""
    out = {}
    for kind in (-1, 0, 1):
        ids = np.flatnonzero((rows["opening"] == kind) & (rows["write"] <= LIMIT))
        _, matrix = sc.harmonics(terms[ids])
        if len(matrix) < 42:
            raise ValueError("insufficient settings")
        _, _, order = qr(matrix.T, pivoting=True, mode="economic")
        out[kind] = ids[np.sort(order[:42])]
    return out


def row(angles, u, v, odd):
    """Construct the row without square roots of the preparation norm."""
    proj = acb(0, -1) if odd else acb(1)
    terms = [(angles[c]*v*angles[b]*u*angles[a])[0, 0]/2 for a,b,c in sc.BITS]
    terms.append(proj*(v*u)[3, 3]/2)
    labels = [tuple(map(int, x))+(0,) for x in sc.BITS]+[(0, 0, 0, 1)]
    weights = {}
    for j in range(len(terms)):
        for i in range(j):
            k = tuple(x-y for x, y in zip(labels[j], labels[i], strict=True))
            weights[k] = weights.get(k, acb(0))+2*terms[i].conjugate()*terms[j]
    return [x.real for x in weights.values()]+[x.imag for x in weights.values()]


def matrices(info, tape, rows, ids):
    """Accumulate each arm along each forward wave of disjoint comparisons."""
    mesh = sc.reader.layout(info)
    code = sc.clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    n = rank.direction(1, 1)
    low = acb_mat(5, 5)
    high = acb_mat(5, 5)
    for i in range(3):
        for j in range(3):
            low[i, j] = n[i]*n[j]
            high[i, j] = int(i == j)-n[i]*n[j]
    identity = acb_mat(np.eye(5, dtype=int).tolist())
    source = acb_mat(5, 5)
    for i in range(5):
        source[i, i] = acb(0, 1)/3 if i < 3 else -acb(0, 1)/2
    field = [acb_mat(5, 5) for _ in mesh.port]
    checked = {}
    last = max(rows["write"][ids])
    for t in range(last):
        pulses = [rank.gate(p, tape["lo"][t, i], tape["hi"][t, i])
                  for i,p in enumerate(mesh.port)]
        if not t:
            links = pulses.copy()
        operators = [[identity] for _ in range(mesh.n)]
        origin = list(range(mesh.n))
        c = code[mesh.pair[:, 0], t, mesh.slot[:, 0]]
        gain = c//3 % 3-c//27
        move = (gain != 0) & ((c//27+c//9%3) % 2 == 1)
        for group in mesh.visits:
            for e in group:
                i, j = mesh.pair[e]
                operators[i][-1] = pulses[e]*operators[i][-1]
                operators[j][-1] = ec.rank.adj(pulses[e])*operators[j][-1]
                if move[e]:
                    operators[i].append(links[e])
                    operators[j].append(ec.rank.adj(links[e]))
                    operators[i], operators[j] = operators[j], operators[i]
                    origin[i], origin[j] = origin[j], origin[i]
        for k in ids[rows["write"][ids] == t+1]:
            end = rows["end"][k]
            if origin[end] != rows["origin"][k]:
                raise ValueError("different source")
            u, v = operators[end]
            checked[k] = row([low, high], u, v, end%2)
        if t+1 < last:
            ec.advance(mesh, links, field, gain, identity, source)
    return checked


def certify(key):
    info, tape, signs = sc.cf.delivery(key)
    inputs = sc.factors(info, tape, signs)
    rows = inputs[0]
    terms = sc.spectrum(*inputs)
    chosen = witness(rows, terms)
    out = {}
    with ctx.workprec(256):
        checked = matrices(info, tape, rows, np.concatenate(list(chosen.values())))
        for mark, ids in chosen.items():
            matrix = arb_mat([checked[k] for k in ids])
            det = matrix.det()
            if not abs(det) > arb(10)**(-125):
                raise ArithmeticError((key, mark, det))
            _, fast = sc.harmonics(terms[ids])
            error = max(abs(matrix[i,j]-arb(float(fast[i,j]))) for i in range(42) for j in range(42))
            if not error < arb(10)**(-10):
                raise ArithmeticError("different response")
            out[str(mark)] = dict(addresses=rows["end"][ids].tolist(),
                                  writes=rows["write"][ids].tolist(),
                                  det=det.str(12), error=float(error.upper()))
    return out


if __name__ == "__main__":
    print(json.dumps({key:certify(key) for key in sc.cf.bookings() if key.startswith("L2")},
                     indent=2, allow_nan=False))
