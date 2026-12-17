"""What fraction of a signed preparation is required by the four observed frequencies?"""

import numpy as np
from scipy.linalg import schur
from scipy.optimize import linprog

from ....base import calendar
from . import audit
from . import charge as c
from . import inverse as inv
from . import records, spectrum as s


def partitions():
    """Ten normalized products of alternating triples up to a common sign."""
    adjacent, first = calendar.projection()
    vectors = [first]
    for v in vectors:
        for swap in adjacent:
            candidate = swap @ v
            if max(abs(x @ candidate) for x in vectors) < .99:
                vectors.append(candidate)
    assert len(vectors) == 10
    return np.array(vectors)


def deficit(v, choices):
    """Bound the probability outside every layout-dependent product subspace."""
    k = v.shape[1]
    z = v.reshape(84, 5, k)
    q, _ = np.linalg.qr(z)
    w = np.maximum(.5, np.sum(abs(choices @ q)**2, axis=2).max(axis=1))
    gram = z.conj().transpose(0, 2, 1) @ z
    # Certify each inequality directly. No accuracy assumption on small QR pivots.
    for direction in choices:
        component = direction @ z
        remainder = (w[:, None, None]*gram -
                     component.conj()[:, :, None]*component[:, None, :])
        assert np.linalg.eigvalsh(remainder).min() > -1e-12
    loss = np.einsum("i,ijk->jk", 1-w, gram)
    return np.linalg.eigvalsh(loss)[0]


def needed(row, lines):
    """A lower bound, even for an unknown positive density on the calibrated singlet."""
    values = np.asarray(row["reference"])[0]
    z = 55*(values/records.TRIALS-.5)
    amplitude = np.linalg.norm(z, axis=1)-inv.radius()
    off = []
    for (i, j), site, signal in zip(s.PAIRS, s.SEATS[row["offset"]], amplitude, strict=True):
        op = np.repeat(c.LOWER[:, site], 5)
        response = abs(np.vdot(lines.vectors[:, j], op*lines.vectors[:, i]))
        # The filter gain is at most one. Round the detector matrix element up.
        off.append(max(0., signal)/(response+1e-6))
    return 2*max(off[0]+off[3], off[1], off[2])


def resolve(u, lists):
    """Smallest singular values of all charge layout effects at a fixed age."""
    blocks = np.linalg.matrix_power(u, lists).reshape(84, 5, 84, 5)
    effects = np.einsum("xyij,xyik->ixjk", blocks.conj(), blocks).reshape(84, 84, 25)
    norms = np.linalg.svd(effects, compute_uv=False)
    return norms[:, -1]


def cut_floor(offset, left):
    """Three alternating positives on each side. The electric field at the cut stays."""
    basis = np.eye(84)[:, (~c.LOWER[:, :left]).sum(axis=1) == 3]
    b = np.kron(basis, calendar.projection()[1][:, None])
    u = b.astype(complex)
    d = np.zeros((b.shape[1], b.shape[1]), complex)
    for h, gate in c.layers(offset, cut=left-1):
        d += u.conj().T @ (h @ u)
        u = gate @ u
        assert np.linalg.norm(u-b @ (b.T @ u)) < 1e-12
    reduced = b.T @ u
    t, v = schur(reduced, output="complex")
    w = t.diagonal()
    assert np.linalg.norm(reduced @ v - v*w) < 1e-12
    gap = (abs(w[:, None]-w)+3*np.eye(len(w))).min()
    assert gap > .001 and np.linalg.norm(d, 2) < 25
    return float((v.conj()*(d @ v)).sum(axis=0).real.min())


def coloured_control(offset):
    """Block exchange at the first cut after three seats, leaving two positives there."""
    _, u, d = c.sweep(offset, cut=2)
    mask = np.repeat((~c.LOWER[:, :3]).sum(axis=1) == 2, 5)
    assert np.linalg.norm(u[mask][:, ~mask]) < 1e-12
    t, v = schur(u[np.ix_(mask, mask)], output="complex")
    work = d[np.ix_(mask, mask)]
    assert np.linalg.norm(work, 2) < 25
    prices = (v.conj()*(work @ v)).sum(axis=0).real
    i = prices.argmin()
    w = t[i, i]
    assert np.linalg.norm(u[np.ix_(mask, mask)] @ v-v*t.diagonal()) < 1e-12
    assert min(abs(np.delete(t.diagonal(), i)-w)) > .001
    return float(prices[i])


def design(layout_rates):
    """Choose one terminal score, common on the low four and smaller everywhere else."""
    sol = linprog(-np.eye(86)[-1],
                  A_ub=np.column_stack([layout_rates[4:], -np.ones(416), np.ones(416)]),
                  b_ub=np.zeros(416),
                  A_eq=np.column_stack([layout_rates[:4], -np.ones(4), np.zeros(4)]),
                  b_eq=np.zeros(4), bounds=[(-1, 1)]*84+[(None, None)]*2)
    if not sol.success:
        raise RuntimeError(sol.message)
    return np.rint(sol.x[:84]*100000).astype(int).tolist()


def score(offset, lines, weights):
    rates = (abs(lines.vectors.reshape(84, 5, -1))**2).sum(axis=1).T
    h = np.array(weights)/100000
    assert np.max(abs(h)) <= 1
    value = rates @ h
    target = round(float(np.mean(value[:4])), 5)
    assert abs(value[:4]-target).max() < 6e-6
    assert value[4:].max() < target-.25
    # Residual disks and unit vector error, including dephasing after twelve draws.
    worst = np.min(lines.gaps)-2*s.RESIDUAL
    assert 2*np.sqrt(2)*s.RESIDUAL/worst < 5e-6
    assert np.sqrt(420)*(2/(2**18*worst))**12 < 1e-8
    pop = rates[:, c.LAYOUTS.index(c.LAUNCH[offset])]/5
    return dict(target=target, mixture=round(float(value @ pop), 7),
                population=round(float(pop[:4].sum()), 7))


def result(row, weights):
    offset = row["offset"]
    prefixes, u, d = c.sweep(offset)
    lines = s.calibrate(u, d)
    s.isolate(offset, lines)
    choices = partitions()
    sharp, losses = [], []
    for p in prefixes:
        v = p @ lines.vectors[:, :4]
        losses.append([deficit(v[:, :k], choices) for k in (1, 2, 4)])
        sharp.append(np.linalg.svd(v.reshape(84, 5, 4), compute_uv=False).max()**2)
    three = resolve(u, 3)
    four = resolve(u, 4)
    return dict(**score(offset, lines, weights),
                minimum=round(float(needed(row, lines)), 7),
                layout_cap=round(float(max(sharp)), 7),
                deficits=np.round(np.array(losses).min(axis=0), 7).tolist(),
                halves=[round(cut_floor(offset, left), 7) for left in range(3, 7)],
                coloured=round(coloured_control(offset), 7),
                short=np.flatnonzero(three < 1e-8).tolist(),
                resolution=round(float(min(four)), 7))


if __name__ == "__main__":
    settings, answers = [], []
    for row in audit.read()["runs"]:
        _, u, d = c.sweep(row["offset"])
        v = s.calibrate(u, d).vectors
        setting = design((abs(v.reshape(84, 5, -1))**2).sum(axis=1).T)
        settings.append(setting)
        answers.append(result(row, setting))
    records.save("stability.json", dict(weights=settings, cases=answers))
