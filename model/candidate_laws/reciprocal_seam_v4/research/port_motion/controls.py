"""Distinguish spatial response, ordered signs, energy shifts and transfer to the far bank."""

import numpy as np

from ..charged_ring import frames
from ..open_guide.spin_plan import inputs
from ..pair_guide import exchange, plan, source
from ..source_motion import crossing
from . import ports, release


def direction():
    """An ordinary bearing fits the earlier two-copy rates, even on the opposite lift."""
    a, b, _ = inputs()
    w = crossing.group()
    x = crossing.projections()[0]
    spatial, local = [], []
    for j in w.vertices[:2]:
        spatial.append(frames.axis(w.charts[j][:3, :3]))
        local.append(frames.axis(frames.bloch(x.conj().T @ crossing.graph.generator(
            j, left=True) @ x)))
    n = frames.triad(*spatial) @ frames.triad(*local).T
    v = n @ np.array([np.vdot(a, op @ a).real for op in frames.PAULI])
    weight = np.array([(1+v @ r[:3, :3].real @ v)/2 for r in w.charts])
    pair = source.Pair()
    errors = []
    for load in plan.LOADS:
        _, y = pair.launch(load)
        for side in range(2):
            z = exchange.separate(pair.arms[side][1], (y.T if side else y)/np.linalg.norm(y))
            rho = z @ z.conj().T
            alternative = (1-weight*np.trace(rho @ rho).real)/2
            original = (1+(abs(b @ a.conj())**2*exchange.compare(z)).real)/2
            errors.extend(abs(original-alternative))
    return dict(count=len(errors), maximum=float(max(errors)))


def alternatives():
    """Keep the routed label. Change only the phase rule, then only the bridge sign."""
    rows = []
    for winding in (-3, -1, 0, 3):
        a = ports.links(winding)
        e, x = np.linalg.eigh(a)
        top = x[:, e > e[-1]-1e-8]
        p = top @ top.conj().T
        levels = np.linalg.eigvalsh(release.generator(0, links=a))
        low = levels[levels > 1e-8].min()
        rows.append(dict(winding=winding, price=float(low),
                         multiplicity=int(sum(abs(levels-low) < 1e-8)),
                         largest=top.shape[1], order=ports.orders(p, 0, np.eye(3))[0, 1].tolist(),
                         quadrature=ports.handed(p, 0)))
    blank, z = release.launch(source.Pair(), 0, 0)
    full = release.load_near(blank, z, release.channel(ports.prepare(0)[1]))
    far = []
    for reverse in (False, True):
        op = release.generator(0, reverse=reverse)
        raw = release.positions(op, 140, blank, full)
        far.append(float(2*(raw[1, 2]-raw[0, 2]).sum()))
    return dict(rows=rows, bridge=far)
