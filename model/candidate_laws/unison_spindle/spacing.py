"""Infer a conditional optical length from the second set of delivered loop reports."""
import json
from math import log, pi, sqrt

import numpy as np

from ..chime import ports, sphere
from ..unison.round_screen import geometry
from ..unison_dwell.read import receive
from ..unison_loom import reader
from .clock import HERE

REFERENCE = 1/9
LIMIT = 2/3
COUNT = 864
PHASES = 1536
MARGIN = 1.e-5


def patch(info, mesh):
    """Check exactly which home pairs lie in a single original flat triangle."""
    f = np.asarray(info['faces'])
    sides = np.unique(np.sort(np.vstack([f[:, [i, i-1]] for i in range(3)]), axis=1), axis=0)
    n = 2**info['level']
    labels, _ = geometry._labels(f, sides, n)
    centres = labels[f].sum(1)
    support = centres > 0
    parents, parent, counts = np.unique(support, axis=0, return_inverse=True, return_counts=True)
    parent = parent.ravel()
    i, j = mesh.pair.T
    same = parent[i] == parent[j]
    links = np.bincount(parent[i[same]])
    if (len(parents) != 20 or np.any(counts != n*n)
            or np.any(links != 3*n*(n-1)//2)):
        raise ValueError('wrong parent faces')
    for a, b in mesh.pair:
        if (b not in info['neighbors'][a] or a not in info['neighbors'][b]
                or len(set(f[a]) & set(f[b])) != 2):
            raise ValueError('unmatched comparison')
    # Centre differences in integer barycentric coordinates on each flat patch.
    choices = [[] for _ in centres]
    for a, b in mesh.pair[same]:
        v = centres[b]-centres[a]
        for home, vector in ((a, v), (b, -v)):
            if vector @ vector != 6 or any(vector @ w != -3 for w in choices[home]):
                raise ValueError('wrong edge or angle')
            choices[home].append(vector)
    return dict(homes=mesh.n, parent_faces=len(parents), per_patch=int(counts[0]),
                internal_pairs=int(links[0]), example=mesh.pair[same][0].tolist(),
                contact_min_product=2*int(links[0])**2/(3*int(counts[0])**2))


def settings(key):
    info, tape, signs, pair = receive(HERE/'records'/key)
    if pair != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('unmatched packet')
    mesh = reader.layout(info)
    words = sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    first = words[mesh.pair[:, 0], 0, mesh.slot[:, 0]]
    gains = first//3 % 3-first//27
    z = (tape['lo'][0]-tape['hi'][0])/sqrt(12)
    u = reader.pulses(ports.H[mesh.port], z)
    _, force = reader.loops_and_gradient(mesh, u)
    winding = np.zeros(mesh.corners, dtype=int)
    for where, ids, rev in mesh.rings:
        winding[where] = (gains[ids]*np.where(rev, -1, 1)).sum(1)
    return patch(info, mesh), mesh, u, force, winding, tape['rate'][1]


def trace_family(mesh, u, force, grid, block):
    """Ordered traces as a function of kick times drift, before the central current."""
    eigen, basis = np.linalg.eigh(1j*force[:, block, block])
    first = u[:, block, block] @ basis
    adjoint = reader.adjoint(basis)
    speeds = abs(eigen).max(axis=1)
    radius = np.empty(mesh.corners)
    out = np.empty((len(grid), mesh.corners), complex)
    for a in range(0, len(grid), 24):
        rows = slice(a, a+24)
        phase = np.exp(1j*grid[rows, None, None]*eigen)
        links = (first*phase[:, :, None, :]) @ adjoint
        for where, ids, rev in mesh.rings:
            radius[where] = speeds[ids].sum(1)
            v = links[:, ids]
            v[:, rev] = reader.adjoint(v[:, rev])
            prod = v[:, :, 0]
            for j in range(1, ids.shape[1]):
                prod = v[:, :, j] @ prod
            out[rows, where] = prod.trace(axis1=-1, axis2=-2)
    return out, radius


def curves(mesh, u, force, winding, readings, grid):
    for size, block, units, col in ((3, slice(3), 2, 0), (2, slice(3, 5), -3, 2)):
        y = readings[:, col]+1j*readings[:, col+1]
        trace, speed = trace_family(mesh, u, force, grid, block)
        yield size, units*winding, y, trace, speed


def likelihood(blocks, keep, phases=PHASES):
    """Return best log score at each product and two global curvature bounds."""
    n = len(blocks[0][3])
    poly = np.zeros((n, phases), complex)
    cp = ca = 0.
    for size, harmonic, y, trace, speed in blocks:
        if 2*max(abs(harmonic)) >= phases:
            raise ValueError('phase grid too short')
        poly[:, 0] -= .5*(abs(trace[:, keep])**2).sum(axis=1)/3
        for m in np.unique(harmonic[keep]):
            active = keep & (harmonic == m)
            poly[:, m] += np.einsum('ij,j->i', trace[:, active], y[active].conj())/3
        cp += (((size*abs(y)+2*size**2)*speed**2)[keep]).sum()/3
        ca += ((size*abs(y)*harmonic**2)[keep]).sum()/3
    values = np.fft.ifft(poly, axis=1, norm='forward').real
    return values.max(1), values.argmax(1), float(cp), float(ca)


def loss(blocks, keep, row, angle):
    return float(sum(((abs(trace[row]*np.exp(1j*m*angle)-y)**2)[keep]).sum()/3
                     for _, m, y, trace, _ in blocks))


def profile(blocks, keep, grid, phases=PHASES):
    # Common settings in the reference. Only the alternative is optimized.
    ref = int(np.argmin(abs(grid-REFERENCE)))
    test = int(np.argmin(abs(grid-2/9)))
    twin = int(np.argmin(abs(grid-1/6)))
    if abs(grid[ref]-REFERENCE)+abs(grid[test]-2/9)+abs(grid[twin]-1/6) > 1.e-12:
        raise ValueError('missing reference or causal threshold')
    chi = loss(blocks, keep, ref, 1/18)
    nominal = .5*(sum((abs(y[keep])**2).sum() for _, _, y, _, _ in blocks)/3-chi)
    values, angle, cp, ca = likelihood(blocks, keep, phases)
    err = (cp*(grid[1]-grid[0])**2+ca*(2*pi/phases)**2)/8+MARGIN
    best = int(np.argmax(values))
    if abs(values[best]-nominal-.5*(chi-loss(blocks, keep, best, angle[best]*2*pi/phases))) > MARGIN:
        raise ArithmeticError('Fourier likelihood mismatch')
    # For any cell, the bilinear interpolant cannot exceed its highest corner.
    alive = nominal-np.maximum(values[:-1], values[1:])-err <= log(20)
    if not alive[ref-1:ref+1].any():
        raise ArithmeticError('lost reference')
    ids = np.flatnonzero(alive)
    lo, hi = float(grid[ids[0]]), float(grid[ids[-1]+1])
    return dict(corners=int(keep.sum()), reference_chi2=chi, best_p=float(grid[best]),
                best_angle=float(angle[best]*2*pi/phases), max_gain=float(values[best]-nominal),
                interval=[lo, hi], minimum_spacing=sqrt(2/(9*hi)),
                at_or_above_twin=float(nominal-values[twin:].max()-err),
                at_zero=float(nominal-values[0]-err),
                at_or_above_contact=float(nominal-values[test:].max()-err), allowance=float(err))


def result(key):
    area, mesh, u, force, winding, readings = settings(key)
    grid = np.linspace(0., LIMIT, COUNT+1)
    blocks = list(curves(mesh, u, force, winding, readings, grid))
    return dict(layout=area, all=profile(blocks, np.ones(mesh.corners, bool), grid),
                no_current_phase=profile(blocks, winding == 0, grid))


if __name__ == '__main__':
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    out = {}
    for name in manifest:
        out[name] = result(name)
        print(name, out[name]['all'], out[name]['no_current_phase']['at_or_above_contact'], flush=True)
    (HERE/'spacing.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
