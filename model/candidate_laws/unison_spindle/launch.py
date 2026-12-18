"""Two launches with one signed survey coordinate, on the same transaction history."""
from itertools import product
import json

import numpy as np
from scipy.special import logsumexp, softmax

from ..chime import ports, sphere
from ..unison_loom import axes, reader, ruler
from . import spacing
from .clock import HERE


def roots(order, x):
    """Inverse of the first three turns on a fixed regular chart, both sheets."""
    if tuple(sorted(order)) != axes.PORTS:
        raise ValueError("wrong port triple")
    a, b, c = ports.M[list(order)]
    target = axes.unitary(x)
    u = axes.rotate(target, a)
    delta = np.arctan2(c @ np.cross(b, a), c @ a - 1/5)
    cos = (c @ u - 1/5) / (4/5)
    if not -1+1.e-12 < cos < 1-1.e-12:
        raise ValueError("singular or unsupported coordinate")
    out = []
    for beta in delta + np.array([-1., 1.])*np.arccos(cos):
        v = axes.rotate(axes.turn(b, beta), a)
        p, q = np.cross(c, v), np.cross(c, u)
        gamma = np.arctan2(c @ np.cross(p, q), p @ q)
        rest = (axes.turn(c, gamma) @ axes.turn(b, beta)).conj().T @ target
        alpha = 2*np.arctan2(-np.trace(axes._sigma(a) @ rest).imag, np.trace(rest).real)
        out.append([alpha, beta, gamma])
    return np.asarray(out)


def weights(turns, required, limit=3):
    """Sum aliases preserving spinor sign and the required odd-contact winners."""
    if limit < 2:
        raise ValueError("insufficient wraps")
    small = (turns+np.pi) % (2*np.pi) - np.pi
    parity = np.rint((turns-small)/(2*np.pi)).astype(int).sum(axis=1) % 2
    # Separate sums in each parity on each axis, then combine the four products.
    k = np.arange(-limit, limit+1)
    z = small[..., None]+2*np.pi*k
    ok = (required[:, None] == 0) | (z*required[:, None] > 0)
    terms = np.where(ok, -.5*z*z, -np.inf)
    sums = np.stack([logsumexp(terms[..., k % 2 == p], axis=2) for p in (0, 1)], axis=-1)
    total = []
    lifts = []
    for i, bit in enumerate(parity):
        choices = np.array([row for row in product(range(2), repeat=3) if sum(row) % 2 == bit])
        parts = sums[i, np.arange(3), choices].sum(axis=1)
        total.append(logsumexp(parts))
        which = choices[np.argmax(parts)]
        use = np.where(k % 2 == which[:, None], terms[i], -np.inf)
        lifts.append(z[i, np.arange(3), use.argmax(axis=1)])
    return softmax(total), np.array(lifts)


def first(info, opening):
    """Pack by address, rank only from x, the mesh and the transaction words."""
    mesh = reader.layout(info)
    data = ruler.settings(info, opening, np.zeros_like(opening))
    code = sphere._codes(info).reshape(mesh.n, -1, 3)[mesh.pair[:, 0], 0, mesh.slot[:, 0]].astype(int)
    odd = (code//27+code//9 % 3) % 2
    required = odd*np.sign(code//3 % 3 - code % 3)
    (corners, ids, backwards), = [v for v in mesh.rings if v[1].shape[1] == 6]
    if not np.array_equal(corners, data['faces']):
        raise ArithmeticError("uncertain survey address")
    used = set()
    pack = []
    for j in np.argsort(corners):
        edges = ids[j, :3]
        if not used.isdisjoint(edges):
            continue
        used.update(edges)
        s = np.where(backwards[j, :3], -1, 1)
        order = data['labels'][j, :3]
        x = data['x'][j]
        turns = roots(order, x)
        prior, lifts = weights(turns, required[edges]*s)
        size = float(4*np.sum(np.sin((turns[0]-turns[1])/2)**2))
        pack.append(dict(corner=int(corners[j]), edges=edges, x=x, order=order, prior=prior,
                         alternatives=lifts*s, score=float(prior.prod()*size)))
    return pack


def identify(choice, opening):
    """Unblind using the settings only. Compare the physical phases modulo 2π."""
    z = opening[choice['edges']]/np.sqrt(12)
    gap = 2*np.linalg.norm(np.sin((choice['alternatives']-z)/2), axis=1)
    if min(gap) > 1.e-8 or max(gap) < 1.e-7:
        raise ValueError("unresolved preparation")
    return int(np.argmin(gap))


def depth(mesh, choice):
    """Unweighted corner distance from the support of the three initial turns."""
    ends = [[] for _ in mesh.pair]
    for corners, ids, _ in mesh.rings:
        for v, ring in zip(corners, ids, strict=True):
            for e in ring:
                ends[e].append(int(v))
    ends = np.asarray(ends)
    other = ends[choice['edges']]
    outside = other[other != choice['corner']]
    if len(outside) != 3 or len(set(outside)) != 3:
        raise ValueError('not three different external loops')
    d = np.full(mesh.corners, mesh.corners)
    d[other] = 0
    for k in range(mesh.corners):
        if max(d) <= k:
            break
        near = ends[d[ends].min(axis=1) == k].ravel()
        d[near[d[near] > k]] = k+1
    if max(d) == mesh.corners:
        raise ValueError("disconnected graph")
    return outside, d, d[ends].min(axis=1)


def sample(key, expected):
    info, tape, signs, got = spacing.receive(HERE/'records'/key)
    if got != expected['receipts']:
        raise ValueError('different deliveries')
    opening = tape['lo'][0]-tape['hi'][0]
    pack = first(info, opening)
    return info, tape, signs, pack


def design():
    book = json.loads((HERE/'manifest.json').read_bytes())
    for key, expected in book.items():
        info, tape, signs, pack = sample(key, expected)
        chosen = max(pack, key=lambda v: v['score'])
        yield key, info, tape, signs, len(pack), chosen
