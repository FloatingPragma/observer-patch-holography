"""Vacuum and excited-field price bounds with the measured link rotations."""

from math import exp

import networkx as nx
import numpy as np
from scipy.sparse import coo_matrix, diags, eye
from scipy.sparse.linalg import eigsh

from ..blank import spectrum
from ..interchange import fork
from ..joint_price import bath
from . import records


CUT = .0282
SHARE = .4
HOP = .098
MARGIN = .00008
RADIUS = 6
RAISE = .025
TEST = .0369


def blocks(i, j, entries, n):
    """Assemble two components per position. Parallel entries add."""
    rows, cols = np.broadcast_arrays(2*i[:, None, None]+np.array([0, 1])[None, :, None],
                                     2*j[:, None, None]+np.array([0, 1])[None, None, :])
    return coo_matrix((entries.ravel(), (rows.ravel(), cols.ravel())),
                      shape=(2*n, 2*n)).tocsr()


def adjoint(matrix):
    return matrix.conj().swapaxes(-2, -1)


def partial_hop(radius, gap, cut=CUT, share=SHARE):
    """Guaranteed coefficient after paying the higher occupations at both ends."""
    if not (0 <= radius < 4 and 0 < cut < gap and 0 < share < 1):
        raise ValueError("Check displacement, positive gap and reserved share")
    square = exp(radius/4)/(1-radius/4)**2
    return 1/(square/bath.G + 6*(square-1)/(share*(2*gap-cut)))


def tree(live):
    trees = nx.Graph(list(nx.bridges(live)))
    return max(nx.connected_components(trees), key=lambda c: (len(c), -min(c)))


def nearby(live):
    """Keep more of the excited hopping beside the largest bridge tree."""
    roots = tree(live)
    patch = nx.multi_source_dijkstra_path_length(live, roots, cutoff=RADIUS)
    return np.array([i for i, x in enumerate(sorted(live)) if x in patch])


def pair(i):
    return slice(2*i, 2*i+2)


def recovery(theta, alpha, vacuum, edges, turns, n, patch, cut, hop):
    """Resolve the one-quantum inverse on a patch. All incoming links count."""
    sites = {x: j for j, x in enumerate(patch)}
    incident = [e for e, (x, y) in enumerate(edges) if x in sites or y in sites]
    ring = sorted(set(edges[incident].ravel()))
    inputs = {x: j for j, x in enumerate(ring)}
    rows, cols = 2*len(patch), 2*len(ring)
    incoming = np.zeros((rows, cols, len(theta)), complex)
    lap = np.zeros((rows, rows), complex)
    for e in incident:
        x, y = edges[e]
        u = turns[e]
        weight = bath.G*vacuum[e]*alpha[e]
        if x in sites:
            incoming[pair(sites[x]), pair(inputs[y])] -= adjoint(u)[:, :, None]*weight
        if y in sites:
            incoming[pair(sites[y]), pair(inputs[x])] += u[:, :, None]*weight
        if x in sites and y in sites:
            i, j = pair(sites[x]), pair(sites[y])
            lap[i, i] += fork.I
            lap[j, j] += fork.I
            lap[j, i] -= u
            lap[i, j] -= adjoint(u)
    values, modes = np.linalg.eigh(lap)
    weights = 1/(theta-cut)-1/(theta-cut+hop*values[:, None])
    columns = adjoint(modes) @ incoming.reshape(rows, -1)
    out = np.zeros((cols, cols), complex)
    for entry, w in zip(columns.reshape(rows, cols, -1), weights, strict=True):
        out += (entry.conj()*w) @ entry.T
    indices = np.ravel([[2*i, 2*i+1] for i in ring])
    return coo_matrix((out.ravel(), (np.repeat(indices, cols), np.tile(indices, cols))),
                      shape=(2*n, 2*n)).tocsr()


def reduced(theta, alpha, edges, turns, n, patch, cut=CUT):
    share = SHARE if len(patch) else 0.
    vacuum, (j, k, e, f), price, tail = spectrum.coefficients(
        theta, alpha, edges, n, cut, share)
    a, b = edges.T

    def into(start, link):
        return np.where((a[link] == start)[:, None, None], turns[link], adjoint(turns[link]))

    transfer = blocks(b, a, vacuum[:, None, None]*turns, n)
    degree = np.bincount(edges.ravel(), minlength=n)
    block = bath.G*(diags(np.repeat(degree, 2).astype(float))-transfer-transfer.conj().T)
    cross = adjoint(into(j, e)) @ into(k, f)
    loss = blocks(j, k, price[:, None, None]*cross, n)
    if len(patch):
        radius = float(np.max(np.einsum("ij,ij->i", alpha, alpha)))
        if partial_hop(radius, 1/20, cut) < HOP:
            raise ValueError("Insufficient one-quantum hopping")
        loss -= recovery(theta, alpha, vacuum, edges, turns, n, patch, cut, HOP)
    return block, (loss+loss.conj().T)*.5, tail


def evaluate(theta, alpha, data, live):
    patch = nearby(live)
    block, penalty, tail = reduced(theta, alpha, data.edges, data.turns, len(live), patch)
    matrix = block-penalty-(CUT+MARGIN)*eye(block.shape[0])
    error = spectrum.factor_error(matrix)
    if not error+tail < MARGIN:
        raise ValueError("Unresolved threshold sign")
    _, vec = eigsh(block, k=1, sigma=0., v0=np.ones(block.shape[0]), tol=1e-8)
    trial = vec[:, 0]/np.linalg.norm(vec[:, 0])
    rayleigh = float((trial.conj() @ (block @ trial)).real)
    signs = records.vacuum_signs(trial, data, alpha)
    if abs(records.hopping(signs)-rayleigh) > 1e-11:
        raise ValueError("Check the measured matching signs")
    probability = np.sum(abs(trial.reshape(-1, 2))**2, axis=1)
    roots = tree(live)
    sites = sorted(live)
    distance = nx.single_source_shortest_path_length(live, min(roots))
    control = sorted(sites, key=lambda x: (-distance[x], x))[:len(roots)]
    remote = sum(p for x, p in zip(sites, probability, strict=True) if x in control)
    raised = np.repeat([RAISE if x in roots else 0. for x in sites], 2)
    _, loose, extra = reduced(theta, alpha, data.edges, data.turns, len(live), [], TEST)
    lifted = block-loose+diags(raised-TEST-MARGIN)
    residual = spectrum.factor_error(lifted)
    if not residual+extra < MARGIN:
        raise ValueError("Unresolved placement test")
    # Orthogonal alignment up to a common change of frame. An improper
    # frame conjugates every Pauli matrix and flips the bridge phases.
    calibration = 3*bath.G*8e-9/data.smallest
    return dict(patch=len(patch), lower=CUT-calibration, upper=rayleigh+calibration,
                estimate=rayleigh, signs=signs, tail=tail, error=error, calibration=calibration,
                peak=sites[np.argmax(probability)], participation=1/float(probability @ probability),
                tree=sorted(roots), remote=control, remote_shift=float(RAISE*remote),
                raised_error=residual, raised_tail=extra, raised_floor=TEST-calibration)
