"""Can every charge be seen, and can these same readings distinguish any two?"""

from fractions import Fraction

import networkx as nx
import numpy as np
from scipy.linalg import null_space, schur

from ... import dynamics as law
from . import decode, leaves


def guarantee(tree):
    """The bound follows from topology, with no schedule or amplitude information."""
    if len(tree) < 3 or not nx.is_tree(tree):
        raise ValueError("Choose a tree with at least one internal vertex")
    root = nx.center(tree)[0]
    children = nx.bfs_tree(tree, root)
    heights = {}
    for site in reversed(list(nx.topological_sort(children))):
        heights[site] = max((heights[w]+1 for w in children.successors(site)), default=0)
    # Both charges have (1 + sqrt(1-T))/sqrt(T) < 121/50.
    c = Fraction(121, 50)
    return 2+2*heights[root], 1/sum(c**(2*h) for h in heights.values())


def layers(sector, tag=5):
    """One complete turn from the exact two-site propagators on the supplied sector."""
    order = [sector.owners[word.index(tag)] for word in sector.words]
    graph = nx.Graph(list(sector.edges))
    diagonal = np.array([nx.shortest_path_length(graph, order[0], v) for v in order])
    price = int(law.Q[tag])**2/leaves.PHASE_DENOMINATOR
    if not np.allclose(sector.electric, price*diagonal, rtol=0, atol=1e-14):
        raise ValueError("Use the blank exterior reference at the launch site")
    g = leaves.RATE
    w = np.hypot(g, price/2)
    s = np.sin(w)/w
    step = np.eye(len(order), dtype=complex)
    rows = {}
    for j, matching in enumerate(sector.layers):
        update = np.diag(np.exp(-1j*price*diagonal))
        for index in matching:
            a, b = sector.edges[index]
            i, k = order.index(a), order.index(b)
            if diagonal[i] > diagonal[k]:
                i, k = k, i
            mean = g+price*(diagonal[i]+.5)
            shift = 1j*s*price/2
            update[np.ix_([i, k], [i, k])] = np.exp(-1j*mean)*np.array([
                [np.cos(w)+shift, 1j*g*s], [1j*g*s, np.cos(w)-shift]])
        step = update @ step
        for index in matching:
            for v in sector.edges[index]:
                if graph.degree(v) == 1:
                    rows[v] = (j+1, step[order.index(v)].copy())
    return order, step, rows


def stationary(unitary, rows):
    """Two orthogonal stationary ensembles tied at every listed terminal."""
    diagonal, basis = schur(unitary, output="complex")
    if np.linalg.norm(diagonal-np.diag(np.diag(diagonal))) > 1e-10:
        raise ArithmeticError("Check spectral decomposition")
    observed = abs(rows @ basis)**2
    hidden = abs(basis)**2
    freedom = null_space(np.vstack((np.ones(len(basis)), observed)), rcond=1e-12)
    if not freedom.shape[1]:
        raise ArithmeticError("Insufficient unobserved occupations")
    # Use the site row with largest projection into the null space.
    choices = (hidden @ freedom) @ freedom.T
    z = choices[np.argmax(np.linalg.norm(choices, axis=1))]
    if np.linalg.norm(z) < 1e-9:
        raise ArithmeticError("Choose a different distinguishing observable")
    positive, negative = np.maximum(0., z), np.maximum(0., -z)
    change = positive/positive.sum()-negative/negative.sum()
    return basis, change, freedom.shape[1]


def cohort(sector, amplitudes):
    """A supplied pure preparation, including all compensating fields and receipts."""
    count = len(sector.owners)
    contacts = [(sector.owners.index(a), sector.owners.index(b)) for a, b in sector.edges]
    state = {}
    for amplitude, word, fields in zip(amplitudes, sector.words, sector.fluxes, strict=True):
        (key, value), = law.primary(word, contacts, fields).items()
        state[key] = value*amplitude
    if len({t for _, _, t in state}) != 1 or len(state) != count:
        raise ArithmeticError("The launch resolves the marker")
    return state


def challenge(level):
    edges = leaves.guide(level)
    pilot = leaves.measure(level, 1, leaves.scans(edges, 1))
    first = {p: k for p, (k, _) in pilot.items()}
    tree, receivers = decode.reconstruct(first)
    length, lower = guarantee(tree)
    source = min(receivers)
    sector, _ = leaves.launch(edges, source, 5)
    order, u, rows = layers(sector)
    names = sorted(rows)
    surface = np.array([rows[v][1] for v in names])
    frame = np.vstack([surface @ np.linalg.matrix_power(u, j) for j in range(length)])
    eig, vectors = np.linalg.eigh(frame.conj().T @ frame)
    # Launch the least visible direction by total squared response.
    trial = vectors[:, 0]
    response = abs(frame @ trial)**2
    t, k = divmod(int(np.argmax(response)), len(names))
    b = names[k]
    state = cohort(sector, trial)
    joint = law.release(state, edges, t*len(sector.layers)+rows[b][0])
    measured = sum(p for (word, _), p in law.distribution(joint).items()
                   if word[sector.owners.index(b)] == 5)
    if abs(measured-max(response)) > 2e-11 or not measured > float(lower):
        raise ArithmeticError("Check boundary recovery")
    # Search for a pair of distinguishable stationary preparations.
    basis, change, nullity = stationary(u, surface)
    delta = (basis*change) @ basis.conj().T
    if np.linalg.norm(u @ delta @ u.conj().T-delta) > 2e-11:
        raise ArithmeticError("Check stationarity")
    tie = abs(surface @ basis)**2 @ change
    if np.max(abs(tie)) > 2e-11 or abs(change.sum()) > 2e-11:
        raise ArithmeticError("Unmatched input")
    interior = abs(basis)**2 @ change
    where = int(np.argmax(abs(interior)))
    # A separate, reversed release on exactly the same preparations.
    alternate = law.Sector(edges[::-1], dict(zip(sector.owners, sector.words[0], strict=True)),
                           [0]*len(edges))
    new_order, _, probes = layers(alternate)
    permutation = [order.index(v) for v in new_order]
    changed = np.array([abs(row @ basis[permutation])**2 @ change for _, row in probes.values()])
    return dict(level=level, source=source, window=length, floor=float(lower),
                minimum_sum=float(eig[0]), receiver=b, local=t+1, hit=float(measured),
                nullity=nullity, site=order[where], gap=float(interior[where]),
                reversed=max(zip(probes, map(abs, changed), strict=True), key=lambda x: x[1]))


if __name__ == "__main__":
    for size in range(1, 5):
        print(challenge(size), flush=True)
