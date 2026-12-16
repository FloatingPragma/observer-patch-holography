"""Certify a lower frame bound for the joint one-lower sector on four trees."""

from itertools import combinations

import networkx as nx
import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from ... import dynamics as law
from . import hidden, leaves

STOPS = 96
FLOOR = ".04"


def setup(edges):
    graph = nx.Graph(list(edges))
    terminals = sorted(v for v in graph if graph.degree(v) == 1)
    sector, _ = leaves.launch(edges, terminals[0], 5)
    return sector, terminals


def ballots(level):
    """Keep the enrolment. Verify both releases against explicit 64-bit ballots."""
    data = leaves.spheres.preparation(level)
    ticket = np.ascontiguousarray(data["primary_rows"][:, 14:22]).view("<u8").ravel()
    edges = leaves.guide(level)
    if len(set(ticket)) != len(ticket):
        raise ValueError("Check ballot collisions")

    def matchings(order):
        sector, _ = setup(order)
        return [set(order[i] for i in layer) for layer in sector.layers]

    for reverse, order in enumerate((edges, edges[::-1])):
        words = np.bitwise_not(ticket) if reverse else ticket
        by_ticket = tuple(sorted(edges, key=lambda e: sorted(
            (int(words[v]) for v in e), reverse=True), reverse=True))
        if matchings(by_ticket) != matchings(order):
            raise ArithmeticError("Comparison schedule unavailable")
    return edges


def propagators(edges):
    """Assemble contact blocks in owner order, with link energies set by distance."""
    if leaves.PHASE_DENOMINATOR != 108 or int(law.Q[5]) != -3 or int(law.Q[4]) != 0:
        raise ValueError("Check electric calibration")
    sector, terminals = setup(edges)
    n = len(sector.owners)
    position = {a: i for i, a in enumerate(sector.owners)}
    depth = nx.single_source_shortest_path_length(nx.Graph(list(edges)), terminals[0])
    energy = [arb(depth[v])/12 for v in sector.owners]
    g = arb.pi()/4
    detune = arb(1)/24
    w = (g*g+detune*detune).sqrt()
    mix, keep = w.sin()/w, w.cos()
    imag = acb(0, 1)
    u = acb_mat(np.eye(n).tolist())
    orders = {}
    for period, group in enumerate(sector.layers, 1):
        block = acb_mat(n, n)
        for i in range(n):
            block[i, i] = (-imag*energy[i]).exp()
        for k in group:
            a, b = edges[k]
            i, j = position[a], position[b]
            if abs(depth[a]-depth[b]) != 1:
                raise ValueError("Check tree")
            phase = (-imag*(g+(energy[i]+energy[j])/2)).exp()
            off = phase*(imag*g*mix)
            block[i, j] = off
            block[j, i] = off
            d = imag*mix*(energy[i]-energy[j])/2
            block[i, i] = phase*(keep-d)
            block[j, j] = phase*(keep+d)
            for site in (a, b):
                if site in terminals:
                    orders[site] = period
        u = block*u
        for site in terminals:
            if orders.get(site) == period:
                orders[site] = (period, [u[position[site], j] for j in range(n)])
    return u, acb_mat([orders[a][1] for a in terminals])


def design(edges, pairs=None):
    """Return real rows in an orthonormal Hermitian basis. Keep all rounding radii."""
    with ctx.workprec(256):
        step, leaf = propagators(edges)
        n = step.nrows()
        pairs = list(combinations(range(n), 2)) if pairs is None else list(pairs)
        scale = arb(2).sqrt()
        out = []
        for _ in range(STOPS):
            for row in leaf.tolist():
                products = [row[i]*row[j].conjugate() for i, j in pairs]
                out.append([abs(x)**2 for x in row]+[scale*x.real for x in products]
                           + [-scale*x.imag for x in products])
            leaf = leaf*step
        return arb_mat(out)


def certify(level):
    edges = ballots(level)
    return checked_rows((edges, edges[::-1]), FLOOR)


def checked_rows(orders, floor, pairs=None):
    """Floating Cholesky proposes a witness. All comparisons use ball arithmetic."""
    with ctx.workprec(96):
        rows = []
        gram = None
        for direction in orders:
            a = design(direction, pairs)
            product = a.transpose()*a
            gram = product if gram is None else gram+product
            for row in a.tolist():
                values = list(map(float, row))
                if not all(abs(x-y) < 1e-10 for x, y in zip(row, values, strict=True)):
                    raise ArithmeticError("Inaccurate decoder")
                rows.append(values)
        m = gram.nrows()
        approx = np.array([list(map(float, r)) for r in gram.tolist()])
        offset = arb(floor)+arb(".001")
        proposal = np.linalg.cholesky(approx-float(offset)*np.eye(m))
        witness = arb_mat(proposal.tolist())
        defect = gram-witness*witness.transpose()
        for i in range(m):
            defect[i, i] -= offset
        if not all(sum(abs(x) for x in row) < arb(".001") for row in defect.tolist()):
            raise ArithmeticError("Insufficient Gram margin")
        return np.array(rows)


def density(x, n, pairs=None):
    i, j = np.triu_indices(n, 1) if pairs is None else zip(*pairs, strict=True)
    result = np.diag(x[:n]).astype(complex)
    real, imag = np.split(x[n:], 2)
    result[i, j] = (real+1j*imag)/np.sqrt(2)
    result[j, i] = result[i, j].conj()
    return result


def rates(edges, packet):
    """Generate the anonymous inputs with the registered Sector evolution."""
    sector, terminals = setup(edges)
    owners = sector.owners
    order = [w.index(5) for w in sector.words]
    sample = packet[order]
    rows = []
    for v in terminals:
        j = next(i for i, matching in enumerate(sector.layers)
                 if any(v in edges[k] for k in matching))
        slot = order.index(owners.index(v))
        rows.append([abs(sector.evolve(t*len(sector.layers)+j+1, sample)[slot])**2
                     for t in range(STOPS)])
    return np.array(rows).T.ravel()


def internal(edges, packet, estimate):
    """Check each home at its own last appointment in the first eleven layers."""
    sector, _ = setup(edges)
    owners = sector.owners
    order = [w.index(5) for w in sector.words]
    state = hidden.cohort(sector, packet[order])
    stops = {v: [k+1 for k in range(11)
                 if any(v in edges[i] for i in sector.layers[k % len(sector.layers)])]
             for v in owners}
    if not all(stops.values()):
        raise ArithmeticError("Missing local stop")
    result = law.distribution(law.release(state, edges, 11))
    actual = np.zeros(len(owners))
    for (word, field), p in result.items():
        i = word.index(5)
        if tuple(field) != sector.fluxes[order.index(i)]:
            raise ArithmeticError("The signed field differs at the held stop")
        actual[i] += p
    # Propagate the decoded operator, including coherences and the compensation.
    u = np.column_stack([sector.evolve(11, v) for v in np.eye(len(owners))])
    response = u[np.ix_(np.argsort(order), np.argsort(order))]
    predicted = np.diag(response @ estimate @ response.conj().T).real
    for stop in {s[-1] for s in stops.values()}:
        local = sector.evolve(stop, packet[order])
        for i, v in enumerate(owners):
            if stops[v][-1] == stop and abs(abs(local[order.index(i)])**2-actual[i]) > 2e-11:
                raise ArithmeticError("Local ordinal mismatch")
    return predicted, actual


def decode_frequencies(rows, rates, n):
    """Reconstruct without a positivity constraint, training labels or a rank prior."""
    x = np.linalg.lstsq(rows, rates, rcond=None)[0]
    with ctx.workprec(96):
        vector = arb_mat(x[:, None].tolist())
        delta = arb_mat(rows.tolist())*vector-arb_mat(rates[:, None].tolist())
        residual = (delta.transpose()*delta)[0, 0].sqrt()
        norm = (vector.transpose()*vector)[0, 0].sqrt()
        radius = (arb(2)/arb("1e-9")).log()/(2*leaves.TRIALS)
        error = 5*(residual+arb(len(rates)).sqrt()*(radius.sqrt()+arb("2e-11")+1e-10*n*norm))
        if not error < arb(".0028"):
            raise ArithmeticError("Unresolved reconstruction")
        return density(x, n), float(error.upper())+1e-12


def experiment(level):
    edges = leaves.guide(level)
    rows = certify(level)
    sector, _ = setup(edges)
    n = len(sector.owners)
    tests = [np.eye(n)[sector.owners.index(0)], 1j**np.arange(n)/np.sqrt(n)]
    reports = []
    for k, packet in enumerate(tests):
        rng = np.random.default_rng([leaves.spheres.PINS["seed"], level, k])
        rates0 = np.concatenate([rates(order, packet) for order in (edges, edges[::-1])])
        measured = rng.binomial(leaves.TRIALS, rates0)/leaves.TRIALS
        estimate, radius = decode_frequencies(rows, measured, n)
        predicted, actual = internal(edges, packet, estimate)
        held = rng.binomial(leaves.TRIALS, actual)/leaves.TRIALS
        miss = np.max(abs(held-predicted))
        error = np.linalg.norm(estimate-np.outer(packet, packet.conj()))
        if (error > radius or miss > radius+leaves.RADIUS or
                np.max(abs(rates0-measured)) > leaves.RADIUS or
                np.max(abs(held-actual)) > leaves.RADIUS):
            raise ArithmeticError("Reconstruction failed")
        reports.append(dict(error=float(error), radius=float(radius), held=float(miss)))
    return rows.shape, float(np.linalg.eigvalsh(rows.T @ rows)[0]), reports


if __name__ == "__main__":
    for size in range(1, 5):
        print(size, experiment(size), flush=True)
