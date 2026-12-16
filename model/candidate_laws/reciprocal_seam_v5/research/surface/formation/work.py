"""Check the release work and signed arrivals on separate terminal cohorts."""

from dataclasses import dataclass

import networkx as nx
import numpy as np
from scipy.linalg import expm

from .....reciprocal_seam_v4.dynamics import WORK_PER_PHASE
from .. import leaves, tomography
from . import recovery, source

DURATION = 17
MINUS = 2*leaves.RATE*WORK_PER_PHASE


@dataclass
class History:
    occupied: np.ndarray
    field: np.ndarray
    transfer: np.ndarray
    negative: np.ndarray

    def switches(self):
        # Charge the next exchange and recover the old one at the same stop.
        return MINUS*(np.r_[self.negative[:, 0], 0]-np.r_[0, self.negative[:, 1]])

    def difference(self):
        return .5*(self.field[-1]-self.field[0]).sum()


def native(primary, matrix):
    """Use the registered generators, electric links and exchange-bank readings."""
    sector = primary.sector
    order = [w.index(5) for w in sector.words]
    rho = matrix[np.ix_(order, order)]
    eig, vec = np.linalg.eigh(rho)
    # Include every input direction, with its weight in the primary cohort.
    cycle = len(sector.layers)
    operators = [recovery.unitary(sector, j) for j in range(1, cycle+1)]
    readouts, electric, transfers, minus = [], [], [], []
    inverse = np.argsort(order)
    links = np.asarray(sector.fluxes)
    bank = np.eye(len(order), dtype=complex)
    for step in range(DURATION+1):
        turn, within = divmod(step, cycle)
        if within == 0:
            bank = np.linalg.matrix_power(operators[-1], turn)
        states = bank @ vec if within == 0 else operators[within-1] @ bank @ vec
        p = abs(states)**2 @ eig
        readouts.append(p[inverse])
        electric.append(p @ (links**2/9))
        transfers.append(p @ links)
        pair = []
        for j in (step-1, step):
            if 0 <= j < DURATION:
                active = sector.layers[j % cycle]
                meters = [sector.work(v, active) for v in states.T]
                if abs(eig @ [r["field"] for r in meters]-.5*sum(electric[-1])) > 2e-11:
                    raise ArithmeticError("Disagreement on electric work")
                pair.append(eig @ [r["exchange"] for r in meters]/MINUS)
        minus.extend(pair)
    # In time order, before and after each matching.
    return History(np.array(readouts), np.array(electric), np.diff(transfers, axis=0),
                   np.array(minus).reshape(DURATION, 2))


def forecast(primary, inferred):
    """Use the anonymous reconstruction, incidence and calibrated local prices."""
    sector = primary.sector
    tree = nx.Graph(list(primary.edges))
    owners = sector.owners
    depth = nx.single_source_shortest_path_length(tree, min(v for v in tree if tree.degree(v) == 1))
    # Each link indicates whether the charge is on its far side.
    profile = np.zeros((len(owners), len(primary.edges)))
    for k, (a, b) in enumerate(primary.edges):
        side = nx.Graph(tree)
        side.remove_edge(a, b)
        far, sign = (b, 1) if depth[b] > depth[a] else (a, -1)
        for v in nx.node_connected_component(side, far):
            profile[owners.index(v), k] = sign
    field = np.diag(np.abs(profile).sum(axis=1)/12)
    operators = []
    for group in sector.layers:
        minus = np.zeros_like(field)
        for k in group:
            ids = [owners.index(v) for v in sector.edges[k]]
            minus[np.ix_(ids, ids)] += np.array([[.5, -.5], [-.5, .5]])
        operators.append((minus, expm(-1j*(field+2*leaves.RATE*minus))))
    rho = inferred
    occupied, negative = [rho.diagonal().real], []
    for step in range(DURATION):
        test, u = operators[step % len(operators)]
        before = np.trace(test @ rho).real
        rho = u @ rho @ u.conj().T
        negative.append([before, np.trace(test @ rho).real])
        occupied.append(rho.diagonal().real)
    p = np.array(occupied)
    links = p @ abs(profile)
    return History(p, links, 3*np.diff(p @ profile, axis=0), np.array(negative))


def compare(primary, estimate, actual, rng):
    n = len(primary.sector.owners)
    expected = forecast(primary, estimate.matrix)
    radius = estimate.radius
    held = {}
    count = 0
    for name, multiplicity in (("occupied", 1), ("field", n-1), ("negative", n//2)):
        probabilities = getattr(actual, name)
        measured = recovery.sample(rng, probabilities)
        count += measured.size
        allowance = leaves.RADIUS+np.sqrt(multiplicity)*radius
        miss = np.max(abs(measured-getattr(expected, name)))
        if miss > allowance:
            raise ArithmeticError(f"Missed the withheld {name} reading")
        held[name] = measured
    # The sign of a nonzero link is fixed by the reference address.
    orientation = np.sign(np.asarray(primary.sector.fluxes).sum(axis=0))
    observed = History(held["occupied"], held["field"],
                       3*np.diff(held["field"], axis=0)*orientation, held["negative"])
    if np.max(abs(observed.transfer-expected.transfer)) > 6*(leaves.RADIUS+np.sqrt(n-1)*radius):
        raise ArithmeticError("Signed transfer")
    for step, changes in enumerate(actual.transfer):
        for k, (a, b) in enumerate(primary.edges):
            delta = np.diff(actual.occupied[step:step+2], axis=0)[0]
            ids = [primary.sector.owners.index(v) for v in (a, b)]
            live = k in primary.sector.layers[step % len(primary.sector.layers)]
            if live and max(abs(changes[k]+3*delta[ids[0]]),
                            abs(changes[k]-3*delta[ids[1]])) > 2e-11:
                raise ArithmeticError("End reports disagree")
            if not live and abs(changes[k]) > 2e-11:
                raise ArithmeticError("Idle link changed")
    balance = observed.switches().sum()-observed.difference()
    if abs(actual.switches().sum()-actual.difference()) > 2e-11:
        raise ArithmeticError("Controller work")
    if abs(balance) > leaves.RADIUS*(2*DURATION*MINUS+n-1):
        raise ArithmeticError("Held bank counts")
    return dict(count=count, balance=float(balance),
                miss=float(np.max(abs(observed.occupied-expected.occupied))),
                transfer=float(np.max(abs(observed.transfer-expected.transfer))),
                switch=float(np.max(abs(observed.switches()-expected.switches()))),
                charge=float(actual.switches()[0]), off=float(actual.switches()[-1]),
                net=float(actual.difference()), signal=float(np.max(abs(actual.transfer))))


def experiment(level, reverse=False):
    edges = tomography.ballots(level)
    primary = source.primary(edges[::-1] if reverse else edges)
    rows = recovery.certificate(primary.edges)
    cases = []
    for marked in (False, True):
        estimate = recovery.observe(primary, rows, recovery.instruments(level, reverse, 2*int(marked)), marked)
        matrix = primary.marked() if marked else primary.density
        actual = native(primary, matrix)
        held = compare(primary, estimate, actual, recovery.instruments(level, reverse, 2*int(marked)+1))
        cases.append(dict(rate=estimate.rate, error=float(np.linalg.norm(matrix-estimate.matrix)),
                          radius=estimate.radius, observations=estimate.rates, **held))
    return dict(level=level, reverse=reverse, first=len(primary.sector.layers[0]),
                floor=float(np.linalg.eigvalsh(rows.T @ rows)[0]),
                success=primary.success, live=cases[0], marked=cases[1])


if __name__ == "__main__":
    for size in range(1, 5):
        for rev in (False, True):
            print(experiment(size, rev), flush=True)
