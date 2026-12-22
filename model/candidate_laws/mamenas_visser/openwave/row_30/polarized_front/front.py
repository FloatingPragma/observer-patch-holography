"""Ordinary posted bookings on a polarized triplet and its earliest observable front."""
from collections import deque
from functools import cache
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation.reference import operators
from ...row_09.physical_decay.source import emission, local


BLANK = np.eye(6, dtype=complex)[:, 0]
SECOND = np.eye(6, dtype=complex)[:, 1]
START = 1


def pure(v):
    return np.outer(v, v.conj())


@cache
def active(a, b):
    return sum(operators(a, b, 1))


def loss(v):
    """Probability for the declared click orthogonal to the host polarization."""
    return max(0., float(1 - abs(np.vdot(BLANK, v))**2))


def negative(u, v):
    """On pure material, two self-comparisons are positive with probability one."""
    return max(0., float((1 - abs(np.vdot(u, v))**2) / 2))


def launch():
    density, weight, gap, _ = emission(0)
    eigenvalues, vectors = np.linalg.eigh(density)
    ray = vectors[:, -1]
    signs = local(0, 1, 0)[0][:, 0, 1]
    if not np.allclose(pure(ray), density, atol=1e-13, rtol=0) or abs(sum(signs)-weight)>1e-13:
        raise ValueError("The exported emitter has another output record")
    return ray, [float(n) for n in signs], gap


def levels(board):
    distance = {START:0}
    queue = deque([START])
    while queue:
        x = queue.popleft()
        for y in board.neighbours[x]:
            if y not in distance:
                distance[y] = distance[x]+1
                queue.append(y)
    return [[v for v in sorted(distance) if distance[v]==n] for n in range(max(distance.values())+1)]


def front(board, ray):
    shells = levels(board)
    edge_count = len(board.seams)
    logs = np.full(board.n, -np.inf)
    logs[START] = math.log(loss(ray))
    paths = [0]*board.n
    paths[START] = 1
    for near, far in zip(shells, shells[1:]):
        far = set(far)
        for x in near:
            for y in board.neighbours[x]:
                if y not in far:
                    continue
                # Both orientations of this physical edge in the uniform calendar.
                weights = [loss(active(i%12,j%12) @ BLANK) for i,j in ((x,y),(y,x))]
                probability = sum(weights)/(4*edge_count)
                if probability:
                    logs[y] = np.logaddexp(logs[y], logs[x]+math.log(probability))
                paths[y] += paths[x]
    return shells, logs, paths


def exhaustive_cell(board, initial, ticks):
    """Sum every sign/address history. Positive AB signs give the identity here."""
    turns = [(a,b,active(a,b)) for i,j in board.seams for a,b in ((i,j),(j,i))]
    material = np.tile(BLANK,(board.n,1))
    material[START] = initial
    totals = np.zeros(board.n)
    closed = 0.

    def advance(vectors, t, weight):
        nonlocal closed
        if t == ticks:
            totals[:] += weight*(1-abs(vectors @ BLANK.conj())**2)
            closed += weight
            return
        staying = weight
        for a,b,unitary in turns:
            branch = weight*negative(vectors[a], vectors[b])/len(turns)
            if branch <= 0:
                continue
            moved = vectors.copy()
            moved[a], moved[b] = unitary @ vectors[a], unitary @ vectors[b]
            staying -= branch
            advance(moved, t+1, branch)
        advance(vectors, t+1, staying)

    advance(material,0,1.)
    if abs(closed-1) > 2e-12:
        raise ValueError("Lost a sign or address in the exhaustive replay")
    return totals


def one_edge_controls(board, y, source):
    """Re-evaluate both instruments in the full 36-dimensional endpoint representation."""
    sw = np.eye(36).reshape(6,6,36).swapaxes(0,1).reshape(36,36)
    product = np.kron(pure(source), pure(BLANK))
    p_minus = law.probability(product, (np.eye(36)-sw)/2)
    weight = 1/(2*len(board.seams))
    result = []
    for exchange in (0.,1.):
        remote = (1-2*weight)*pure(BLANK)
        for a,b in ((START,y),(y,START)):
            for p, setting in ((1-p_minus,0.),(p_minus,math.sqrt(2))):
                ops = operators(a%12,b%12,int(setting>0))
                arrived = law.exchange_control(ops, product, exchange)
                remote += weight*p*law.marginals(arrived)[1]
        result.append(remote)
    return result


def first_active(offers, incident, defect, witnesses):
    """The first nonzero booking while every material address remains as enrolled."""
    if defect == 0 or incident == 0:
        return 0.
    first_at_contact = -math.expm1(witnesses*math.log1p(-defect/2))
    return -math.expm1(offers*math.log1p(-incident*first_at_contact))


def history(board, ray, signs, rng, ticks):
    """One original launch, all subsequent native AB signs, terminal recipient read."""
    enrollment = int(rng.choice(3,p=[*signs,1-sum(signs)]))
    material = np.tile(BLANK,(board.n,1))
    if enrollment != 2:
        material[START] = ray
    recipient = min(board.neighbours[START])
    tape = []
    for _ in range(ticks):
        a,b = board.seams[int(rng.integers(len(board.seams)))]
        if rng.integers(2):
            a,b = b,a
        active_here = bool(rng.random() < negative(material[a],material[b]))
        if active_here:
            turn = active(a%12,b%12)
            material[a],material[b] = turn @ material[a],turn @ material[b]
        tape.append([a,b,-1 if active_here else 1])
    click = int(rng.random()<loss(material[recipient]))
    return {"emitter":["plus emission","minus emission","no emission"][enrollment],
            "ordered_seam_and_AB":tape,"recipient":recipient,"remote_click":click}
