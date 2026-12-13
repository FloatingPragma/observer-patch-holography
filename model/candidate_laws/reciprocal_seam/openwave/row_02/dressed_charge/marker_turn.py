"""A signed turn test on a weighed single with two neutral markers at C."""
from functools import cache
from itertools import combinations
import json
from math import log, pi, sin, sqrt

import numpy as np
from scipy.linalg import expm

from . import frame_turns, vacancy_ladder as ladder

CYCLES = ((0, 1, 5, 11), (2, 3, 8, 7, 6))
ROUNDS = 256
N = 2**34
RADIUS = sqrt(log(2*1024/.01)/(2*N))+1e-8


def boundary(face):
    return tuple(zip(face, face[1:]+face[:1], strict=True))


@cache
def geometry():
    frames = frame_turns.identity
    rays = np.array(frames.oriented_cell_frames()[0].evalf(), float).T
    rotation = np.array(frames.operator_state_tables()[0])[::2, :3, :3].real
    dest = np.repeat(((rotation@rays.T).transpose(0, 2, 1)@rays.T).argmax(axis=2), 2, axis=0)
    adjacency = np.zeros((12, 12), dtype=int)
    for i, j in frame_turns.CELL_SEAMS:
        adjacency[i, j] = adjacency[j, i] = 1
    faces = []
    for a, b, c in combinations(range(12), 3):
        if adjacency[a, b]*adjacency[b, c]*adjacency[c, a]:
            face = (a, b, c)
            faces.append(face if np.linalg.det(rays[list(face)]) > 0 else (a, c, b))
    return adjacency, dest, faces


def wiring(root=0):
    """One marker shift around every oriented face, modulo twenty."""
    adjacency, _, faces = geometry()
    order = [root]
    parent = {}
    for i in order:
        for j in range(len(faces)):
            if j not in order and len(set(faces[i]).intersection(faces[j])) == 2:
                order.append(j)
                parent[j] = i
    shifts = np.zeros_like(adjacency)
    for j in order[:0:-1]:
        a, b = next((x, y) for x, y in boundary(faces[j])
                    if (y, x) in boundary(faces[parent[j]]))
        shifts[a, b] = 1-sum(shifts[u, v] for u, v in boundary(faces[j]))
        shifts[b, a] = -shifts[a, b]
    return shifts


def correction(shifts, p):
    """Moving one port then turning must agree with turning then moving."""
    adjacency = geometry()[0]
    c = np.zeros(12, dtype=int)
    order = [0]
    for i in order:
        for j in np.flatnonzero(adjacency[i]):
            if j not in order:
                order.append(j)
                c[j] = (c[i]+shifts[p[i], p[j]]-shifts[i, j]) % 20
    if np.any(((shifts[p][:, p]-shifts-c[None, :]+c[:, None])*adjacency) % 20):
        raise ValueError("Turn changes measured loop shifts")
    return c


def sector(shifts, q):
    """One Fourier component of an initially sharp pair of markers."""
    z = np.exp(-2j*pi*q*shifts/20)
    return (5*np.eye(12)-geometry()[0]*z)/2


def select(shifts, gateway, parity):
    """Odd or even marker result, then undriven exchange versus holding."""
    components = []
    for q in range(parity, 20, 2):
        levels, vectors = np.linalg.eigh(sector(shifts, q))
        keep = ((1+np.exp(-1j*levels))/2)**ROUNDS
        components.append(vectors@(keep*vectors[gateway].conj())/sqrt(20))
    state = np.array(components)
    success = float(np.linalg.norm(state)**2)
    if success < 1e-10:
        raise ArithmeticError("Unresolved selection")
    return success, state/sqrt(success)


def turn_test(shifts, gateway, state, parity):
    adj, dest, _ = geometry()
    # Read the opposite port after one and two registered vertex turns.
    opposite = int(np.argmin((np.eye(12)+adj+adj@adj)[gateway]))
    j = next(t for t in frame_turns.group().turns if dest[t, gateway] != gateway)
    a, b = 32, 86
    c = {t: correction(shifts, dest[t]) for t in (a, b, j)}
    qs = np.arange(parity, 20, 2)

    def move(t, data):
        out = np.empty_like(data)
        out[:, dest[t]] = data*np.exp(2j*pi*qs[:, None]*c[t]/20)
        return out

    one = move(j, state)
    two = move(j, one)
    order = move(a, move(b, state))-move(b, move(a, state))
    return [float(np.linalg.norm(s[:, opposite])**2) for s in (one, two)]+[
        float(np.linalg.norm(order)**2/4)]


def dwell(links, state, parity):
    return np.array([expm(-1j*sector(links, q))@v
                     for q, v in zip(range(parity, 20, 2), state, strict=True)])


def return_signal(links, state, parity, site):
    """Complex fringe after one dwell, including every retained component."""
    out = dwell(links, state, parity)
    return np.vdot(state[:, site], out[:, site])/np.linalg.norm(state[:, site])/sqrt(12)


def hemisphere(rng, links, state, parity, site):
    """Before any turn, compare the two hemispheres and a full dwell against holding."""
    positive = geometry()[0][site].astype(bool)
    positive[site] = True
    hits = int(rng.binomial(N, np.linalg.norm(state[:, positive])**2))
    z = np.vdot(state, dwell(links, state, parity))
    counts = ladder.quadratures(rng, 0, abs(z), np.angle(z), N)
    amplitude = abs(complex(counts[2]-counts[0], counts[3]-counts[1]))/N
    deficit = 1-max(0., amplitude-2*sqrt(2)*RADIUS)**2
    if deficit < 0:
        raise ArithmeticError("Dwell visibility exceeds unity outside the counting interval")
    imbalance = max(0., abs(2*hits/N-1)-2*RADIUS)
    # Both generators have spectral width at most five after common shifts.
    return dict(positive_ports=np.flatnonzero(positive).tolist(), hits=hits, counts=counts,
                imbalance_lower=imbalance,
                ordinary_spread_floor=(sqrt(5)-1)*imbalance/4,
                spread_upper=2.5*sqrt(deficit)/sin(2.5))


def price(rng, parts):
    # After selection compare a hold at B with returning to A and keeping
    # its uniform mode. On this latter path only the occupied gateway passes.
    prob = float(np.prod([part["gateway"]/12 for part in parts]))
    field = sum(part["field"] for part in parts)
    cross = np.prod([complex(*part["signal"]) for part in parts])*np.exp(-1j*field)
    zero = ladder.quadratures(rng, 0, sqrt(prob), 0, N)
    wait = ladder.quadratures(rng, 0, abs(cross), -np.angle(cross), N)
    # Round only the rejection sampler's probability, in units of the
    # ordinary return (one of 12 gateways, then a 1/12 overlap per arm).
    # Last-bit changes here can shift the RNG stream for the next pair.
    scale = 144 ** len(parts)
    draw_probability = round(prob * scale, 10) / scale
    refused = int(rng.negative_binomial(8*N, draw_probability))
    return dict(keep=prob, refused=refused, zero=zero, wait=wait,
                energy=ladder.difference(zero, wait, field, 1, N))


def run():
    rng = np.random.default_rng(ladder.source.route.LEAD+9)
    neutral_rng = np.random.default_rng(ladder.source.route.LEAD+10)
    bearing_rng = np.random.default_rng(ladder.source.route.LEAD+11)
    shifts = wiring()
    data = {}
    for key, (_, slot, ports) in ladder.source.RECEIVERS.items():
        field = ladder.prepare(key)
        site = ports[slot]
        cases = {}
        for tag, links, parity in [("plain", shifts*0, 1), ("even", shifts, 0), ("odd", shifts, 1)]:
            p, v = select(links, site, parity)
            rates = turn_test(links, site, v, parity)
            counts = rng.binomial(N, np.clip(rates, 0, 1))
            frequencies = counts[:2]/N
            if frequencies[0] <= RADIUS:
                raise ArithmeticError("Unresolved opposite port")
            ratio = [(frequencies[1]+s*RADIUS)/(frequencies[0]-s*RADIUS) for s in (-1, 1)]
            trials = 2**32
            partner = int(rng.binomial(trials, .5))
            selected = int(rng.binomial(partner, p))
            cross = return_signal(links, v, parity, site)
            part = dict(gateway=float(np.linalg.norm(v[:, site])**2),
                        signal=[cross.real, cross.imag],
                        field=field, selection=p, counts=counts.tolist(), ratio=ratio,
                        trials=trials, partner=partner, selected=selected)
            part["clock"] = price(rng, [part])
            part["hemisphere"] = hemisphere(bearing_rng, links, v, parity, site)
            if tag == "odd":
                # Trigger the same contact on a neutral upper. With the
                # lower held at H, the A-B electric translation vanishes.
                neutral = ladder.source.route.swap_term(4, 0).flux**2/36
                part["neutral"] = price(neutral_rng, [dict(part, field=neutral)])
            cases[tag] = part
        data[key] = cases
    paired = [dict(keys=[a, b], **price(rng, [data[a]["odd"], data[b]["odd"]]))
              for a, b in combinations(data, 2)]
    return dict(single=data, pairs=paired)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
