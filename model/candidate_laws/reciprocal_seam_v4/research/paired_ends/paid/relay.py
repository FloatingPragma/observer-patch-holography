"""Signed terminal records on the enrolled holders, with uniform unused colours."""

from hashlib import sha256
from itertools import combinations
import json
from math import pi

import numpy as np

from ....openwave.row_26 import colour_ruler as ruler
from ....openwave.row_26 import seven_registration as reg

NAMES = "GDHICEF"
PAIRS = tuple(map("".join, combinations(NAMES, 2)))
ADDRESSES = dict(zip(reg.LABELS, reg.KEYS, strict=True), H=1549354375, I=1549354418)
DIGEST = "05438a78febc2f6fd4efb61b51adfd4baeda35f8d682c46c5eda2c45011de6f5"
TRIALS = 2**48
SEED = 4077605828


def registration():
    raw = reg.OUT.read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != DIGEST:
        raise ValueError("The enrolled contacts differ")
    info = json.loads(raw)
    layers = reg.verify(info)
    layers[0].append("GI")
    layers.append(["GH"])
    for edge in ("GH", "GI"):
        slot, = (s for s in info["records"][-1]["slots"] if s["neighbour"] == ADDRESSES[edge[1]])
        if slot["rank"] != slot["reverse"] or slot["rank"] == 0:
            raise ValueError("Missing reciprocal contact")
    ports = ruler.ports()
    for name, via in ("CD", "ED", "FB"):
        station = info["records"][reg.LABELS.index(name)]
        slot, = (s for s in station["slots"] if s["neighbour"] == ADDRESSES[via])
        ports[name] = slot["port"]
    return layers[3:]+layers[:3], ports


def first_path(layers, sender, receiver):
    """Trace a single active input through the first arrival or refuse the reduction."""
    affected = {sender}
    visits = []
    for stop, layer in enumerate(layers*3, 1):
        for edge in layer:
            live = affected.intersection(edge)
            if live:
                visits.append((edge, live))
                affected.update(edge)
        if receiver in affected:
            break
    else:
        raise ValueError("No arrival in three periods")
    path = []
    at = receiver
    for edge, live in reversed(visits):
        if at in edge:
            if len(live) != 1:
                raise ValueError("Two affected inputs require a joint calculation")
            before, = live
            path.append((edge, before == at))
            at = before
    if at != sender:
        raise ValueError("No unique source")
    return stop, path[::-1]


def frequencies(path, pulse, a, b, angle):
    """Read the three signs after actual two-site colour turns along the path."""
    inputs = pulse[a] @ ruler.COLOUR @ pulse[a].conj().T
    turn = np.cos(angle)*np.eye(9)+1j*np.sin(angle)*ruler.SWAP
    for _, retained in path:
        joint = turn @ np.kron(inputs, ruler.MIXED) @ turn.conj().T
        matrix = joint.reshape((-1, 3, 3, 3, 3))
        inputs = np.trace(matrix, axis1=2, axis2=4) if retained else np.trace(
            matrix, axis1=1, axis2=3)
    receivers = pulse[b] @ ruler.COLOUR @ pulse[b].conj().T
    plus, minus = [np.einsum("aji,aij->a", r, inputs).real.mean()
                   for r in (receivers, receivers.conj())]
    return np.array([plus, minus, 1-plus-minus])


def survey(rng, *, reverse=False, angle=pi/4):
    layers, ports = registration()
    settings = [ruler.turns(ports, theta) for theta in (0, pi/2, pi)]
    if reverse:
        for pulse in settings:
            pulse["C"] = pulse["C"].conj().T
    rows = {}
    for pair in PAIRS:
        stop, path = first_path(layers, *pair)
        probabilities = [frequencies(path, pulse, *pair, angle) for pulse in settings]
        rows[pair] = dict(stop=stop, counts=[rng.multinomial(TRIALS, p) for p in probabilities])
    return rows
