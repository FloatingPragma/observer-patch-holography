"""Transfer a weak doublet coherently over one bridge presented in several directions."""

from functools import cache
import json
from math import log, sqrt

import numpy as np

from . import weak_orbital as w

GATE = w.ob.ladder.source
KEY = GATE.route.LEAD
SEED = KEY+13
# Initial herald and all refusals are included in each direction and basis bank.
SHOTS = 2**42
IDENTITY = np.eye(4)
HADAMARD = np.kron([[1, 1], [1, -1]], [[1, 1], [1, -1]])/2


def booking():
    offsets = GATE.route.booking()[0]
    slot, other, ports = GATE.RECEIVERS[KEY]
    send = next(row[1][slot] for row in GATE.GATES if row[0] == KEY)
    receive = ports[other]
    if (send, receive, w.ob.ladder.prepare(KEY)) != (8, 10, .25):
        raise ValueError("Wrong lower crossing")
    back = GATE.route.swap_term(0, 5, 3)
    if (back.left, back.right, back.flux) != (5, 0, 0):
        raise ValueError("The reverse delivery leaves a field record")
    return offsets[:3], send, receive


def blank(x):
    opposite = w.ob.chamber()[2]
    u = np.full(12, -1/6)
    u[[x, opposite[x]]] += 1
    return sqrt(3/5)*u


def insertion(gateway, u):
    """Use the first proper permutation taking each presented position to the mouth."""
    routes = w.ob.marker.geometry()[1][::2]
    indices, columns = [], []
    order = {word: j for j, word in enumerate(w.WORDS)}
    for i in range(12):
        turn = int(np.flatnonzero(routes[:, i] == gateway)[0])
        indices.append(turn)
        p = routes[turn]
        routed = w.source(gateway, u[np.argsort(p)])
        undo = [order[p[a], *sorted((p[b], p[c]))] for a, b, c in w.WORDS]
        columns.append(routed[undo])
    return np.column_stack(columns), indices


@cache
def projector(parity):
    """Thirty times the unordered-pair projector onto rotation type four and parity."""
    if parity not in (-1, 1):
        raise ValueError("Unknown inversion")
    if parity == -1:
        return w.chamber()[1]
    opposite = w.ob.chamber()[2]
    inverse = [w.PAIRS.index(tuple(sorted((opposite[i], opposite[j])))) for i, j in w.PAIRS]
    unit = np.eye(66, dtype=int)
    central = np.zeros_like(unit)
    for p in w.ob.marker.geometry()[1][::2]:
        rows = [w.PAIRS.index(tuple(sorted((p[i], p[j])))) for i, j in w.PAIRS]
        central += w.ob.character(p)*unit[rows]
    return central+central[inverse]


def line(received, parity, sign):
    """Map all twelve insertions onto the selected weak doublet, including the flag cost."""
    h, _, z = w.chamber()
    selected = projector(parity) @ (z.T@received)/(30*sqrt(66))
    return (selected+sign*(h@selected-10*selected)/sqrt(2 if parity == 1 else 10))/2


def directions():
    """Four orthogonal zero-sum controls on the five neighbours."""
    v = np.zeros((5, 4))
    for j in range(1, 5):
        v[:j, j-1] = 1
        v[j, j-1] = -j
        v[:, j-1] /= sqrt(j*(j+1))
    return v


def transfer(a, b, ports, marked=False):
    """Kraus amplitudes after the direction register's uniform output."""
    branches = [np.outer(a[:, i], b[:, i].conj())/len(ports) for i in ports]
    return branches if marked else [sum(branches)]


def counters(rng, launch, paths, basis):
    """Two observers compare four labels on every accepted pair."""
    load = np.linalg.norm(launch)**2/4
    analyser = launch@basis/sqrt(load)
    # The reference stays at B. Its input amplitudes are half those of the four columns.
    arrivals = [path@launch@basis for path in paths]
    table = sum(abs(analyser.conj().T@image)**2 for image in arrivals)/4
    passed = sum(np.linalg.norm(image)**2 for image in arrivals)/4
    if abs(passed-table.sum()) > 1e-14 or not 0 < passed <= load <= .9:
        raise ArithmeticError("Inconsistent branch weights")
    upper = int(rng.binomial(SHOTS, .5))
    vacant = int(rng.binomial(upper, .9))
    ready = int(rng.binomial(vacant, load/.9))
    arrived = int(rng.binomial(ready, passed/load))
    if not arrived:
        raise ArithmeticError("No complete arrivals")
    counts = rng.multinomial(arrived, (table/passed).ravel()).reshape(4, 4)
    eps = sqrt(log(2048/.01)/(2*arrived))+1e-10
    return dict(upper=upper, vacant=vacant, ready=ready, arrived=arrived, counts=counts.tolist(),
                agreement=float(np.trace(counts)/arrived), radius=eps)


def panel(rng, received, b, sites, sign):
    a = line(received, 1, sign)
    launch = b[:, sites]@directions()/sqrt(5)
    load = np.linalg.norm(launch)**2/4
    if np.linalg.norm(launch.T@launch-load*IDENTITY) > 1e-12:
        raise ArithmeticError("Input filter distorts the reference")
    data = {}
    for name, ports in (("twelve", range(12)), ("five", sites), ("four", sites[:-1]),
                        ("marked", sites), ("dephased", sites)):
        if name == "dephased":
            # The changed law dephases all receiving words before the line flag.
            raw, = transfer(received, b, ports)
            final = line(np.eye(len(w.WORDS)), 1, sign)
            paths = [np.outer(col, row) for col, row in zip(final.T, raw, strict=True)]
        else:
            paths = transfer(a, b, ports, name == "marked")
        success = sum(np.linalg.norm(path@launch)**2 for path in paths)/(4*load)
        rows = [counters(rng, launch, paths, basis) for basis in (IDENTITY, HADAMARD)]
        data[name] = dict(transfer=success, complete=.5*load*success, banks=rows,
                          fidelity_floor=sum(r["agreement"]-r["radius"] for r in rows)-1)
    return dict(load=load, settings=data)


def run():
    offsets, a, x = booking()
    sites = np.flatnonzero(w.ob.marker.geometry()[0][x])
    u = blank(x)
    left, first = insertion(a, u)
    right, second = insertion(x, u)
    rng = np.random.default_rng(SEED)
    even, odd = {}, {}
    for s in (-1, 1):
        even[str(s)] = panel(rng, left, line(right, 1, s), sites, s)
        # Compare the same direction control on the odd lines with unequal gains.
        y = line(right, -1, s)[:, sites]@directions()/sqrt(5)
        odd[str(s)] = np.linalg.eigvalsh(y.T@y).tolist()
    return dict(key=KEY, offsets=offsets, mouths=[a, x], seed=SEED, trials=SHOTS,
                charts=[first, second], five=sites.tolist(), even=even, odd=odd)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
