"""Move the camera's own charged single through a supplied open detector."""
from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..electric_localization.camera import contacts, end_load, options
from ..measurement_audit.gateway_support import CAMERAS
from . import frame_escape as op

MANIFEST = "7c894e222c2ec37a622f4a294868f983c25a73519d8206b102490abdb2dc2757"
# Nine path addresses, exit, parked reference.
SITES = {
    "row9": (1569296124, 1569296118, 1569296085, 1569296093, 1569296095,
             1569296094, 1569296082, 1569295953, 1569295964, 1569296119, 1569296127),
    "face": (1597173463, 1597173462, 1597173417, 1597173419, 1597173418,
             1597173429, 1597173431, 1597173430, 1597173397, 1597173468, 1597173461),
}
HANDS = {"row9": (1569296022, 1569296028), "face": (1597173341, 1597173338)}


def signed(f, a, b):
    return f[a, b] if a < b else -f[b, a]


def route(adj, start, accept, exclude=(), blocked=()):
    """Bounded search in enrolled gateway order on one camera."""
    seen = {start}
    queue = deque([(start,)])
    while queue:
        path = queue.popleft()
        i = path[-1]
        if accept(i):
            return path
        if len(path) < 24:
            for j in adj(i):
                if j not in seen and j not in exclude and tuple(sorted((i, j))) not in blocked:
                    seen.add(j)
                    queue.append(path+(j,))
    raise ValueError("No short local route")


def camera_bytes(path):
    """Undo an all-CRLF Git checkout before checking the pinned LF blob."""
    data = path.read_bytes()
    if data.count(b"\n") == data.count(b"\r\n"):
        return data.replace(b"\r\n", b"\n")
    return data


def camera(folder, name):
    manifest = camera_bytes(folder/"manifest.json")
    digest, owner = CAMERAS[name]
    data = camera_bytes(folder/(name+".json"))
    if (sha256(manifest).hexdigest() != MANIFEST or sha256(data).hexdigest() != digest
            or json.loads(manifest)["cameras"][name]["sha256"] != digest):
        raise ValueError("Wrong camera or release index")
    raw = json.loads(data)
    if raw["release"] != "20261203-electric-seams-v1" or raw["run"] != "level202-r3000":
        raise ValueError("Wrong source")
    nodes = {r[0]: r for r in raw["nodes"]}
    a, b = SITES[name][:2]
    first, second = nodes[a], nodes[b]
    s, t = first[4].index(b), second[4].index(a)
    if (owner != b or (first[6][s], second[6][t]) != (18, 24)
            or first[7][s] != {"row9": 5, "face": 10}[name]
            or (first[8][s], second[8][t]) != (3, -3)
            or first[8][5:7] != [-3, 0] or second[8][5:7] != [0, -3]
            or end_load(first) != 1 or end_load(second) != 1):
        raise ValueError("Missing sharp transfer to the former vacancy")
    if name == "row9":
        exit_row = nodes[SITES[name][9]]
        u, v = second[4].index(exit_row[0]), exit_row[4].index(b)
        if (second[7][u] != 14 or second[6][u] != 1 or end_load(exit_row) != 0
                or second[8][3:5] != [3, 0] or exit_row[8][3:5] != [-3, 0]
                or (second[8][7], exit_row[8][7]) != (u, v)):
            raise ValueError("Missing vacant booking and return")
    return nodes


def hand(nodes, pair, busy):
    """Disjoint enrolled upper and vacancy for one exchange unit on each replica."""
    i, j = pair
    a, b = nodes[i], nodes[j]
    s, t = a[4].index(j), b[4].index(i)
    if (busy.intersection(pair) or a[5][s] != t or b[5][t] != s
            or a[6][s] != 1 or b[6][t] != 4 or a[7][s] != 19 or b[7][t] != 19
            or (end_load(a), end_load(b), a[8][6], b[8][6]) != (1, 0, 0, 0)
            or any(r[8][u] for r in (a, b) for _, u in contacts(r))):
        raise ValueError("Missing independent neutral hand")
    word, flux = {i: 4, j: 0}, {tuple(sorted(pair)): 0}
    if op.arms.book(word, flux, i, j) or word != {i: 0, j: 4}:
        raise ValueError("Clock transfer changed the electric work")
    return pair


def loop(book, path, supply, change):
    """Send +1 around a cycle, restoring all material and the supply route."""
    transpose = op.arms.source.transpose
    for i, j in transpose(supply):
        book(i, j)
    cycle = [(path[0], path[-1])]+transpose(path[::-1])
    for _ in range(abs(change)):
        for i, j in (cycle[::-1] if change > 0 else cycle):
            book(i, j)
    for i, j in transpose(supply):
        book(i, j)


def prepare(nodes, sites, wind=True):
    """Start from the settled records. The ten cuts and all gates are supplied."""
    def adj(i):
        return tuple(nodes[i][4][s] for _, s in contacts(nodes[i]) if nodes[i][4][s] in nodes)

    def stock(i):
        return options(end_load(nodes[i]), nodes[i][8][6])[0]

    if len(set(sites)) != 11 or len(sites) != 11:
        raise ValueError("Expected distinct detector sites")
    y = sites[1]
    independent = [(sites[i], sites[j]) for i, j in (*op.EDGES[:8], (0, 10))]
    blocked = {tuple(sorted(e)) for e in independent}
    routes = [route(adj, i, lambda v: v == j, blocked=blocked) for i, j in independent]
    network = set(sum(routes, ()))
    # Isolate the recorded lower wherever a real vacancy is off all windings.
    parking = route(adj, y, lambda v: v not in network and stock(v) == 0,
                    exclude={i for i in network if i != y and stock(i) in (5, 6)})
    safe = set(parking)-set(sites)
    links = independent+[(y, sites[9])]
    w = {i: stock(i) for i in sites}
    f = {(a, b): nodes[a][8][nodes[a][4].index(b)] for a, b in map(sorted, links)}
    swaps = []

    def book(i, j):
        if j not in adj(i):
            raise ValueError("Unavailable link")
        for a in (i, j):
            w.setdefault(a, stock(a))
        a, b = sorted((i, j))
        f.setdefault((a, b), nodes[a][8][nodes[a][4].index(b)])
        swaps.append([i, j, op.arms.book(w, f, i, j)])

    def trade(path):
        for i, j in op.arms.source.transpose(path):
            book(i, j)

    def transfer():
        if ({w.get(i, stock(i)) for i in (y, parking[-1])} != {0, 5}
                or any(w.get(i, stock(i)) in (5, 6) for i in parking[1:-1])):
            raise ValueError("Competing charge in the return lane")
        trade(parking)

    def donor(j):
        return j not in sites and j not in safe and w.get(j, stock(j)) == 0

    transfer()
    for i in sites:
        if w[i]:
            trade(route(adj, i, donor, exclude={parking[-1]}))
    transfer()

    # Check what the cuts would read with the lower returned to address 1.
    def flux(i, j):
        return signed(f, i, j) if tuple(sorted((i, j))) in f else nodes[i][8][nodes[i][4].index(j)]

    targets = (-2, -1, -2, -1, -2, -1, -2, 2, 0)
    adjustment = [v-flux(i, j) for v, (i, j) in zip(targets, independent, strict=True)]
    transfer()
    for path, change in zip(routes, adjustment, strict=True):
        if wind and change:
            supply = route(adj, path[0], lambda i: w.get(i, stock(i)) == 1, exclude={parking[-1]})
            loop(book, path, supply, change)
    transfer()
    if wind and ([flux(*e) for e in independent] != list(targets) or flux(y, sites[9]) != -4):
        raise ValueError("Wrong release fields")
    if [w[i] for i in sites] != [0, 5]+[0]*9:
        raise ValueError("Wrong release readings")
    if Counter(w.values()) != Counter(map(stock, w)):
        raise ValueError("Material changed")
    # Independent charge-change test. Check even the incident parked links.
    internal, exterior = set(), set()
    for i, label in w.items():
        row = nodes[i]
        change = 0
        for rank, s in contacts(row):
            j, t = row[4][s], row[5][s]
            peer, m, old = nodes[j], row[6][s], row[8][s]
            mirror = (m & 240) | (m & 3) << 2 | (m >> 2 & 3)
            back = peer[4][t], peer[5][t], peer[6][t], peer[7][t], peer[8][t]
            if back != (i, s, mirror, rank, -old):
                raise ValueError("Mismatched reciprocal records")
            (internal if j in w else exterior).add(tuple(sorted((i, j))))
            change += flux(i, j)-old
        if (sum(row[8][u] for _, u in contacts(row)) != row[8][6]-row[8][5]
                or change != op.arms.source.Q[label]-row[8][6]):
            raise ValueError("Incorrect divergence")
    if not f.keys() <= internal:
        raise ValueError("Unregistered contact")
    # Face shutters stay closed. Pay c4 on every incident link after each booking.
    edges = internal | exterior
    initial = sum(nodes[i][8][nodes[i][4].index(j)]**2 for i, j in edges)
    total, phase = initial, 0
    for _, _, work in swaps:
        total += work
        phase += total
    if total != sum(flux(i, j)**2 for i, j in edges):
        raise ValueError("Electric work does not balance")
    result = dict(start36=initial, final36=total, phase108=phase, owners=len(w),
                  parked_internal=len(internal)-len(op.EDGES), external=len(exterior),
                  parking=parking, swaps=len(swaps), work36=sum(s[-1] for s in swaps),
                  gates_sha256=sha256(json.dumps(swaps).encode()).hexdigest())
    return w, f, result


def release(w, f, sites):
    """Compare every sharp location with the same lower held at the store."""
    w, f = w.copy(), f.copy()
    book = op.arms.book

    def cost():
        return sum(x*x for x in f.values())

    align = book(w, f, sites[1], sites[0])
    if signed(f, sites[0], sites[10]) != 0:
        raise ValueError("Nonzero cost shift on the reference edge")
    park = book(w, f, sites[0], sites[10])
    reference = cost()
    if park != 9 or w[sites[10]] != 5 or signed(f, sites[0], sites[10]) != 3:
        raise ValueError("Wrong stored charge or wire")
    delta = [book(w, f, sites[10], sites[0])]
    if park != -delta[0]:
        raise ValueError("Reference did not reverse")
    for i, j in op.EDGES:
        delta.append(delta[i]+book(w, f, sites[i], sites[j]))
        if w[sites[j]] != 5 or cost() != reference+delta[-1]:
            raise ValueError("Wrong sharp transfer")
        if j == 8:
            for t in range(8, 1, -1):
                book(w, f, sites[t], sites[t-1])
    if align != delta[0]-delta[1]:
        raise ValueError("Wrong alignment work")
    return delta


def confined(delta):
    """Unit gain. Zero exit forces position 1 to vanish, then position 0 fixes E."""
    energy = delta[0]+18
    v = [1, 0, -1]
    for j in range(2, 8):
        v.append(Fraction(delta[j]+36-energy, 18)*v[-1]-v[-2])
    return (delta[8]+18-energy)*v[-1] == 18*v[-2]


def verify(nodes, sites, clock=None):
    w, f, result = prepare(nodes, sites)
    if clock is not None:
        result["neutral_hand"] = hand(nodes, clock, set(w))
    control, g, bare = prepare(nodes, sites, False)
    if not control.keys() <= w.keys() or any(
        v != control.get(i, options(end_load(nodes[i]), nodes[i][8][6])[0]) for i, v in w.items()
    ):
        raise ValueError("Control changed the material")
    delta, unwound = release(w, f, sites), release(control, g, sites)
    np.testing.assert_array_equal(delta, op.field(0))
    if not confined(delta) or confined(unwound):
        raise ValueError("Control does not distinguish the commissioned cuts")
    return dict(result, sites=sites, field36=delta, control36=unwound, control_work36=bare["work36"])


def replay(folder):
    results = {name: verify(camera(folder, name), sites, HANDS[name]) for name, sites in SITES.items()}
    return dict(cameras=results, checks=op.CHECKS, survival_error_denominator=op.integer_bound(1)**2,
                changed_gain_survival_bound_denominator=op.integer_bound(2)**2)


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2))
