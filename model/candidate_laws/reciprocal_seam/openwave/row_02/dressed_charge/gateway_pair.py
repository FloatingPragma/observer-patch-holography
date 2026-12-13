"""A sharp birth can feed a confined two-owner exchange line on a tuned replica."""
import argparse
from itertools import combinations
import json
from math import asin, atan2, log, sqrt
from urllib.request import Request, urlopen

import numpy as np
from scipy.linalg import expm

from model.executable_model.carrier import CELL_SEAMS
from . import guarded_scale as route
from ..catalogue_balance import listeners as src

# Source id, A ports, H ports and the two slots on their shared seam.
GATES = (
    (79044080123329, (8, 0, 2), (1, 10, 3), 2, 0),
    (79044661207247, (0, 2, 8), (1, 10, 3), 0, 2),
    (79044661257994, (2, 8, 0), (3, 1, 10), 2, 0),
    (79044831427069, (0, 2, 8), (10, 3, 1), 2, 0),
    (79044831447604, (8, 0, 2), (1, 10, 3), 2, 0),
)
# Source route slot, receiver slot and B's port row in the same order.
RECEIVERS = {
    79044080123329: (1, 0, (3, 1, 10)),
    79044661207247: (1, 0, (1, 10, 3)),
    79044661257994: (1, 2, (3, 1, 10)),
    79044831427069: (1, 0, (1, 10, 3)),
    79044831447604: (1, 1, (10, 3, 1)),
}
DATA = "https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level202-r7904/"
LDC = "https://ldc.floatingpragma.ai/LSS/data/"
STEPS = 2**20
N = 2**34
RADIUS = sqrt(log(2*200/.01)/(2*N))+1e-9


def leads():
    route.booking()
    receipt = route.checked(route.CATALOGUE/"route.json", route.ROUTE)
    rows = {r["id"]: r for r in receipt["selected"] if r["sharpThirds"] == -3}
    if set(rows) != {g[0] for g in GATES} or receipt["manifest"] != src.MANIFEST:
        raise ValueError("Different negative apertures")
    return rows


def verify_source(fetch):
    """Read only one authenticated port block per aperture."""
    rows = leads()
    src.checked(fetch(DATA+"manifest.json"), src.MANIFEST)
    index = json.loads(src.checked(fetch(LDC+"observer-directory/index.json"), src.INDEX))
    filename = "data/excitations/level202-r7904-weak-two-hop.json"
    digest = route.checked(route.CATALOGUE/"route.json", route.ROUTE)["files"][filename]
    raw = json.loads(src.checked(fetch(LDC+filename[5:]), digest))
    for key, a, h, i, j in GATES:
        block = index["block"]
        left, right = rows[key]["rows"][:2]
        k = left//block
        buf = src.checked(fetch(DATA+"material/ports.u8", k*3*block, 3*block),
                          index["blocks"]["ports.u8"][k])
        receiver = rows[key]["rows"][2]
        send, receive, dest = RECEIVERS[key]
        for number, ports in [(left, a), (right, h), (receiver, dest)]:
            p = 3*(number % block)
            src.require(number//block == k and tuple(buf[p:p+3]) == ports, "Wrong three mouths")
        item, = (r for r in raw["sources"] if r["component_id"] == key)
        b = item["original_birth_and_booking"]
        src.require((send, receive, receiver, 3) ==
                    tuple(b[name] for name in ("source_route_slot", "receiver_slot",
                                               "receiver_row", "booked_outward_thirds")),
                    "Mismatched first delivery")
        src.require((left, right, i, j, a[i], h[j]) ==
                    tuple(b[name] for name in ("source_row", "partner_row", "source_seam_slot",
                                               "second_slot", "source_birth_mouth", "partner_mouth")),
                    "Mismatched strict comparison")


def fetch_public(url, offset=0, size=None):
    headers = {"Range": f"bytes={offset}-{offset+size-1}"} if size else {}
    with urlopen(Request(url, headers=headers), timeout=60) as response:
        return response.read((size or 18_000_000)+1)


def apparatus(gate, opening, left, right):
    """Exact generator in 48ths. Local contact gains are in twelfths."""
    _, a, h, i, j = gate
    start, peer = a[i], h[j]+12
    exits = [x for x in a if x != start]+[12+x for x in h if 12+x != peer]
    eye = np.eye(24, dtype=np.int64)
    cell = sum(np.outer(eye[u, :12]-eye[v, :12], eye[u, :12]-eye[v, :12])
               for u, v in CELL_SEAMS)
    price = route.swap_term(5, 4, opening).flux
    difference = (price**2-opening**2)//3
    if 3*difference != price**2-opening**2:
        raise ValueError("Field price outside the register")
    link = eye[start]-eye[peer]
    h48 = np.kron(np.diag([2*left, 2*right]), cell)+24*np.outer(link, link)
    h48[12:, 12:] += 4*difference*np.eye(12, dtype=np.int64)
    return h48, exits, start, peer


def capture(gate, opening, left, right):
    h48, exits, start, peer = apparatus(gate, opening, left, right)
    flight = expm(-1j*h48/144)
    follow = flight.copy()
    follow[exits] = 0
    v = np.linalg.matrix_power(follow, STEPS)[:, start]
    keep = float(np.linalg.norm(v)**2)
    if keep < 1e-12:
        return keep, None
    v /= sqrt(keep)
    odd = [sum(abs(v[u+k]-v[w+k])**2 for u, w in CELL_SEAMS)/60 for k in (0, 12)]
    flags = [*odd, float(np.linalg.norm(v[12:])**2), abs(v[start]-v[peer])**2/2,
             abs(v[start]+v[peer])**2/2]
    return keep, (flags, np.vdot(v, flight@v))


def decode(counts, opening, left, right):
    if len(counts) != 5 or any(type(c) is not int or not 0 <= c <= N for c in counts):
        raise ValueError("Incomplete junction counters")
    weights = np.array([30*left/12, 30*right/12, (2*opening+3)/12, 1., 0.])
    energy = float(weights@(np.array(counts)/N))
    radius = float(abs(weights).sum()*RADIUS)
    return [energy-radius, energy+radius]


def clock(amplitude, rng):
    counts = rng.binomial(N, (1+np.array([amplitude.real, -amplitude.imag]))/2).tolist()
    x, y = 2*np.array(counts)/N-1
    radius = 3*asin(2*sqrt(2)*RADIUS/.999)
    if np.hypot(x, y) < .999+2*sqrt(2)*RADIUS:
        raise ValueError("Unresolved clock")
    return dict(counts=counts, energy=[3*atan2(y, x)+s*radius for s in (-1, 1)])


def compact_word(gate):
    """Integer amplitudes from the six antipodal pairs in each chamber."""
    _, a, h, i, j = gate
    adjacency = np.zeros((12, 12), dtype=int)
    for u, v in CELL_SEAMS:
        adjacency[u, v] = adjacency[v, u] = 1
    opposite = np.argmin(np.eye(12)+adjacency+adjacency@adjacency, axis=1)
    result = []
    for ports, slot in ((a, i), (h, j)):
        p = list(ports)
        source = p.pop(slot)
        w = np.full(12, -1)
        w[p] = w[opposite[p]] = 0
        w[source] = w[opposite[source]] = 3
        result.extend(w)
    return np.array(result)


def close_pair(gate, opening, left, right, rng):
    """Symmetric product on distinct ports. A new prepared comparison."""
    amp = compact_word(gate)
    pairs = list(combinations(range(24), 2))
    basis = {pair: j for j, pair in enumerate(pairs)}
    v = np.array([amp[i]*amp[j] for i, j in pairs], float)
    v /= np.linalg.norm(v)

    def odd(a, b):
        swap = {a: b, b: a}
        order = [basis[tuple(sorted((swap.get(x, x), swap.get(y, y))))] for x, y in pairs]
        return np.linalg.norm(v-v[order])**2/4

    _, _, start, peer = apparatus(gate, opening, left, right)
    rates = [sum(odd(u+k, w+k) for u, w in CELL_SEAMS)/30 for k in (0, 12)]
    rates.append(odd(start, peer))
    counts = rng.binomial(N, rates).tolist()
    numbers = [int(u >= 12)+int(w >= 12) for u, w in pairs]
    field = rng.multinomial(N, np.bincount(numbers, weights=v**2)).tolist()
    weights = np.array([30*left/12, 30*right/12, 1., (2*opening+3)/12, (opening+3)/3])
    price = float(weights@np.array(counts+field[1:])/N)
    radius = float(abs(weights).sum()*RADIUS)
    return dict(counts=counts, field=field, energy=[price-radius, price+radius])


def exchange_route(gate, labels=None):
    """Compile a whole-chamber interchange into signed full swaps on the two cells."""
    _, a, h, i, j = gate
    start, peer = a[i], 12+h[j]
    word = compact_word(gate) if labels is None else labels
    # Pair ports with identical coefficients. Use one shared physical seam.
    edges = [(x+k, y+k) for k in (0, 12) for x, y in CELL_SEAMS]+[(start, peer)]
    order = [*np.argsort(word[:12], kind="stable")]
    targets = np.argsort(word[12:], kind="stable")+12
    if not np.array_equal(word[order], word[targets]):
        raise ValueError("Chamber coefficients do not match")
    route_edges = []
    for u, v in zip(order, targets, strict=True):
        paths = {int(u): []}
        queue = [int(u)]
        for site in queue:
            for x, y in edges:
                if x == site or y == site:
                    other = y if site == x else x
                    if other not in paths:
                        paths[other] = paths[site]+[(x, y)]
                        queue.append(other)
        path = paths[int(v)]
        route_edges.extend(path+path[-2::-1])
    return route_edges


def field_test():
    from . import supplier_echo

    q1, q2 = supplier_echo.check(single_bridge=True)
    lo, hi = supplier_echo.visibility_bounds(q1, q2, kick_squared=9)
    return dict(visibility=[lo, hi], minimum_bridge_odd=[3*(1-hi)/16, 3*(1-lo)/16],
                minimum_odd_word=[(1-hi)/2, (1-lo)/2],
                exchanges=len(exchange_route(GATES[2])))


def unread_birth():
    """Compare the *unread* strict input to a measured lower on the same pair."""
    from ..pattern_anchor import pattern

    rows = leads()
    results = {}
    for owners, _, raw, flipped, bounds in pattern.predictions():
        gate, = (g for g in GATES if rows[g[0]]["offsets"][:2] == owners)
        key = gate[0]
        opening = rows[key]["birthThirds"]
        right = 11 if opening == 0 else 13
        h, exits, start, peer = apparatus(gate, opening, 12, right)
        step = expm(-1j*h/144)
        step[exits] = 0
        filtered = np.linalg.matrix_power(step, STEPS)
        supplies = (6, 0) if opening == 0 else (0, 6)
        branches = {}
        for term in route.repair_terms(*supplies):
            at = start if term.left == 5 else peer
            if term.flux != opening+3*int(at == peer):
                raise ValueError("Wrong strict phase reference")
            state = branches.setdefault(term.collar, np.zeros(24))
            state[at] += float(term.amplitude)
        phase = np.ones(24)
        phase[peer] = -1
        coherent = sum(np.linalg.norm(filtered@x)**2 for x in branches.values())
        changed = sum(np.linalg.norm(filtered@(phase*x))**2 for x in branches.values())
        marked = sum(np.linalg.norm(filtered*x)**2 for x in branches.values())
        if (raw, flipped) != (-1, 1):
            raise ValueError("Recheck strict comparison")
        if key == route.LEAD:
            bounds = field_test()["visibility"]
        # Fresh terminal projection test. No continued sharp-price dwell
        # on a field superposition is assumed.
        lo, hi = bounds
        results[key] = dict(unread=float(coherent), flipped=float(changed), marked=float(marked),
                            after_one_min=[3*(1-hi)/16, 3*(1-lo)/16],
                            after_one_max=[3*(1+lo)/16, 3*(1+hi)/16])
    if set(results) != set(rows):
        raise ValueError("Incomplete appointment panel")
    return results


def run():
    rows = leads()
    rng = np.random.default_rng(79044661257999)
    data = {}
    for left in (12, 6):
        banks, phases = {}, {}
        for gate in GATES:
            key = gate[0]
            opening = rows[key]["birthThirds"]
            right = left-(1 if opening == 0 else -1)
            keep, (rates, phase) = capture(gate, opening, left, right)
            counts = rng.binomial(N, rates).tolist()
            reference, _ = capture(gate, opening, left, left)
            reversed_gain, _ = capture(gate, opening, left, 2*left-right)
            phases[key] = (keep, phase)
            banks[key] = dict(right=right, opening=opening, pass_rate=keep,
                              other_pass=[reference, reversed_gain],
                              other_counts=rng.binomial(N, [reference, reversed_gain]).tolist(),
                              rejected=int(rng.negative_binomial(7*N, keep)),
                              flags=counts, energy=decode(counts, opening, left, right),
                              hand=clock(phase, rng))
        joint = []
        for i, j in combinations(sorted(phases), 2):
            a, x = phases[i]
            b, y = phases[j]
            joint.append(dict(ids=[i, j], rejected=int(rng.negative_binomial(2*N, a*b)),
                              **clock(x*y, rng)))
        near = {g[0]: close_pair(g, banks[g[0]]["opening"], left,
                                 banks[g[0]]["right"], rng) for g in GATES}
        data[left] = dict(banks=banks, joint=joint, close=near)
    return data


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify-public", action="store_true")
    if cli.parse_args().verify_public:
        verify_source(fetch_public)
    print(json.dumps(dict(preparations=run(), release=field_test(), strict=unread_birth()),
                     allow_nan=False, indent=2))
