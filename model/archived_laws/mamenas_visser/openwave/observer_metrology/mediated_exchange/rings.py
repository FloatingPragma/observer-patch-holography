"""Material routes, pinned sources and travelling few-mark energies on finite cycles."""

from collections import deque
from itertools import combinations, pairwise
import math

import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from model.executable_model import carrier
from .instrument import SEEDS, draw

LENGTHS = (5, 10, 20)
ANSATZ_SHOTS = 2**42
CAP = 768


def find_cycle(adj, n):
    def go(word):
        if len(word) == n:
            return word if word[0] in adj[word[-1]] else None
        for v in sorted(adj[word[-1]] - set(word)):
            seq = go(word + [v])
            if seq is not None:
                return seq
        return None

    return go([0])


def mediator_path(board, a, b, blocked):
    allowed = {
        v for v in range(board.n) if v // 12 in (a // 12, b // 12) and v not in blocked
    }
    start = sorted(set(board.neighbours[a]) & allowed)
    finish = set(board.neighbours[b]) & allowed
    parents = dict.fromkeys(start)
    q = deque(start)
    while q:
        x = q.popleft()
        if x in finish:
            path = []
            while x is not None:
                path.append(x)
                x = parents[x]
            return path[::-1]
        for y in sorted((set(board.neighbours[x]) & allowed) - parents.keys()):
            parents[y] = x
            q.append(y)
    raise ValueError("no mediator path between the occupied ports")


def layouts():
    board = carrier.federation(0)
    external = {i for x in board.external for i in x}
    data = [
        min(x for x in range(12 * i, 12 * i + 12) if x not in external)
        for i in range(board.cells)
    ]
    adj = {i: set() for i in range(board.cells)}
    for a, b in board.external:
        i, j = a // 12, b // 12
        adj[i].add(j)
        adj[j].add(i)
    rings = {}
    for n in LENGTHS:
        cycle = find_cycle(adj, n)
        hosts = [data[i] for i in cycle]
        edges = []
        for a, b in pairwise(hosts + [hosts[0]]):
            path = mediator_path(board, a, b, set(hosts))
            assert path[0] in board.neighbours[a] and path[-1] in board.neighbours[b]
            assert all(y in board.neighbours[x] for x, y in pairwise(path))
            free = (
                set(range(12 * (a // 12), 12 * (a // 12) + 12)) - set(path) - set(hosts)
            )
            hand = next((x, y) for x, y in board.seams if x in free and y in free)
            ref = min(free - set(hand))
            edges.append(
                {
                    "data": [a, b],
                    "mediator_out_then_retrace": path,
                    "hand_seam": hand,
                    "reference": ref,
                }
            )
        rings[n] = {"cells": cycle, "hosts": hosts, "edges": edges}
    return rings


def shift(m, n):
    return ((m << 1) & ((1 << n) - 1)) + (m >> (n - 1))


def hamiltonian(n, words):
    idx = {w: j for j, w in enumerate(words)}
    rows = []
    cols = []
    val = []
    for j, w in enumerate(words):
        for i in range(n):
            b = (i + 1) % n
            if ((w >> i) ^ (w >> b)) & 1:
                rows.extend([j, j])
                cols.extend([j, idx[w ^ (1 << i) ^ (1 << b)]])
                val.extend([0.5, -0.5])
    return sparse.csr_matrix((val, (rows, cols)), shape=(len(words), len(words)))


def levels(n, r):
    words = sorted(sum(1 << i for i in picks) for picks in combinations(range(n), r))
    h = hamiltonian(n, words)
    indices = {w: i for i, w in enumerate(words)}
    pending = set(words)
    orbits = []
    while pending:
        x = min(pending)
        orbit = []
        while x in pending:
            orbit.append(indices[x])
            pending.remove(x)
            x = shift(x, n)
        orbits.append(orbit)
    out = []
    for q in range(n):
        rr = []
        cc = []
        zz = []
        dim = 0
        for orbit in orbits:
            d = len(orbit)
            if d * q % n == 0:
                rr.extend(orbit)
                cc.extend([dim] * d)
                zz.extend(np.exp(-2j * np.pi * q * np.arange(d) / n) / math.sqrt(d))
                dim += 1
        basis = sparse.csr_matrix((zz, (rr, cc)), shape=(len(words), dim))
        block = (basis.conjugate().T @ h @ basis).toarray()
        vals, vs = eigh(block, subset_by_index=(0, min(dim - 1, 3)))
        v = basis @ vs[:, 0]
        val = float(vals[0])
        res = float(np.linalg.norm(h @ v - val * v))
        assert res < 1e-12
        if r == 1:
            assert abs(val - (1 - math.cos(2 * math.pi * q / n))) < 3e-14
        # Each random edge read is the same operator the returning clock phases.
        bonds = []
        for j in range(n):
            k = (j + 1) % n
            flipped = [
                indices[w ^ (1 << j) ^ (1 << k)] if ((w >> j) ^ (w >> k)) & 1 else i
                for i, w in enumerate(words)
            ]
            bonds.append(max(0.0, float(np.linalg.norm(v - v[flipped]) ** 2 / 4)))
        assert abs(sum(bonds) - val) < 3e-12
        out.append(
            {
                "energy": max(0.0, val),
                "first_four_levels_or_all": np.maximum(vals, 0),
                "eigen_residual": res,
                "individual_bond_minus": bonds,
            }
        )
    return out


def anchored_count(n, r, at):
    """Compress the measured sum of odd bonds to fixed opposite pin readings."""
    free = [x for x in range(n) if x not in (0, at)]
    words = [(1 << at) + sum(1 << i for i in x) for x in combinations(free, r)]
    idx = {v: i for i, v in enumerate(words)}
    h = np.zeros((len(words), len(words)))
    for i, w in enumerate(words):
        for a in range(n):
            b = (a + 1) % n
            if ((w >> a) ^ (w >> b)) & 1:
                h[i, i] += 0.5
                swapped = w ^ (1 << a) ^ (1 << b)
                if swapped in idx:
                    h[i, idx[swapped]] -= 0.5
    return float(eigh(h, eigvals_only=True, subset_by_index=(0, 0))[0])


def pin_bounds(n, r):
    lower = sum(1 / (2 * (4 * length - 3)) for length in (r, n - r))
    odd = [
        (1 - math.cos(math.pi / length)) / 4
        for length in (r, n - r)
        for _ in range(length)
    ]
    upper = sum(odd)
    exact = min(anchored_count(n, k, r) for k in range(n - 1)) if n <= 10 else None
    if exact is not None:
        assert lower - 1e-12 <= exact <= upper + 1e-12
    return {
        "entangled_lower": lower,
        "twist_upper": upper,
        "twist_edge_minus": odd,
        "exact_small_ring_minimum": exact,
        "local_flip_upper": 1.0,
    }


def parity_read(rng, p, station, routes):
    # One random bond per new launch. In both parity sectors the complete
    # sign/auxiliary-return statistics are supplied by the native five-triplet instrument.
    outputs = station["modes"]["odd_energy_read"]["preparations"]
    even = outputs["even"]["conditional_sign_return_or_fail"]
    odd = outputs["odd"]["conditional_sign_return_or_fail"]
    pe = np.array([v for a in even.values() for v in a])
    po = np.array([v for a in odd.values() for v in a])
    hop_fail = (17 / 18) ** CAP
    # Hop failures are never dropped. For a uniform random bond, the exact
    # response can correlate with its route length. Supply p per edge to the
    # independent enclosures below; the following loss is < 1e-16 per launch.
    probs = np.zeros(10)
    for route, bond in zip(routes, p, strict=True):
        hops = 2 * (len(route["mediator_out_then_retrace"]) - 1)
        timeout = -math.expm1(hops * math.log1p(-hop_fail))
        probs[0] += 80 / 81
        probs[1] += timeout / 81
        probs[2:] += (1 - timeout) * ((1 - bond) * pe + bond * po) / 81
    counts = draw(rng, ANSATZ_SHOTS, probs / len(routes))
    return counts


def run(gates):
    rings = layouts()
    for n, board in rings.items():
        nuclei = {r: levels(n, r) for r in range(1, min(n - 1, 4) + 1)}
        for r, entries in nuclei.items():
            if r < 2:
                continue
            for q, x in enumerate(entries):
                candidates = [
                    (
                        nuclei[a][p]["energy"] + nuclei[r - a][(q - p) % n]["energy"],
                        a,
                        p,
                    )
                    for a in range(1, 1 + r // 2)
                    for p in range(n)
                ]
                f, a, p = min(candidates)
                x.update(
                    fragment_minimum=f,
                    fragment_split=[a, r - a],
                    fragment_windings=[p, (q - p) % n],
                    binding=f - x["energy"],
                )
            assert abs(entries[0]["binding"]) < 1e-12
        board["momentum_spectra"] = nuclei
        board["pinned"] = {r: pin_bounds(n, r) for r in range(1, n // 2 + 1)}
        # Single-site pin and empty-pair floors have explicit all-equal, zero-odd witnesses.
        board["empty_and_one_pin_floors"] = [0, 0, 0]
        board["observers"] = {}
        for seed in SEEDS:
            rng = np.random.default_rng(seed + n)
            momenta = {}
            for r, entries in nuclei.items():
                for q in sorted({0, 1, n // 2}):
                    probs = entries[q]["individual_bond_minus"]
                    momenta[f"{r},{q}"] = parity_read(
                        rng, probs, gates["stations"][str(seed)], board["edges"]
                    )
            twist = {}
            for r in board["pinned"]:
                probs = board["pinned"][r]["twist_edge_minus"]
                twist[r] = parity_read(
                    rng, probs, gates["stations"][str(seed)], board["edges"]
                )
            example = []
            for edge in board["edges"]:
                steps = edge["mediator_out_then_retrace"]
                route = steps + steps[-2::-1] if len(steps) > 1 else steps
                moves = []
                for a, b in pairwise(route):
                    options = rng.choice(
                        7, CAP, p=[4 / 9, 2 / 9, 2 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36]
                    )
                    accepted = np.flatnonzero(options >= 5)
                    moves.append(
                        options[
                            : int(accepted[0]) + 1 if len(accepted) else CAP
                        ].tolist()
                    )
                    assert len(accepted) > 0
                example.append(moves)
            board["observers"][seed] = {
                "candidate_bond_readiness_timeout_then_sign_and_return": momenta,
                "twist_bond_readiness_timeout_then_sign_and_return": twist,
                "one_shuttle_tape_per_routed_bond": example,
            }
    return {
        "shots_per_random_bond_read": ANSATZ_SHOTS,
        "shuttle_attempt_limit": CAP,
        "rings": rings,
    }
