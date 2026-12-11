"""Gauss bounds and motion of a screened lower on the complete enrolled spheres."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import spsolve

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_22.relaxed_potential import FlowMinimum, SCALE
from ...row_31.loop_phase import loop_phase

RUNS = Path(__file__).resolve().parents[3] / "runs"
TREE = ((0, 1), (0, 2), (0, 3), (1, 4), (1, 5))
START = (5, 1, 2, 3, 0, 0)
TARGETS = [(i, 5, 0, 0, j, k) for i, j, k in permutations((1, 2, 3))]
STAR = F(1, 12)
GAP = F(1, 108)


def _check(test, reason):
    if not test:
        raise ValueError(reason)


def enrolled(level):
    raw = (RUNS / "manifest.json").read_bytes()
    _check(sha256(raw).hexdigest() == loop_phase.MANIFEST_SHA256, "run manifest")
    meta = json.loads(raw)
    _check(meta["release"] == loop_phase.RELEASE, "wrong release")
    run = next(r for r in meta["runs"] if r["level"] == level)
    archive = RUNS / run["archive"]
    _check(sha256(archive.read_bytes()).hexdigest() == run["archive_sha256"], "journal")
    with np.load(archive, allow_pickle=False) as data:
        peers, reverse = data["neighbors"], data["reverse"]
        rows, electric = data["primary_rows"], data["electric"]
    _check(sha256(rows.tobytes()).hexdigest() == run["primary_rows_sha256"], "rows")
    digest = run["electric_summary"]["electric_sha256"]
    _check(sha256(electric.tobytes()).hexdigest() == digest, "electric readings")
    status = rows[:, 4:7] >> 4
    active = status != 3
    ids = np.arange(len(peers))[:, None]
    np.testing.assert_array_equal(peers[peers, reverse], np.broadcast_to(ids, peers.shape))
    np.testing.assert_array_equal(active[peers, reverse], active)
    _check(
        (peers[10, 1], peers[11, 1], rows[10, 0], rows[11, 0]) == (11, 10, 2, 0)
        and status[10, 1] == status[11, 1] == 1
        and electric[10, 1] == electric[11, 1] == 0
        and (electric[10, 6], electric[11, 6]) == (-3, 0)
        and rows[13, 1] == 0 and active[[10, 13]].all(),
        "different 10-11 birth or vacancy",
    )
    a, slot = np.where(active & (ids < peers))
    edges = list(zip(a.tolist(), peers[a, slot].tolist(), strict=True))
    sites = (10, 13, *sorted(set(map(int, peers[10])) - {13}),
             *sorted(set(map(int, peers[13])) - {10}))
    tree = {tuple(sorted((sites[i], sites[j]))) for i, j in TREE}
    _check(len(set(sites)) == 6 and tree == {e for e in edges if set(e) <= set(sites)},
           "wrong induced aperture")
    return len(peers), edges, sites


def resistance_interval(edges, terminals):
    """Polarize the four-terminal energy into six certified two-terminal solves."""
    low = high = 0
    for i, a in enumerate(terminals[:-1]):
        flow = FlowMinimum(a, edges)
        for b in terminals[i + 1:]:
            lo, hi = flow.bracket(b)
            if i == 0:
                low, high = low + 3 * lo, high + 3 * hi
            else:
                low, high = low - hi, high - lo
    return F(low, 36 * SCALE**2), F(high, 36 * SCALE**2)


def survey(level):
    n, edges, sites = enrolled(level)
    a, b = np.array(edges).T
    d = sparse.csr_matrix(
        (np.tile([1, -1], len(a)), (np.array(edges).ravel(), np.repeat(np.arange(len(a)), 2))),
        shape=(n, len(a)),
    )
    graph = abs(d) @ abs(d.T)
    hops = shortest_path(graph, directed=False, unweighted=True, indices=10)
    connected = np.flatnonzero(np.isfinite(hops))
    far = connected[np.argsort(-hops[connected], kind="stable")[:3]]
    radius = int(min(hops[far]))
    cuts = [int(np.sum((hops[a] <= r) ^ (hops[b] <= r))) for r in range(radius)]
    lower = sum(F(1, 4 * size) for size in cuts)
    lo, hi = resistance_interval(edges, [10, *far.tolist()])
    _check(STAR < lower <= lo <= hi and hi - lo < F(1, 10**8), "resistance certificate")

    # Independent grounded solve with all three returns in a single right hand side.
    q = np.zeros(n)
    q[10], q[far] = -3, 1
    keep = connected[connected != 10]
    rows = d[keep]
    flow = rows.T @ spsolve(rows @ rows.T, q[keep])
    np.testing.assert_allclose(d @ flow, q, atol=1e-10)
    u = flow @ flow / 36
    _check(float(lo) - 1e-10 <= u <= float(hi) + 1e-10, "independent energy")
    for i in (0, 1):
        source = sites[i]
        returns = [sites[j] for j in (1, 2, 3)] if i == 0 else [sites[j] for j in (0, 4, 5)]
        q.fill(0)
        q[source], q[returns] = -3, 1
        star = -d.getrow(source).toarray().ravel()
        np.testing.assert_array_equal(d @ star, q)
        _check(star @ star == 3, "wrong star norm")
    return dict(sites=sites, returns=far.tolist(), radius=radius, lower=lower, far=(lo, hi))


def prepare():
    """Matched replica with an inverse free turn before the strict comparison."""
    mesh = loop_phase.level1_chart()
    c, grad, area = mesh.matrices()
    a, b = mesh.seams.index((10, 11)), mesh.seams.index((8, 11))
    e = -grad[:, 10].copy()
    e[b] += 1  # reverse the colour handoff at 8 and 11
    magnetic = (c.T @ e) / (3 * area)
    terms = repair_terms(6, 0)
    outcomes = Counter()
    for branch in terms:
        field, face = e.copy(), magnetic.copy()
        handoff = swap_term(2, branch.right)
        for index, term in ((a, branch), (b, handoff)):
            field[index] += term.flux
            face -= (c.T @ field) / (3 * area)
            field += c @ face / 3
        word = (branch.left, handoff.left, handoff.right)
        q = np.zeros(len(mesh.owners))
        q[[10, 8, 11]] = [CHARGE_THIRDS[s] for s in word]
        q[[13, 36]] = 1
        np.testing.assert_allclose(grad.T @ field, q, atol=1e-13)
        if word == (5, 4, 2):
            np.testing.assert_allclose(field, -grad[:, 10], atol=1e-13)
            np.testing.assert_allclose(face, 0, atol=1e-13)
        outcomes[word] += F(branch.amplitude**2)
    _check(outcomes == {(5, 4, 2): F(1, 2), (4, 5, 2): F(1, 2)}, "herald")
    return outcomes


def calibrated_star():
    """Compare early and late full exchanges after one record on matched copies."""
    mesh = loop_phase.level1_chart()
    vacuum = loop_phase.Vacuum(mesh)
    _, gradient, _ = mesh.matrices()
    star = tuple(map(int, -gradient[:, 10]))
    results = []
    for stock, other in enumerate((13, 11, 36), start=1):
        index = mesh.seams.index((10, other))
        d = swap_term(5, stock).flux
        kick = mesh.kick(index, 10, d)
        late, early = [(kick, 1)], [(kick, 0)]
        phase = -loop_phase.phase_kappa(mesh, star, late, early) / 18
        visibility = vacuum.visibility(mesh, late, early, 18)
        # In-phase and quadrature arrival probabilities on independent replicas.
        xy = visibility * np.array([np.cos(float(phase)), np.sin(float(phase))])
        probabilities = (1 + xy) / 2
        reading = np.arctan2(*(2 * probabilities[::-1] - 1))
        value = (54 * reading - d*d/2) / d
        _check(phase == F(2, 27) and visibility > 0, "wrong local phase")
        np.testing.assert_allclose(value, -1, atol=1e-12, rtol=0)
        results.append((value, visibility))
    return results


def swap(word, edge):
    i, j = TREE[edge]
    term = swap_term(word[i], word[j])
    result = list(word)
    result[i], result[j] = term.left, term.right
    return tuple(result), term.flux


def booked_control():
    """Shortest scheduled transfers with both centres acting at every record."""
    rounds = [(0,), (1, 3), (1, 4), (2, 3), (2, 4)]
    target = TARGETS[0]
    paths = {START: [()]}
    frontier = [START]
    while frontier and target not in paths:
        new = defaultdict(list)
        for word in frontier:
            for batch in rounds:
                dest = word
                for edge in batch:
                    dest, _ = swap(dest, edge)
                if dest not in paths:
                    new[dest].extend(p + (batch,) for p in paths[word])
        frontier = list(new)
        paths.update(new)
    mesh = loop_phase.level1_chart()
    sites = enrolled(1)[2]
    c, grad, area = mesh.matrices()
    energies = []
    for path in paths[target]:
        word = START
        e, b = -grad[:, 10], np.zeros_like(area)
        immediate = e.copy()
        work = 0.0
        for batch in path:
            for edge in batch:
                word, shift = swap(word, edge)
                a, dest = (sites[i] for i in TREE[edge])
                index = mesh.seams.index(tuple(sorted((a, dest))))
                d = shift if a < dest else -shift
                work += (d * (e[index] - c[index] @ b / 6) + d*d/2) / 18
                e[index] += d
                immediate[index] += d
            b -= (c.T @ e) / (3 * area)
            e += c @ b / 3
        np.testing.assert_array_equal(immediate, -grad[:, 13])
        np.testing.assert_allclose(grad.T @ (e - immediate), 0, atol=1e-12)
        excess = (e @ e + (area*b) @ b - e @ (c @ b) / 3 - 3) / 36
        np.testing.assert_allclose(excess, work, atol=1e-12, rtol=0)
        energies.append((len(path), work))
    return energies


def histories(cutoff=18):
    """Count all ordered words and keep each shortest prefix for the error bound."""
    counts = Counter({START: 1})
    totals = {target: [0] for target in TARGETS}
    paths = {START: [()]}
    for depth in range(1, cutoff + 1):
        pending = Counter()
        fresh = defaultdict(list)
        for word, count in counts.items():
            for bond in range(len(TREE)):
                dest, _ = swap(word, bond)
                pending[dest] += count
                if dest not in paths:
                    fresh[dest].extend(p + (bond,) for p in paths[word] if len(p) == depth - 1)
        paths.update(fresh)
        counts = pending
        _check(sum(counts.values()) == 5**depth, "dropped an exchange word")
        for target in TARGETS:
            totals[target].append(counts[target])
    return totals, paths


def free_error(path, target):
    """Upper bound on the simplex mean generator norm, using integer arithmetic."""
    word = START
    e = [-1, -1, -1, 0, 0]
    total = 0
    for edge in path:
        word, shift = swap(word, edge)
        e[edge] += shift
        excess = F(sum(x*x for x in e) - 3, 36)
        bound = (5 * excess / 4)**2 + 4 * excess
        # Round each square root up to a multiple of 1/1000.
        n = isqrt(int(10**6 * bound))
        total += n + int(n*n < 10**6 * bound)
    _check(word == target and e == [1, 0, 0, -1, -1], "residual circulation")
    return F(total, 1000 * (len(path) + 1))


def release(totals, paths, records, gain):
    """Bound intact transfer under five simultaneous exchange terms, no route."""
    t = F(records, 3)
    z = t * gain / 2
    low = high = F(0)
    for target in TARGETS:
        counts = totals[target]
        first = next(n for n, count in enumerate(counts) if count)
        _check(len(paths[target]) == counts[first], "shortest words")
        average = sum(free_error(p, target) for p in paths[target]) / counts[first]
        leading = counts[first] * z**first / factorial(first)
        tail = sum(c * z**n / factorial(n) for n, c in enumerate(counts) if n > first)
        end = len(counts)
        _check(0 < 5*z < end + 1, "unresolved Dyson tail")
        tail += (5*z)**end / factorial(end) / (1 - 5*z / (end + 1))
        low += max(0, leading * (1 - t * average) - tail)**2
        high += (leading + tail)**2
    return low, min(1, high)


def report():
    for level in range(1, 5):
        result = survey(level)
        print(level, result["sites"], result["returns"], result["radius"],
              float(result["lower"]), tuple(map(float, result["far"])))
    print("Preparation", prepare())
    print("Local readings and visibilities", calibrated_star())
    print("Booked control", booked_control())
    totals, paths = histories()
    for gain in (F(1), F(1, 2), F(1, 4096)):
        print("Gain", gain, "all-time outside bound", float(min(1, 5 * gain / (2 * GAP))))
        for records in (1, 2, 3):
            lo, hi = release(totals, paths, records, gain)
            if records <= 2:
                _check(0 < lo < hi < 1, "transfer unresolved")
            print(records, float(lo), float(hi))


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
