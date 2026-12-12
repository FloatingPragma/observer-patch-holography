"""Two returned references and the momentum bins of an enrolled neutral tag."""

from fractions import Fraction as F
from itertools import pairwise, product

import networkx as nx
import numpy as np

from .calibrate import check


def controls(graph, occupied, columns):
    strict = {v[k] for v in columns["repair"][0][6] for k in ("left", "right")}
    check(strict == {4, 5}, "Birth products")
    swap = columns["exchange"]
    # The fringe between returned exchange and idle. First use material only.
    overlap = np.zeros((7, 7), dtype=int)
    for a, b in product(range(7), repeat=2):
        (term,) = swap[a][b]
        check((term["left"], term["right"], term["amplitudeHalves"]) == (b, a, 2),
              "Native exchange column")
        overlap[a, b] = int(term["left"] == a and term["right"] == b)
    weight = overlap[:, 1:4].sum(axis=1) - 3*overlap[:, 5]
    q = [swap[0][a][0]["changeThirds"] for a in range(7)]
    check(weight[:6].tolist() == q[:6] and q[4] == 0 and q[5] == -3, "Weak calibration")
    for a, b in product(range(7), repeat=2):
        check(swap[a][b][0]["changeThirds"] == q[b]-q[a], "Transfer including spectators")

    def cycles(path):
        if len(path) == 11:
            if graph.has_edge(path[0], path[-1]) and path[1] < path[-1]:
                yield path
            return
        for v in sorted(graph[path[-1]]):
            if v > path[0] and v not in occupied and v not in path:
                yield from cycles(path + [v])

    ring = next(p for i in sorted(set(graph)-occupied) for p in cycles([i]))
    spare = sorted(set(graph)-occupied-set(ring))[:8]
    # Neutral stock takes each real step. Read its final position and the
    # reciprocal current on each gateway, including the closing gateway.
    loads = [4]+[0]*10
    for j in range(11):
        a, b = j, (j+1) % 11
        (move,) = swap[loads[a]][loads[b]]
        check(graph.has_edge(ring[a], ring[b]) and move["changeThirds"] == 0
              and move["right"] == 4, "Neutral translation")
        loads[a], loads[b] = move["left"], move["right"]
    check(loads == [4]+[0]*10, "Completed circuit")

    # Symbolic path transport verifies the native return on every stock word.
    # A formal input label at each site carries its own initial charge.
    paths = {}
    for u, v in product(spare[:5], sorted(occupied)):
        path = min(nx.all_shortest_paths(graph, u, v))
        word = list(pairwise(path))
        currents = np.zeros((len(path)-1, len(graph)), dtype=int)
        at = list(range(len(graph)))
        for a, b in word + word[:-1][::-1]:
            i = word.index((a, b))
            currents[i, at[b]] += 1
            currents[i, at[a]] -= 1
            at[a], at[b] = at[b], at[a]
        wanted = list(range(len(graph)))
        wanted[u], wanted[v] = v, u
        check(at == wanted and all(row[u] == -1 and row[v] == 1 and
                                    np.count_nonzero(row) == 2 for row in currents),
              "Endpoint swap plus the complete signed current")
        paths[f"{u}-{v}"] = path
    return q, overlap, {"ring": ring, "references": spare,
                         "charge_in_thirds": q[:6], "paths": paths}


def phase_reading(coeff, m, phase, rng):
    """All 22 joint Born probabilities, then a fresh simulated pointer bank."""
    z = np.arange(m)
    angle = 2*np.pi*np.outer(z, z)/m
    fringe = np.cos(angle - phase) @ np.array(coeff, dtype=float)
    probs = np.stack((1+fringe, 1-fringe), axis=1)/(2*m)
    check(probs.min() >= 0 and abs(probs.sum()-1) < 1e-12, "Born normalization")
    counts = rng.multinomial(2**30, probs.ravel()).reshape(m, 2)
    return {"probabilities": probs.round(13).tolist(), "counts": counts.tolist()}


def invert(banks, number, kind):
    """Read only the two signed pointer counts and ring momentum at each phase."""
    def diff(key):
        data = np.array(banks[key][kind])
        return (data[:, 0]-data[:, 1])/data.sum()

    f = (diff("colour") - diff("lower")
         - 1j*(diff("colour90") - diff("lower90"))) * (81/number)
    return len(f)*np.fft.ifft(f).real


def compare(graph, core, letters, cuts, overlap, partner, seed):
    """The sector is fixed by the measured outside label. No landmark is supplied."""
    rng = np.random.default_rng(seed)
    m = 11
    n = len(letters)
    dist = dict(nx.all_pairs_shortest_path_length(graph))
    # Confirm journal distances by independent synchronous unions.
    seen = {i: {i} for i in graph}
    depth = np.zeros((9, 9), dtype=int)
    for t in range(1, len(graph)+1):
        after = {i: seen[i].union(*(seen[j] for j in graph[i])) for i in graph}
        for i, a in enumerate(core):
            for j, b in enumerate(core):
                if b in after[a]-seen[a]:
                    depth[i, j] = t
        if after == seen:
            break
        seen = after
    check(all(len(x) == len(graph) for x in seen.values()) and
          depth.tolist() == [[dist[i][j] for j in core] for i in core]
          and depth.max() <= 5, "Complete ordinal ranges")
    check(all(nx.is_connected(graph.subgraph(core[i:i+3])) for i in (0, 3, 6)),
          "Connected triples")

    def shells(matrix, denom):
        return [F(int(matrix[depth == r].sum()), denom) for r in range(m)]

    # Returned comparison against a fresh isolated stock. A matching letter
    # restores all charges and labels. Otherwise the changed reference is
    # orthogonal to the idle arm. Even at i=j both references must match.
    upper, lower = (overlap[letters, a] for a in (4, 5))
    colour = sum(overlap[letters, a] for a in (1, 2, 3))
    number = 1 + partner
    check(np.all(upper.sum(axis=1) == number) and np.all(lower.sum(axis=1) == 3-number),
          "Birth inventory")
    coeff = {"colour": shells(upper.T @ colour, 3*81*n),
             "lower": shells(upper.T @ lower, 81*n)}
    banks = {}
    for name, profile in coeff.items():
        for suffix, phase in [("", 0), ("90", np.pi/2)]:
            banks[name+suffix] = phase_reading(profile, m, phase, rng)
    recovered = invert(banks, number, "probabilities")
    sampled = invert(banks, number, "counts")
    direct = shells(upper.T @ cuts, 3*n*number)
    exact = [81*(a-b)/number for a, b in zip(*coeff.values())]
    check(direct == exact and sum(direct) == partner, "Independent charged cuts")
    check(np.max(abs(recovered-np.array(direct, float))) < 1e-9, "Momentum inversion")
    # Sixteen banks and eleven radii. The sign times each sine/cosine
    # is a single score in [-1,1]. Budget 0.00015 for each score.
    check(np.max(abs(sampled-recovered)) < .0486/number, "Finite comparison")
    wrong = shells(lower.T @ cuts, 3*n*(3-number))
    # The three weak holders count equally, with neither sign revealed.
    # Minimize among occupied core sites and split ties equally.
    weak = upper + lower
    distances = weak @ (depth**2).T
    winners = distances == distances.min(axis=1, keepdims=True)
    enclosed = cuts @ (depth <= 1).T
    centre = sum(F(int(x), int(y)) for x, y in zip(
        (enclosed*winners).sum(axis=1), winners.sum(axis=1))) / (3*n)
    if not partner:
        check(centre < 0, "Charge-blind weak centre")
    independent = shells(np.outer(upper.sum(axis=0), cuts.sum(axis=0)), 3*n*n*number)
    link_counts = [sum(depth[i, j] == 1 for i in range(9) for j in range(i)
                       if (i//3 == j//3) == same) for same in (True, False)]
    if not partner:
        within, between = map(int, link_counts)
        check(direct[0] == 0 and direct[1] == F(2*(3*within-between), 81) > 0
              and sum(direct[2:]) == -direct[1], "Landmark sign")
        check(not any(independent) and not any(cuts.sum(axis=0))
              and wrong[0] == -1, "Elastic null and alternative centre")
    copied = {k: {"probabilities": np.full((m, 2), 1/(2*m))} for k in banks}
    parked = invert(copied, number, "probabilities")
    check(not any(parked), "Distinguishable routes")
    return {
        "ranges": depth.tolist(), "within_between_links": list(map(int, link_counts)),
        "upper_count": number, "seed": seed, "trials_per_bank": 2**30,
        "pointer_banks": banks, "exact_meter_e": exact, "direct_cut_e": direct,
        "from_simulated_counts_e": sampled.round(8).tolist(),
        "lower_landmark_e": wrong, "independent_landmark_e": independent,
        "three_weak_centre_within_one_e": centre,
        "elastic_mean_sites_e": [F(int(v), 3*n) for v in cuts.sum(axis=0)],
        "copied_route_e": parked.tolist(),
    }
