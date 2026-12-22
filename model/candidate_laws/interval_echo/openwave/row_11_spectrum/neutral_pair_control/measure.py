"""Read a supplied neutral pair across a live gateway in the settled L202 chamber."""

import argparse
from collections import deque
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.stats import beta

from ..settled_pair_search import measure as base

HERE = Path(__file__).resolve().parent
SEEDS = (2026124201, 2026124223)
TIMES = (0.25, 0.5, 1.0, 2.0, 4.0)
SHOTS = 2**28
ORDER = 32
SUBSTEPS = 16


def taylor_comparison(h, initial):
    """Independent fixed-step centered power series on the same invariant sector."""
    scaled = h * (-1j / SUBSTEPS)
    state = initial.copy()
    outputs = []
    ticks = {round(t * SUBSTEPS) for t in TIMES}
    for tick in range(1, max(ticks) + 1):
        term = state
        advanced = state.copy()
        for n in range(1, ORDER + 1):
            term = (scaled @ term) / n
            advanced += term
        state = advanced
        if tick in ticks:
            outputs.append(state)
    return outputs


def shortest_order(matrix, start, destinations):
    """Count shortest exchange paths to any complete receiver word."""
    queue = deque([start])
    distance, count = {start: 0}, {start: 1}
    completed = []
    while queue:
        a = queue.popleft()
        depth = distance[a]
        if completed and depth > distance[completed[0]]:
            break
        if a in destinations:
            completed.append(a)
        for b in matrix.indices[matrix.indptr[a] : matrix.indptr[a + 1]]:
            if b == a:
                continue
            if b not in distance:
                distance[b], count[b] = depth + 1, 0
                queue.append(b)
            if distance[b] == depth + 1:
                count[b] += count[a]
    return distance[completed[0]], [count[a] for a in completed]


def interval(successes, trials, tail):
    # Exact binomial limits applied to the both-collector bin.
    low = beta.ppf(tail, successes, trials - successes + 1) if successes else 0.0
    high = (
        beta.ppf(1 - tail, successes + 1, trials - successes)
        if successes < trials
        else 1.0
    )
    return [float(low), float(high)]


def run():
    source, adj, degree, writes, exterior = base.chamber()
    owners = [int(owner) for owner, _ in source["labels"]]
    edges = [
        (a, int(b))
        for a, owner in enumerate(owners)
        if owner == 0
        for b in np.flatnonzero(adj[a])
        if owners[b] != 0
    ]
    p, receiver_gateway = min(edges)
    q = min(int(b) for b in np.flatnonzero(adj[p]) if owners[b] == 0)
    _, matrix, words = base.make_matrices(adj, degree, writes, exterior, 0)
    start = words.index((p, q))
    receiver = owners[receiver_gateway]
    tags = np.array(
        [(owners[v] == receiver) + 2 * (owners[e] == receiver) for v, e in words]
    )
    target = set(np.flatnonzero(tags == 3).tolist())
    assert len(target) == 12 * 11 and tags[start] == 0
    onset, routes = shortest_order(matrix, start, target)

    lo, hi = base.envelope(matrix)
    center = (lo + hi) / 4
    h = matrix.astype(float) / 2 - center * sparse.eye(len(words), format="csr")
    initial = np.zeros(len(words), dtype=complex)
    initial[start] = 1.0
    independent = taylor_comparison(h, initial)
    truncation_bound = (
        2
        * max(TIMES)
        * SUBSTEPS
        * ((hi - lo) / (4 * SUBSTEPS)) ** (ORDER + 1)
        / factorial(ORDER + 1)
    )
    max_disagreement = 0.0
    labs = [np.random.default_rng(s) for s in SEEDS]
    phases = []
    for time, separate in zip(TIMES, independent, strict=True):
        amplitude = expm_multiply((-1j * time) * h, initial)
        max_disagreement = max(
            max_disagreement, float(np.linalg.norm(amplitude - separate))
        )
        Born = np.bincount(tags, weights=abs(amplitude) ** 2, minlength=4)
        np.testing.assert_allclose(Born.sum(), 1.0, atol=2e-12, rtol=0)
        banks = [lab.multinomial(SHOTS, Born / Born.sum()).tolist() for lab in labs]
        phases.append(
            {
                "time": time,
                "probability": Born.tolist(),
                "counts": banks,
                "both_interval_99_simultaneous": [
                    interval(b[3], SHOTS, 0.01 / (2 * (len(TIMES) + 2) * len(labs)))
                    for b in banks
                ],
            }
        )
    assert max_disagreement < 5e-12 and all(b[3] > 0 for b in phases[-1]["counts"])

    # Parking every exit of the source owner leaves the same prepared material
    # inside and gives the receiver no live path to either nonunit load.
    cut = adj.copy()
    for a, b in edges:
        cut[a, b] = cut[b, a] = 0
    _, cut_matrix, cut_words = base.make_matrices(
        cut, degree, writes + edges, exterior, 0
    )
    assert cut_words == words
    shifted = cut_matrix.astype(float) / 2 - center * sparse.eye(
        len(words), format="csr"
    )
    cut_state = expm_multiply((-1j * TIMES[-1]) * shifted, initial)
    assert np.count_nonzero(cut_state[tags > 0]) == 0
    return {
        "level": 202,
        "source_labels": [source["labels"][i] for i in (p, q)],
        "receiver_owner": str(receiver),
        "receiver_gateway": source["labels"][receiver_gateway],
        "candidate_words": len(words),
        "receiver_words": len(target),
        "readout": ["neither", "vacancy_only", "excess_only", "both"],
        "seeds": SEEDS,
        "shots_per_station": SHOTS,
        "clock_appointments": phases,
        "positive_path_certificate": {
            "first_amplitude_order": onset,
            "shortest_path_counts_per_terminal_word": routes,
            "leading_probability_numerator": sum(c * c for c in routes),
            "leading_probability_denominator": (2**onset * factorial(onset)) ** 2,
        },
        "numerical_crosscheck": {
            "taylor_step": 1 / SUBSTEPS,
            "taylor_order": ORDER,
            "analytic_series_truncation_bound_in_vector_norm": truncation_bound,
            "maximum_observed_vector_disagreement": max_disagreement,
        },
        "controls_at_final_appointment": {
            "source_off": [[SHOTS, 0, 0, 0]] * len(labs),
            "source_owner_exits_parked": [[SHOTS, 0, 0, 0]] * len(labs),
            "parked_exit_count": len(edges),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "records.json"
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        with path.open("x") as out:
            out.write(data)
    elif json.loads(data) != json.loads(path.read_text()):
        raise ValueError("Neutral pair control differs from its receipt")
    for row in result["clock_appointments"]:
        print(row["time"], row["probability"][3], [b[3] for b in row["counts"]])


if __name__ == "__main__":
    main()
