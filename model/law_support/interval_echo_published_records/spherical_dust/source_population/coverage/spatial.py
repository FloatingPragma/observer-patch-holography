"""An ordinary monitored surveyor predicts the local coincidence profile on all 80 owners."""

import argparse
from collections import deque
from fractions import Fraction as Q
import json
import math

import numpy as np
from scipy import sparse
from scipy.linalg import expm

from . import experiment as ex, law


CAL_SHOTS = 2**18
SITE_SHOTS = 2**17
SEED = 19065000


def excess(b):
    b1, b2, b3, b4 = b
    return (64 * b1 - 16 * b2 + 4 * b3 - b4) / 1024


def material():
    board = ex.federation(1)
    neighbors = [sorted(row) for row in board.neighbours]
    degree = np.array(list(map(len, neighbors)))
    unit = math.lcm(*(int(2 * d) for d in set(degree)))
    chance = np.zeros((board.n, max(degree)), int)
    rows = []
    cols = []
    weights = []
    for u, ns in enumerate(neighbors):
        chance[u, : len(ns)] = ns
        rows.extend([u, *ns])
        cols.extend([u] * (1 + len(ns)))
        weights.extend([unit // 2] + [unit // (2 * len(ns))] * len(ns))
    kernel = sparse.csr_matrix(
        (weights, (rows, cols)), shape=(board.n, board.n), dtype=np.int64
    )
    assert np.all(np.asarray(kernel.sum(axis=0)) == unit)
    h0, h1 = ex.clock.law.local_term_parts()
    i, j = [ex.clock.law.SRC.index(x) for x in ((1, 0), (0, 1))]
    p = expm(-0.5j * np.pi * (h0 + ex.clock.KAPPA * h1))
    np.testing.assert_allclose(
        abs(p[np.ix_([i, j], [i, j])]) ** 2, 0.5, rtol=0, atol=1e-12
    )
    assert np.linalg.norm(np.delete(p[:, [i, j]], [i, j], axis=0)) < 1e-12
    return board, neighbors, degree, unit, chance, kernel, float(abs(p[j, i]) ** 2)


def step(pos, neighbors, degree, probability, rng):
    choice = rng.integers(degree[pos])
    return np.where(rng.random(len(pos)) < probability, neighbors[pos, choice], pos)


def forecast(board, kernel, unit):
    # One column per tested owner. At an odd tick delete exactly the mass
    # visiting that owner. Every surviving walk remains in the denominator.
    count = np.zeros((board.n, board.cells), np.int64)
    count[:12] = 1
    den = 12
    assert 12 * unit**7 < 2**62
    survival = []
    for n in range(1, 8):
        count = kernel @ count
        den *= unit
        if n % 2:
            count[np.arange(board.n), np.arange(board.n) // 12] = 0
            survival.append([Q(int(x), den) for x in count.sum(axis=0)])
    return list(zip(*survival, strict=True))


def coverage_bank(board, neighbors, degree, prob):
    rng = np.random.default_rng(SEED)
    pos = rng.integers(12, size=CAL_SHOTS)
    avoided = np.ones((CAL_SHOTS, board.cells), dtype=bool)
    index = np.arange(CAL_SHOTS)
    shots = []
    for n in range(1, 8):
        pos = step(pos, neighbors, degree, prob, rng)
        if n % 2:
            avoided[index, pos // 12] = False
            shots.append(avoided.sum(axis=0).tolist())
    return list(map(list, zip(*shots, strict=True)))


def endpoint_bank(cell, pulse, neighbors, degree, prob, seed=None):
    rng = np.random.default_rng(SEED + 100 + cell if seed is None else seed)
    pos = rng.integers(12, size=SITE_SHOTS)
    direction = (rng.random(SITE_SHOTS) < pulse[1, 1, 0]).astype(np.int8)
    first = 1 - direction
    age = np.zeros(SITE_SHOTS, dtype=np.int8)
    count = np.zeros(4, dtype=np.int64)
    for n in range(1, law.CAP + 1):
        pos = step(pos, neighbors, degree, prob, rng)
        age += 1
        end = (
            rng.integers(2, size=len(pos)) == 0
            if n < law.CAP
            else np.ones(len(pos), bool)
        )
        read = end | (pos // 12 == cell)
        direction[read] = (
            rng.random(int(read.sum())) < pulse[age[read], 1, direction[read]]
        ).astype(np.int8)
        age[read] = 0
        count += np.bincount(2 * first[end] + direction[end], minlength=4)
        pos, age, first, direction = pos[~end], age[~end], first[~end], direction[~end]
    assert count.sum() == SITE_SHOTS
    return count.tolist()


def distances(board):
    links = [set() for _ in range(board.cells)]
    for a, b in board.external:
        links[a // 12].add(b // 12)
        links[b // 12].add(a // 12)
    seen = {0: 0}
    todo = deque([0])
    while todo:
        a = todo.popleft()
        for b in links[a] - seen.keys():
            seen[b] = seen[a] + 1
            todo.append(b)
    return [seen[i] for i in range(board.cells)]


def run():
    board, adj, degree, unit, neighbors, kernel, walk_p = material()
    pulse, _ = ex.native_apparatus()
    predicted = forecast(board, kernel, unit)
    calibration = coverage_bank(board, neighbors, degree, walk_p)
    distance = distances(board)
    reference = list(ex.archive.posted_words())
    rows = []

    # All 80*4 prefix comparisons and 80*4 joint-word probabilities,
    # plus the contrasts quoted below, share this 1% family error.
    def width(n):
        return math.sqrt(math.log(2 * 1024 / 0.01) / (2 * n))

    for c, b in enumerate(predicted):
        d = excess(b)
        assert (
            0 <= b[3] <= b[2] <= b[1] <= b[0] <= 1 and 3 * b[0] / 64 <= d <= b[0] / 16
        )
        bank = endpoint_bank(c, pulse, neighbors, degree, walk_p)
        assert all(
            abs(x / CAL_SHOTS - float(y)) <= width(CAL_SHOTS)
            for x, y in zip(calibration[c], b, strict=True)
        )
        assert all(
            abs(x / SITE_SHOTS - float(y)) <= width(SITE_SHOTS)
            for x, y in zip(
                bank, [Q(1, 4) + d, Q(1, 4) - d, Q(1, 4) - d, Q(1, 4) + d], strict=True
            )
        )
        rows.append(
            dict(
                cell=c,
                handoffs=distance[c],
                avoidance=list(map(str, b)),
                avoidance_counts=calibration[c],
                endpoint_counts=bank,
                connected=str(d),
            )
        )
    ordinary, _ = ex.exterior_reader.source_counts()["ordinary"]
    gains = [
        m / ordinary
        for m in ex.sphere.mass_lengths(ex.sphere.geometry_tickets(ordinary, ordinary))
    ]

    def load(indices, divisor):
        word = [Q(0)] * 4
        empirical = [Q(0)] * 4
        word[0] = empirical[0] = Q(divisor - len(indices), divisor)
        for i in indices:
            d = excess(predicted[i])
            for j, sign in enumerate((1, -1, -1, 1)):
                word[j] += (Q(1, 4) + sign * d) / divisor
                empirical[j] += Q(rows[i]["endpoint_counts"][j], SITE_SHOTS * divisor)

        def read(w):
            return ex.raw_geometry(
                dict(zip(ex.archive.PAIRS, w, strict=True)), reference
            )

        population = read(word)
        held = read(empirical)
        assert all(
            abs(x - g * (word[2] + 2 * word[3])) < ex.sphere.TOLERANCE
            for x, g in zip(ex.sphere.mass_lengths(population), gains, strict=True)
        )
        return dict(
            cells=len(indices),
            connected=str(sum(excess(predicted[i]) for i in indices) / divisor),
            population_geometry=population,
            held_geometry=held,
        )

    apertures = [
        load([i for i, d in enumerate(distance) if d <= k], board.cells)
        for k in range(max(distance) + 1)
    ]
    far = distance.index(max(distance))
    paired = [load([i], 1) for i in (0, far)]
    differences = {
        k: [
            float(a - b)
            for a, b in zip(
                ex.sphere.mass_lengths(paired[1][k]),
                ex.sphere.mass_lengths(paired[0][k]),
                strict=True,
            )
        ]
        for k in ("population_geometry", "held_geometry")
    }
    exact = (excess(predicted[far]) - excess(predicted[0])) / 4
    assert all(abs(x - float(exact)) < 1e-8 for x in differences["population_geometry"])
    assert all(
        abs(x - float(exact)) < float(max(gains)) * 6 * width(SITE_SHOTS) + 2e-8
        for x in differences["held_geometry"]
    )
    estimate = [excess([Q(a, CAL_SHOTS) for a in calibration[i]]) for i in (0, far)]
    measured_centre = float((estimate[1] - estimate[0]) / 4)
    source_halfwidth = 2 * 85 / 1024 * width(CAL_SHOTS) / 4
    precision = []
    batches = 32
    for arm, i in enumerate((0, far)):
        counts = np.zeros(4, dtype=np.int64)
        for j in range(batches):
            counts += endpoint_bank(
                i, pulse, neighbors, degree, walk_p, SEED + 1000 + arm * batches + j
            )
        words = {
            pair: Q(int(n), SITE_SHOTS * batches)
            for pair, n in zip(ex.archive.PAIRS, counts, strict=True)
        }
        precision.append(
            dict(
                cell=i,
                counts=counts.tolist(),
                tickets=ex.raw_geometry(words, reference),
            )
        )
    reads = [
        float(a - b)
        for a, b in zip(
            ex.sphere.mass_lengths(precision[1]["tickets"]),
            ex.sphere.mass_lengths(precision[0]["tickets"]),
            strict=True,
        )
    ]
    external_halfwidth = 4 * float(max(gains)) * width(SITE_SHOTS * batches) + 2e-8
    assert all(abs(x - float(exact)) <= external_halfwidth for x in reads)
    assert all(
        abs(x - measured_centre) <= source_halfwidth + external_halfwidth for x in reads
    )
    minfirst = min(row[0] for row in calibration) / CAL_SHOTS - width(CAL_SHOTS)
    assert minfirst > 0
    return dict(
        schema="oph.coverage-ordinary-traffic.v1",
        start_owner=0,
        surveyor_transfer=walk_p,
        transition_denominator=unit,
        native_adjacency=adj,
        seed=SEED,
        calibration_shots=CAL_SHOTS,
        endpoint_shots_per_cell=SITE_SHOTS,
        simultaneous_coverage=0.99,
        cell_results=rows,
        apertures=apertures,
        near_far_cells=[0, far],
        near_far=paired,
        near_far_mass_length={
            **differences,
            "exact": str(exact),
            "from_ordinary_visits": [
                measured_centre - source_halfwidth,
                measured_centre + source_halfwidth,
            ],
            "precision_readings": reads,
            "precision_comparison_halfwidth": external_halfwidth,
        },
        precision_cohorts=precision,
        precision_first_seed=SEED + 1000,
        precision_batches=batches,
        all_sites_connected_lower_from_first_access=3 * minfirst / 64,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = ex.HERE / "spatial.json"
    if args.write:
        path.write_text(json.dumps(result, indent=1) + "\n")
    else:
        ex.exterior_reader.check_archive(result, json.loads(path.read_text()))
    print(result["near_far_cells"], result["near_far_mass_length"])
