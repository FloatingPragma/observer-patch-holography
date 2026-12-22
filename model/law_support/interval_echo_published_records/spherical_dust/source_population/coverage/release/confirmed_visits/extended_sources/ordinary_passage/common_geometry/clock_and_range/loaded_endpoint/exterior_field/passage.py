"""Track every injected material unit through repeated native swaps to its first shell receipt."""

import argparse
from collections import deque
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model import federation
from ....acquire import binomial, ordinary, publications, store_or_check
from ..apparatus import ports

HERE = Path(__file__).resolve().parent
STARTS = 2**34
SEED = 69134819
SETTINGS = (
    "linked/dense",
    "linked/sparse",
    "inverted/dense",
    "inverted/sparse",
    "independent/dense",
    "independent/sparse",
    "ordinary",
    "blank",
)


def pulses():
    a, b = law.local_term_parts()
    native = expm(-1j * np.pi * (a + 8 * b))
    control = expm(-1j * np.pi * np.kron(np.eye(11), law.seam_term(8)))
    memory = [1 + law.LABELS.index((c, d)) for c, d in product((0, 1), (-2, 2))]
    worst = 0.0
    for op, irrespective in ((native, False), (control, True)):
        for label in [0, *memory]:
            for pair in ((0, 1), (1, 0), (1, 2), (2, 1), (1, 1)):
                col = op[:, 9 * label + law.SRC.index(pair)].reshape(11, 9)
                target = pair[::-1] if not label or irrespective else pair
                selected = [0] if label == 0 else memory
                # Check the forbidden amplitudes, including leakage and later
                # coherent superpositions of the four possible written labels.
                keep = np.zeros_like(col)
                i = law.SRC.index(target)
                keep[selected, i] = col[selected, i]
                worst = max(worst, float(np.linalg.norm(col - keep)))
    assert worst < 2e-12
    return worst


def distances(car, origin):
    d = np.full(car.n, -1, dtype=int)
    d[origin] = 0
    queue = deque([origin])
    while queue:
        a = queue.popleft()
        for b in car.neighbours[a]:
            if d[b] < 0:
                d[b] = d[a] + 1
                queue.append(b)
    assert min(d) >= 0
    return d


def cohort(rng, pulse, setting):
    if setting in ("blank", "ordinary"):
        bits = [STARTS, 0, 0, 0]
    else:
        bits = np.sum(publications(rng, pulse, setting.split("/")[1], STARTS), axis=0)
    rows = []
    for word, n in enumerate(bits):
        if setting == "ordinary":
            delivered = n
        elif setting.startswith("independent"):
            delivered = binomial(rng, n, pulse[1, 1, 0])
        else:
            yes = (
                setting.startswith("linked")
                and word % 2 == 1
                or setting.startswith("inverted")
                and word % 2 == 0
            )
            delivered = n if yes else 0
        plus = binomial(rng, delivered, pulse[1, 1, 0])
        rows.append([int(delivered - plus), int(n - delivered), int(plus)])
    return rows


def routes(car, x, w, depths, R, shut):
    interior = np.flatnonzero(depths < R)
    rim = np.flatnonzero(depths == R)
    vertices = np.r_[interior, rim]
    index = {int(v): i for i, v in enumerate(vertices)}
    destinations = []
    for p in interior:
        outlets = [p if shut and {p, q} == {x, w} else q for q in car.neighbours[p]]
        outlets.extend([p] * (6 - len(outlets)))
        destinations.append([index[q] for q in outlets])
    return vertices, np.array(destinations)


def walk(rng, car, x, w, depths, R, shut, initial):
    """Each multinomial split counts independent local address choices for every visitor."""
    v, route = routes(car, x, w, depths, R, shut)
    n, groups = len(route), len(initial)
    held = np.zeros((len(v), groups), dtype=np.int64)
    held[np.flatnonzero(v == w)[0]] = initial
    incoming = np.zeros((R, groups), dtype=np.int64)
    outgoing = np.zeros_like(incoming)
    shell = depths[v]
    origin = shell[:n]
    cuts = [
        [
            (
                np.flatnonzero((origin == r) & (shell[dest] == r + 1)),
                np.flatnonzero((origin == r + 1) & (shell[dest] == r)),
            )
            for r in range(R)
        ]
        for dest in route.T
    ]
    # Coalesce the six possible destinations on a native step using indexed sums.
    steps = 0
    while held[:n].any():
        stays = held[:n].copy()
        held[:n] = 0
        for j, dest in enumerate(route.T):
            moved = rng.binomial(stays, 1 / (6 - j)) if j < 5 else stays
            np.add.at(held, dest, moved)
            for r, (out, inc) in enumerate(cuts[j]):
                outgoing[r] += moved[out].sum(axis=0)
                incoming[r] += moved[inc].sum(axis=0)
            if j < 5:
                stays -= moved
        steps += 1
        if steps > 100_000:
            raise RuntimeError("The stopped walk retained material")
    assert np.array_equal(held[n:].sum(axis=0), initial)
    return dict(
        rim=v[n:].tolist(),
        exits=held[n:].T.tolist(),
        appointments=steps,
        outward=outgoing.T.tolist(),
        inward=incoming.T.tolist(),
    )


def run():
    rng = np.random.default_rng(SEED)
    residual = pulses()
    pulse, _ = ordinary.transport.source.native_apparatus()
    charts = {}
    for level in (0, 1):
        car = federation(level)
        x, w, _ = ports(car)
        depths = distances(car, w)
        series = {}
        for R in (2, 4, 6):
            settings = list(SETTINGS) + [
                "control/linked/dense",
                "control/linked/sparse",
            ]
            enrolled = {
                name: cohort(rng, pulse, name.removeprefix("control/"))
                for name in settings
            }
            batches = []
            for shut in (False, True):
                ids = []
                numbers = []
                for name, rows in enrolled.items():
                    for word, row in enumerate(rows):
                        if bool(word // 2 and not name.startswith("control/")) != shut:
                            continue
                        for col in (0, 2):
                            if row[col]:
                                ids.append([name, word, col])
                                numbers.append(row[col])
                counts = walk(rng, car, x, w, depths, R, shut, np.array(numbers))
                batches.append(dict(shut=shut, groups=ids, **counts))
            series[str(R)] = dict(enrolled=enrolled, batches=batches)
        charts[str(car.cells)] = series
    return dict(starts=STARTS, seed=SEED, pulse_leakage_norm=residual, charts=charts)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--write", action="store_true")
    opts = a.parse_args()
    store_or_check(HERE / "passages.json", run(), opts.write)
    print(
        "Verified all native address lotteries, terminal stock and complete shell crossings."
    )
