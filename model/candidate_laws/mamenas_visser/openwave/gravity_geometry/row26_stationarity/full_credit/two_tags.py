"""Release two independently located labels and compare their separation at four local sweep ages."""

import argparse
from collections import Counter
from hashlib import sha256
import json
import math

import numpy as np

from run import EDGES, HERE, bernstein, law

N = 8192
TIMES = {0, 4, 8, 16}
ANGLES = {e: sum(law.seam_kraus(e, math.sqrt(2))).real for e in EDGES}


def distances(weights):
    lens = np.full((12, 12), np.inf)
    np.fill_diagonal(lens, 0.0)
    for (a, b), w in zip(EDGES, weights, strict=True):
        lens[a, b] = lens[b, a] = w
    for i in range(12):
        lens = np.minimum(lens, lens[:, [i]] + lens[[i], :])
    return lens


GRAPH = distances([1] * 30).astype(int)


def census(states, rng, initial, flip):
    projection = np.square(states[:, :, :3]).sum(axis=2)
    # Every prepared material is sector-sharp, so the Born detector's
    # registered outcome is deterministic on these actual service histories.
    sharp = np.rint(projection)
    assert np.max(abs(projection - sharp)) < 1e-12
    sector0 = sharp.astype(bool)
    assert np.all(sector0.sum(axis=1) == 2)
    ids = np.where(sector0)[1].reshape(N, 2)
    occupancy = Counter(map(tuple, ids.tolist()))
    same = int(occupancy[initial])
    gd = GRAPH[ids[:, 0], ids[:, 1]]
    marks = []
    clocks = []
    low = []
    hi = []
    rates = []
    for a, b in EDGES:
        dot = np.einsum("ij,ij->i", states[:, a], states[:, b])
        p = (1 - dot**2) / 2
        count = int((rng.random(N) < np.maximum(0, p)).sum())
        clock = int((rng.random(N) < 0.5).sum())
        marks.append(count)
        clocks.append(clock)
        pl, ph = bernstein(count, N)
        cl, ch = bernstein(clock, N)
        assert pl > 0
        low.append(cl / ph)
        hi.append(ch / pl)
        rates.append(clock / count)
        if not flip:
            predicted = 1 / 3 if ((a in initial) == (b in initial)) else 0.5
            assert pl < predicted < ph and cl < 0.5 < ch
    i, j = initial
    band = [float(distances(bounds)[i, j]) for bounds in (low, hi)]
    return dict(
        unchanged_pair=same,
        graph_separations=np.bincount(gd, minlength=4).tolist(),
        occupied_pairs={f"{a},{b}": c for (a, b), c in sorted(occupancy.items())},
        cross_negative=marks,
        independent_ticks=clocks,
        offered_per_edge=N,
        original_address_distance=float(distances(rates)[i, j]),
        routed_99=band,
    )


def execute(rng, partner, flip):
    tags = (0, partner)
    xyz = rng.normal(size=(N, 12, 3))
    xyz /= np.linalg.norm(xyz, axis=2)[:, :, None]
    states = np.zeros((N, 12, 6))
    for i in range(12):
        start = 0 if i in tags else 3
        states[:, i, start : start + 3] = xyz[:, i]
    epochs = {}
    signs = []
    for age in range(17):
        if age in TIMES:
            epochs[str(age)] = census(states, rng, tags, flip)
        if age == 16:
            break
        sweep = []
        for e in EDGES:
            a, b = e
            q = np.einsum("ij,ij->i", states[:, a], states[:, b])
            active = rng.random(N) < np.maximum(0, (1 - q * q) / 2)
            left = states[active, a] @ ANGLES[e].T
            right = states[active, b] @ ANGLES[e].T
            states[active, a], states[active, b] = (
                (right, left) if flip else (left, right)
            )
            sweep.append(int(active.sum()))
        signs.append(sweep)
    exact_weights = [1.5 if ((x in tags) == (y in tags)) else 1.0 for x, y in EDGES]
    native_distance = float(distances(exact_weights)[0, partner])
    if not flip:
        for cut in epochs.values():
            assert (
                cut["unchanged_pair"] == N
                and cut["routed_99"][0] < native_distance < cut["routed_99"][1]
            )
    else:
        assert epochs["16"]["unchanged_pair"] < N // 2
    return dict(
        partner=partner,
        graph_distance=int(GRAPH[0, partner]),
        exchange_control=flip,
        native_predicted_ticks=native_distance,
        epochs=epochs,
        active_signs_by_age_and_edge=signs,
    )


def run():
    protocol = json.loads((HERE / "two-tag-protocol.json").read_bytes())
    assert (
        sha256((HERE / "TWO_TAG_DESIGN.md").read_bytes()).hexdigest()
        == protocol["design_sha256"]
    )
    rng = np.random.default_rng(protocol["seed"])
    partners = [int(np.flatnonzero(GRAPH[0] == j)[0]) for j in (1, 2, 3)]
    rows = [
        execute(rng, partner, flip) for partner in partners for flip in (False, True)
    ]
    return dict(seed=protocol["seed"], n=N, edges=EDGES, panels=rows)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    d = run()
    text = json.dumps(d, separators=(",", ":"), allow_nan=False) + "\n"
    file = HERE / "two-tags.json"
    if cli.parse_args().write:
        file.write_text(text)
    else:
        assert json.loads(file.read_bytes()) == json.loads(text)
    for r in d["panels"]:
        print(
            r["partner"],
            r["exchange_control"],
            r["native_predicted_ticks"],
            r["epochs"]["16"]["unchanged_pair"],
            r["epochs"]["16"]["routed_99"],
        )
