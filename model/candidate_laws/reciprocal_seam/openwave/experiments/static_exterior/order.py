"""Can c6 clocked first arrivals all be shortest optical paths on one round shell?"""

import argparse
from collections import deque
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...row_26.free_attraction.cuts.common import inputs
from ...row_26.operational_coarea.consensus_code.instrument import (
    JOURNALS,
    enroll,
    release,
    require,
)
from ...row_26.operational_coarea.consensus_code.optics import collider, loop

HERE = Path(__file__).resolve().parent
# Search-selected hardware. Levels 1 and 2 use the full fan and
# first-closed calibration addresses respectively. Fixed across masks.
CASES = (
    (
        1,
        59,
        (1, 8, 19, 23),
        ((16, 10), (7, 2), (16, 6), (9, 2), (26, 9), (6, 0), (26, 7), (10, 0)),
    ),
    (
        2,
        22,
        (1, 5, 11, 76),
        (
            (38, 24),
            (34, 27),
            (50, 24),
            (50, 27),
            (59, 17),
            (37, 21),
            (21, 14),
            (71, 21),
        ),
    ),
)
SCALE = 10**12
THRESHOLD = 100
GAP = 3


def signature(chart, j):
    return tuple((a, b) for a, b, _ in loop(chart, j))


def exact(c, origin):
    """Normalized leading magnitudes for an initial unit circulation."""
    L = (c.C.T @ c.C).toarray()
    dist = {origin: 0}
    strengths = {origin: Q(1)}
    queue = deque([origin])
    while queue:
        i = queue.popleft()
        for j in np.flatnonzero(L[i]):
            j = int(j)
            if j not in dist:
                dist[j] = dist[i] + 1
                strengths[j] = Q(0)
                queue.append(j)
            if dist[j] == dist[i] + 1:
                strengths[j] += strengths[i] * Q(
                    6 * abs(round(L[i, j])), 9 * int(c.area6[j])
                )
    # The first magnetic reading is one inverse step larger.
    return dist, {j: 3 * v for j, v in strengths.items()}


def record(c, stepper, faces):
    """A launch at each loop, a matched blank, a delayed launch and a sign reversal."""
    step = stepper(c)
    marks = c.C[:, faces].toarray()
    seed = c.C[:, 0].toarray()
    E = np.column_stack(
        (seed, seed + marks, seed - marks, np.tile(seed, (1, len(faces))))
    )
    b = np.zeros((c.F, E.shape[1]))
    # Independently pool the signed seam histories around each ring.
    integrated = np.zeros((len(faces), E.shape[1] - 1))
    gains = 2 / np.asarray(c.area6)[faces, None]
    data = []
    for n in range(12):
        if n == GAP:
            E[:, -len(faces) :] += marks
        integrated -= gains * (marks.T @ (E[:, 1:] - E[:, :1]))
        step.step(E, b)
        np.testing.assert_allclose(
            integrated, b[faces, 1:] - b[faces, :1], atol=2e-13, rtol=0
        )
        data.append(b[faces, 1:] - b[faces, :1])
    counts = np.rint(np.array(data) * SCALE).astype(np.int64)
    raw, opposite, later = np.split(counts, 3, axis=2)
    require(np.max(np.abs(raw + opposite)) <= 1, "Background failed")
    require(np.max(np.abs(raw[:-GAP] - later[GAP:])) <= 1, "Delayed pulse changed")
    return raw, later


def measure(level, center, anchors, pairs, build, stepper):
    w, _ = release(level, center)
    neighbours = list(map(int, w["peers"][center]))
    panels = [build(enroll(w, center, y), observer=center) for y in neighbours]
    ref = panels[0]
    if level == 1:
        mask = w["enrolled"].copy()
        mask[center] = True
        mask[w["peers"][center], w["back"][center]] = True
        ref = build(w | {"enrolled": mask}, observer=center)
    labels = sorted(set(anchors) | {j for pair in pairs for j in pair})
    sig = {j: signature(ref, j) for j in labels}
    paths = [(a, b) for a in anchors for b in sorted(set(labels) - set(anchors))]
    report = []
    for y, c in zip(neighbours, panels, strict=True):
        lookup = {signature(c, j): j for j in range(c.F)}
        idx = [lookup[sig[j]] for j in labels]
        require(
            all(
                loop(ref, j) == loop(c, i) and ref.area6[j] == c.area6[i]
                for j, i in zip(labels, idx, strict=True)
            ),
            "Reoriented ring",
        )
        require(len(set(idx)) == len(labels), "Station collision")
        if level == 2:
            require(
                all(int(c.natives[j]) == 1 and int(c.area6[j]) == 6 for j in idx),
                "Need unchanged single hexagons",
            )
        raw, later = record(c, stepper, idx)
        forecast = [exact(c, f) for f in idx]
        times = {}
        readings = []
        for a, b in paths:
            pair = []
            for u, v in [(a, b), (b, a)]:
                i, j = labels.index(u), labels.index(v)
                d, m = forecast[i]
                t = d[idx[j]]
                r = int(raw[t - 1, j, i])
                require(abs(abs(r) - SCALE * m[idx[j]]) <= 1, "First amplitude")
                for delay, bank in [(0, raw), (GAP, later)]:
                    hits = np.flatnonzero(abs(bank[:, j, i]) >= THRESHOLD)
                    require(
                        len(hits) > 0 and hits[0] + 1 == t + delay,
                        "Clock or first receipt",
                    )
                pair.append([t, r, int(later[t + GAP - 1, j, i])])
            require(pair[0][0] == pair[1][0], "Nonreciprocal front")
            times[a, b] = pair[0][0]
            readings.append([a, b, *pair])
        diffs = [[times[a, u] - times[a, v] for a in anchors] for u, v in pairs]
        margins = [abs(i) for row in diffs for i in row]
        require(min(margins) > 0, "Arrival tie")
        patterns = {tuple(int(np.sign(t)) for t in row) for row in diffs}
        require(
            patterns | {tuple(-x for x in t) for t in patterns}
            == set(product((-1, 1), repeat=4)),
            "Missing order word",
        )
        report.append(
            dict(
                closed=y,
                readings=readings,
                differences=diffs,
                min_ticks=min(margins),
                minimum_counter=min(abs(t[1]) for r in readings for t in r[2:]),
            )
        )
    return dict(
        level=level,
        archive_sha256=JOURNALS[level],
        center=center,
        anchors=anchors,
        pairs=pairs,
        loops=sig,
        panels=report,
    )


def run():
    build, stepper, hashes = collider()
    info = inputs()
    require(
        info["manifest_sha256"]
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a",
        "Manifest",
    )
    data = [measure(*case, build, stepper) for case in CASES]
    return json.loads(
        json.dumps(
            dict(
                release=info["release"],
                manifest_sha256=info["manifest_sha256"],
                collider=hashes,
                scale=SCALE,
                trigger=THRESHOLD,
                gap=GAP,
                cases=data,
            )
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    path = HERE / "order.json"
    result = run()
    if parser.parse_args().verify:
        require(json.loads(path.read_text()) == result, "Order receipt changed")
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    for item in result["cases"]:
        print(
            item["level"],
            item["panels"][0]["differences"],
            min(p["minimum_counter"] for p in item["panels"]),
        )
