"""Transport a neutral group across one settled junction with a face reader."""

import argparse
from collections import Counter
from itertools import permutations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ..joint_field.vacuum import source
from ..row_02.charged_pair import archived_openings as apertures
from ..row_30 import waves

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
EDGES = ((0, 2), (1, 4), (0, 1), (0, 3), (1, 5))
INITIAL = (-1, 0, -1, -1, 0)
LAYERS = ((0, 1), (2,), (3, 4))
# Midpoint writes of the two alternatives at the first receiving count.
MIDDLE = np.array([[-1, -1, 2, -1, 3], [3, -1, -2, -1, -1]])


def projections(chart, sites):
    records = {}
    for j, (a, b) in enumerate(EDGES):
        x, y = sites[a], sites[b]
        seam = chart.index[min(x, y), max(x, y)]
        for face, sign in chart.sides[seam]:
            records.setdefault(face, [0] * 5)[j] += sign if x < y else -sign
    return {str(f): records[f] for f in sorted(records) if any(records[f])}


def layouts(mounted=False):
    links = waves.wiring(mounted)
    step = waves.step
    chart = source.sphere_chart("level4", "registered", *source.archive(4))
    assert len(links) == 2 * len(chart.seams)
    peers = {}
    for i, j in links:
        peers.setdefault(i, []).append(j)
    with np.load(step.s.RUNS / "level4-seed2026120113.npz") as data:
        events, _ = apertures.windows(links, data)
        post = data["electric"][:, 6]
    shapes = Counter()
    selections = []
    for a, b, move in events:
        if len(peers[a]) != 3 or len(peers[b]) != 3:
            continue
        arms = []
        earlier = []
        for i, j in ((a, b), (b, a)):
            first, second = sorted(set(peers[i]) - {j}, key=lambda t: links[i, t])
            arms.extend([first, second])
            earlier.append(sum(links[i, t] < links[i, j] for t in (first, second)))
        shapes[tuple(earlier)] += 1
        if earlier != [1, 1]:
            continue
        sites = [a, b, *arms]
        ranks = [links[sites[i], sites[j]] for i, j in EDGES]
        assert len(set(sites)) == 6 and max(ranks[:2]) < ranks[2] < min(ranks[3:])
        rows = projections(chart, sites)
        matrix = np.array(list(rows.values()))
        mid = MIDDLE @ matrix.T
        assert np.all(mid[0] != mid[1])
        assert not (matrix @ INITIAL).any()
        assert not (matrix @ [0, -1, 1, 0, -1]).any()
        selections.append(
            dict(
                sites=sites,
                ranks=ranks,
                write=move,
                archived_charges=post[sites].tolist(),
                faces=rows,
                midpoint=mid.tolist(),
            )
        )
    return dict(
        release=step.s.RELEASE,
        seed=step.s.SEED,
        level=4,
        manifest_sha256=step.PIN,
        archive_sha256=step.DIGEST,
        strict=len(events),
        calendars=[[shapes[i, j] for j in range(3)] for i in range(3)],
        selections=selections,
    )


def model():
    s = Sector(EDGES, dict(enumerate((5, 1, 2, 3, 0, 0))), INITIAL)
    assert not any(s.exterior) and s.layers == LAYERS
    order = list(permutations((1, 2, 3)))
    give = [s.words.index((5, *v, 0, 0)) for v in order]
    take = [s.words.index((v[2], 5, 0, 0, v[0], v[1])) for v in order]
    u = [expm(-1j * s._generator(q)) for q in LAYERS]
    return s, give, take, u


def ints(x):
    return np.rint(UNIT * np.asarray(x)).astype(np.int64).tolist()


def read(mounted=False):
    ref = layouts(mounted)
    s, give, take, u = model()
    field = np.array(s.fluxes)
    prices = np.sum(field**2, axis=1)
    assert np.array_equal(np.flatnonzero(prices == 3), sorted(give + take))
    first = ref["selections"][0]
    assert first["sites"] == [177, 154, 179, 188, 157, 155]
    cm = np.array(list(first["faces"].values()))
    curl = field @ cm.T
    k = curl[:, 0]
    v = np.eye(len(field))[:, give]
    reports = []
    for t in range(7):
        p = abs(v[:, 0]) ** 2
        reports.append(
            dict(
                stop=t,
                rates=ints(
                    [
                        sum(p[give]),
                        sum(p[take]),
                        sum(p[~curl.any(axis=1)]),
                        prices @ p,
                        (k**2) @ p,
                    ]
                ),
            )
        )
        if t == 3:
            mid = v.copy()
        if t < 6:
            assert np.linalg.norm(v[take]) < 1e-12
            v = u[t % 3] @ v
    final = (u[2] @ u[1] @ u[0])[take]
    parts = [final @ (np.all(field == m, axis=1)[:, None] * mid) for m in MIDDLE]
    gain = parts[0][0, 0]
    for a in parts:
        assert np.linalg.norm(a - gain * np.eye(6)) < 1e-12
    assert np.linalg.norm(v[take] - sum(parts)) < 1e-12
    shots = []
    for numerator in [0, 1, 2, 3, 4]:
        angle = numerator * np.pi / 24
        out = final @ (np.exp(1j * k * angle)[:, None] * mid)
        shots.append(ints(np.linalg.norm(out[:, 0]) ** 2))
    marked = {}
    for kind, labels in [
        ("signed", k),
        ("absolute", abs(k)),
        ("electric", prices),
        ("all_faces", curl),
        ("each_write", field),
    ]:
        classes = np.unique(labels, axis=0, return_inverse=True)[1].reshape(-1)
        weights = []
        for m in np.unique(classes):
            selected = classes == m
            transfer = final[:, selected] @ mid[selected, 0]
            if np.linalg.norm(transfer) > 1e-12:
                weights.append(
                    dict(
                        answer=labels[selected][0].tolist(),
                        mark_and_arrive=ints(np.linalg.norm(transfer) ** 2),
                    )
                )
        marked[kind] = weights
    return dict(
        **ref,
        unit=UNIT,
        edges=EDGES,
        initial=INITIAL,
        middle=MIDDLE.tolist(),
        columns=[
            "start",
            "arrival",
            "zero_circulation",
            "electric_square",
            "face_62_square",
        ],
        stops=reports,
        arm=ints([gain.real, gain.imag]),
        pulse=shots,
        recorded=marked,
        inferred_gravitational_mass=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--mounted", action="store_true")
    args = cli.parse_args()
    record = json.dumps(read(args.mounted), indent=2) + "\n"
    if args.write:
        OUT.write_text(record)
    assert record == OUT.read_text()
