"""Check one-offer causal cones on Shuttle 1020040 with two delivered copies."""

from hashlib import sha256
from itertools import permutations
import json
from math import cos, log, sin, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

import numpy as np

from ...chime import memory, sphere
from ...unison_loom import reader
from ..transit import audit_phase, phase, surveys

HERE = Path(__file__).parent
BASE = HERE.parent / "transit"
UNIT = 200000
ALPHA = 0.01 / 20000
GAUSSIAN = NormalDist().inv_cdf(1 - ALPHA / 2)
SIGN = sqrt(2 * log(2 / ALPHA))


def coordinates():
    extension = json.loads((BASE / "extension.json").read_bytes())
    raw = (BASE / "waiting.json").read_bytes()
    assert sha256(raw).hexdigest() == extension["stations"]
    waiting = json.loads(raw)
    assert waiting["scale"] == extension["scale"] == UNIT
    run = waiting["histories"]["1020040"]
    fits = {}
    for dim, name in enumerate(("plane", "space"), 2):
        (cert,) = [p for p in extension["charts"][name]["placements"] if p["motion"]]
        assert cert["wait"] == 7
        anchor = run["fit"]["models"][dim - 1]["coordinates"]
        fit = dict(zip(waiting["homes"], anchor, strict=True))
        for h, x in zip(cert["homes"], cert["positions"], strict=True):
            assert fit.setdefault(h, x) == x
        assert len(fit) == len(set(map(tuple, fit.values()))) == 96
        assert all(
            len(x) == dim and all(type(i) is int for i in x) for x in fit.values()
        )
        fits[name] = fit
    assert fits["plane"].keys() == fits["space"].keys()
    return run["manifest"], fits


def opportunities(info, tape, homes, check):
    # Home 0 uses both words and the signed ring layout. Home 1279 uses
    # the higher endpoint's words and rebuilds orientation from the triangles.
    if check:
        ring, _, _, odd = audit_phase.census(info, tape)
        ring = ring.T.tocsr()
        slots = memory.chart(info)[2]
        pair = np.argsort(slots.ravel(), kind="stable").reshape(-1, 2) // 3
    else:
        ring, _, odd, _ = phase.registered(info, tape)
        pair = reader.layout(info).pair
    # For each ordered pair of charted homes, keep every contact of
    # the source with a third home whose corner the reporter records.
    faces = info["faces"]
    possible = {}
    for e, (i, j) in enumerate(pair.tolist()):
        if i not in homes and j not in homes:
            continue
        for k in range(ring.indptr[e], ring.indptr[e + 1]):
            v = int(ring.indices[k])
            assert v in faces[i] and v in faces[j]
            for home in (i, j):
                if home in homes:
                    for report in homes:
                        if report not in (i, j) and v in faces[report]:
                            possible.setdefault((home, report), []).append(
                                (e, v, int(ring.data[k]))
                            )
    words = sphere._codes(info).reshape(len(faces), info["passes"], 3)
    labels = np.arange(1, info["passes"] - 1)  # array index of source label t >= 2
    lab = tape["lab"]
    events = {}
    for e in sorted({e for row in possible.values() for e, _, _ in row}):
        i, j = pair[e]
        t = labels[(lab[labels, i, 2] == j) & (lab[labels, j, 2] == i)]
        w = words[j if check else i, t, 2].astype(int)
        parity = (w // 27 + w // 9 % 3) % 2
        sign = np.sign(tape["lo"][t, e] - tape["hi"][t, e]).astype(int)
        assert np.array_equal(sign * parity, odd[t, e])
        events[e] = [t[parity == p] for p in (1, 0)]
    return pair, possible, events


def exposures(links, events, index, check):
    # Input is ordered by origin and reporter. A last appointment is
    # unique at its origin. Choose one intervention per measured trace.
    if check:
        chosen = {}
        for e, v, s in links:
            for t in events[e][index]:
                chosen.setdefault((int(t), v), (e, s))
        return np.array([(*k, *chosen[k]) for k in sorted(chosen)], int).reshape(-1, 4)
    pieces = []
    for e, v, s in links:
        t = events[e][index]
        pieces.append(np.column_stack((t, np.broadcast_to([v, e, s], (len(t), 3)))))
    if not pieces:
        return np.empty((0, 4), int)
    data = np.concatenate(pieces)
    _, first = np.unique(data[:, :2], axis=0, return_index=True)
    return data[first]


def contrast(raw, u, check):
    if check:
        a, b, c, d = raw.T
        value = 0.4 * (a * sin(1 / 9) + u * b * (1 - cos(1 / 9))) + 0.6 * (
            c * sin(1 / 6) - u * d * (1 - cos(1 / 6))
        )
        variance = 6 * (0.16 * (1 - cos(1 / 9)) + 0.36 * (1 - cos(1 / 6)))
    else:
        x = raw[:, ::2] + 1j * raw[:, 1::2]
        coeff = (
            u[:, None] * [0.4, -0.6] * (1 - np.exp(-1j * u[:, None] * [1 / 9, -1 / 6]))
        )
        value = (coeff * x).imag.sum(axis=1)
        variance = 3 * np.sum(np.abs(coeff[0]) ** 2)
    return float(value.mean()), sqrt(variance / len(raw))


def control(x, t, e, check):
    # x already includes the common fair sign on each edge. Both
    # incident corners can be used. Sum before squaring the weights.
    if check:
        cost = {}
        for key, v in zip(zip(t, e, strict=True), x, strict=True):
            cost[key] = cost.get(key, 0.0) + v
        sums = np.array(list(cost.values()))
    else:
        _, group = np.unique(np.stack((t, e), axis=1), axis=0, return_inverse=True)
        sums = np.bincount(group, weights=x)
    return float(sums.sum() / np.linalg.norm(sums)) if np.any(sums) else 0.0


def readings(tape, links, events, check):
    values = []
    for k in (0, 1):
        data = exposures(links, events, k, check)
        t, v, e, r = data.T
        sign = np.sign(tape["lo"][t, e] - tape["hi"][t, e])
        u = r * sign
        raw = tape["rate"][t + 1, v]
        if k == 0:
            mean, se = contrast(raw, u, check) if len(t) else (None, None)
            values.extend([len(t), int(np.sum(t >= 900)), mean, se])
        else:
            x = u * (0.4 * raw[:, 1] - 0.6 * raw[:, 3])
            values.extend([len(t), control(x, t, e, check) if len(t) else None])
    return values


def distances(fits, a, b):
    return [
        sum((i - j) ** 2 for i, j in zip(fit[a], fit[b], strict=True))
        for fit in fits.values()
    ]


def witness(pair, links, events, fits, tape):
    candidates = []
    for (a, b), row in links.items():
        for e, v, r in row:
            times = events[e][0]
            if len(times):
                candidates.append(
                    (distances(fits, a, b)[1], a, b, e, v, r, int(times[0]))
                )
    d, a, b, e, v, r, t = max(candidates)
    assert d > (2 * UNIT) ** 2
    return dict(
        origin=a,
        reporter=b,
        contact=pair[e].tolist(),
        label=t + 1,
        corner=v,
        sense=r,
        offers=[float(tape[k][t, e]) for k in ("lo", "hi")],
        trace=tape["rate"][t + 1, v].tolist(),
        positions={name: [x[a], x[b]] for name, x in fits.items()},
        squared=distances(fits, a, b),
    )


def far_records(links, events, fits, tape, check):
    # Keep every component of the two-write statistic replayable from
    # the small report. Index the actual source label t and corner v.
    receipts = {}
    for a, b in sorted(links):
        if distances(fits, a, b)[1] <= (2 * UNIT) ** 2:
            continue
        for e, v, r in links[a, b]:
            for t in events[e][0]:
                u = int(r * np.sign(tape["lo"][t, e] - tape["hi"][t, e]))
                receipts.setdefault(
                    (int(t) + 1, v), [a, b, e, u, *tape["rate"][t + 1, v].tolist()]
                )
    rows = [[*key, *receipts[key]] for key in sorted(receipts)]
    sample = np.asarray(rows)
    mean, se = contrast(sample[:, 6:], sample[:, 5], not check)
    return rows, mean, se


COLUMNS = ["odd", "after900", "change", "se", "even", "control"]


def compute(root, receiver):
    manifest, fits = coordinates()
    info, tape, digest = surveys.open_survey(root, receiver)
    assert digest == manifest
    check = receiver == 1279
    addresses = sorted(fits["plane"])
    pair, links, events = opportunities(info, tape, addresses, check)
    rows = []
    for a, b in permutations(addresses, 2):
        if (a, b) in links:
            rows.append(
                [
                    a,
                    b,
                    *distances(fits, a, b),
                    *readings(tape, links[a, b], events, check),
                ]
            )
    groups = {}
    for radius in (1, 2, 3):
        sets = {k: [] for k in ("plane", "space", "plane_only", "space_only", "both")}
        for a, b, left, right, *_ in rows:
            bound = (radius * UNIT) ** 2
            link = links[a, b]
            if left > bound:
                sets["plane"].extend(link)
            if right > bound:
                sets["space"].extend(link)
            if max(left, right) > bound:
                key = (
                    "both"
                    if min(left, right) > bound
                    else ("plane_only" if left > bound else "space_only")
                )
                sets[key].extend(link)
        for name, group in sets.items():
            scores = readings(tape, group, events, check)
            groups[f"{radius}_{name}"] = dict(zip(COLUMNS, scores, strict=True))
    far, mean, se = far_records(links, events, fits, tape, check)
    assert len(far) == groups["2_space"]["odd"]
    assert abs(mean - groups["2_space"]["change"]) < 1e-12
    assert abs(se - groups["2_space"]["se"]) < 1e-12
    return dict(
        manifest=digest,
        far_columns=[
            "t",
            "corner",
            "origin",
            "reporter",
            "edge",
            "u",
            "reA",
            "imA",
            "reD",
            "imD",
        ],
        far=far,
        writes=info["passes"],
        scale=UNIT,
        plan=sha256((HERE / "CONE_PLAN.md").read_bytes()).hexdigest(),
        extension=sha256((BASE / "extension.json").read_bytes()).hexdigest(),
        gaussian=GAUSSIAN,
        control=SIGN,
        groups=groups,
        witness=witness(pair, links, events, fits, tape),
        ordered=len(addresses) * (len(addresses) - 1),
        columns=["origin", "reporter", "plane2", "space2", *COLUMNS],
        pairs=rows,
    )


def compare(a, b):
    if isinstance(a, (list, dict)):
        assert type(a) is type(b) and len(a) == len(b)
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            return max(compare(a[k], b[k]) for k in a)
        return max(compare(x, y) for x, y in zip(a, b, strict=True))
    if isinstance(a, float):
        assert abs(a - b) < 1e-10
        return abs(a - b)
    assert a == b
    return 0.0


def run(root):
    result = compute(root, 0)
    result["max_difference"] = compare(result, compute(root, 1279))
    return result


if __name__ == "__main__":
    (root,) = sys.argv[1:]
    print(json.dumps(run(Path(root)), allow_nan=False, indent=1))
