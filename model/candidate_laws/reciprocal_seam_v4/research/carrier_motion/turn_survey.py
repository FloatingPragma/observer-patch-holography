"""Reconstruct a whole component using single trits at each home.

The two teams exchange the identifiers of their references and one common
origin. Training uses no mouth numbers, directions, catalogue positions,
pulse responses of the field or motion of the tags.
"""

import json
from itertools import pairwise
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist

HERE = Path(__file__).resolve().parent
DATA = HERE / "turn_records.json"
SCALE = float(3 / np.sin(2 * np.pi / 5) ** 2)
ALPHABET = np.array([-1, -1 / sqrt(5), 1 / sqrt(5), 1])
GUIDE = (152, 288, 291, 290, 153)
TERMS = 2 * (818 * 3 + 13)
GLOBAL_RISK = 0.008
RANK_RISK = 0.002


def rate(counts):
    z = np.asarray(counts)
    if z.shape[-1] != 3 or z.dtype.kind not in "ui" or z.min() < 0:
        raise ValueError("All three integer counts required")
    n = z.sum(axis=-1)
    if np.any(n < 1):
        raise ValueError("Unmeasured setting")
    estimate = SCALE * (z[..., 2] - z[..., 0]) / n
    radius = SCALE * np.sqrt(2 * log(2 * TERMS / GLOBAL_RISK) / n)
    return estimate, radius, n


def table(records):
    y, r, n = rate(records)
    ok = abs(y[..., None] - ALPHABET) <= r[..., None]
    if not np.all(ok.sum(axis=-1) == 1):
        raise ValueError("Incompatible or unresolved return")
    return ALPHABET[ok.argmax(axis=-1)], y, r, n


def circuit(arcs):
    arrows = [tuple(x) for x in arcs]
    index = {p: i for i, p in enumerate(arrows)}
    if (
        len(index) != 818
        or len(index) != len(arrows)
        or any(i == j or (j, i) not in index for i, j in arrows)
    ):
        raise ValueError("Incomplete paired contacts")
    names = sorted({u for u, _ in arrows})
    links = sorted(e for e in arrows if e[0] < e[1])
    b = np.zeros((len(links), len(names)))
    for k, (a, c) in enumerate(links):
        b[k, names.index(a)], b[k, names.index(c)] = -1, 1
    # Each column maps signed contacts to one displacement from the
    # common reference. The grounded inverse never uses a spatial reading.
    t = b[:, 1:]
    j = np.column_stack((np.zeros(len(links)), np.linalg.solve(t.T @ t, t.T).T))
    np.testing.assert_allclose(
        b.T @ j, np.eye(len(names)) - np.eye(len(names))[:, 0, None], atol=1e-11
    )
    return index, names, links, b, j


def score_rank(index, rows, n):
    # Use only the first three links of the guide, BEFORE angular decoding.
    u = [index[i, j] for i, j in pairwise(GUIDE[:4])]
    v = [index[j, i] for i, j in pairwise(GUIDE[:4])]
    a = (rows[u] - rows[v]) / 2
    # Independent launches at opposite ends of an edge.
    radii = SCALE * np.sqrt(log(2 * 18 / RANK_RISK) * (1 / n[u] + 1 / n[v]) / 2)
    penalty = float(np.linalg.norm(radii))
    s = np.linalg.svd(a, compute_uv=False)
    return {
        "cross_response": a.tolist(),
        "singular_values": s.tolist(),
        "radius": penalty,
        "lower": float(s[-1] - penalty),
    }


def check_ranges(held, names, links, x, d, j):
    if len(held) != 13:
        raise ValueError("Missing direct range")
    result = []
    for a, c, z, *counts in held:
        s, t = names.index(a), names.index(c)
        f = j[:, t] - j[:, s]
        length = float(abs(f).sum())
        if abs(length - z) > 1e-8:
            raise ValueError("Wrong path weights")
        y, r, n = rate(counts)
        target = x[t] - x[s]
        d2 = float(target @ target)
        value = float(y * length**2)
        radius = float(r * length**2)
        case = {
            "pair": [a, c],
            "prediction": d2,
            "reading": value,
            "radius": radius,
            "fraction": abs(value - d2) / radius,
            "trials": int(n),
        }
        if (a, c) in links:
            k = links.index((a, c))
            # An adjacent pair uses the direct link with probability f[k].
            # Its contribution and Jensen on the complement bound the bias
            # caused by reusing one tree in both draws.
            p = float(f[k])
            delta = d[k] - target
            case["inclusion"] = p
            case["one_tree_excess_lower"] = (
                float(p / (1 - p) * (delta @ delta)) if p < 1 - 1e-10 else 0.0
            )
        result.append(case)
    return result


def decode(team, graph):
    index, names, links, b, j = graph
    h = team["home"]
    refs = [index[tuple(a)] for a in team["references"]]
    scores, r, n = rate(team["outcomes"])
    if scores.shape != (len(index), 3) or len(set(refs)) != 3:
        raise ValueError("Wrong programme")
    rank = score_rank(index, scores, n)
    hits = table(team["outcomes"])[0]
    gram = hits[refs]
    if not np.array_equal(gram, gram.T):
        raise ValueError("Asymmetric comparisons")
    base = np.linalg.cholesky(gram)
    tips = np.linalg.solve(base, hits.T).T
    if not np.allclose(np.sum(tips**2, axis=1), 1, rtol=0, atol=1e-12):
        raise ValueError("A mouth has unresolved transverse response")
    d = np.stack([(tips[index[i, k]] - tips[index[k, i]]) / 2 for i, k in links])
    x = j.T @ d
    x -= x[names.index(h)]
    np.testing.assert_allclose(b.T @ (b @ x - d), 0, atol=2e-11)
    distances = pdist(x)
    guide = x[[names.index(i) for i in GUIDE]]
    held = check_ranges(team["held"], names, links, x, d, j)
    if max(t["fraction"] for t in held) > 1:
        raise ValueError("Reserved range outside allowance")
    data = {
        "home": h,
        "references": team["references"],
        "origin": x[0].tolist(),
        "sampled_arms": len(index),
        "training_trials": int(n.sum()),
        "held_trials": sum(t["trials"] for t in held),
        "rank_without_alphabet": rank,
        "largest_angular_error": float(abs(hits - scores).max()),
        "largest_angular_radius": float(np.max(r)),
        "pilot_gram": gram.tolist(),
        "unit_residual": float(abs(np.sum(tips**2, axis=1) - 1).max()),
        "guide": guide.tolist(),
        "widths": (
            np.linalg.svd(x - x.mean(axis=0), compute_uv=False) / sqrt(len(x))
        ).tolist(),
        "range_count": len(distances),
        "minimum": float(distances.min()),
        "maximum": float(distances.max()),
        "direct": held,
    }
    return x, tips, base, data


def match(graph, l, r):
    index, names, *_ = graph
    x, p, a, s = l
    y, q, b, t = r
    ia = [index[tuple(z)] for z in s["references"]]
    ib = [index[tuple(z)] for z in t["references"]]
    # Nine mixed readings. Only the matched record at zero sets translation.
    cross = p[ib] @ a.T
    np.testing.assert_allclose(cross, b @ q[ia].T, atol=1e-12)
    rot = np.linalg.solve(a, cross.T) @ np.linalg.inv(b.T)
    shift = y[names.index(0)] - x[names.index(0)] @ rot
    np.testing.assert_allclose(rot @ rot.T, np.eye(3), atol=1e-12)
    return (
        rot,
        shift,
        {
            "cross": cross.T.tolist(),
            "turn": rot.tolist(),
            "shift": shift.tolist(),
            "position_error": float(abs(x @ rot + shift - y).max()),
            "bearing_error": float(abs(p @ rot - q).max()),
            "range_error": float(abs(pdist(x) - pdist(y)).max()),
            "wrong_turn": float(abs(x @ rot * np.array([1, 1, -1]) + shift - y).max()),
        },
    )


def field_check(source, names, l, r):
    # Open the independent hand and magnetic response deposit only here.
    from . import network

    bank = network.read()
    row = bank["levels"][1]
    for key in ("level", "manifest_sha256", "archive_sha256"):
        if source[key] != row[key]:
            raise ValueError("Different component")
    ids, ends, _, c = network.incidence(row)
    np.testing.assert_array_equal(names, ids)
    pairs = network.archive(row)
    plus, minus = np.array(bank["hand"])
    hand = (plus - minus) * sqrt(12)
    pilots = network.FIELD_PILOTS
    basis = np.linalg.cholesky(hand[np.ix_(pilots, pilots)])
    x, _ = network.field_survey(ids, ends, c, network.reports(hand[pilots], pairs))
    ranges = pdist(np.linalg.solve(basis, x.T).T)
    return [float(abs(pdist(d[0]) - ranges).max()) for d in (l, r)]


def motion(graph, l, r, rot, shift):
    from . import end_history

    names = graph[1]
    idx = [names.index(i) for i in GUIDE]
    records = json.loads(end_history.INPUT.read_bytes())
    teams = []
    for response in (l, r):
        home = response[3]["home"]
        m = end_history.decode(
            home, records["homes"][str(home)], records["scale"], response[0][idx]
        )
        teams.append(m)
    s, t = teams
    if s["sweeps"] != t["sweeps"]:
        raise ValueError("Different elapsed intervals")

    def diff(key, offset):
        return float(abs(np.asarray(s[key]) @ rot + offset - t[key]).max())

    return {
        "marks": [d["ordered_marks"] for d in teams],
        "sweeps": s["sweeps"],
        "mean_square_separation": s["mean_square_separation"],
        "position_error": diff("positions", shift),
        "velocity_error": diff("velocity_per_sweep", 0),
        "separation_error": float(
            abs(
                np.subtract(s["mean_square_separation"], t["mean_square_separation"])
            ).max()
        ),
        "heads": [
            {
                k: m[k]
                for k in (
                    "home",
                    "positions",
                    "velocity_per_sweep",
                    "motion_singular_values",
                    "time_intervals",
                )
            }
            for m in teams
        ],
    }


def make():
    from . import registration

    raw = json.loads(DATA.read_bytes())
    graph = circuit(raw["arcs"])
    l, r = [decode(raw["teams"][h], graph) for h in ("152", "153")]
    rot, shift, comparison = match(graph, l, r)
    return {
        "source": raw["source"],
        "records_sha256": registration.digest(DATA),
        "motion_sha256": registration.digest(HERE / "end_records.json"),
        "field_sha256": registration.digest(HERE / "stationary.json.gz"),
        "scope": "Simulated trits and registered vertex turns. Angular decoding uses a discrete calibration. Plane exclusion uses unsnapped counts. Field and local motion checks use separate preparations.",
        "confidence": 1 - GLOBAL_RISK - RANK_RISK,
        "home_records": [l[3], r[3]],
        "match": comparison,
        "motion": motion(graph, l, r, rot, shift),
        "field_range_discrepancies": field_check(raw["source"], graph[1], l, r),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
