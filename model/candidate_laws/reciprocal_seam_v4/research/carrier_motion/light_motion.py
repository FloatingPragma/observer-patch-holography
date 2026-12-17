"""Recover two unlabelled spatial surveys and their unmonitored histories.

No station labels, port tables, field chart or temporal grouping beyond
the observer's own cutoff enter the inference. Use five pairs of translated
observables to predict the sixth at every cutoff.
"""

import json
from itertools import combinations, permutations
from math import asin, sqrt

import networkx as nx
import numpy as np

from .light_plan import means, pair
from .light_score import EPS, N, gain, meter, product_error, response
from .registration import HERE, digest

RAW = HERE / "light_blind.json"
OUTPUT = HERE / "light_motion.json"
DG = 8e-7
DK = 3e-6
# Absolute row errors for raw unconditioned colour and electric signs.
EF = 3 * EPS
EZ = 1.42 * EPS
# Ten continuous fractions on the two histories, see light_check.
INTEGRAL = 6e-9


def local(scan):
    t, p, m = means(scan["price"])
    z = 0.75 * complex(2 * t - p - m, m - p)
    if abs(abs(z) - 1) > 3e-6 or not 0.8 < np.angle(z) < 1:
        raise ValueError("Unresolved short wave number")
    return float(np.angle(z))


def basis(table):
    g = np.eye(3)
    for (i, j), item in zip(combinations(range(3), 2), table, strict=True):
        g[i, j] = g[j, i] = pair(item)
    if min(np.linalg.eigvalsh(g)) - 2 * DG <= 0.105:
        raise ValueError("Independent axes unresolved")
    return g


def positions(lab, g, ref, index):
    # Obtain all nine positions solely from source-correlated terminal
    # signs. Each first-site calibration uses at most three transfers.
    v = []
    err = []
    for scan in lab["scans"][:3]:
        k = local(scan)
        assert 3 * (k + DK) < np.pi
        rows = [response(b, ref, index) for b in scan["booked"]]
        p = np.array([t[0] for t in rows])
        r = max(np.hypot(a, b) for _, a, b, _ in rows) + product_error(k + DK, 64, 3)
        if np.any(abs(p) < 0.99) or max(abs(np.angle(p))) + asin(r) >= np.pi:
            raise ValueError("Ambiguous directional phase")
        v.append(np.angle(p) / k)
        err.append((asin(r) + 3 * DK) / k)
    inverse = np.linalg.inv(g)
    coeff = (inverse @ np.array(v)).T
    bound = np.linalg.norm(inverse, np.inf)
    radius = bound * (max(err) + 2 * DG * abs(coeff).max()) / (1 - bound * 2 * DG)
    if radius >= 0.1:
        raise ValueError("Position uncertainty too large")
    words = np.rint(coeff)
    resolved = bool(
        abs(coeff - words).max() <= radius and len(set(map(tuple, words))) == 9
    )
    # The interval test on the first three steps proves rank without
    # imposing the integer word hypothesis.
    star = []
    anchor = np.vstack([np.zeros(3), np.eye(3)])
    for step in anchor:
        match = np.flatnonzero(abs(abs(coeff) - step).max(axis=1) <= radius)
        if len(match) != 1:
            raise ValueError("Missing measured unit reference")
        star.append(int(match[0]))
    deficit = (
        np.linalg.norm(abs(coeff[star[1:]] - coeff[star[0]]) - np.eye(3), np.inf)
        + 6 * radius
    )
    assert deficit < 1
    x = coeff @ np.linalg.cholesky(g)
    sq = ((x[:, None] - x[None, :]) ** 2).sum(axis=2)
    z = words[:, None] - words[None, :]
    squares = np.sum((z @ g) * z, axis=2)
    # Integer words are an optional, separately checked refinement.
    return {
        "reference": star,
        "raw": coeff.tolist(),
        "radius": radius,
        "star_deficit": deficit,
        "cartesian": x.tolist(),
        "resolved_words": resolved,
        "words": words.astype(int).tolist(),
        "squares": squares.tolist(),
        "raw_squares": sq.tolist(),
        "distance_radius": 6 * radius + sqrt(sq.max()) * (2 * DG / 0.105),
        "word_square_radius": float((abs(z).sum(axis=-1) ** 2).max() * DG),
    }


def linear(rows):
    f, p, m = rows
    return [0.75 * (2 * f - p - m), 0.75 * (m - p)]


def readings(series, idx):
    return np.array([meter(s, idx) for s in series])


def history(lab, ref, idx):
    # Columns are the six cosine and sine pairs on each booked
    # endpoint. The unconditioned sign has no frequency denominator.
    g, dg = ref
    base = [np.ones(9)]
    prob = [np.ones(6)]
    field = []
    for scan in lab["scans"]:
        init = np.array([readings(s, idx) for s in scan["booked"]])
        base.extend(linear(init[:, :, 5].real.T))
        data = np.array([readings(s, idx) for s in scan["unknown"]])
        prob.extend(linear(data[:, :, 5].real.T))
        if not field:
            field.append(data[:, 0, 0])
        field.extend(linear((data[:, :, 1] / (1j * g)).T))
    a, p, z = map(np.asarray, (base, prob, field))
    train = a[:11]
    inv = np.linalg.pinv(train)
    gainmax = np.linalg.norm(inv, np.inf)
    defect = np.linalg.norm(inv @ train - np.eye(9), np.inf) + 9 * gainmax * EF
    if defect >= 1:
        raise ValueError("Spatial filters unresolved")
    # Bound unknowns using the exact l1 budget one for either column.
    residual = np.linalg.norm(inv @ train - np.eye(9), np.inf)
    assert residual < 1e-10
    dp = gainmax * 2 * EF + residual + 1e-12
    dz = gainmax * (3 * (EZ + dg) / g + EF) + residual + 1e-12
    # The signed contrast ratio cancels the common field integral.
    # For unnormalised history coefficients compare to the continuum
    # simplex moments as well as to the sampled quadrature.
    dp += 9 * INTEGRAL
    dz += 9 * INTEGRAL
    coeff = inv @ p[:11]
    electric = inv @ z[:11]
    test = a[11:]
    e1 = np.max(abs(test @ coeff - p[11:]))
    e2 = np.max(abs(test @ electric - z[11:]))
    assert e1 < 9 * dp + 2 * EF and e2 < 9 * dz + 3 * (EZ + dg) / g + EF
    assert np.min(coeff) >= -dp and abs(coeff.sum(axis=0) - 1).max() <= 9 * dp
    return {
        "probability": coeff.T.tolist(),
        "field_real": electric.T.real.tolist(),
        "field_imag": electric.T.imag.tolist(),
        "probability_radius": dp,
        "field_radius": dz,
        "gain": gainmax,
        "inverse_defect": defect,
        "reserved_probability_error": e1,
        "reserved_field_error": e2,
        "singular_values": np.linalg.svd(train, compute_uv=False).tolist(),
    }


def recover(mapping, series):
    """Recover all resolved transfers without opening a port or a name."""
    p = np.asarray(series["probability"])
    dp = series["probability_radius"]
    r = mapping["distance_radius"]
    d = np.sqrt(mapping["raw_squares"])
    pts = np.array(mapping["cartesian"])
    rows = []
    for change in np.diff(p, axis=0):
        active = np.flatnonzero(abs(change) > 2 * dp)
        incoming = [int(i) for i in active if change[i] > 0]
        outgoing = [int(i) for i in active if change[i] < 0]
        if len(incoming) != len(outgoing):
            raise ValueError("Changes inconsistent with resolved disjoint transfers")
        pairs = []
        for targets in permutations(incoming):
            links = list(zip(outgoing, targets, strict=True))
            if all(
                abs(change[i] + change[j]) <= 4 * dp and abs(d[i, j] - 1) <= r
                for i, j in links
            ):
                pairs.append(links)
        if len(pairs) != 1:
            raise ValueError("Transfers not identified")
        links = pairs[0]
        transitions = []
        for i, j in links:
            mass = (change[j] - change[i]) / 2
            transitions.append(
                {"from": i, "to": j, "weight": mass, "step": (pts[j] - pts[i]).tolist()}
            )
        rows.append({"crossings": transitions, "mean_step": (change @ pts).tolist()})
    if sum(len(q["crossings"]) for q in rows) != len(p.T) - 1:
        raise ValueError("Some visits have no resolved net current")
    return {"intervals": rows, "weight_radius": 2 * dp, "means": (p @ pts).tolist()}


def agree(a, b):
    # Find an isometry and break possible geometric ties with the
    # recovered temporal distributions, never the hidden delivery code.
    def metric(r):
        g = nx.Graph()
        for i, j in combinations(range(9), 2):
            g.add_edge(i, j, d=sqrt(r["map"]["raw_squares"][i][j]))
        return g

    d2 = sum(t["map"]["distance_radius"] for t in (a, b))
    matcher = nx.isomorphism.GraphMatcher(
        metric(a), metric(b), edge_match=lambda x, y: abs(x["d"] - y["d"]) < d2
    )
    placements = [[m[k] for k in range(9)] for m in matcher.isomorphisms_iter()]
    p, q = [np.array(t["history"]["probability"]) for t in (a, b)]
    dp = sum(t["history"]["probability_radius"] for t in (a, b))
    matches = [perm for perm in placements if np.max(abs(p - q[:, perm])) <= dp]
    if len(matches) != 1:
        raise ValueError("Matching is not unique")
    perm = matches[0]
    x, y = [np.array(t["map"]["cartesian"]) for t in (a, b)]
    y = y[perm]
    u, _, v = np.linalg.svd(x.T @ y)
    rot = u @ v
    steps = []
    velocities = []
    for f, g in zip(a["motion"]["intervals"], b["motion"]["intervals"], strict=True):
        velocities.append(
            np.linalg.norm(np.array(f["mean_step"]) @ rot - g["mean_step"])
        )
        for item in f["crossings"]:
            (other,) = [
                s
                for s in g["crossings"]
                if (s["from"], s["to"]) == (perm[item["from"]], perm[item["to"]])
            ]
            steps.append(np.linalg.norm(np.array(item["step"]) @ rot - other["step"]))
            assert abs(item["weight"] - other["weight"]) <= 2 * dp
    return {
        "step_error": max(steps),
        "mean_step_error": max(velocities),
        "placements": len(placements),
        "matching": perm,
        "rival_mismatch": min(
            np.max(abs(p - q[:, t])) for t in placements if t != perm
        ),
        "residual": np.max(abs(p - q[:, perm])),
        "map": rot.tolist(),
        "position_error": max(np.linalg.norm(x @ rot - y, axis=1)),
    }


def blind(held, labs):
    ans = {}
    for name, index in (("P", 0), ("W", 1)):
        lab = labs[name]
        r = gain(held, index)
        g = basis(lab["pairs"])
        ans[name] = {
            "gram": g.tolist(),
            "map": positions(lab, g, r, index),
            "history": history(lab, r, index),
        }
        ans[name]["motion"] = recover(ans[name]["map"], ans[name]["history"])
    return {"surveys": ans, "agreement": agree(*ans.values())}


def make():
    data = json.loads(RAW.read_bytes())
    assert (
        data["trials"] == N and data["local_trials"] == 2**48 and data["repeats"] == 64
    )
    return {
        "manifest_sha256": data["manifest_sha256"],
        "input": digest(RAW),
        **blind(data["held"], data["labs"]),
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
