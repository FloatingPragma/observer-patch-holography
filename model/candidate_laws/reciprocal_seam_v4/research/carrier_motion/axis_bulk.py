"""Read the seven-site spatial and temporal predictions from two local tapes.

The decoder gets the registered instruments, the angular and word
frequencies and the shared endpoint names. It has no launch key.
"""

import json
from functools import cache
from itertools import product
from math import log, pi, sin, sqrt

import numpy as np
from scipy.spatial import ConvexHull
from scipy.spatial.distance import pdist, squareform

from ...openwave.row_23 import neutral_stress
from ...openwave.row_26 import blind_bins
from . import axis_words as w
from . import registration

HERE = w.HERE
INPUT = HERE / "axis_tapes.json"
CERT = HERE / "axis_words.json"
ALPHA = 0.001
MARKS = [57, 60, 63, 66, 69]
REVEAL = [0, 1, 2, 3, 4, 5, 6, *MARKS]


def ruler(data, team):
    """Six directed displacements from signed comparisons at the home."""
    rows = np.asarray(data["panels"][team]["signed_pairs"], dtype=np.int64)
    n = data["angle_trials"]
    assert np.all(rows.sum(axis=1) == n)
    coefficient = 3 / sin(2 * pi / 5) ** 2
    y = coefficient * (rows[:, 2] - rows[:, 0]) / n
    eps = coefficient * sqrt(2 * log(2 * 42 / ALPHA) / n)
    a = np.array([-1, -1 / sqrt(5), 1 / sqrt(5), 1])
    agree = abs(y[:, None] - a) <= eps
    if not np.all(agree.sum(axis=1) == 1):
        raise ValueError("A signed comparison is unresolved")
    gram = np.zeros((6, 6))
    raw = gram.copy()
    for (i, j), z, r in zip(
        data["angle_questions"], a[agree.argmax(axis=1)], y, strict=True
    ):
        gram[i, j] = gram[j, i] = z
        raw[i, j] = raw[j, i] = r
    pick = [0, 1, 3] if not team else [3, 0, 1]
    sub = gram[np.ix_(pick, pick)]
    raw_lower = float(np.linalg.eigvalsh(raw[np.ix_(pick, pick)])[0] - 3 * eps)
    assert raw_lower > 0
    chart = np.linalg.cholesky(sub)
    # Each home chooses its own orientation. Use the six actual links,
    # including the spoke, to test both recovered frames.
    if team:
        chart[:, -1] *= -1
    step = np.linalg.solve(chart, gram[pick]).T
    np.testing.assert_allclose(step @ step.T, gram, atol=1e-12)
    points = np.zeros((7, 3))
    for delta, (i, j) in zip(step, data["ordered_edges_zero_based"], strict=True):
        points[j] = points[i] + delta
    points -= points[w.HOMES[team]]
    return {
        "gram": gram.tolist(),
        "raw_lower": raw_lower,
        "raw_radius": eps,
        "points": points.tolist(),
        "step": step.tolist(),
        "parallelepiped": float(abs(np.linalg.det(chart))),
    }


def align(panels):
    x, y = [np.asarray(row["points"]) for row in panels]
    a, b = [np.asarray(row["step"])[[0, 1, 3]] for row in panels]
    # Fix the map with three shared transfers and the guest as origin.
    rot = np.linalg.solve(a, b)
    shift = y[6] - x[6] @ rot
    np.testing.assert_allclose(rot @ rot.T, np.eye(3), atol=1e-12)
    np.testing.assert_allclose(x @ rot + shift, y, atol=1e-12)
    return rot, shift


def decode(back, frequencies):
    # Coefficients for all target readings, derived solely from the word
    # frequencies. Project on normalization, which cannot enlarge error.
    v = (back / w.DEN) @ frequencies
    v[:20] += (1 - sum(v[:20])) / 20
    tab = np.diag(v[:20].astype(complex))
    tab[w.I, w.J] = v[20:210] + 1j * v[210:]
    tab[w.J, w.I] = tab[w.I, w.J].conj()
    return tab


@cache
def charge_stops():
    _, s, x, labels = w.apparatus()
    gates = w.guide.gates(s)
    stops = {}
    for i in range(max(REVEAL) + 1):
        if i in REVEAL:
            stops[i] = np.stack([w.guide.effect(x, loc) for loc in (labels == 1).T])
        x = w.guide.advance(gates[i % 3], x)
    return np.stack([stops[i] for i in REVEAL])


@cache
def extra():
    """Unprobed neutral variations. No visitor and no six early readings."""
    n = neutral_stress.nb
    q, current, _ = neutral_stress.frame(1)
    effects = np.zeros((4, 4, 20, 20), complex)
    classes = blind_bins.ex.BINS
    for i, bits in enumerate(product(range(2), repeat=5)):
        k = n.ID
        for j, (arm, b) in enumerate(zip((1, 3, 0, 2, 4), bits, strict=True)):
            if j == 2:
                k = n.B @ k
            k = (n.P[arm] if b else n.ID - n.P[arm]) @ k
        c = next(r for r, g in enumerate(classes) if i in g)
        for row, word in zip(k, n.WORDS, strict=True):
            e = blind_bins.decode(
                *bits[:3], bits[-1], word[0] // 4, word[4] // 4, word[5] // 4
            )
            effects[c, e] += np.outer(row.conj(), row)
    np.testing.assert_allclose(effects.sum(axis=(0, 1)), n.ID, atol=1e-13)
    return q, current[2], effects


def mean(effects, tab):
    return np.einsum("...ij,ji->...", effects, tab).real


def readings(tab, points):
    p = mean(charge_stops(), tab)
    q, flow, labels = extra()
    a = mean(labels, tab)
    sites = mean(q, tab)
    d2 = squareform(pdist(points[:6], "sqeuclidean"))
    # Also read the aperture on a centred triad. This removes a binary
    # layer and keeps the planar component at a new normalization.
    short = points[3] - points[4]
    faces = np.array([points[1] - points[0], points[1] - points[2], short])
    normal = faces.sum(axis=0)
    normal /= np.linalg.norm(normal)
    flat = points - np.outer(points @ normal, normal)
    planar = squareform(pdist(flat[:6], "sqeuclidean")) / np.sum(
        (flat[1] - flat[0]) ** 2
    )
    return {
        "unmonitored": p.tolist(),
        "mean_position": (p @ points).tolist(),
        "velocity_per_write": (np.diff(p[-5:] @ points, axis=0) / 3).tolist(),
        "ordered_exchange": float(sum(sites)),
        "site_profile": sites.tolist(),
        "current34": float(mean(flow, tab)),
        "area_weights_material": (d2 @ sites).tolist(),
        "area_weights_centred": (planar @ sites).tolist(),
        "compared_letters": a.tolist(),
        "log_extensions_nats": float(log(2) * (2 * a[0].sum() + a[1].sum())),
    }


def read_team(data, proof, team, step):
    home = w.HOMES[team]
    pane = data["panels"][team]
    assert (
        proof["panels"][team]["observer"]
        == pane["observer"]
        == data["source"]["holders"][home]
    )
    rows = w.effects(step, home)
    back = w.inverse_estimate(rows)
    safety = w.certificate(rows, back)
    assert (
        safety["total_residual_billionths"] < 8000
        and safety["inverse_norm_upper"] <= 9000
    )
    frame = ruler(data, team)
    x = np.array(frame["points"])
    out = {}
    tables = {}
    for key, record in pane["local_words"].items():
        p = np.array(record["rate_units"]) / data["rate_scale"]
        sample = np.array(record["counts"]) / data["word_trials"]
        if (
            min(p) < 0
            or abs(sum(p) - 1) > 1e-10
            or min(sample) < 0
            or abs(sum(sample) - 1) > 1e-10
        ):
            raise ValueError("Incomplete word record")
        tab = decode(back, p)
        empirical = decode(back, sample)
        out[key] = readings(tab, x)
        survey = readings(empirical, x)
        out[key]["sampled_current34"] = survey["current34"]
        out[key]["sampled_exchange"] = survey["ordered_exchange"]
        out[key]["sampled_unmonitored"] = survey["unmonitored"]
        tables[key] = tab
    return {"observer": pane["observer"], "ruler": frame, "predictions": out}, tables


def compare(data):
    assert data["alphabet"] == list(w.LETTERS)
    proof = json.loads(CERT.read_bytes())
    assert data["writes"] == proof["local_writes"]
    assert data["source"] == proof["source"]
    step = w.constrained_step()
    panels = []
    tables = []
    for team in (0, 1):
        pane, tab = read_team(data, proof, team, step)
        panels.append(pane)
        tables.append(tab)
    rot, delta = align([p["ruler"] for p in panels])
    holder = panels[0]["ruler"]
    x = np.array(holder["points"])
    openings = []
    # The circuit bounds possible support. Check the resolved arrivals
    # independently with both receivers' word laws for each preparation.
    reached = {6}
    locations = []
    for t in range(6):
        if t:
            before = reached.copy()
            for i, j in data["source"]["layers"][(t - 1) % 3]:
                ends = {i - 1, (j or 7) - 1}
                if before & ends:
                    reached.update(ends)
        v = sorted(reached)
        for panel in panels:
            for row in panel["predictions"].values():
                for instrument in ("unmonitored", "sampled_unmonitored"):
                    p = np.asarray(row[instrument][t])
                    if set(np.flatnonzero(p > 0.01)) != reached:
                        raise ValueError("Unresolved first arrival")
        locations.append([i + 1 for i in v])
        mass = 0 if len(v) < 4 else ConvexHull(x[v]).volume
        openings.append(float(mass))
    miss = []
    for key in tables[0]:
        a, b = [p["predictions"][key] for p in panels]
        miss.append(
            np.max(
                abs(np.asarray(a["mean_position"]) @ rot + delta - b["mean_position"])
            )
        )
        miss.append(
            np.max(
                abs(np.asarray(a["velocity_per_write"]) @ rot - b["velocity_per_write"])
            )
        )
    return {
        "source": data["source"],
        "word_marks": data["writes"],
        "fresh_comparison_marks": REVEAL,
        "scope": "2a and 2b. The observer tapes supply frequencies and angular comparisons. The common action, registers, matched writes and material response convention are supplied. Positions and velocities are ensemble readings. The enclosed volume is the convex hull of accessible sites.",
        "rotation": rot.tolist(),
        "translation": delta.tolist(),
        "max_frame_component_difference": float(max(miss)),
        "resolved_holders_one_based": locations,
        "volumes_through_writes_zero_to_five": openings,
        "panels": panels,
    }, tables


def make():
    data = json.loads(INPUT.read_bytes())
    report, _ = compare(data)
    report["tapes_sha256"] = registration.digest(INPUT)
    return report


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
