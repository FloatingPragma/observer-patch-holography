"""Learn the spatial chart from three returns with anonymous angular totals."""

import argparse
import json
from itertools import combinations, product
from math import exp, isqrt

import numpy as np
import sympy as sy

from ...dynamics import Sector
from . import flight
from .rail_motion import BASIS, LABELS, prefix, read
from .rail_reconstruction import spatial
from .rail_stream import HERE, SHOTS, Cut, digest

QUESTIONS = {"P": (0, 1, 4), "Q": (5, 8, 9)}
SEED = 202612161836
GRID = 10**8
ROOT = isqrt(GRID**2 // 5)
SYMBOLS = np.asarray([-GRID, -ROOT, ROOT, GRID], dtype=np.int64)
DELTA = GRID * 11 // 5000  # .0022 for the joint angular and frequency comparison
STOPS = [5, 10, 15, 20, 25, 30]


def instrument(c, rng):
    """Pool the terminal circular readouts at occupied heads. Keep the no-answer outcomes."""
    edges = [
        (c.homes[i], c.homes[j]) for i, j, *_ in sorted(c.tree, key=lambda row: row[-1])
    ]
    columns = []
    for label in [1, 2, 3]:
        g = Sector(edges, {h: label * int(h == c.homes[0]) for h in c.homes}, [0] * 10)
        where = [
            next(i for i, w in enumerate(g.words) if w[g.owners.index(h)])
            for h in c.homes
        ]
        columns.append([g.evolve(t)[where] for t in STOPS])
    A = np.stack(columns, axis=-1)
    np.testing.assert_allclose(A, A[:, :, :1] * np.ones(3), atol=1.0e-14, rtol=0)
    states = flight.spectrum()
    # Each home except G has exactly one incoming contact. No home index is
    # included in a receiver's circular report.
    yes = np.zeros((len(STOPS), 12))
    no = yes.copy()
    other = yes.copy()
    for _, j, _, q, _ in c.tree:
        local = A[:, j, :]
        received = (local[:, :, None] * local[:, None, :].conj())[:, None] * states[
            None
        ]
        yes += np.einsum("tmij,ji->tm", received, states[q]).real
        no += np.einsum("tmij,ji->tm", received, states[q].conj()).real
        other += np.trace(received, axis1=-2, axis2=-1).real
    miss = 1 - other
    assert abs(miss - abs(A[:, 0, :1]) ** 2).max() < 1.0e-12
    probs = np.stack([miss, yes, no, other - yes - no], axis=-1)
    assert probs.min() > -1.0e-12
    return np.asarray(
        [
            [rng.multinomial(SHOTS, p.clip(min=0) / p.clip(min=0).sum()) for p in block]
            for block in probs
        ]
    )


def calibration():
    """One registered probe standard, with no link assignments."""
    v = flight.spectrum()
    law = np.einsum("mij,nji->mn", v, v - v.conj()).real
    code = SYMBOLS[np.argmin(abs(law[:, :, None] - SYMBOLS / GRID), axis=-1)]
    assert abs(law - code / GRID).max() < 1 / GRID
    return code


def frequencies(rows, keys):
    out = []
    for t in STOPS:
        row = rows[t]
        assert row["stop"] == t
        data = dict(row["bins"])
        assert set(data) == set(keys) and sum(data.values()) == SHOTS
        out.append([data[k] for k in keys[1:]])
    return np.asarray(out, dtype=np.int64)


def possibilities(m, y):
    """Complete 4^10 search by columns, with conservative integer brackets."""
    answers = [[] for _ in range(3)]
    assert m.shape == (3, 10) and y.shape == (3, 3)
    assert m.min() >= 0 and m.sum(axis=1).max() <= SHOTS and abs(y).max() <= SHOTS
    for base in range(0, 4**10, 4**8):
        rows = (np.arange(base, base + 4**8)[:, None] >> np.arange(0, 20, 2)) % 4
        predicted = SYMBOLS[rows] @ m.T
        for k in range(3):
            keep = abs(predicted - y[:, k] * GRID).max(axis=1) <= SHOTS * (DELTA + 1)
            answers[k].extend(rows[keep].tolist())
    return answers


def assignments(options, letters):
    rows = {tuple(v): i for i, v in enumerate(letters.tolist())}
    if len(rows) != 12:
        raise ValueError("The three probe settings do not identify a port")
    for triple in product(*options):
        word = [rows.get(x, -1) for x in zip(*triple, strict=True)]
        if min(word) >= 0:
            yield word


def exact(a):
    vals = dict(
        zip(
            SYMBOLS, (-sy.S.One, -sy.sqrt(5) / 5, sy.sqrt(5) / 5, sy.S.One), strict=True
        )
    )
    return sy.Matrix([[vals[x] for x in row] for row in a])


def decode(m, y, settings, code):
    """Only the pooled 3 by 3 counts and the three field histograms enter."""
    options = possibilities(m, y)
    book = -code[:, settings]
    letters = np.argmin(abs(book[:, :, None] - SYMBOLS), axis=-1)
    candidates = list(assignments(options, letters))
    if len(candidates) != 1:
        raise ValueError("No unique registration")
    word = candidates[0]
    residual = abs(m @ book[word] - y * GRID)
    if residual.max() > SHOTS * (DELTA - 1):
        raise ValueError("Rounding could affect the selected assignment")
    return word, list(map(len, options))


def estimate_chart(settings, word, code, ends):
    H = exact(code[np.ix_(settings, settings)])
    Z = exact(-code[word][:, settings])
    step = (Z * H.inv().applyfunc(sy.radsimp) * Z.T).applyfunc(sy.expand)
    L = sy.Matrix(-prefix(ends))
    G = (L * step * L.T).applyfunc(sy.expand)
    assert all(step[i, i] == 1 for i in range(10))
    _, chart = spatial(G)
    return G, chart


def solve(m, raw, name, ends, code):
    """No home trits, port numbers, trajectory amplitudes or candidate coordinates."""
    settings = QUESTIONS[name]
    assert np.array_equal(np.array(ends)[:, 1], np.arange(1, 11))
    assert raw.shape == (6, 12, 4) and np.all(raw.sum(axis=2) == SHOTS)
    # Reverse the head convention to get a positive outward step.
    signed = raw[:, :, 2] - raw[:, :, 1]
    y = signed[:3, settings]
    # The empirical pooled response itself excludes two linear coordinates.
    J = sy.Matrix(y) / SHOTS
    B = J * J.T
    gap = 4 * B.det() - sy.Rational(1, 250) ** 2 * B.trace() ** 2
    if gap <= 0:
        raise ValueError("Rank of the raw directional table unresolved")
    word, sizes = decode(m[:3], y, settings, code)
    G, chart = estimate_chart(settings, word, code, ends)
    # Withhold every other setting and the last three dates.
    error = abs(-m @ code[word] - signed * GRID)
    hold = np.ones((6, 12), dtype=bool)
    hold[:3, settings] = False
    maximum = int(error[hold].max())
    assert maximum <= SHOTS * (DELTA - 1)
    assert not m[:2, 8].any() and m[2, 8] > 0
    # An opposite incoming L signal is silent until the third return.
    rival = word.copy()
    rival[8] = int(code[word[8]].argmin())
    neg = abs(-m @ code[rival] - signed * GRID)
    assert np.array_equal(neg[:2], error[:2]) and neg[
        2, list(settings)
    ].max() > SHOTS * (DELTA + 1)
    return G, {
        "settings": settings,
        "rank_margin": str(gap),
        "column_counts": sizes,
        "recovered": word,
        "gram": chart["gram"],
        "first_two_ambiguous": "L",
        "held_count": int(hold.sum()),
        "pooled_max_error": maximum / (GRID * SHOTS),
        "opposite_L_error": float(neg[2, list(settings)].max() / (GRID * SHOTS)),
    }


def make(mount=False):
    c = Cut(mount)
    history = read("rail_stream")
    keys = read("rail_charge_map")
    assert (
        history["source"]["manifest_sha256"]
        == keys["source"]["manifest_sha256"]
        == c.meta["manifest_sha256"]
    )
    c.meta["inputs"].update(
        {
            f: digest(HERE / f)
            for f in [
                "rail_stream.json",
                "rail_charge_map.json",
                "flight.py",
                "../../charts.py",
            ]
        }
    )
    seed = np.random.default_rng(SEED)
    code = calibration()
    keys = [v % keys["modulus"] for v in keys["homes"]]
    ends = [e[:2] for e in c.tree]
    results = {}
    grams = []
    X = {}
    from .field_positions import frame

    for name in QUESTIONS:
        m = frequencies(history["panels"][name]["records"], keys)
        raw = instrument(c, seed)
        G, result = solve(m, raw, name, ends, code)
        results[name] = {"counts": raw.tolist(), "populations": m.tolist(), **result}
        grams.append(G)
        distance = np.array(
            [
                [float(G[i, i] + G[j, j] - 2 * G[i, j]) for j in range(11)]
                for i in range(11)
            ]
        )
        X[name] = frame(distance, BASIS[name])
    assert grams[0] == grams[1]
    # Unseal the independent per-link readings and generator assignment.
    assert (
        [e[3] for e in c.tree] == results["P"]["recovered"] == results["Q"]["recovered"]
    )
    assert history["order"] == LABELS
    for name, x in X.items():
        np.testing.assert_allclose(
            x, history["panels"][name]["positions"], atol=1.0e-11, rtol=0
        )
    # Compare in the P and Q local frames. Use four matches and hold seven.
    i, *j = BASIS["P"]
    R = np.linalg.solve(X["P"][j] - X["P"][i], X["Q"][j] - X["Q"][i])
    b = X["Q"][i] - X["P"][i] @ R
    miss = np.linalg.norm(X["P"] @ R + b - X["Q"], axis=1)
    assert np.linalg.norm(R @ R.T - np.eye(3)) < 1.0e-11 and miss.max() < 1.0e-11
    pairs = max(
        len(np.unique(code[:, ab], axis=0)) for ab in combinations(range(12), 2)
    )
    assert pairs == 8
    risk = (
        2
        * 2
        * 6
        * (1024 * exp(-SHOTS * 0.0012**2 / 2) + 12 * exp(-SHOTS * 0.001**2 / 2))
    )
    assert risk < 0.00002
    return {
        "scope": "2a and 2b. Anonymous circular counts on six matched returns. Known incidence, registered probe law and calibrated exterior dictionary. Independent simulated terminal copies.",
        "source": c.meta,
        "seed": SEED,
        "shots": SHOTS,
        "order": LABELS,
        "stops": STOPS,
        "probes": code.tolist(),
        "grid": GRID,
        "angular_margin": 0.001,
        "distribution_margin": 0.0012,
        "sampling_risk": risk,
        "two_setting_maximum": pairs,
        "arms": results,
        "four_matches": BASIS["P"],
        "held_homes": 7,
        "transform": R.tolist(),
        "translation": b.tolist(),
        "frame_miss": float(miss.max()),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
