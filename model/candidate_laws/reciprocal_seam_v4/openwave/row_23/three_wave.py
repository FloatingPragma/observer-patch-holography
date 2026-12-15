"""Three colour marks. Infer order coefficients from uncombined inputs, then predict a later reading."""

from itertools import permutations, combinations
import json
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from . import mixed_probe as m

OUT = Path(__file__).with_suffix(".json")
ORDERS = list(permutations(range(3)))
X = (4, 1, -2)
TRAIN = list(combinations(range(8, 13), 3))
HELD = list(combinations(range(11, 16), 3))


def swap(j):
    return np.eye(3)[[1, 0, 2] if j == 0 else [0, 2, 1]]


def crossing(d, j, g):
    return (d * swap(j) - 1j * g * np.eye(3)) / (d + 1j * g)


def prediction(g):
    """One inversion adds one pair action. Verify agreement on the two paths to 210."""
    lookup = {ORDERS[0]: np.eye(3)}
    for p in sorted(ORDERS, key=lambda t: sum(a > b for a, b in combinations(t, 2))):
        for j in range(2):
            a, b = p[j : j + 2]
            if a > b:
                continue
            after = list(p)
            after[j], after[j + 1] = b, a
            d = X[a] - X[b]
            image = crossing(d, j, g) @ lookup[p]
            if not np.allclose(
                lookup.setdefault(tuple(after), image), image, rtol=0, atol=1e-11
            ):
                raise ValueError("inconsistent order")
    return np.vstack([lookup[p] for p in ORDERS])


def geometry():
    edges = [(i, i + 1) for j in (0, 1) for i in range(j, m.N - 1, 2)]
    sector = Sector(
        edges, dict.fromkeys(range(m.N), 1) | {0: 2, 1: 2, 2: 3}, [0] * len(edges)
    )
    if sector.electric.any():
        raise ValueError("uncontrolled electric price")
    return sector


def prepare(s):
    words = np.array(s.words)
    sites = np.nonzero(words > 1)[1].reshape(-1, 3)
    colour = (np.take_along_axis(words, sites, 1) == 3).argmax(axis=1)
    basis = np.stack([m.wave(x) for x in X])
    inputs = np.column_stack(
        [
            np.prod(basis[list(p), sites], axis=1) * (colour == j)
            for p in ORDERS
            for j in range(3)
        ]
    )
    lookup = {
        (*row, k): i for i, (row, k) in enumerate(zip(sites, colour, strict=True))
    }
    return inputs, lookup


def observe(s, inputs, lookup, phase):
    norm = np.linalg.norm(inputs, axis=0)
    v = inputs / norm

    def tap(v, triples):
        return v[[lookup[*r, k] for r in triples for k in range(3)]]

    signals = [tap(v, TRAIN), tap(v, HELD)]
    words = np.array(s.words)
    for t in range(6):
        for edge in s.layers[t % 2]:
            v = m.A * v + m.B * v[s.swaps[edge]]
            if phase == -1:
                a, b = s.edges[edge]
                v[(words[:, a] > 1) & (words[:, b] > 1)] *= phase
        if phase == "triple" and not t % 2:
            hit = np.nonzero(words > 1)[1].reshape(-1, 3)
            v[hit[:, -1] - hit[:, 0] == 2] *= -1
        if t == 1:
            signals.append(tap(v, TRAIN))
    signals.append(tap(v, HELD))
    return norm, signals


def compare(norm, signals, eigen, weights):
    launch, test, after, later = (a * norm for a in signals)
    first = after - eigen * launch
    hold = later - eigen**3 * test
    rest, base = first[:, 3:], first[:, :3]
    guess, _, rank, sv = np.linalg.lstsq(rest, -base, rcond=1e-10)
    recovered = np.vstack([np.eye(3), guess])
    # Withhold all three columns for the first wave order at the later stop.
    forecast = (eigen**3 * test @ weights - later[:, 3:] @ weights[3:]) / norm[:3]
    return {
        "forecast_first_tap": m.pack(forecast[0]),
        "max_held_error": float(abs(forecast - signals[-1][:, :3]).max()),
        "singular": np.linalg.svd(first, compute_uv=False).round(11).tolist(),
        "rank_without_seed": int(rank),
        "min_without_seed": round(float(sv[-1]), 11),
        "weight_210": m.pack(recovered[-3:]),
        "coefficient_error": float(abs(recovered - weights).max()),
        "first_residual": float(abs(first @ recovered).max()),
        "later_residual": float(abs(hold @ recovered).max()),
        "prediction_error": float(abs(hold @ weights).max()),
    }


def calibration():
    """Use one measured exchange d=3 and separate one-mark phase readings."""
    rec = next(
        x
        for x in json.loads(m.OUT.read_bytes())["trials"]
        if x["branch"] == "symmetric" and x["setting"] == 1.5
    )
    pilot, pair = (np.array(rec[k]) @ [1, 1j] for k in ("one", "pair"))
    scattering, d, _ = m.read(pilot, pair, 1)
    g = -1j * d * (1 - scattering) / (1 + scattering)
    if abs(g.imag) > 1e-9:
        raise ValueError("nonunitary calibration")
    one = m.words(False)
    sites = np.array([w.index(2) for w in one.words])
    rows = np.stack(
        [
            m.send(one, m.wave(x)[sites])[[0, 2], np.flatnonzero(sites == m.TAP).item()]
            for x in X
        ]
    )
    return float(g.real), rows


def report():
    s = geometry()
    v, lookup = prepare(s)
    g, pilots = calibration()
    weights = prediction(g)
    eigen = np.prod(pilots[:, 1] / pilots[:, 0])
    out = {
        "guide_holders": m.N,
        "orders": ORDERS,
        "labels": X,
        "one_mark": m.pack(pilots),
        "calibration": g,
        "sweep": m.pack(eigen),
        "early_positions": TRAIN,
        "late_positions": HELD,
        "response_210": m.pack(weights[-3:]),
        "readings": {},
    }
    for name, phase in [("v4", 1), ("marked_pair", -1), ("adjacent_triple", "triple")]:
        norm, signals = observe(s, v, lookup, phase)
        out["readings"][name] = compare(norm, signals, eigen, weights)
        out["readings"][name]["initial_example"] = m.pack(signals[1][0])
        out["readings"][name]["late_example"] = m.pack(signals[-1][0])
        if name == "v4":
            out["norms"] = norm.round(12).tolist()
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
