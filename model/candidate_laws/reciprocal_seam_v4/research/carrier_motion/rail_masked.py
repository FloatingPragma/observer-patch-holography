"""Locate a sharp charge or pair after three unreported phase displacements."""

import json
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations

import numpy as np
import sympy as sy

from ...dynamics import Sector
from . import rail_trains as rt
from .rail_extension import (
    ACTIVE,
    HERE,
    Cut,
    collect,
    decode,
    digest,
    encode,
    qa,
    qr,
    read,
    region,
)
from .rail_motion import LABELS, prefix

OUTSIDE = [
    (1597170000 + a, 1597170000 + b)
    for a, b in [(7770, 7781), (7413, 7458), (7733, 7735), (7425, 7427)]
]
GROUPS = ("PQRW", "outer")
HOME = range(11)
PAIRS = list(combinations(HOME, 2))
JL = (LABELS.index("J"), LABELS.index("L"))
BOOKS = {"single": [(i,) for i in HOME], "pair": PAIRS}
# Two linear forms on the five active material coefficients, selected on the code.
CHECK = sy.Matrix([[-2, -1, 1, 2, 0], [-2, 2, 2, -1, -2]])


def labels(q):
    return "".join(LABELS[i] for i in q)


def settings():
    cap, K = rt.prior()
    tr = read("rail_trains")
    K.extend(decode(tr["returns"][str(n)]["table"]) for n in (12, 13))
    rows = {i: r for i, *r in read("rail_extension")["registration"] + tr["extra_rows"]}
    g, edges, _sizes = region(cap, rows)
    for i in range(len(g.area)):
        for a, b in g.boundary[i]:
            g.face(b, a)
    assert len(g.area) == 329
    assert [(g.index[d], g.index[d[::-1]]) for d in OUTSIDE] == [
        (6, 17),
        (7, 18),
        (8, 14),
        (9, 21),
    ]
    assert not set(sum(edges, ())) & set(sum(OUTSIDE, ()))
    c = Cut()
    assert edges[:10] == c.edges
    path = sy.Matrix(prefix(read("rail_reroot")["edges"])).T
    assert c.paths.T == path
    return c, g, edges, path, K


def calibration(c, g, edges, K):
    # Linear displacement from an otherwise zero difference on two copies.
    taps = edges[10:] + OUTSIDE
    A = [sy.zeros(8, 9) for _ in range(14)]
    for j, d in enumerate(ACTIVE):
        minus, plus = [
            collect(c, g, defaultdict(F), sign, edges[d], 13) for sign in (-1, 1)
        ]
        for n in range(1, 14):
            for i, b in enumerate(taps):
                A[n][i, j] = (minus[n][0][b] - plus[n][0][b]) / (2 * qa.PHASE)
    assert all(r[:4, :] == k[10:, list(ACTIVE)] for r, k in zip(A, K, strict=True))
    return A


def train(table, group, n):
    off = 4 * GROUPS.index(group)
    return sy.Matrix.vstack(
        *(
            sy.Matrix.hstack(*(table[t - j][i, :] for j in range(4)))
            for i in range(off, off + 4)
            for t in range(4, 4 + n)
        )
    )


def noise(A):
    return sy.Matrix.hstack(
        *(A[:, j : j + 9] - A[:, j + 9 : j + 18] for j in (0, 9, 18))
    )


def codes(path):
    return -(decode(read("rail_caps")["static_projection"])[:, :10] * path)


def values(Q, words):
    return sy.Matrix.hstack(
        *(sum((Q[:, i] for i in word), sy.zeros(Q.rows, 1)) for word in words)
    )


def projected(A, C):
    """Exact projection onto the complement of the 27 unknown pulse directions."""
    N = noise(A)
    S = A[:, :9] * C / 54
    L = S - N * ((N.T * N).inv(method="DM") * (N.T * S))
    assert L.T * N == sy.zeros(11, 27) and L.T * L == L.T * S
    return L


def margin(L, words):
    """Each difference is a legal unit l1 separating functional after normalization."""
    V = values(L, words)
    import math

    den = math.lcm(*(int(z.q) for z in V))
    cols = [[int(z * den) for z in row] for row in V.T.tolist()]
    best = None
    for i, j in combinations(range(len(words)), 2):
        v = [a - b for a, b in zip(cols[i], cols[j], strict=True)]
        size = F(sum(a * a for a in v), den * sum(map(abs, v)))
        assert size > 0
        if best is None or size < best[0]:
            best = (size, i, j)
    m, i, j = best
    return {
        "pair": [labels(words[i]), labels(words[j])],
        "floor_times_1e12": int(m * 10**12),
    }


def analysis(table, g, C):
    A = train(table, g, 6)
    assert noise(A).to_DM().rank() == 24
    B = train(table, g, 7)
    N = noise(B)
    w = N.T.nullspace()
    assert len(w) == 1
    seven = w[0].T * B[:, :9] * C / (54 * sum(map(abs, w[0])))
    A = train(table, g, 9)
    L = sy.Matrix.hstack(*([sy.eye(9)] * 4)) * A.inv(method="DM")
    assert L * noise(A) == sy.zeros(9, 27)
    assert L * A[:, :9] == sy.eye(9)
    U = projected(train(table, g, 10), C)
    result = {}
    for key, words in BOOKS.items():
        M = list(values(seven, words))
        assert len(set(M)) == len(words)
        result[key] = {
            "placements": len(words),
            "seven_min_gap": str(min(abs(x - y) for x, y in combinations(M, 2))),
            "ten_projected_separation": margin(U, words),
        }
    return result, 54 * L


def release(c, path):
    """Sector order from registered bookings. Exterior held fixed at the J,L preparation."""
    order = sorted(range(10), key=lambda i: c.tree[i][-1])
    g = Sector(
        [c.edges[i] for i in order],
        {h: int(i in JL) for i, h in enumerate(c.homes)},
        [0] * 10,
    )
    assert len(g.words) == 55 and len(g.layers) == 5
    by_word = {}
    for i, w in enumerate(g.words):
        q = tuple(j for j, h in enumerate(c.homes) if w[g.owners.index(h)])
        flux = sy.Matrix([g.fluxes[i][order.index(j)] for j in range(10)])
        assert flux == path[:, q[0]] + path[:, q[1]] - path[:, JL[0]] - path[:, JL[1]]
        by_word[q] = (i, flux)
    return g, by_word


def simulate(g, edges, initial, salt, *, absolute=False, receivers=None):
    """Direct field update, with different unreported signs at each sharp placement."""
    e = defaultdict(F)
    for d, v in zip(edges[:10], initial, strict=True):
        qr.fb.add(e, d, F(int(v)))
    z = [F()] * len(g.area)
    pulses = np.random.default_rng(202612162000 + salt).choice([-1, 1], size=(3, 9))
    taps = edges[10:] + OUTSIDE if receivers is None else receivers
    readings = []
    for n in range(1, 14):
        if n <= 3:
            for k, sign in zip(ACTIVE, pulses[n - 1], strict=True):
                for d, a in [(edges[k], 1), (edges[k][::-1], -1)]:
                    j = g.index[d]
                    z[j] += int(sign) * a * 6 * qa.PHASE / g.area[j]
        prev = e
        e, z = qr.fb.step(g, (e, z))
        if receivers is not None and n == 11:
            return sy.Matrix([e[d] for d in taps]), pulses
        if absolute and n >= 9:
            readings.append([e[d] for d in taps])
        elif not absolute and n >= 4:
            readings.append([e[d] - prev[d] for d in taps])
    return sy.Matrix(readings).T, pulses


def decode_word(L, Y, C):
    recovered = L * sy.Matrix([a for row in Y[:, :9].tolist() for a in row])
    target = values(C, PAIRS)
    v = recovered + target[:, PAIRS.index(JL)]
    index = [k for k in range(len(PAIRS)) if v == target[:, k]]
    if len(index) != 1:
        raise ValueError("unidentified terminal pair")
    return PAIRS[index[0]]


def basis(tags):
    ix = np.indices((13, 13)).reshape(2, -1).T
    return np.exp((2j * np.pi / 13) * ((ix @ tags) % 13))


def invert_modes(raw, table):
    """Only the field filter, the reference, and the measured ordered phase ratios enter."""
    D = basis(table)
    p = (D.conj().T @ raw) / 169
    if (
        np.min(p.real) < -1e-10
        or np.max(abs(p.imag)) > 1e-10
        or np.max(abs(D @ p - raw)) > 1e-10
    ):
        raise ValueError("inconsistent phase table")
    return p.real


def coordinates(name):
    from .rail_motion import BASIS, frame

    G = np.array(
        [
            [float(sy.sympify(s)) for s in row]
            for row in read("rail_pool")["arms"][name]["gram"]
        ]
    )
    D = G.diagonal()[:, None] + G.diagonal() - 2 * G
    return frame(D, BASIS[name])


def trajectory(p, X):
    mid = np.array([(X[i] + X[j]) / 2 for i, j in PAIRS])
    centre = p.T @ mid
    offsets = centre[1:] - centre[0]
    s = np.linalg.svd(offsets, compute_uv=False)
    radii = np.array([np.linalg.norm(X[i] - X[j]) for i, j in PAIRS])
    return {
        "centres": centre.round(9).tolist(),
        "secants_per_five_records": np.diff(centre, axis=0).round(9).tolist(),
        "mean_separations": (radii @ p).round(9).tolist(),
        "offset_singular_values": s.round(9).tolist(),
    }


def experiment(c, g, edges, path, T, C, filters):
    sector, words = release(c, path)
    stops = list(range(0, 31, 5))
    order = np.random.default_rng(23713).permutation(55)
    order = [PAIRS[j] for j in order]
    slots = [words[k][0] for k in order]
    p = np.column_stack([np.abs(sector.evolve(t)[slots]) ** 2 for t in stops])
    code = values(C, PAIRS)
    target = (
        np.array(
            CHECK * (code[:5, :] - code[:5, PAIRS.index(JL)] * sy.ones(1, 55)),
            dtype=int,
        )
        % 13
    )
    assert len(set(map(tuple, target.T))) == 55
    encoded = {g: [] for g in GROUPS}
    examples = {}
    for j, key in enumerate(order):
        Y, pulses = simulate(g, edges, words[key][1], j)
        for arm, group in enumerate(GROUPS):
            Z = Y[4 * arm : 4 * arm + 4, :]
            L = filters[group]
            vector = sy.Matrix([a for row in Z[:, :9].tolist() for a in row])
            shift = L * vector
            encoded[group].append(tuple(int(x) % 13 for x in CHECK * shift[:5, :]))
            assert decode_word(L, Z, C) == key
            # Independent validation against all ten increments, including the last date.
            A = train(T, group, 10)
            mask = sy.Matrix(pulses.reshape(-1, 1).tolist()) * qa.PHASE
            delta = code[:, PAIRS.index(key)] - code[:, PAIRS.index(JL)]
            assert A[:, :9] * delta / 54 + noise(A) * mask == sy.Matrix(
                [x for row in Z.tolist() for x in row]
            )
        if j < 2:
            examples[str(j)] = {"reports": encode(Y), "terminal_check": labels(key)}
    arms = {}
    predictions = []
    for arm, name in zip(GROUPS, ("P", "Q"), strict=True):
        # Ratios for a supplied common nonvanishing reference. They are computed
        # from the simulated field differences before the inverse sees the order.
        ratios = basis(np.array(encoded[arm]).T) @ p
        decoded = invert_modes(ratios, target)
        assert np.max(abs(decoded - p[[order.index(pair) for pair in PAIRS]])) < 1e-12
        X = coordinates(name)
        traj = trajectory(decoded, X)
        assert traj["offset_singular_values"][-1] > 0.1568
        predictions.append(decoded)
        arms[arm] = {
            "calibration": name,
            "terminal_pairs_checked": 55,
            "held_tenth_increments": 220,
            "phase_ratios_real": ratios.real.round(12).tolist(),
            "phase_ratios_imag": ratios.imag.round(12).tolist(),
            "material": traj,
        }
    assert np.max(abs(predictions[0] - predictions[1])) < 1e-12
    return {
        "preparation": "J and L initially carry stock 1. Zero internal starting flux. Park after each chosen stop on fresh copies. Use JL as the electric reference.",
        "record_stops": stops,
        "ordered_pair_codes": {
            labels(q): z.tolist() for q, z in zip(PAIRS, target.T, strict=True)
        },
        "example_increments": examples,
        "arms": arms,
        "common_distribution": predictions[0].round(12).tolist(),
        "phase_status": "Calculated characteristic ratios of the terminal mixture using a common displaced probe model. A nonzero reference and phase-sensitive detection at the required strengths are conditions on the apparatus.",
    }


def make():
    c, g, edges, path, K = settings()
    T = calibration(c, g, edges, K)
    C = codes(path)
    results = {}
    filters = {}
    for name in GROUPS:
        results[name], filters[name] = analysis(T, name, C)
    return {
        "scope": "2a to 2b. Independent exterior detector quartets after parking. Three early arbitrary shifts on the nine directions. Calibrated signed mean tests and a separate conditional phase test. No proper clock or trajectory of an individual particle supplied by the comparisons.",
        "source": read("rail_caps")["source"],
        "inputs": {
            f: digest(HERE / f)
            for f in (
                "rail_extension.json",
                "rail_trains.json",
                "rail_caps.json",
                "rail_pool.json",
                "rail_reroot.json",
                "rail_signals.json",
            )
        },
        "receivers": edges[10:] + OUTSIDE,
        "charge_code": encode(C),
        "outer_calibration": [encode(x[4:, :]) for x in T[1:]],
        "separation": results,
        "release": experiment(c, g, edges, path, T, C, filters),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
