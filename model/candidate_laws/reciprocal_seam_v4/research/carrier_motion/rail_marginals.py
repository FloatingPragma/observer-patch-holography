"""Local electric moments at five field visits determine all 55 pair probabilities."""

import json
from itertools import combinations_with_replacement
from math import comb

import numpy as np
import sympy as sy
from flint import fmpz_mat, nmod_mat

from . import rail_masked as m

STOPS = tuple(range(0, 31, 5))
DEN = 10**9
P = 1009


def pilot(C):
    """Single-visit expectations from the separately calibrated pulse responses."""
    _, K = m.rt.prior()
    t = m.read("rail_trains")
    K.extend(m.decode(t["returns"][str(n)]["table"]) for n in (12, 13))
    A = m.values(C, m.PAIRS)
    dif = (A - A[:, m.PAIRS.index(m.JL)] * sy.ones(1, 55)) / 54
    V = sy.zeros(8, 55)
    output = []
    for j, q in enumerate(m.read("rail_masked")["outer_calibration"], 1):
        T = K[j][10:, list(m.ACTIVE)].col_join(m.decode(q))
        V += T * dif
        if j >= 9:
            output.append(V)
    return sy.Matrix.vstack(*output)


def cubic(C):
    """A pair of positive distributions with identical cubic data. Check the centre gap."""
    Z = m.values(C[:5, :], m.PAIRS).col_join(sy.ones(1, 55))
    M = sy.Matrix(
        [
            [sy.prod(Z[t, j] for t in word) for j in range(55)]
            for word in combinations_with_replacement(range(6), 3)
        ]
    )
    w = {
        "GB": 4,
        "GC": -8,
        "GD": 4,
        "AB": -12,
        "AC": 24,
        "AD": -12,
        "AK": 1,
        "BC": -2,
        "BJ": 4,
        "CD": 1,
        "CJ": -8,
        "DJ": 4,
    }
    v = sy.Matrix([w.get(m.labels(a), 0) for a in m.PAIRS])
    assert M * v == sy.zeros(56, 1) and M.to_DM().rank() == 44
    mass = sum(max(0, int(z)) for z in v)
    a = sy.zeros(11, 1)
    for val, (i, j) in zip(v, m.PAIRS, strict=True):
        a[i] += val / (2 * mass)
        a[j] += val / (2 * mass)
    gram = sy.Matrix(
        [
            [sy.sympify(t) for t in row]
            for row in m.read("rail_pool")["arms"]["P"]["gram"]
        ]
    )
    return {
        "cubic_rank": 44,
        "weights": w,
        "mass": mass,
        "centre_gap_squared": str(sy.expand((a.T * gram * a)[0])),
    }


def design(Y):
    scale = [max(map(abs, row)) for row in Y.tolist()]
    assert min(scale) > 0
    Z = sy.diag(*[1 / q for q in scale]) * Y
    M = sy.Matrix.vstack(
        sy.ones(1, 55), *(Z.applyfunc(lambda v, k=k: v**k) for k in range(1, 5))
    )
    return scale, M


def precision(M):
    # Prove a singular value bound without treating a floating SVD as a certificate.
    assert M.shape == (81, 55)
    assert nmod_mat(m.rt.modular(M, P), P).rank() == 55
    R = fmpz_mat(
        [[int(sy.floor(DEN * t + sy.S.Half)) for t in row] for row in M.tolist()]
    )
    G = R.transpose() * R
    for i in range(55):
        G[i, i] -= 101000**2
    rows = G.tolist()
    assert all(
        fmpz_mat([line[:k] for line in rows[:k]]).det() > 0 for k in range(1, 56)
    )
    return {
        "prime": P,
        "rank": 55,
        "positive_leading_minors": 55,
        "singular_value_lower_bound": 0.0001,
    }


def instruments(raw, distributions):
    """One scalar per trial. Common, deliberately asymmetric detector noise for each trial."""
    # Subtract the matched reference mean before taking powers.
    reference_mean = raw[:, m.PAIRS.index(m.JL)]
    values = np.asarray(raw - reference_mean * sy.ones(1, 55), dtype=float)

    # Two point apparatus with stationary weights, applied to both science and reference copies.
    def moment(k):
        return (2 * (values - 1 / 64) ** k + (values + 1 / 32) ** k) / 3

    reference = np.array([moment(k)[:, m.PAIRS.index(m.JL)] for k in range(5)])
    mixed = np.array([moment(k) @ distributions for k in range(5)])
    return reference, mixed


def deconvolve(reference, mixed, scale):
    """Triangular removal of the matched reference, then response normalization."""
    if not np.allclose(reference[0], 1) or not np.allclose(mixed[0], 1):
        raise ValueError("mass")
    t = [np.ones_like(mixed[0])]
    for k in range(1, 5):
        t.append(
            mixed[k]
            - sum(comb(k, j) * reference[k - j, :, None] * t[j] for j in range(k))
        )
    x = np.array(scale, dtype=float)[:, None]
    return np.vstack([t[0][0]] + [t[k] / x**k for k in range(1, 5)])


def recover(M, b, atol=1e-9):
    A = np.asarray(M, dtype=float)
    p = np.linalg.lstsq(A, b, rcond=None)[0]
    if min(p.flatten()) < -atol or np.max(abs(A @ p - b)) > atol:
        raise ValueError("incompatible marginal moments")
    return p / p.sum(axis=0)


def make():
    c, g, edges, path, _ = m.settings()
    sector, words = m.release(c, path)
    C = m.codes(path)
    Y = pilot(C)
    # Common unreported train before the first three visits. Same train for the reference.
    raw = sy.Matrix.hstack(
        *(
            m.simulate(g, edges, words[q][1], 173, absolute=True)[0].T.reshape(40, 1)
            for q in m.PAIRS
        )
    )
    assert raw - raw[:, m.PAIRS.index(m.JL)] * sy.ones(1, 55) == Y
    slots = [words[q][0] for q in m.PAIRS]
    probability = np.column_stack([abs(sector.evolve(t)[slots]) ** 2 for t in STOPS])
    result = {}
    for j, name in enumerate(m.GROUPS):
        sel = [8 * t + 4 * j + i for t in range(5) for i in range(4)]
        scale, M = design(Y[sel, :])
        reference, mixed = instruments(raw[sel, :], probability)
        b = deconvolve(reference, mixed, scale)
        est = recover(M, b)
        assert np.max(abs(est - probability)) < 1e-9
        result[name] = {
            "proof": precision(M),
            "calibration_scale": list(map(str, scale)),
            "reference": reference.tolist(),
            "mixed": mixed.tolist(),
            "normalized_moments": b.tolist(),
            "material": m.trajectory(est, m.coordinates(("P", "Q")[j])),
        }
    return {
        "scope": "2a to 2b. Terminal pair release on the Q guide. Calculated marginal moment comparison with supplied common additive readout. No simultaneous sharp field measurement. No proper-time calibration.",
        "source": m.read("rail_caps")["source"],
        "inputs": {
            f: m.digest(m.HERE / f)
            for f in ("rail_masked.json", "rail_trains.json", "rail_pool.json")
        },
        "record_stops": STOPS,
        "field_visits": [9, 10, 11, 12, 13],
        "detector": "Centre both arms on the matched JL mean. Add -1/64 with probability 2/3, otherwise 1/32. Reference and trial receive the same early train.",
        "control": cubic(C),
        "arms": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
