"""Recover two-pair motion from measured squared ranges, without a depth chart."""

import json
from itertools import combinations, product

import numpy as np

from . import strand_field as field
from . import strand_motion as law
from .registration import HERE, digest

A = (4, 2, 5, 7)
E = (0, 1, 6, 9)
DIGITS = 10**10
ORDER = np.array(law.JOINT)
ALL = np.eye(10, dtype=np.int64)[ORDER]
REL = ALL[:, 0] - ALL[:, 1]
L = REL - REL[law.ZERO]
EXAMPLE = law.WITNESS[1:]


def replay(bank, echo):
    # Stored marks switch the apertures. Their earlier contact histories
    # never enter the optical calculation. Unit drive, with both references.
    M, N = field.moment(bank, echo, np.ones(20))
    ids = [field.track.PAIRS.index(q) for q in law.born.SITES]

    def symmetric(row):
        q = row[np.ix_(ids, ids)]
        return np.rint((1 - (q + q.T) / 2) * DIGITS).astype(np.int64)

    return symmetric(M), symmetric(N)


def locate(D, base):
    # Expose the four reference rows only. Do not use a held entry
    # even on the diagonal or in symmetrization during reconstruction.
    _i, *other = base
    B = D[list(base), :]
    G = (B[0, :, None] + B[0, other][None, :] - B[1:].T) / 2
    # Copy the Gram columns into Euclidean coordinates, fixing handedness
    # by a positive diagonal at the three non-origin landmarks.
    axes = np.linalg.cholesky(G[other, :])
    return np.linalg.solve(axes, G.T).T


def change(x, y):
    a = x[list(A)]
    b = y[list(A)]
    # Match the three independent oriented legs, allowing reflection.
    U, _, V = np.linalg.svd((a[1:] - a[0]).T @ (b[1:] - b[0]))
    q = U @ V
    shift = b[0] - a[0] @ q
    return q, shift


def exact_minors(T, rows):
    # T is twice the Gram matrix, in units of 10^-10.
    # Subtract 2e-7 times the identity before Sylvester's test.
    G = T.tolist()
    minima = [10**50] * 3
    for i, j, k in rows:
        a, b, c = G[i][i] - 4000, G[j][j] - 4000, G[k][k] - 4000
        d, e, f = G[i][j], G[i][k], G[j][k]
        den = [
            a,
            a * b - d * d,
            a * b * c + 2 * d * e * f - a * f * f - b * e * e - c * d * d,
        ]
        minima = list(map(min, minima, den))
    if min(minima) <= 0:
        raise ValueError("Insufficient directional rank")
    return minima


def differences(squares):
    T = -L @ squares @ L.T
    F = law.HALF[law.HALF != law.SWAP]
    rows = [
        p
        for h in combinations(F, 3)
        for p in product(*[(i, law.REVERSE[i]) for i in h])
    ]
    minor = exact_minors(T, rows)
    eig = np.linalg.eigvalsh(T[np.ix_(EXAMPLE, EXAMPLE)] / (2 * DIGITS))
    return {"choices": len(rows), "least_minors": minor, "witness": eig.tolist()}


def report():
    pilot = json.loads(field.PILOT.read_bytes())
    rec = json.loads((HERE / "strand_motion.json").read_bytes())
    assert pilot["manifest_sha256"] == rec["source"]["manifest_sha256"]
    results = {}
    charts = []
    for i, (home, base) in enumerate([("A", A), ("E", E)]):
        raw, flat = replay(*field.surface(pilot, [48, 28][i], bool(i)))
        D = raw / DIGITS
        x = locate(D, base)
        charts.append(x)
        held = np.array(list(combinations(sorted(set(range(10)) - set(base)), 2)))
        z = np.square(x[:, None] - x).sum(-1)
        err = abs(z - D)[tuple(held.T)].max()
        assert err < 1.0e-8
        r = D[tuple(ORDER[law.HALF].T)]
        gap = np.diff(np.sort(r)).min()
        assert gap > 0.0654
        sample = D[tuple(ORDER.T)]
        decoded = law.HALF[abs(sample[:, None] - r).argmin(axis=-1)]
        np.testing.assert_array_equal(decoded, np.minimum(np.arange(30), law.REVERSE))
        T = -L @ flat @ L.T / (2 * DIGITS)
        off = np.linalg.eigvalsh(T[np.ix_(EXAMPLE, EXAMPLE)])
        assert abs(off[0]) < 1.0e-9
        dims = []
        for F in (ALL[:, 0], ALL[:, 1], REL):
            V = F[EXAMPLE] - F[law.ZERO]
            dims.append(np.linalg.eigvalsh(-0.5 * V @ D @ V.T).tolist())
        assert np.min(dims) > 0.046
        results[home] = dict(
            anchors=[law.NAMES[j] for j in base],
            squares=raw.tolist(),
            without_internal_echoes=flat.tolist(),
            points=x.tolist(),
            held=held.tolist(),
            max_held_error=float(err),
            range_square_gap=float(gap),
            without_echo_eigenvalues=off.tolist(),
            witness_grams=dims,
            **differences(raw),
        )
    x, y = charts
    q, b = change(x, y)
    place = float(np.linalg.norm(x @ q + b - y, axis=1).max())
    assert place < 1e-8
    dt = np.mean(rec["records"]["example"]["gap_intervals"], axis=1)

    def observations(x):
        r = REL @ x
        u = r / np.linalg.norm(r, axis=-1, keepdims=True)
        seq = np.stack([ALL[:, 0] @ x, ALL[:, 1] @ x, r])[:, law.WITNESS]
        return u, np.diff(seq, axis=1) / dt[None, :, None]

    a, v = observations(x)
    c, w = observations(y)
    vel = float(np.linalg.norm(v @ q - w, axis=-1).max())
    angle = float(np.linalg.norm(a @ q - c, axis=-1).max())
    assert max(vel, angle) < 1e-8
    # Reserve the complete independently derived material chart for last.
    material = field.track.pilot_frame()
    s, t = change(x, material)
    diff = float(np.linalg.norm(x @ s + t - material, axis=1).max())
    assert diff < 1e-8
    return {
        "source": rec["source"],
        "input_sha256": {
            f: digest(HERE / f) for f in ["free_pair.json", "strand_motion.json"]
        },
        "scope": "Two supplied range readers on stored terminal marks. No midpoint or half-separation in the reconstruction. Times from the separate modular comparison.",
        "labels": law.NAMES,
        "squared_range_digits": DIGITS,
        "charts": results,
        "comparison": {
            "rotation_or_reflection": q.tolist(),
            "translation": b.tolist(),
            "max_position": place,
            "max_bearing": angle,
            "max_velocity": vel,
            "max_material": diff,
            "measured_secants_A": v.tolist(),
            "measured_secants_E": w.tolist(),
        },
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
