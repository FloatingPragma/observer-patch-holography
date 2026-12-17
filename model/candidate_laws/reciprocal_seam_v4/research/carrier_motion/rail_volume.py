"""Finite translation between delayed surface products, eleven positions and free scalar tests."""

import json
from itertools import combinations_with_replacement
from math import log, pi, sqrt

import numpy as np
import sympy as sy
from scipy.spatial import ConvexHull

from .rail_motion import C, forecast, prefix, read
from .registration import HERE, digest

FAILURE = 0.0005
NAMES = ("P", "Q")


def columns(a, h):
    """Only reverse pulses. Gains are fixed by the registered face-step lattice."""
    path = prefix(a["edges"])
    center, r = forecast(path, a["panels"][h]["pilot"])
    gains = np.array([18, 162, 1458])
    exact = np.rint(center * gains / a["den"]).astype(int)
    e = (r + 0.5) * gains / a["den"]
    if np.any(e >= 0.5) or np.any(abs(center * gains / a["den"] - exact) > e):
        raise ValueError("Pilot does not isolate a lattice value")
    return exact


def design(x, powers):
    return sy.Matrix([[int(u) ** i * int(v) ** j for i, j in powers] for u, v in x])


def invert(D, totals):
    """Preserve integer precision. Return counts only on a consistent code."""
    columns = D.rref()[1]
    if len(columns) != 11:
        raise ValueError("Incomplete measurement")
    data = sy.Matrix(totals)
    H = data[:, columns] * D[:, columns].inv()
    if H * D != data or not all(q.is_integer and q >= 0 for q in H):
        raise ValueError("Inconsistent totals for this preparation and calibration")
    return np.array(H.tolist(), dtype=np.int64)


def lower_order(D):
    # A pair of actual sharp-site mixtures with the same cubic answers.
    M = D[:, :10]
    w = next(v for v in M.T.nullspace() if sum(v[7:]))
    w = w * sy.ilcm(*[t.q for t in w])
    if sum(w[7:]) < 0:
        w = -w
    mass = sum(max(t, 0) for t in w)
    assert (
        sum(w) == 0
        and w.T * M == sy.zeros(1, 10)
        and (w.T * D)[:, 10:] != sy.zeros(1, 5)
    )
    return {
        "signed_weights": list(map(int, w)),
        "total_each": int(mass),
        "branch_difference": float(sum(w[7:]) / mass),
    }


def shell(X):
    """Sharp mode multipliers. Continuum probes require a calibrated coupling and wave unit."""
    u, v = sqrt((1 + C) / 2), sqrt((1 - C) / 2)
    omega = 2 * pi / (7 * u)
    energy = 4 * omega
    modes = []
    for n in (1, 2, 3):
        q = sqrt(energy**2 - (omega * n) ** 2)
        phase = np.exp(1j * n * omega * X[:, 0])
        modes.append(phase * np.cos(q * X[:, 2]))
    for n in (1, 2):
        q = sqrt(energy**2 - (omega * n) ** 2)
        assert 0 < q * v < pi
        modes.append(np.exp(1j * n * omega * X[:, 0]) * np.sin(q * X[:, 2]) / q)
    return energy, np.column_stack(
        [np.ones(11)] + [part for wave in modes for part in (wave.real, wave.imag)]
    )


def transfer(X, S, p):
    # Independently invert the normal pair and then the ordinary seven-site DFT.
    branch = p[:, 7:] @ S[7:, 7:]
    z = np.linalg.solve(S[7:, 7:].T, branch.T).T
    observed = p @ S
    core = observed[:, :7] - z @ S[7:, :7]
    x = core @ np.diag([1, 2, 2, 2, 2, 2, 2]) @ S[:7, :7].T / 7
    np.testing.assert_allclose(np.column_stack([x, z]), p, atol=1e-13, rtol=0)
    return observed


def tilted(X):
    """A different normal puts G,A,J at equal depth increments.
    Predict the channel ratios before testing any independent wave records.
    """
    from flint import arb, arb_mat, ctx

    from .local_strands import lower, upper

    with ctx.workprec(176):
        c = 1 / arb(5).sqrt()
        u = ((1 + c) / 2).sqrt()
        v = ((1 - c) / 2).sqrt()
        axis = [0, float(u), -float(v)]
        s = [0, 1, 2, 3, 4, 5, 6, 1, 2, 4, 5]
        heights = [(t % 2) * c for t in s[:7]] + [2 * c, arb(-1), arb(-1), 2 * c]
        np.testing.assert_allclose(X @ axis, [float(t) for t in heights], atol=1e-13)
        lam = 2 * arb.pi() / (7 * u)
        matrices = []
        tests = []
        for n in range(1, 4):
            q = arb(16 - n * n).sqrt() * lam
            a = c * q
            assert a > 0 and a < arb.pi()
            ratio = 2 * a.cos()
            alpha = (a + q).sin() / a.sin()
            beta = -q.sin() / a.sin()
            for f in (lambda t, q=q: (q * t).cos(), lambda t, q=q: (q * t).sin() / q):
                assert (f(2 * c) + f(0) - ratio * f(c)).contains(0)
                assert (f(-1) - alpha * f(0) - beta * f(c)).contains(0)
            tests.append(
                {
                    "n": n,
                    "q": [lower(q), upper(q)],
                    "JA": [lower(ratio), upper(ratio)],
                    "K_from_GA": [[lower(x), upper(x)] for x in [alpha, beta]],
                }
            )
        for tilted_axis in (False, True):
            h = heights if tilted_axis else [arb(0)] * 7 + [v] * 4
            rows = []
            for i, t in zip(s, h, strict=True):
                row = [arb(1)]
                for odd, nset in [
                    (False, (1, 2, 3)),
                    (True, (2, 3) if tilted_axis else (1, 2)),
                ]:
                    for n in nset:
                        q = arb(16 - n * n).sqrt() * lam
                        angle = 2 * arb.pi() * n * i / 7
                        g = (q * t).sin() / q if odd else (q * t).cos()
                        row.extend([angle.cos() * g, angle.sin() * g])
                rows.append(row)
            M = arb_mat(rows)
            inv = M.inv()
            bound = 1 / sum(x**2 for x in inv.entries()).sqrt()
            assert bound > 0.1
            matrices.append(
                {
                    "minimum_singular_lower": lower(bound),
                    "rows": [[float(t) for t in row] for row in rows],
                }
            )
        np.testing.assert_allclose(matrices[0]["rows"], shell(X)[1], atol=1e-13)
        return dict(
            normal=axis,
            z=[float(t) for t in heights],
            tests=tests,
            original_sigma_lower=matrices[0]["minimum_singular_lower"],
            **matrices[1],
        )


def mirror(F, S, T):
    """Axial reflection in the Q records and the predicted modes, origin C."""
    opposite = [6, 5, 4, 3, 2, 1, 0, 10, 9, 8, 7]
    C0 = F[3]
    X = F - C0
    assert np.array_equal(X[opposite], -X)
    # Compare the signed, equal-projection unit translations B -> K and D -> L.
    K = (F[8] - F[2]) * np.array([81, 9, 1])
    L = (F[9] - F[4]) * np.array([81, 9, 1])
    assert K.tolist() == [0, 9, 31] and np.array_equal(K, -L)
    ranks = []
    for idx in ((1, 2), (0, 1, 2)):
        coeff = X[:, idx]
        full = []
        for d in range(1, 5):
            dims = []
            for parity in (0, 1):
                terms = [
                    np.prod(coeff[:, js], axis=1).tolist()
                    for j in range(parity, d + 1, 2)
                    for js in combinations_with_replacement(range(len(idx)), j)
                ]
                dims.append(sy.Matrix(terms).rank())
            full.append(dims)
        ranks.append(full)
    assert ranks == [[[1, 2], [4, 2], [4, 5], [6, 5]], [[1, 3], [6, 3], [6, 5], [6, 5]]]
    ratio = []
    for rows, modes in ((S, [1, 2, 3, 1, 2]), (T, [1, 2, 3, 2, 3])):
        Z = (rows[:, 1::2] + 1j * rows[:, 2::2]) * np.exp(
            -6j * np.pi * np.array(modes) / 7
        )
        np.testing.assert_allclose(Z[opposite], Z.conj(), atol=3e-14, rtol=0)
        assert np.linalg.matrix_rank(np.column_stack([np.ones(11), Z.real])) == 6
        assert np.linalg.matrix_rank(Z.imag) == 5
        if rows is T:
            for n in (1, 2, 3):
                gamma = np.exp(4j * np.pi * n / 7)
                bk = Z[8, n - 1] - Z[2, n - 1]
                dl = Z[9, n - 1] - Z[4, n - 1]
                assert abs(bk) > 0.1 and abs(dl - gamma * bk) < 1e-13
                ratio.append([float(gamma.real), float(gamma.imag)])
    return {
        "permutation": opposite,
        "Q_center": C0.tolist(),
        "Q_BK_1458": K.tolist(),
        "Q_DL_1458": L.tolist(),
        "predicted_DL_over_BK": ratio,
        "even_odd_23": ranks[0],
        "even_odd_123": ranks[1],
    }


def make():
    a = read("rail_signals")
    r = read("rail_motion")
    b = read("rail_products")
    assert (
        b["signals_sha256"]
        == r["inputs"]["rail_signals.json"]
        == digest(HERE / "rail_signals.json")
    )
    X = np.array(r["survey"]["canonical"])
    energy, S = shell(X)
    sigma = float(np.linalg.svd(S, compute_uv=False)[-1])
    assert sigma > 0.1
    # Scalar response for an azimuth held out of the five modes.
    tang = pi / (2 * sqrt((1 - C) / 2))
    normal = sqrt(energy**2 - tang**2)
    test = np.exp(1j * (tang * X[:, 1] + normal * X[:, 2]))
    tables = {h: columns(a, h) for h in NAMES}
    forms = {h: design(F[:, 1:], b["powers"]) for h, F in tables.items()}
    matched = sy.Matrix.hstack(forms["P"][:, :6], forms["Q"][:, 1:6])
    assert matched.det() == 47999264005993130156096
    early = [design(F[:, :2], b["powers"][:6]) for F in tables.values()]
    first = sy.Matrix.hstack(early[0], early[1][:, 1:])
    assert first.rank() == 10 and first[5, :] == first[6, :]
    combos = {h: invert(forms[h], b["panels"][h]["sums"]) for h in NAMES}
    joined = [
        p + q[1:]
        for p, q in zip(*(b["panels"][h]["matched"] for h in NAMES), strict=True)
    ]
    combos["together"] = invert(matched, joined)
    N = b["shots"]
    eps = sqrt(log(2 * 3 * 11 * 11 / FAILURE) / (2 * N)) + 1e-10
    tilt = tilted(X)
    trials = {}
    for name, total in combos.items():
        assert (total.sum(axis=1) == N).all()
        p = total / N
        diffs = {}
        for h in NAMES:
            ref = r["panels"][h]
            diff = float(np.max(abs(p - ref["probabilities"])))
            assert diff < eps + ref["eps"]
            diffs[h] = diff
        waves = transfer(X, S, p)
        held = np.linalg.solve(S, test)
        pred = waves @ held
        np.testing.assert_allclose(pred, p @ test, rtol=0, atol=1e-13)
        trials[name] = {
            "counts": total.tolist(),
            "max_frequency_difference": diffs,
            "shell": waves.tolist(),
            "tilted": (p @ np.array(tilt["rows"])).tolist(),
            "held_azimuth": np.column_stack([pred.real, pred.imag]).tolist(),
        }
    # Separate draws have the same probabilities but do not share sampling errors.
    broken = (
        sy.Matrix(
            [
                p[:6] + q[1:6]
                for p, q in zip(*(b["panels"][h]["sums"] for h in NAMES), strict=True)
            ]
        )
        * matched.inv()
    )
    # Infinity-norm sensitivity to independent errors of normalized raw moments.
    scale = sy.diag(*[max(map(abs, matched[:, j])) for j in range(11)])
    inv = scale * matched.inv()
    gain = max(sum(map(abs, inv[1:, j])) for j in range(11))
    return {
        "source": r["source"],
        "inputs": {
            name: digest(HERE / name)
            for name in ("rail_signals.json", "rail_motion.json", "rail_products.json")
        },
        "scope": "2a to 2b. Exact aggregate moments of stopped records. Scalar translation is a conditional prediction for calibrated probes.",
        "labels": r["labels"],
        "guide": a["guide"],
        "shots": N,
        "powers": b["powers"],
        "coded": {
            h: {
                "readings": tables[h].tolist(),
                "ranks": [forms[h][:, :n].rank() for n in (3, 6, 10, 15)],
                "pivots": list(forms[h].rref()[1]),
                "equal_cubics": lower_order(forms[h]),
            }
            for h in NAMES
        },
        "shared": {
            "determinant": int(matched.det()),
            "first_two_rank": first.rank(),
            "normalized_error_gain": float(gain),
            "unmatched_noninteger": sum(not z.is_integer for z in broken),
            "unmatched_min": float(min(broken) / N),
        },
        "reflection": mirror(tables["Q"], S, np.array(tilt["rows"])),
        "free": {
            "tilted": tilt,
            "energy": energy,
            "rows": S.tolist(),
            "min_singular": sigma,
            "hull_volume": float(ConvexHull(X).volume),
            "exposed_radius": float(np.linalg.norm(X, axis=1).max()),
        },
        "results": trials,
        "frequency_error": eps,
        "failure_upper": FAILURE + r["failure_upper"],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
