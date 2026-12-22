"""Retrospective test of reciprocal finite changes on one Thread return."""

from itertools import combinations
from pathlib import Path
import json

import numpy as np

HERE = Path(__file__).parent
CASES = ("original", "far", "short", "wait", "near", "meter", "shortfar")
EARLY = ("original", "launch", "one", "stay")
EPS = 1e-8


def gains(mesh, row):
    """Recover using the appointments, including both views of each exchange."""
    i, j = mesh.pair.T
    if not np.all(i < j):
        raise ValueError("lower address convention")
    t = np.arange(6)[:, None]

    def read(a, b):
        match = row["lab"][:, a] == b[None, :, None]
        if not np.all(match.sum(axis=-1) == 1):
            raise ValueError("unmatched appointment")
        w = row["words"][t, a, match.argmax(-1)].astype(int)
        return tuple(w // r % 3 for r in (27, 9, 3, 1))

    u, v, x, y = read(i, j)
    np.testing.assert_array_equal(read(j, i), (v, u, y, x))
    np.testing.assert_array_equal(x - u, v - y)
    np.testing.assert_array_equal(x - u, row["gain"])
    return x - u


def circulation(mesh, rates):
    """K from the calibrated surface force, with one sign per ring entry."""
    z = (2 * rates[:, :, 1] - 3 * rates[:, :, 3]) / 5
    out = np.zeros((len(rates), len(mesh.pair)))
    for corners, ids, backwards in mesh.rings:
        k = -2 * np.where(backwards, -1, 1) / ids.shape[1]
        for row, values in zip(out, z[:, corners], strict=True):
            np.add.at(row, ids, k * values[:, None])
    return out


def differences(a):
    return a[0] - a[1:]


def errors(x):
    return float(np.max(abs(x)))


def panel(mesh, data):
    """All gains at 55, all indicated responses, no change of edge weights."""
    records = [data[name] for name in CASES]
    G = np.array([gains(mesh, row) for row in records])
    C = np.array([row["close"] for row in records])
    opening = np.array([(row["lo"] + row["hi"]) / 2 for row in records])
    loops = np.array([row["rate"] for row in records])
    if errors(differences(G[:, :3])) or errors(differences(loops[:, :4])):
        raise ValueError("earlier contact or loop discrepancy")
    # The altered 54 closing is on one edge only. Never treat that reading
    # as a common-error difference in the physical response.
    addresses = np.nonzero(differences(C[:, 2]))
    if set(zip(*addresses)) != {(i, 906) for i in (1, 4, 5)}:
        raise ValueError("wrong meter arms")
    F = differences(G[:, 3])
    U = differences(C[:, 4] - G[:, 4])
    direct = differences(C[:, 3])
    prediction = F + circulation(mesh, differences(loops[:, 4]))
    checks = dict(
        direct=errors(direct - F),
        next_opening=errors(differences(opening[:, 4]) - F),
        later_opening=errors(differences(opening[:, 5] - G[:, 4]) - U),
        force=errors(U - prediction),
        prior_openings=errors(differences(opening[:, :4])),
    )
    if max(checks.values()) > EPS:
        raise ValueError(f"matched detector test failed {checks}")
    Q = differences(G[:, 4])
    V = differences(C[:, 5] - G[:, 5])
    checks["force57"] = errors(
        V - differences(C[:, 4]) - circulation(mesh, differences(loops[:, 5]))
    )
    if checks["force57"] > EPS:
        raise ValueError("force at 57")
    return F, U, Q, V, checks


def equations(F, U):
    """One column per input address, one reciprocity test per pair."""
    return np.array(
        [F[i] * U[j] - F[j] * U[i] for i, j in combinations(range(len(F)), 2)]
    )


def initial(F, U):
    """Original minus far, original minus short. No raw errors enter."""
    f, g = F[:2]
    u, v = U[:2]
    fg = float(f @ v)
    gf = float(g @ u)
    gap = abs(fg - gf)
    n = int(f @ f + g @ g)
    l1 = int(np.sum(abs(f) + abs(g)))
    # Changes include the same original, even for three fresh detectors.
    fresh_sd = float(np.sqrt(3 * (n + (f - g) @ (f - g))))
    return dict(
        left=fg,
        right=gf,
        gap=gap,
        response_l2_lower=(gap - l1 * EPS) / np.sqrt(n),
        response_max_lower=(gap - l1 * EPS) / l1,
        independent_noise_sd=fresh_sd,
        gap_in_independent_errors=gap / fresh_sd,
    )


def custody():
    from ..ring_scale import pack

    meta = json.loads((pack.VIEW / "hashes.json").read_bytes())
    names = CASES + EARLY[1:]
    rows = [meta["cases"][k] for k in names]
    common = {}
    for key in ("prefix_52", "draw_digest_55_57"):
        only = {row[key] for row in rows}
        if len(only) != 1:
            raise ValueError("mixed histories or detector draws")
        common[key] = only.pop()
    for row in rows:
        receipts = row["seals"]
        if (
            not {394, 397, 440} <= {s["receiver"] for s in receipts}
            or len({s["active_sha256"] for s in receipts}) != 1
        ):
            raise ValueError("missing or different history")
    return dict(
        **common, files={k: r["file"] for k, r in zip(names, rows, strict=True)}
    )


def single(mesh, F, U):
    """One feasible reweighting and a near-matching lower certificate.

    Eight active inputs in increasing address order. Decimal witnesses from
    a linear program, checked directly without trusting an optimizer.
    """
    ix = np.flatnonzero(np.any(F, axis=0))
    diagonal = np.array(
        [
            1.0,
            1.603672976058736,
            1.0,
            1.4383611911095748,
            1.4690650268837764,
            1.0,
            1.1768202907976082,
            1.5526256469954385,
        ]
    )
    w = np.ones(len(mesh.pair))
    w[ix] = diagonal
    residual = errors(equations(F, U) @ w)
    if residual > EPS:
        raise ValueError("infeasible calibration")
    # Lower bound from pairs (far,short), (far,wait), (far,near),
    # (short,wait), (short,near), (wait,near).
    c = np.array(
        [
            -7.05209388662,
            95.8752825902,
            -81.59912912,
            -7.05209388662,
            0.0,
            95.6584572739,
        ]
    )
    parts = c @ equations(F[:4], U[:4])[:, ix]
    # Normalize min weight to one. Each gap has at most two signed
    # unit factors on an edge, each multiplying a response with error EPS.
    allowance = 2 * np.sum(abs(c)) * len(ix) * EPS
    need = -np.minimum(parts, 0).sum() / (np.maximum(parts, 0).sum() + allowance)

    # Normalized coordinates. X and Y have one row per distinct change.
    # The action on all other directions is a completion, not a prediction.
    X = F[:4] * np.sqrt(w)
    R = (F[:4] - U[:4]) * np.sqrt(w)
    M = X @ R.T
    Z = np.linalg.solve(np.linalg.cholesky((M + M.T) / 2), R)
    spectrum = 1 - np.linalg.eigvalsh(Z @ Z.T)
    x = F * np.sqrt(w)
    err = errors((x - (x @ Z.T) @ Z) / np.sqrt(w) - U)
    # Check that the completion changes only divergence-free components.
    D = np.zeros((len(Z), mesh.n))
    for d, z in zip(D, Z / np.sqrt(w), strict=True):
        np.add.at(d, mesh.pair[:, 0], z)
        np.add.at(d, mesh.pair[:, 1], -z)
    if err > EPS or errors(D) > EPS or errors(spectrum) > 1:
        raise ValueError("not a reciprocal contraction preserving the cut sums")
    return dict(
        edges=ix.tolist(),
        weights=diagonal.tolist(),
        ratio_at_least=float(need),
        weighted_error=residual,
        construction_error=err,
        divergence_error=errors(D),
        changed_eigenvalues=spectrum.tolist(),
    )


def delayed(F, U, Q, V):
    """Allow arbitrary symmetric impulse responses at both lags."""
    first = equations(F, U)
    later = equations(F, V) - equations(U, Q)
    return np.vstack([first, later])


def witness(mesh, F, U, Q, V, data):
    """Signed linear combination, pairs in lexicographic order as above."""
    rows = delayed(F[:4], U[:4], Q[:4], V[:4])
    c = np.array([0, 233, 0, 74, 138, 0, -109, -94, 0, -246, 0, 105])
    parts = (c @ rows) / np.sum(abs(c))
    ix = np.flatnonzero(np.any(F, axis=0) | np.any(Q, axis=0))
    if np.any(abs(F) > 1) or np.any(abs(Q) > 1):
        raise ValueError("nonunit changes")
    if np.any(np.delete(parts, ix) != 0) or parts[ix].min() <= 4 * EPS:
        raise ValueError("inconclusive separation")
    # For unknown reciprocal H0, its first response is measured to 2*EPS
    # from F. Its remaining influence involves only Q and the gains on 57.
    gains57 = differences(np.array([data[k]["gain"][5].astype(int) for k in CASES]))
    extra = np.setdiff1d(np.flatnonzero(np.any(gains57, axis=0)), ix)
    ratio = 10000
    if np.max(abs(gains57)) > 1:
        raise ValueError("nonunit later change")
    allowance = EPS * (8 + 4 * len(extra) * ratio / len(ix))
    if parts[ix].min() <= allowance:
        raise ValueError("general instantaneous response not resolved")
    return dict(
        extra57=extra.tolist(),
        max_weight_ratio_general=ratio,
        general_margin=float(parts[ix].min() - allowance),
        edges=ix.tolist(),
        pairs=mesh.pair[ix].tolist(),
        coefficient=parts[ix].tolist(),
        response_max_lower=(float(parts[ix].min()) - 4 * EPS) / 4,
    )


def earlier(mesh, data):
    """Retrospective, distinct one-step comparison from 54 to 55."""
    rows = [data[k] for k in EARLY]
    G = np.array([gains(mesh, r) for r in rows])
    C = np.array([r["close"] for r in rows])
    loops = np.array([r["rate"] for r in rows])
    if errors(differences(G[:, :2])) or errors(differences(loops[:, :3])):
        raise ValueError("different initial history")
    F = differences(G[:, 2])
    U = differences(C[:, 3] - G[:, 3])
    check = max(
        errors(differences(C[:, 2]) - F),
        errors(U - F - circulation(mesh, differences(loops[:, 3]))),
    )
    if check > EPS or errors(F) > 1:
        raise ValueError("unmatched early changes")
    c = np.array([41473, -19493, 39034])
    parts = c @ equations(F, U) / sum(abs(c))
    active = np.flatnonzero(parts != 0)
    other = np.setdiff1d(np.flatnonzero(np.any(F, axis=0)), active)
    # Normalize weights by their sum on the four nonzero terms. Allow
    # errors also on the four driven edges with nominally zero terms.
    ratio = 1000
    margin = float(
        parts[active].min() - 2 * EPS * (1 + ratio * len(other) / len(active))
    )
    if not margin > 0:
        raise ValueError("inconclusive earlier control")
    return dict(
        check=check,
        edges=active.tolist(),
        other=other.tolist(),
        coefficient=parts[active].tolist(),
        max_weight_ratio=ratio,
        margin=margin,
    )


def report():
    from ..ring_scale import pack

    verified = custody()
    data = pack.load()
    mesh = pack.layout()
    F, U, Q, V, checks = panel(mesh, data)
    return dict(
        inputs=verified,
        checks=checks,
        first=initial(F, U),
        single=single(mesh, F, U),
        two=witness(mesh, F, U, Q, V, data),
        earlier=earlier(mesh, data),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
