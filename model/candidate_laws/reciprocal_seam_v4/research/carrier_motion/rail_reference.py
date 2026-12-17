"""Compare the blind-source cycle average with the common G clock on fixed modes."""

import json
from math import exp, log

import numpy as np
from flint import acb, acb_mat, arb_mat, ctx

from . import rail_tomography as tomo
from .registration import HERE, digest

SPECIAL = 6.8e-5
EPS = tomo.EPS
NORMAL = np.r_[np.ones(11), np.zeros(110)]
HOLD = sorted(set(range(1024)) - set(tomo.FREE))


def coords(A):
    return [A[i, i].real for i in range(11)] + [
        x for i, j in tomo.PAIRS for x in (A[i, j].real, A[i, j].imag)
    ]


def adj(A):
    return A.conjugate().transpose()


def calibration(U, ranks):
    z, V = U.eig(right=True)
    by_phase = sorted(range(11), key=lambda j: z[j].arg())
    order = [by_phase[k - 1] for k in ranks]
    projectors = []
    for j in order:
        v = acb_mat([[V[i, j]] for i in range(11)])
        projectors.append((v * adj(v)) / sum(abs(V[i, j]) ** 2 for i in range(11)))
    g = acb_mat([[int(i == 0)] for i in range(11)])
    L = projectors[0] * g * adj(g) * projectors[7]
    phase = (z[order[7]] / z[order[0]]).arg()
    line = [(L + adj(L)) / 2, (L - adj(L)) / acb(0, 2)]
    targets = [*projectors, *line]
    powers = [acb_mat(np.eye(11, dtype=int).tolist()), U]
    for k in range(2, 1024):
        powers.append(powers[k // 2] * powers[k - k // 2])
    free = [tomo.feature(t.tolist()[0]) for t in powers]
    signs = [1] * 11 + [(-1 if i == 0 else 1) for i, j in tomo.PAIRS for _ in range(2)]
    rev = [[q * s for q, s in zip(r, signs, strict=True)] for r in free]
    Y = arb_mat(list(map(coords, targets)))
    M = arb_mat(
        [NORMAL.tolist(), *[free[k] for k in tomo.FREE], *[rev[k] for k in tomo.FLIP]]
    )
    C = Y * M.inv()
    assert all(abs(C[i, j]) < 1e-20 for j in range(112, 121) for i in (11, 12))
    minimal = np.array(C.tolist(), dtype=float)
    assert (
        max(abs(x - y) for x, y in zip(C.entries(), minimal.flat, strict=True)) < 1e-12
    )
    # Independent free lags for the same complex coefficient one return later.
    shifted, err1 = dual([free[k] for k in HOLD], [adj(U) * A * U for A in line])
    # Optional precision bank on the same two settings. No sign-control
    # or direct placement readout is included.
    wide, err2 = dual([*free, *rev], [projectors[0], projectors[7]])
    return (
        minimal,
        shifted,
        wide,
        {"f": float(phase), "operator_error_upper": max(err1, err2)},
    )


def dual(rows, targets):
    # Arbitrary real effect coordinates. The Frobenius norm bounds
    # the induced probability error for every normalized preparation.
    A = arb_mat([NORMAL.tolist(), *rows])
    B = arb_mat(list(map(coords, targets)))
    sol = np.linalg.lstsq(
        np.array(A.tolist(), dtype=float).T,
        np.array(B.tolist(), dtype=float).T,
        rcond=1e-11,
    )[0].T
    residual = arb_mat(sol.tolist()) * A - B
    err = max(
        tomo.clock.upper((2 * sum(x * x for x in row)).sqrt())
        for row in residual.tolist()
    )
    assert err < 1e-9
    return sol, err


def error(X, eps=EPS):
    return (
        eps * np.linalg.norm(X[..., 1:], axis=-1)
        + 1e-9 * abs(X[..., 1:]).sum(-1)
        + 1e-8
    )


def interval(x, e):
    return [float(x - e), float(x + e)]


def gap(X, y, eps):
    a = X[0]
    d = X[1] - a
    l, u = interval(a @ y, error(a, eps))
    x, z = interval(d @ y, error(d, eps))
    assert min(x, l) > 0
    return {
        "one": [l, u],
        "difference": [x, z],
        "gap": [-log(1 + z / l), -log(1 + x / u)],
    }


def panel(row, n, fit):
    sparse, shifted, wide, spec = fit
    y = tomo.rates(row, n)
    z = np.r_[1, np.array(row["origin"])[HOLD] / n]
    yy = np.r_[1, np.asarray(row["origin"]) / n, np.asarray(row["flip"]) / n]
    entries = sparse[:11] @ y
    allowance = error(sparse[:11])
    assert min(entries - allowance) > 0
    common = gap(sparse[[0, 7]], y, SPECIAL)
    full = gap(wide, yy, EPS)
    # No flip counts enter either quadrature.
    G = sparse[11:, :112]
    c = complex(*(G @ y[:112]))
    f = complex(*(shifted @ z))
    ec = np.linalg.norm(error(G))
    ef = np.linalg.norm(error(shifted))
    assert abs(c) > ec and abs(f) > ef
    arg = np.angle(f / c)
    radius = np.arcsin(ec / abs(c)) + np.arcsin(ef / abs(f))
    assert abs(arg - spec["f"]) < radius and arg > radius
    return {
        "weights": [interval(t, e) for t, e in zip(entries, allowance, strict=True)],
        "minimal": common,
        "extended": full,
        "line": [c.real, c.imag],
        "next_line": [f.real, f.imag],
        "magnitude": interval(abs(c), ec),
        "phase": interval(arg, radius),
    }


def joint(panels, key, sub=None):
    a, b = [p[key] if sub is None else p[key][sub] for p in panels.values()]
    assert max(a[0], b[0]) <= min(a[1], b[1])
    return [max(a[0], b[0]), min(a[1], b[1])]


def quotient(a, b):
    assert b[1] < 0
    q = [u / v for u in a for v in b]
    return [float(min(q)), float(max(q))]


def make():
    raw, survey, rail = tomo.load()
    ref = tomo.motion.read("rail_clock")
    assert survey["inputs"]["rail_clock.json"] == digest(HERE / "rail_clock.json")
    r = [p["rank_in_principal_order"] for p in ref["panels"].values()]
    assert r[0] == r[1]
    with ctx.workprec(192):
        fit = calibration(tomo.apparatus(rail), r[0])
    n = raw["shots"]
    panels = {h: panel(row, n, fit) for h, row in raw["panels"].items()}
    phase = joint(panels, "phase")
    g = joint(panels, "extended", "gap")
    narrow = joint(panels, "minimal", "gap")
    risk = 8 * exp(-2 * n * SPECIAL**2) + 128 * exp(-2 * n * EPS**2)
    assert risk < 0.0005
    return {
        "source": survey["source"],
        "inputs": {
            s: digest(HERE / s)
            for s in ("rail_clock.json", "rail_blind.json", "rail_tomography.json")
        },
        "scope": "Same signed modes, new cycle average. Clock calibration on independent G copies is retained when dating motion.",
        "rank_in_G_reference": [1, 8],
        "operator_check": fit[-1],
        "panels": panels,
        "G_gap": ref["gap"],
        "minimal_gap": narrow,
        "extended_gap": g,
        "phase": phase,
        "signed_principal_step": quotient(phase, g),
        "signed_ratio_to_G": quotient(ref["gap"], g),
        "first_positive_lift": quotient(np.array(phase) - 2 * np.pi, g),
        "sampling_failure_upper": risk,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
