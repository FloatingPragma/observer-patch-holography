"""Time and phase controls on the actual v5 six-home transfer."""

import json
from math import asin, atanh, cos, log, pi, sin, sqrt

import numpy as np

from . import frame as f

s = f.s
N = 2**20
SEED = 202612171253
REF = np.array([4, 4, 7, 1]) / 16


def analyzer(i, j):
    # Compare the ordered pair in slots A,C using the registered analyzers.
    free = [k for k in range(6) if k not in (i, j)]
    return s.product(s.permutation([*free[:2], i, j, *free[2:]]))


def signs(v, pair):
    # v is a list of subnormalized alternatives after any sharp mark.
    k = analyzer(*pair)
    out = []
    for axis in s.AXES:
        word, a, b = s.analysis(2, axis)
        hit = sum(abs(s.product(word) @ k @ w) ** 2 for w in v)
        out.append([hit[a].sum(), hit[b].sum(), max(0.0, 1 - hit[2:].sum())])
    return np.array(out)


def echo(turns, mark=False):
    # All four positions A,C,D,B have a registered image in D,B,H,J.
    p = s.product(s.ROUTE)
    back = s.product(s.permutation([4, 5, 0, 1, 2, 3]))
    assert abs(abs(p) - np.eye(6)[[2, 3, 4, 5, 0, 1]]).max() < 1e-12
    marks = [s.ROOT]
    if mark:
        h = np.diag([0, 0, 0, 0, 1, 0])
        marks = [h, s.ROOT - h]
    return [back @ s.product((0,) * turns) @ m @ p for m in marks]


def angular(branches):
    # All three input axes plus the two possible blanks, independently.
    worst = 0.0
    for i in range(2):
        p = signs([a @ s.ROOT[:, i] for a in branches], (2, 3))
        assert np.max(abs(p[:, 2] - 1)) < 1e-12
    for axis in s.AXES:
        for pole in (1, -1):
            x = s.prepare(axis, pole)
            before = signs([x], (2, 3))
            after = signs([a @ x for a in branches], (2, 3))
            worst = max(worst, float(abs(after - before).max()))
    return worst


def experiment(turns, mark, rng):
    branches = echo(turns, mark)
    y = s.prepare("Y", 1)
    data = []
    for name, pair in (("AC", (2, 3)), ("DC", (0, 3))):
        v = analyzer(*pair).conj().T @ y
        assert np.max(abs(signs([v], pair)[:, 0] - [0.5, 1, 0.5])) < 1e-12
        p = signs([a @ v for a in branches], pair)
        p = np.maximum(0.0, p) / p.sum(axis=1)[:, None]
        counts = rng.multinomial(N, p)
        x = float((counts[0, 0] - counts[0, 1]) / N)
        data.append(
            {
                "pilot": name,
                "probabilities": np.round(p, 12).tolist(),
                "counts": counts.tolist(),
                "X": x,
            }
        )
    return {
        "extra_turns": turns,
        "marked_H": mark,
        "max_angular_change": round(angular(branches), 12),
        "pilots": data,
    }


def control(rng):
    # Same phase setting as the registered CHJ loop. Retain failures.
    loop = (3, 4, 3, 3, 3)
    adjoint = tuple(i for i in reversed(loop) for _ in range(3))
    g = s.product(loop)[2:4, 2:4]
    h = s.product((2, 2) + adjoint + (2, 2))[2:4, 2:4]
    out = echo(0)[0] @ s.prepare("Y", 1)
    out[2:4] = h @ g @ out[2:4]
    p = signs([out], (2, 3))
    assert abs(p[0] - [0.5, 0.125, 0.375]).max() < 1e-12
    counts = rng.multinomial(N, p[0])
    return {
        "X_counts_with_loss": counts.tolist(),
        "X_conditioned": float((counts[0] - counts[1]) / counts[:2].sum()),
    }


def run():
    rec = s.registration()
    s.pulse_checks()
    rng = np.random.default_rng(SEED)
    # Direct reference counts at the transferred D, B, H, J terminal sites,
    # relabeled here in the corresponding source order.
    observed = abs(s.product(s.ROUTE)[[4, 5, 0, 1], :4]) ** 2 @ REF
    assert abs(observed - REF).max() < 1e-12
    counts = rng.multinomial(N, observed / observed.sum())
    q = counts[2:].sum() / N
    r = (counts[2] - counts[3]) / counts[2:].sum()
    w = np.log(counts[[2, 0]] / counts[3])
    # Hypothesis of central static radar time in units of 2 pi a.
    delay = atanh(0.75) / pi
    rows = [
        experiment(t, m, rng)
        for t, m in ((0, False), (4, False), (1, False), (0, True))
    ]
    # Two quadratures on two pilot pairs and four interventions.
    eps = sqrt(2 * log(2 * 16 / 1e-6) / N)
    assert all(abs(row["pilots"][0]["X"]) < eps for row in (rows[0], rows[1]))
    upper = asin(abs(rows[0]["pilots"][0]["X"]) + eps) / log(7)
    exact_pilots = [
        {
            "gap": log(j),
            "modular_X": sin(log(j) * delay),
            "modular_Y": cos(log(j) * delay),
        }
        for j in (7, 4)
    ]
    for a in (0, 4, 8):
        b = echo(a)[0]
        assert abs(b - b[0, 0] * s.ROOT).max() < 1e-12
    return {
        "manifest": rec["manifest"],
        "extract": rec["extract"],
        "homes": rec["homes"],
        "route": s.ROUTE,
        "seed": SEED,
        "shots": N,
        "reference_DBAC": counts.tolist(),
        "q": q,
        "signed_r": r,
        "area_over_4piL2": q * r * r,
        "observed_gaps": w.tolist(),
        "predicted_modular_time": delay,
        "phase_targets": exact_pilots,
        "tolerance": eps,
        "small_time_upper": upper,
        "records": rows,
        "phase_control": control(rng),
    }


if __name__ == "__main__":
    (f.HERE / "transfer.json").write_text(json.dumps(run(), indent=2) + "\n")
