"""Recover Q and BK from simultaneous exterior electric readings."""

import json
from math import lcm
from pathlib import Path

import sympy as sy

from . import q_strip as s

OUT = Path(__file__).with_suffix(".json")
AB, CD = s.link(7764, 7784), s.link(7736, 7739)


def _responses(g, edges, taps, n):
    """Potential differences after an initial signed unit momentum transfer.

    Use a common denominator L^t. The missing far faces have zero response
    in every stencil that can reach these taps by the last requested date.
    """
    degree = [len(rim) for rim in g.boundary]
    neighbours = [
        [g.index[d[::-1]] for d in rim if d[::-1] in g.index] for rim in g.boundary
    ]
    denom = lcm(*(9 * a for a in g.area))
    coeff = [denom // (9 * a) for a in g.area]
    sensors = [(g.index[d], g.index[d[::-1]]) for d in taps]
    histories = []
    for edge in edges:
        previous = [0] * len(g.area)
        current = previous.copy()
        for dart, sgn in ((edge, -1), (edge[::-1], 1)):
            i = g.index[dart]
            current[i] += 54 * sgn * coeff[i]
        history = []
        for step in range(1, n + 1):
            history.append(
                sy.Matrix(
                    [
                        sy.Rational(current[a] - current[b], denom**step)
                        for a, b in sensors
                    ]
                )
            )
            if step == n:
                break
            previous, current = (
                current,
                [
                    2 * denom * value
                    - denom**2 * previous[i]
                    + coeff[i]
                    * (sum(current[j] for j in neighbours[i]) - degree[i] * value)
                    for i, value in enumerate(current)
                ],
            )
        histories.append(history)
    return histories


def design(g, kicks, taps, n=11, blocks=3):
    """Columns for early phases by date, then BD and AC relative to AD."""
    if n < 1 or not 1 <= blocks <= n:
        raise ValueError("A phase needs a scheduled field write")
    assert len(kicks) == 9 and all(d not in (AB, CD, AB[::-1], CD[::-1]) for d in taps)
    histories = _responses(g, [*kicks, AB, CD], taps, n)
    rows = [col[n - 1 - t] for t in range(blocks) for col in histories[:-2]]
    # A permanent electric offset d drives each step like a phase of d/54.
    rows.extend(
        sum(h, sy.zeros(len(taps), 1)) * amp / 54
        for h, amp in zip(histories[-2:], (4, -4), strict=True)
    )
    return sy.Matrix.hstack(*rows)


# Entries excluded from each 36-link array. Keys are the coefficients
# of X and Y respectively. Solve the four possible orderings up to sign.
OMIT = (
    {
        (3, -1): (17, 22, 27, 31, 32, 34, 35),
        (3, 1): (5, 6, 22, 25, 26, 30, 32),
        (1, -3): (9, 10, 21, 30, 31, 32, 34),
        (-1, -3): (5, 9, 10, 22, 27, 30, 31),
    },
    {
        (3, -1): (4, 19, 26, 29, 30, 31, 35),
        (3, 1): (8, 13, 15, 18, 19, 31, 35),
        (1, -3): (3, 4, 8, 19, 25, 28, 31),
        (-1, -3): (4, 8, 15, 19, 25, 28, 31),
    },
)


def certificate(B, a, b, drop):
    """Exact interpolation and dual lower bound over one score ordering."""
    active = [j for j in range(B.rows) if j not in drop]
    assert B.shape == (36, 29) and len(active) == 29
    target = sy.Matrix([0] * 27 + [-a - b, a - b])
    scale = sy.ilcm(*(d.q for d in B))
    core = (B[active, :] * scale).to_DM().convert_to(sy.ZZ)
    w_num, w_den = core.transpose().solve_den(
        (scale * target).to_DM().convert_to(sy.ZZ)
    )
    w = w_num.to_Matrix() / int(w_den)
    sig = w.applyfunc(sy.sign)
    v_num, v_den = core.solve_den((scale * sig).to_DM().convert_to(sy.ZZ))
    v = v_num.to_Matrix() / int(v_den)
    dual = B * v
    assert dual[active, :] == sig and all(abs(dual[i]) < 1 for i in drop)
    assert B[active, :].T * w == target and all(w)

    norm = sum(map(abs, w))
    assert norm == target.dot(v)
    x = sy.sign(a) * (v[-1] - v[-2])
    y = sy.sign(b) * (-v[-1] - v[-2])
    outer = x if abs(a) == 3 else y
    assert outer > 0 and x + y > 0
    return norm, active, w, outer, x + y


def panel_result(g, kicks, taps, index):
    B = design(g, kicks, taps)
    candidates = {ab: certificate(B, *ab, drop) for ab, drop in OMIT[index].items()}
    a, b = min(candidates, key=lambda key: candidates[key][0])
    norm, idx, w, _, _ = candidates[a, b]
    assert all(r[0] > norm for key, r in candidates.items() if key != (a, b))
    return {
        "score_X_Y": [a, b],
        "AD_AC_BD_BC": [b, a, -a, -b],
        "gain": str(norm),
        "ceil_gain_micro": int(sy.ceiling(10**6 * norm)),
        "ceil_abs_error_at_1e_minus5_nanounits": int(sy.ceiling(20000 * norm)),
        "readers": [[*taps[i], str(z)] for i, z in zip(idx, w, strict=True)],
        "ordering_gains": [[x, y, str(c[0])] for (x, y), c in candidates.items()],
    }


def report():
    from .q_exterior import apparatus

    g, kicks, panels = apparatus()
    return {
        "manifest": s.MANIFEST,
        "date": 11,
        "reference": "AD",
        "early_phases": kicks,
        "panels": [panel_result(g, kicks, t, i) for i, t in enumerate(panels)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
