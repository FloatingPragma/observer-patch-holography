"""Two disjoint arrays at a single common field visit separate charge and magnetic pulses."""

import json
from collections import defaultdict
from fractions import Fraction as F

import numpy as np
import sympy as sy

from . import rail_masked as m

# Selected by pivoted QR on the calibrated columns, scaled to unit norm.
# Freeze the two lists. Receivers at both ends of a link report one electric value.
SETS = [
    [
        [7413, 7458],
        [7770, 7781],
        [7734, 7740],
        [7409, 7420],
        [7435, 7434],
        [7465, 7470],
        [6969, 6974],
        [7783, 7782],
        [7775, 7773],
        [7437, 7439],
        [7420, 7423],
        [7749, 7757],
        [7740, 7729],
        [7424, 7760],
        [7732, 7735],
        [7408, 7411],
        [7790, 7785],
        [6962, 6963],
        [7763, 7761],
        [7781, 7783],
        [7467, 7466],
        [7762, 7809],
        [7415, 7413],
        [4080, 4592],
        [7584, 7560],
        [7445, 7453],
        [7775, 7774],
        [7833, 7835],
        [7810, 7822],
        [7820, 7814],
        [6970, 6973],
        [7745, 7756],
        [7408, 4400],
        [7434, 7437],
        [7458, 7459],
        [7425, 7427],
    ],
    [
        [7418, 7421],
        [6968, 6971],
        [7778, 7779],
        [7768, 7780],
        [7563, 7561],
        [7748, 7751],
        [4401, 4412],
        [7553, 7564],
        [7448, 7540],
        [6966, 4089],
        [7752, 7776],
        [7812, 7844],
        [4406, 7417],
        [4082, 4083],
        [4404, 7416],
        [7832, 7748],
        [7450, 7451],
        [7753, 7758],
        [7428, 7431],
        [7018, 7019],
        [4451, 4448],
        [7017, 7022],
        [7444, 7447],
        [7746, 7747],
        [4402, 4403],
        [7850, 7829],
        [7469, 7461],
        [7505, 7682],
        [7683, 7681],
        [6961, 4082],
        [7758, 7746],
        [7590, 7557],
        [6972, 6966],
        [4601, 4606],
        [7821, 7818],
        [7554, 7555],
    ],
]


def arrays(g, edges):
    panels = [[(1597170000 + a, 1597170000 + b) for a, b in group] for group in SETS]
    seen = set(sum(edges, ()))
    for arm in panels:
        ends = set(sum(arm, ()))
        assert not (seen & ends)
        assert max(g.index[d] for edge in arm for d in (edge, edge[::-1])) < 105
        seen |= ends
    return panels


def pilots(c, g, edges, taps):
    L = [sy.zeros(len(taps), 9) for _ in range(12)]
    for j, k in enumerate(m.ACTIVE):
        lo, hi = [
            m.collect(c, g, defaultdict(F), sign, edges[k], 11) for sign in (-1, 1)
        ]
        for n in range(1, 12):
            for i, d in enumerate(taps):
                L[n][i, j] = (lo[n][0][d] - hi[n][0][d]) / (2 * m.qa.PHASE)
    return L


def matrix(lags, n=11):
    V = sum(lags[1 : n + 1], sy.zeros(*lags[1].shape))
    return sy.Matrix.hstack(lags[n], lags[n - 1], lags[n - 2], V / 54)


def gain(U):
    return max(sum(map(abs, r)) for r in U.tolist())


def report(A):
    U = A.inv(method="DM")
    assert U * A == sy.eye(36)
    G = gain(U[27:, :])
    assert G < 14404
    return U, {
        "matrix": m.encode(A),
        "max_charge_gain": str(G),
        "mean_error_cap": "1/100000",
        "max_charge_error_at_cap": float(G / 50000),
    }


def locate(U, y, C):
    # No information on the shifts, selected terminal pair or probability enters.
    x = (U[27:, :] * y).applyfunc(lambda t: sy.floor(t + sy.S.Half))
    code = m.values(C, m.PAIRS)
    ref = code[:, m.PAIRS.index(m.JL)]
    q = [v for i, v in enumerate(m.PAIRS) if code[:, i] - ref == x]
    if len(q) != 1:
        raise ValueError("ambiguous or invalid placement")
    return q[0]


def draw(L, block):
    return [q[36 * block : 36 * block + 36, :] for q in L]


def make():
    c, g, edges, path, _ = m.settings()
    C = m.codes(path)
    _, words = m.release(c, path)
    taps = arrays(g, edges)
    all_taps = taps[0] + taps[1]
    L = pilots(c, g, edges, all_taps)
    arms = {}
    inv = []
    for n in range(2):
        lags = draw(L, n)
        U, rec = report(matrix(lags))
        rec["receivers"] = taps[n]
        rec["prior_ranks"] = [matrix(lags, t).to_DM().rank() for t in range(3, 11)]
        inv.append(U)
        arms[str(n)] = rec
    order = list(np.random.default_rng(110036).permutation(len(m.PAIRS)))
    book = []
    for j, a in enumerate(order):
        q = m.PAIRS[a]
        readings, w = m.simulate(g, edges, words[q][1], 372 + j, receivers=all_taps)
        for i, U in enumerate(inv):
            data = readings[36 * i : 36 * i + 36, :]
            shifts = (U * data)[:27, :]
            assert shifts == sy.Matrix(w.reshape(27, 1).tolist()) * m.qa.PHASE
            assert locate(U, data, C) == q
            # Adversarial signs on two means at the cap, aligned to the worst charge row.
            largest = max(range(27, 36), key=lambda r: sum(map(abs, U.row(r))))
            perturb = U.row(largest).T.applyfunc(sy.sign) / 50000
            assert locate(U, data + perturb, C) == locate(U, data - perturb, C) == q
        book.append({"readings": list(map(str, readings)), "label": m.labels(q)})
    return {
        "scope": "2a to 2b. Equal-visit electric detector arrays on the registered Level 202 guide. Two calculated measurements per placement under opposite extreme error signs. The noise cap is conditional. Field visit eleven is separate from material time.",
        "source": m.read("rail_caps")["source"],
        "inputs": {
            f: m.digest(m.HERE / f)
            for f in ("rail_masked.json", "rail_extension.json", "rail_trains.json")
        },
        "arms": arms,
        "all_placements": book,
        "charge_coordinates": m.encode(C),
        "known_reference": "JL",
        "visit": 11,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))
