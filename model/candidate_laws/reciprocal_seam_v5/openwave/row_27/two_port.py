"""Time-tagged charge and sign returns on the six-home v5 World fork."""

import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ... import dynamics as v5
from ...research.holography.common.settled.sky import sky

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171332
TRIALS = 2**20
STOP = 256
AT = (2, 4)
# D B A C H J in sky order, each contact oriented outwards except A -> C.
PAIRS = ((2, 1), (1, 0), (3, 4), (4, 5), (2, 3))
AC = (2, 3)
OUTSIDE = (0, 1, 4, 5)


def apparatus(left, right, stock=(1, 5)):
    marker, background = stock
    charge = v5.Q[marker] - v5.Q[background]
    if marker == background or (2 - charge) ** 2 != 4:
        raise ValueError("Distinct stocks and balanced inner turns required")
    reg = sky.registration()
    homes = reg["homes"]
    ranks = {(i, i + 1): r for i, (r, _) in enumerate(reg["edges"])}
    order = sorted(PAIRS, key=lambda e: ranks[tuple(sorted(e))])
    assert order == [(3, 4), (4, 5), (2, 1), (1, 0), (2, 3)]
    fields = {p: 2 for p in PAIRS}
    fields[1, 0] += left
    fields[4, 5] += right
    sector = v5.Sector(
        [(homes[a], homes[b]) for a, b in order],
        {h: marker if h == homes[2] else background for h in homes},
        [fields[p] for p in order],
    )
    assert sector.layers == ((0, 2), (1, 3, 4))
    perm = [
        next(
            i
            for i, word in enumerate(sector.words)
            if word[sector.owners.index(h)] == marker
        )
        for h in homes
    ]
    assert len(set(perm)) == len(sector.words) == 6

    def gate(layer):
        return expm(-1j * sector._generator(layer))[np.ix_(perm, perm)]

    step = gate(sector.layers[1]) @ gate(sector.layers[0])
    gates = [
        gate([order.index((i, i + 1) if (i, i + 1) in order else (i + 1, i))])
        for i in range(5)
    ]
    f = np.array(sector.fluxes)[perm]
    assert np.all(f[:, 4] ** 2 == 4)
    assert np.all(f[:, 1] == 2 + right - charge * (np.arange(6) == 5))
    assert np.all(f[:, 3] == 2 + left - charge * (np.arange(6) == 0))
    return step, gates


def flight(left, right, sign=1, stock=(1, 5)):
    """Unnormalized projection on joint misses. Each row retains both alternatives."""
    u, gates = apparatus(left, right, stock)
    v = np.linalg.matrix_power(gates[2], 2 - sign)[:, 2].copy()
    obs = []
    for _ in range(STOP):
        v = u @ v
        obs.append(v[list(AC)])
        v[list(AC)] = 0
    return np.array(obs), float(np.vdot(v, v).real), gates


def observe(gates, x, axis):
    """All four other homes have reported the background at this stop."""
    if axis == "X":
        # Move A,C to B,A. They and the C,H helpers have balanced fields.
        code, yes, no = sky.analysis(1, "X")
        code = (1, 1, 2, 2) + code
    else:
        code, yes, no = sky.analysis(2, axis)
    v = np.zeros(6, complex)
    v[list(AC)] = x
    for k in code:
        v = gates[k] @ v
    probs = abs(v) ** 2
    out = np.array([sum(probs[yes]), sum(probs[no])])
    assert abs(out.sum() - np.vdot(x, x).real) < 1e-13
    return out


def wing(d):
    """Independent three-seat recurrence from the exchange and the measured fields."""
    delta = ((2 + d - 4) ** 2 - (2 + d) ** 2) / 108
    g = pi / 4
    outer = np.array([[g, -g], [-g, g + delta]])
    u = expm(-1j * outer)
    r, t = (1 - 1j) / 2, (1 + 1j) / 2
    # a is the first return amplitude, w the two unreturned amplitudes
    # just after the outer visit. No change of phase reference between wings.
    a = [r]
    w = u @ np.array([t, 0])
    for _ in range(1, STOP):
        a.append(t * w[0])
        w = u @ np.array([r * w[0], np.exp(-1j * delta) * w[1]])
    return np.array(a)


def predict(left, right, sign=1):
    f, h = wing(left), wing(right)
    # Ignore a common phase. The final AC visit is part of the detector.
    return np.array([f - sign * h, 1j * (f + sign * h)]).T / 2


def counts(rng, probabilities):
    # Round cumulative fractions for portable draws. The last bin accumulates
    # only the specified tail, or the combined earlier hits and misses.
    p = np.asarray(probabilities, dtype=float)
    assert np.min(p) > -1e-13 and abs(p.sum() - 1) < 1e-12
    edges = np.rint(np.cumsum(np.maximum(p, 0)) * 10**12).astype(np.int64)
    assert edges[-1] == 10**12
    shots = rng.integers(10**12, size=TRIALS)
    j = np.searchsorted(edges, shots, side="right")
    return np.bincount(j, minlength=len(p))


def mark_arm(left, right, sign):
    """After a first miss, copy the AC field once. It says which wing was entered."""
    u, gates = apparatus(left, right)
    start = np.linalg.matrix_power(gates[2], 2 - sign)[:, 2]
    v = u @ start
    p = [abs(v[list(AC)]) ** 2]
    v[list(AC)] = 0
    # Field +2 on the D,B wing and -2 on H,J. Preserve coherence in each.
    branches = np.zeros((6, 2), complex)
    branches[:2, 0] = v[:2]
    branches[4:, 1] = v[4:]
    for _ in range(1, STOP):
        branches = u @ branches
        p.append(np.sum(abs(branches[list(AC)]) ** 2, axis=1))
        branches[list(AC)] = 0
    return np.array(p)


def pilot(rng, d):
    """Separate sharp pair. Read both charges and the outgoing electric field."""
    init = v5.launch((1, 5), (2 + d,))
    dist = v5.distribution(v5.release(init, ((0, 1),), 1))
    stay, after = dist[((1, 5), (2 + d,))], dist[((5, 1), (d - 2,))]
    freq = counts(rng, [stay, after])
    return [2 + d, d - 2, *freq.tolist()]


def control(rng):
    rows = []
    for d in (0, 2):
        p = mark_arm(0, d, 1)
        bins = np.vstack((p[0], p[1:].sum(axis=0))).ravel()
        rows.append([d, *counts(rng, [*bins, 1 - bins.sum()]).tolist()])
    return rows


def run():
    rng = np.random.default_rng(SEED)
    rows = []
    for left, right, sign in (
        (0, 0, 1),
        (0, 1, 1),
        (0, -1, 1),
        (0, 2, 1),
        (2, 0, 1),
        (0, 2, -1),
    ):
        x, late, gates = flight(left, right, sign)
        p = abs(x) ** 2
        predicted = predict(left, right, sign)
        assert np.max(abs(abs(predicted) ** 2 - p)) < 2e-13
        k = counts(rng, [*p.ravel(), late])
        rows.append(
            {
                "bd": left,
                "hj": right,
                "sign": sign,
                # Restrict storage to occupied sample bins. Visit number is explicit.
                "stops": [
                    [j + 1, int(a), int(c)]
                    for j, (a, c) in enumerate(k[:-1].reshape(-1, 2))
                    if a + c
                ],
                "late": int(k[-1]),
                "analysers": [],
            }
        )
        for n in AT:
            for axis in ("X", "Y"):
                prob = observe(gates, x[n - 1], axis)
                ref = predicted[n - 1]
                cross = ref[0].conjugate() * ref[1]
                assert (
                    abs(
                        prob[0]
                        - prob[1]
                        - 2 * (cross.real if axis == "X" else cross.imag)
                    )
                    < 1e-13
                )
                shots = counts(rng, [*prob, 1 - prob.sum()])
                rows[-1]["analysers"].append([n, axis, *shots.tolist()])
    return {
        "registration": sky.registration(),
        "attempts": TRIALS,
        "seed": SEED,
        "deadline": STOP,
        "runs": rows,
        "local_calibration": [pilot(rng, d) for d in (0, 1, -1, 2)],
        "arm_record": control(rng),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
