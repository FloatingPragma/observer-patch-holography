"""Commutation test on the 15-home primary replay. Only sharp terminal frequencies."""

import json
import sys
from collections import defaultdict
from hashlib import sha256
from math import exp, sqrt
from pathlib import Path

import numpy as np
from flint import acb, acb_mat, arb, ctx

from ...area import aperture as survey
from ...consensus import response
from ...echo import solve

HERE = Path(__file__).resolve().parent
ABC = {"J": (796, 790, 1113), "B": (1117, 1114, 1115)}
PROBES = (-4, 4, 0)
SEED = 202612170957
N = 2**48
T = 32
PAD = 1e-12


def transition(reg, field, j):
    """Independent transfer by unique paths. Each bond occurs once on a tree."""
    signs = {k: s for _, _, k, s in response.topology(reg, 1118)[1]}
    with ctx.workprec(160):
        p = [[arb(int(i == h)) for h in range(15)] for i in range(15)]
        for k in reg["trees"][0]:
            x, y = [reg["sites"].index(i) for i in reg["order"][k][1:]]
            h = solve.probability(j, signs[k] * field[k])
            assert 0 < h < 1
            for col in range(15):
                a, b = p[x][col], p[y][col]
                p[x][col], p[y][col] = (1 - h) * a + h * b, h * a + (1 - h) * b
        return np.array([[float(x) for x in row] for row in p])


def indices(reg, key):
    return tuple(reg["sites"].index(i) for i in ABC[key])


def support(reg, p):
    for key in ABC:
        x, y, z = indices(reg, key)
        assert list(np.flatnonzero(p[:, x] * p[z, :])) == [y]


def all_pairs(reg, words):
    """Exact-model comparison across groups agreeing everywhere except field 11."""
    paired = defaultdict(dict)
    for i, w in enumerate(words):
        paired[w[:11] + w[12:]][w[11]] = i
    cases = [(pair[0], pair[-3]) for pair in paired.values() if len(pair) == 2]
    assert len(cases) == 98
    minima = {}
    for j in (-4, 4):
        x, y, z = indices(reg, "J")
        margins = []
        for left, right in cases:
            p, q = (transition(reg, words[k], j) for k in (left, right))
            support(reg, p)
            support(reg, q)
            assert p[z, y] == q[z, y]
            margins.append(abs(sqrt(p[y, x] * q[z, y]) - sqrt(p[z, y] * q[y, x])))
        assert min(margins) > 0.0003
        minima[str(j)] = round(min(margins), 12)
    return {"pairs": len(cases), "minimum_exact_model_defect": minima}


def coherent(reg, field, j):
    """Independent complex-ball reconstruction of powers after global phase removal."""
    root, route, steps, idle = response.topology(reg, 1118)
    levels = [0] * 15
    for a, b, k, s in route:
        levels[b] = levels[a] + j * (j + 2 * s * field[k])
    with ctx.workprec(response.PREC):
        u = acb_mat([[int(i == l) for i in range(15)] for l in range(15)])
        for pairs, held in zip(steps, idle, strict=True):
            m = acb_mat([[0] * 15 for _ in range(15)])
            for a in held:
                m[a, a] = acb(0, -arb(levels[a]) / 108).exp()
            for a, b in pairs:
                m[a, a], m[b, b], m[a, b] = response.gate(levels[a], levels[b])
                m[b, a] = m[a, b]
            u = m * u
        u2 = u * u
        u3 = u2 * u
        start = np.array([float(abs(u3[l, root]) ** 2) for l in range(15)])
        later = np.array(
            [[float(abs(u2[i, k]) ** 2) for k in range(15)] for i in range(15)]
        )
        return start, later


def draw(rng, n, p):
    """Round only positive probabilities. Impossible outcomes stay impossible."""
    active = np.flatnonzero(p > 1e-20)
    prob = p[active].round(14)
    prob[np.argmax(prob)] += 1 - prob.sum()
    adjusted = np.zeros(15)
    adjusted[active] = prob
    assert np.max(abs(adjusted - p)) < PAD
    counts = np.zeros(15, dtype=np.int64)
    counts[active] = rng.multinomial(int(n), prob)
    return counts


def shot(rng, reg, field, j, lag=1):
    """Prepare from C, measure after three coherent turns, then after a further lag."""
    u = survey.transfer(reg, field, j)
    p = transition(reg, field, j)
    assert np.max(abs(abs(u) ** 2 - p)) < PAD
    c = reg["sites"].index(1118)
    opening, later = coherent(reg, field, j)
    assert np.max(abs(opening - abs(np.linalg.matrix_power(u, 3)[:, c]) ** 2)) < PAD
    assert np.max(abs(later - abs(u @ u) ** 2)) < PAD
    assert min(opening) > 0.0017
    # A complete location question creates the conditional launch cohorts for free.
    n = draw(rng, N, opening)
    if lag != 1:
        assert lag == 2
        p = later
    counts = np.column_stack([draw(rng, a, b) for a, b in zip(n, p.T, strict=True)])
    assert np.array_equal(n, counts.sum(axis=0))
    bound = sqrt(T / 2) / np.sqrt(n) + PAD
    assert np.all(abs(counts / n - p) < bound)
    return counts.tolist()


def interval(n, c):
    assert n > 0 and 0 <= c <= n
    if c == 0:
        return 0.0, T / n + PAD
    err = sqrt(T / (2 * n)) + PAD
    return max(0, c / n - err), min(1, c / n + err)


def transfer_bounds(counts):
    n = np.array(counts).sum(axis=0)
    return np.array(
        [[interval(m, c) for m, c in zip(n, row, strict=True)] for row in counts]
    )


def gap(x, y):
    return max(x[0] - y[1], y[0] - x[1], 0.0)


def witness(reg, key, base, other):
    """No phases, exposure bounds, trial amplitudes or zero-support promises as inputs."""
    x, y, z = indices(reg, key)
    p, q = transfer_bounds(base), transfer_bounds(other)
    left = np.sqrt(p[:, x, :] * q[z, :, :])
    right = np.sqrt(q[:, x, :] * p[z, :, :])
    difference = gap(left[y], right[y])
    residual = sum(left[i, 1] + right[i, 1] for i in range(15) if i != y)
    return {
        "difference_lower": round(float(difference), 11),
        "other_paths_upper": round(float(residual), 11),
        "exclusion_lower": round(float(difference - residual), 11),
    }


def probability(counts, row, col):
    return counts[row][col] / sum(entries[col] for entries in counts)


def result():
    reg, words, basis = survey.opening()
    cell = basis["cell"]
    rng = np.random.default_rng(SEED)
    counts = {}
    for i in cell:
        counts[str(i)] = {str(j): shot(rng, reg, words[i], j) for j in PROBES}
    waits = {str(j): shot(rng, reg, words[cell[0]], j, 2) for j in PROBES}
    blank = counts[str(cell[0])]
    tests = {}
    reference_wait = {}
    for key in ABC:
        x, y, _ = indices(reg, key)
        reference_wait[key] = {}
        for probe, samples in waits.items():
            test = witness(reg, key, blank[probe], samples)
            assert test["exclusion_lower"] <= 0
            reference_wait[key][probe] = test
        tests[key] = {}
        for idx, i in enumerate(cell):
            bit = idx // 2 if key == "J" else idx % 2
            rec = counts[str(i)]
            trials = {}
            for probe, entries in rec.items():
                check = witness(reg, key, blank[probe], entries)
                expected = bool(
                    bit and (probe == "4" or (probe == "-4" and key == "J"))
                )
                assert (check["exclusion_lower"] > 0) == expected
                trials[probe] = check
            neg, pos = rec["-4"], rec["4"]
            contrast = gap(transfer_bounds(pos)[y, x], transfer_bounds(neg)[y, x])
            assert (contrast > 0) == bool(bit)
            tests[key][str(i)] = {
                "commutation": trials,
                "opposite_charge_lower": round(float(contrast), 11),
                "transfer_minus": round(float(probability(neg, y, x)), 11),
                "transfer_plus": round(float(probability(pos, y, x)), 11),
            }
    # Predict the independent radius-two entrance differences from the sharp x -> y result.
    area_path = survey.HERE / "aperture.json"
    area = json.loads(area_path.read_text())
    assert area["manifest"] == basis["manifest"] and area["cell"] == cell
    x, y, _ = indices(reg, "J")
    estimates = []
    for before, after in ((0, 2), (1, 3)):
        flux = area["trials"]["-4"]
        diff = flux[before]["estimated_flux"] - flux[after]["estimated_flux"]
        p, q = [
            transfer_bounds(counts[str(cell[i])]["-4"])[y, x] for i in (before, after)
        ]
        lo, hi = p[0] - q[1], p[1] - q[0]
        err = 14 * area["epsilon"] + 1e-9
        assert lo - err <= diff <= hi + err and lo > 0
        estimates.append(
            {
                "from_to": [cell[before], cell[after]],
                "forecast": [round(float(lo), 11), round(float(hi), 11)],
                "held_difference": round(diff, 11),
                "held_error": err,
            }
        )
    return {
        "manifest": basis["manifest"],
        "catalogue": basis["catalogue"],
        "archive": basis["archive"],
        "sites": reg["sites"],
        "calibration": cell[0],
        "seed": SEED,
        "samples": N,
        "list_degrees": [
            sum(h in reg["order"][k][1:] for k in reg["trees"][0]) for h in reg["sites"]
        ],
        "union_risk": 3 * 225 * (len(cell) + 1) * len(PROBES) * exp(-T),
        "counts": counts,
        "extra_wait": waits,
        "reference_wait": reference_wait,
        "checks": tests,
        "contexts": all_pairs(reg, words),
        "area_sha256": sha256(area_path.read_bytes()).hexdigest(),
        "area_prediction": estimates,
    }


if __name__ == "__main__":
    data = result()
    path = HERE / "witness.json"
    if sys.argv[1:] == ["--write"]:
        path.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        assert len(sys.argv) == 1 and json.loads(path.read_text()) == data
    print(data["contexts"], data["area_prediction"])
    print({h: p["340"] for h, p in data["checks"].items()})
