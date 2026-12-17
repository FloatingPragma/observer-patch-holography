"""Read a three-parameter detector on both sides of the Level 202 World fork."""

import json
from functools import cache
from hashlib import sha256
from itertools import pairwise
from math import log, pi

import numpy as np
from scipy.linalg import expm

from ..returns import survey as s

# B, D are the receiving pair. A, C carry the exterior alternatives.
# Work in path order D B A C H J. H and J are empty helper homes.
SUFFIX = (782, 777, 730, 731, 728, 776)
HOMES = tuple(s.SHORT + i for i in SUFFIX)
SEED = 202612171211
N = 2**24
AXES = "XYZ"
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
EYE = np.eye(2)
ROOT = np.eye(6, dtype=complex)


@cache
def registration():
    manifest = s.stream.RECEIPTS / "level202-r13952/manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == s.stream.PIN
    primary = s.read()
    assert primary["ABCD_E"][:4] == [HOMES[t] for t in (2, 1, 3, 0)]
    data = json.loads((s.HERE / "sites.json").read_bytes())
    rows = {row[0]: row for row in data["rows"]}
    world = s.lens.ldc(rows)
    assert world["panel"] == list(s.stream.PANEL)
    ids = [i - s.lens.BASE for i in HOMES]
    receipts = []
    for h in ids:
        r = rows[h]
        q = s.dynamics.Q[r[4]] + sum(v for v in r[5] if v != -128)
        assert q == 0 and bytes.fromhex(r[3])[1] == int(h == ids[0])
        receipts.append(
            s.lens.assess.record(np.frombuffer(bytes.fromhex(r[7]), s.stream.ROW)[0])[
                "versions"
            ]
        )
    edges = []
    for i, j in pairwise(ids):
        a, b = rows[i], rows[j]
        priority = s.lens.links(a)[j]
        assert priority and priority == s.lens.links(b)[i]
        f = a[5][a[2].index(j)]
        assert f == -b[5][b[2].index(i)]
        edges.append([priority, f])
    assert edges == [[28, 0], [27, 0], [31, 0], [19, 0], [20, 1]]
    views = world["views"]
    assert len(views) == 28
    unique = [
        len({(receipts[i][n % 7], tuple(v[a])) for i, a in enumerate(HOMES)})
        for n, v in enumerate(views)
    ]
    assert unique == [6] * 28
    return {
        "manifest": s.stream.PIN,
        "extract": s.PIN,
        "homes": HOMES,
        "receivers": world["panel"],
        "edges": edges,
        "versions": receipts,
        "distinct_in_views": unique,
    }


@cache
def pulses():
    data = registration()
    sector = s.dynamics.Sector(
        list(pairwise(HOMES)),
        {a: 4 * int(i == 0) for i, a in enumerate(HOMES)},
        [t[1] for t in data["edges"]],
    )
    order = [
        next(k for k, w in enumerate(sector.words) if w[sector.owners.index(h)] == 4)
        for h in HOMES
    ]
    # The 728->776 link contributes the same phase to every neutral word.
    assert len(sector.words) == 6 and np.all(
        np.array(sector.fluxes) ** 2 == [0, 0, 0, 0, 1]
    )
    return [expm(-1j * sector._generator([j]))[np.ix_(order, order)] for j in range(5)]


def product(word):
    m = ROOT.copy()
    for i in word:
        m = pulses()[i] @ m
    return m


def permutation(want):
    current = list(range(6))
    word = []
    for k, a in enumerate(want):
        z = current.index(a)
        for j in range(z - 1, k - 1, -1):
            word.extend([j] * 2)
            current[j], current[j + 1] = current[j + 1], current[j]
    assert current == list(want)
    return tuple(word)


# A,C enter D,B. The two helpers replace A,C. A pre-existing D or B
# signal leaves the four-home detector, so no outcome is manufactured.
ROUTE = permutation([2, 3, 4, 5, 0, 1])


def analysis(start, axis):
    i, j, k = start, start + 1, start + 2
    if axis == "Z":
        return (), [i], [j]
    if axis == "Y":
        return (i,) * 3, [i], [j]
    assert axis == "X"
    # Interleave the two alternatives and two vacancies. Split each
    # onto its helper. Interchange just the helper paths, then recombine.
    inter = (j, j)
    split = (i, k)
    cross = (j, j, k, k, j, j)
    undo = (i,) * 3 + (k,) * 3
    return inter + split + cross + undo, [i, k], [j, k + 1]


def effects(inside, axis):
    word, yes, no = analysis(0 if inside else 2, axis)
    code = (ROUTE if inside else ()) + word
    w = product(code)
    out = []
    for hits in (yes, no):
        assert np.linalg.norm(w[np.ix_(hits, [0, 1])]) < 1e-12
        block = w[np.ix_(hits, [2, 3])]
        out.append(block.conj().T @ block)
    return np.array(out)


def prepare(axis, sign):
    # After the primary, use the recorded endpoint to route to the desired
    # initial seat. Condition on an exterior opportunity. The two failed
    # helper checks can be retried after routing the stock back.
    v = ROOT[:, 2 + int(sign < 0)].copy()
    if axis == "Z":
        return v
    v = product((2,)) @ v
    if axis == "Y":
        return v
    assert axis == "X"
    for word in ((3,), (2, 2, 3, 3, 3, 2, 2)):
        v = product(word) @ v
        v[4:] = 0
    assert abs(np.vdot(v, v) - 0.5) < 1e-12
    return v * np.sqrt(2)


def pulse_checks():
    record = {}
    for i, axis in enumerate(AXES):
        a, b = effects(False, axis), effects(True, axis)
        ref = np.array([(EYE + sign * PAULI[i]) / 2 for sign in (1, -1)])
        assert np.max(abs(a - ref)) < 1e-12 and np.max(abs(b - ref)) < 1e-12
        for j, sign in enumerate((1, -1)):
            v = prepare(axis, sign)[2:4]
            assert np.max(abs(np.outer(v, v.conj()) - b[j])) < 1e-12
        word, yes, no = analysis(0, axis)
        record[axis] = {"read": word, "plus": yes, "minus": no}
    # C-H-J loop and its time reverse with conjugation by the AC swap.
    # After each loop require the two helpers to remain vacant.
    loop = (3, 4, 3, 3, 3)
    reverse = tuple(j for j in reversed(loop) for _ in range(3))
    g = product(loop)[2:4, 2:4]
    h = product((2, 2) + reverse + (2, 2))[2:4, 2:4]
    op = h @ g
    ratio = op[1, 1] / op[0, 0]
    assert np.max(abs(op.conj().T @ op - 5 / 8 * EYE)) < 1e-12
    assert abs(ratio - (4 - 3j) / 5) < 1e-12
    return {
        "route": ROUTE,
        "settings": record,
        "phase": [round(ratio.real, 12), round(ratio.imag, 12)],
        "success": 5 / 8,
    }


def response(q, vector, detector):
    # A failure is a third outcome. No normalization to the nonempty arm.
    rho = (EYE + np.einsum("i,ijk->jk", vector, PAULI)) / 2
    y = q * np.einsum("kij,ji->k", detector, rho).real
    prob = np.r_[y, 1 - q]
    assert min(prob) > -1e-13 and abs(prob.sum() - 1) < 1e-12
    return np.maximum(0, prob) / np.maximum(0, prob).sum()


def trial():
    rng = np.random.default_rng(SEED)
    result = {}
    for q in (0.25, 0.5, 0.75):
        reports = []
        for i, axis in enumerate(AXES):
            det = effects(True, axis)
            # The polar test fixes the radius at .6. Two transverse probes
            # sense orientation. The third probe is withheld from the area.
            inputs = [0.6 * np.eye(3)[2], np.eye(3)[i], -np.eye(3)[i]]
            p = np.array([response(q, v, det) for v in inputs])
            shots = rng.multinomial(N, p)
            assert np.max(abs(shots / N - p)) < 0.001

            def fisher(probs):
                center, plus, minus = probs
                return np.sum((plus - minus) ** 2 / (4 * center))

            expected = q if i < 2 else q / (1 - 0.6**2)
            assert abs(fisher(p) - expected) < 1e-12
            reports.append(
                {"counts": shots.tolist(), "information": float(fisher(shots / N))}
            )
        x, y, z = [t["information"] for t in reports]
        transverse = np.sqrt(x * y)
        # Direct radial readings vs the transverse forecast.
        zplus, zminus, _ = reports[2]["counts"][0]
        radius = (zplus - zminus) / (zplus + zminus)
        area = 4 * pi * transverse * radius**2
        # D's actual primary endpoint register on an independent bank.
        direct = rng.multinomial(N, [q, (1 - q) / 2, (1 - q) / 2])
        # Weak sign test on fresh data. AC sends opposite poles with a
        # hidden binary weighting, observers use B and D when already inside.
        estimates = []
        for contrast in (0.0, 0.25, 0.5, 1.0):
            weights = np.array(
                [
                    q * (1 + contrast * 0.6) / 2,
                    q * (1 - contrast * 0.6) / 2,
                    (1 - q) / 2,
                    (1 - q) / 2,
                ]
            )
            seen = rng.multinomial(N, weights)
            assert np.max(abs(seen / N - weights)) < 0.001
            a, b, _, _ = seen
            score = (a - b) / (a + b)
            estimates.append(
                {
                    "contrast": contrast,
                    "counts": seen.tolist(),
                    "conditional_mean": score,
                    "info": (a + b) / N * entropy_deficit(score),
                }
            )
        # No fitted gain or frequency from the weak bank in this prediction.
        pred = area / (4 * pi)
        a, b, _, _ = estimates[-1]["counts"]
        observed = (a - b) ** 2 / ((a + b) * N)
        assert abs(observed - pred) < 0.008
        assert abs(transverse - direct[0] / N) < 0.008
        assert abs(z - transverse / (1 - radius**2)) < 0.008
        result[str(q)] = {
            "directions": reports,
            "D": direct.tolist(),
            "r_from_Z": radius,
            "horizon_coefficient": transverse,
            "area_at_point": area,
            "radial_prediction": transverse / (1 - radius**2),
            "binary": estimates,
            "predicted_response": pred,
            "observed_response": observed,
            "conditional_only": 0.6**2,
            "erase_missing_flag": (q * 0.6) ** 2,
        }
    return result


def entropy_deficit(z):
    if abs(z) == 1:
        return log(2)
    return ((1 + z) * np.log1p(z) + (1 - z) * np.log1p(-z)) / 2


def control():
    # Keep the input position before the same release. The sharp mark
    # removes both transverse readings, without altering the Z calibration.
    rows = []
    for i, a in enumerate(AXES):
        det = effects(True, a)
        val = []
        for sign in (1, -1):
            psi = prepare(a, sign)[2:4]
            measured = np.diag(abs(psi) ** 2)
            val.append(np.trace((det[0] - det[1]) @ measured).real)
        rows.append((val[0] - val[1]) / 2)
        assert abs(rows[-1] - int(i == 2)) < 1e-12
    return [round(float(t), 12) for t in rows]


def run():
    return {
        "source": registration(),
        "instrument": pulse_checks(),
        "position_mark": control(),
        "draws": N,
        "seed": SEED,
        "readings": trial(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
