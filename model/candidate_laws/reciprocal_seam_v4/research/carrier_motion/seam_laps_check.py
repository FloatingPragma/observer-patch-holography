"""An independent check of all raw bins by oscillator propagation.

Keep the incoming correlations at each cut, expand a terminal quadrature
once in the eight populated modes and once in the orthogonal vacuum.
"""

import json
from itertools import pairwise
from math import comb

import numpy as np
from scipy.sparse import csr_matrix

from . import seam_laps as s
from . import seam_star_check as osc
from .registration import HERE, digest


def kick(doc, star):
    C, A, index = osc.physical(star)
    live = [index[x["home"], x["port"]] for x in doc["panels"]]
    labels = [int(j) for j in doc["sites"]]
    # A unit input at any slot follows a permutation through each word.
    # This checks the effect even at the vacancy and all spectators.
    ref = int(doc["spare"])
    vertices = sorted({k for word in doc["words"] for edge in word for k in edge})
    original = {k: i for i, k in enumerate(vertices)}
    effects = []
    for word in doc["words"]:
        current = original.copy()
        increments = np.zeros((C.shape[0], len(vertices)), int)
        for a, b in word:
            j, sign = index[str(a), str(b)]
            increments[j, current[a]] -= sign
            increments[j, current[b]] += sign
            current[a], current[b] = current[b], current[a]
        if current != original:
            raise ValueError("Permutation")
        effects.append(increments)
    direction = effects[0][:, original[labels[0]]]
    if abs(direction).sum() != 6:
        raise ValueError("No circuit")
    for key, M in zip(labels, effects, strict=True):
        weight = np.zeros(len(vertices), int)
        weight[original[key]] = 1
        weight[original[ref]] = -1
        if not np.array_equal(M, np.outer(direction, weight)):
            raise ValueError("Changed tag")
    curl = C.T @ direction
    assert not np.any(curl % A)
    three = 9 * direction - C @ (curl // A)
    u = np.array([three[j] * sign / 3 for j, sign in live])
    v = np.array([direction[j] * sign for j, sign in live])
    return u, v, len(vertices)


def raw(doc, star, ref):
    C, A, idx = osc.physical(star)
    base = np.zeros(C.shape[0])
    for a, b in pairwise(ref["delivery"]):
        j, sgn = idx[str(a), str(b)]
        base[j] -= sgn
    # A unit endpoint shift must also be propagated through the final wait.
    adj = np.zeros((C.shape[0], 4))
    for k, label in enumerate(doc["sites"][1:], 1):
        j, sgn = idx[doc["sites"][0], label]
        adj[j, k] = -sgn
    adj -= C @ ((C.T @ adj) / A[:, None]) / 9
    # Independent construction from the forward evolution on all columns.
    field = np.column_stack([base, 3 * C.toarray()]).astype(complex)
    flux = np.column_stack([np.zeros(len(A)), 3j * np.eye(len(A))])
    ports = [idx[p["home"], p["port"]] for p in doc["panels"]]
    rows = []
    for _ in range(5):
        flux -= C.T @ field / 3
        field += C @ (flux / A[:, None]) / 3
        rows.append(np.stack([t * field[j] for j, t in ports]))
    # Two extra oscillator degrees for forming Y^2 on the truncated wave.
    degree = 8
    size, l, h, d, w = osc.weights(8, degree + 2)
    coeff = {}
    output = {}

    def store(wave, k, U):
        if marked and k < 4:
            return
        key = 5 if marked else k
        if key not in output:
            output[key] = np.zeros((len(ports), 4, 5))
        state = np.pad(wave, [(0, 0), (0, size - wave.shape[1])]).T
        for a, (j, sign) in enumerate(ports):
            t, v = rows[k][a, 0].real, rows[k][a, 1:]
            f = U.conj().T @ v
            rem = float(np.linalg.norm(v - U @ f) ** 2)
            shift = t + sign * adj[j]
            if k == 4 and a not in coeff:
                coeff[a] = rem
            up = csr_matrix((w * f[d], (h, l)), shape=(size, size))
            X = up + up.conj().T
            once = X @ state + state * shift
            twice = X @ once + once * shift

            def pair(y, z):
                return (y.conj() * z).sum(axis=0).real

            m0, m1, m2 = pair(state, state), pair(state, once), pair(once, once)
            result = np.stack(
                [
                    m0,
                    m1,
                    m2 + rem * m0,
                    pair(once, twice) + 3 * rem * m1,
                    pair(twice, twice) + 6 * rem * m2 + 3 * rem**2 * m0,
                ],
                axis=1,
            )
            output[key][a] += result

    for marked in (False, True):
        osc.occupation(star, ref, degree=degree, erase=marked, probe=store)
    return output, coeff


def make():
    doc = json.loads(s.INPUT.read_bytes())
    star = json.loads((HERE / "seam_star_source.json").read_bytes())
    ref = json.loads(s.star.INPUT.read_bytes())
    u, v, n = kick(doc, star)
    stats, rem = raw(doc, star, ref)
    worst = {2: 0.0, 4: 0.0}
    total = 0
    for a, panel in enumerate(doc["panels"]):
        c0, c1 = panel["clock"]["passive"]
        ct = s.star.sr.ct
        for cut in panel["cuts"]:
            k = (
                5
                if cut["marked"]
                else round(
                    ct.centre(
                        ct.difference(cut["marks"][0], c0) / ct.difference(c1, c0)
                    )
                )
            )
            for row in cut["reports"]:
                signs = np.array(
                    [-1 if v == row["reverse"] else 1 for v in doc["sites"]]
                )
                for l, r, p, count in row["bins"] + row["pairs"]:
                    shift = l * u[a] + r * v[a] * signs
                    x = sum(
                        comb(p, i) * np.dot(stats[k][a, :, i], shift ** (p - i))
                        for i in range(p + 1)
                    )
                    error = float(abs(x - count * s.SCALE**p / s.TRIALS))
                    worst[p] = max(error, worst[p])
                    total += 1
    assert all(worst[p] < s.ERROR[p] for p in worst)
    return {
        "manifest_sha256": doc["manifest_sha256"],
        "input_sha256": digest(s.INPUT),
        "word_vertices": n,
        "early": u.tolist(),
        "late": v.tolist(),
        "vacuum_remainder_at_last_cut": list(rem.values()),
        "bins": total,
        "square_error": worst[2],
        "fourth_error": worst[4],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
