"""Independent oscillator calculation of the registered four-visit experiment.

Propagate the free columns forward, then evolve the material amplitudes in
the interacting oscillator basis. No simplex quadrature or fitted response.
"""

import json
from itertools import combinations_with_replacement, pairwise
from math import factorial, pi, sqrt

import numpy as np
from scipy.sparse import csr_matrix

from . import seam_star as reader
from . import seam_star_source as src
from .registration import HERE, digest

H = 1 / 3
CHI = 1 / 108
G = pi / 4


def physical(source):
    # Set up link and face incidence directly from the support.
    s = source["support"]
    area = np.asarray(s["areas"])
    e = s["field"]
    index = {}
    dense = np.zeros((len(e), len(area)))
    for i, (a, _, b, _, j, k) in enumerate(e):
        index[str(a), str(b)] = i, 1
        index[str(b), str(a)] = i, -1
        dense[i, j] = 1
        if k >= 0:
            dense[i, k] = -1
    return csr_matrix(dense), area, index


def weights(dim, n):
    # Bases are ordered by total number. Build sparse creation entries.
    words = [
        w for j in range(n + 1) for w in combinations_with_replacement(range(dim), j)
    ]
    index = {w: i for i, w in enumerate(words)}
    lo = []
    hi = []
    direction = []
    scale = []
    for j, w in enumerate(words):
        for a in sorted(set(w)):
            k = w.index(a)
            lo.append(index[w[:k] + w[k + 1 :]])
            hi.append(j)
            direction.append(a)
            scale.append(sqrt(w.count(a)))
    return len(words), np.array(lo), np.array(hi), np.array(direction), np.array(scale)


def occupation(order, measure, degree=9, erase=False, tours=(), probe=None):
    C, A, index = physical(order)
    centre = str(order["hub"])
    leaves = sorted(str(k) for k, *_ in order["visits"])
    active = [1 + leaves.index(str(j)) for j, *_ in order["visits"]]
    # Convert a coherent launch to physical free E and flux at each cut.
    # Background guard gradients are common and vanish on the probes.
    base = np.zeros(C.shape[0])
    for x, y in pairwise(map(str, measure["delivery"])):
        i, t = index[x, y]
        base[i] -= t
    for copies, cycle in tours:
        for x, y in pairwise(cycle + cycle[:1]):
            j, sign = index[x, y]
            base[j] -= copies * sign
    assert all(index[centre, b][1] == 1 for b in leaves)
    ids = [index[centre, b][0] for b in leaves]
    field = np.column_stack([base, 3 * C.toarray()]).astype(complex)
    flux = np.column_stack([np.zeros(len(A)), 3j * np.eye(len(A))])
    free = []
    for j in range(4):
        free.append(field[ids])
        flux -= H * C.T @ field
        field += H * (C @ (flux / A[:, None]))
    f = np.stack(free)[:, :, 1:]
    U = np.linalg.qr(f[:, :2].reshape(8, -1).T)[0]
    local = f @ U.conj()
    assert np.max(abs(local @ U.T - f)) < 1e-11
    size, lo, hi, d, w = weights(8, degree)
    ket = np.zeros((4, size), complex)
    ket[0, 0] = 1
    answer = []

    def report(wave, k):
        if probe is not None:
            probe(wave, k, U)
        phat = np.sum(abs(wave) ** 2, axis=1)
        cloud = np.sum(wave[:, lo].conj() * wave[:, hi], axis=0) * w
        z = U @ (np.bincount(d, cloud.real) + 1j * np.bincount(d, cloud.imag))
        electric = base * phat.sum() + 6 * (C @ z.real)
        magnetic = 6 * z.imag
        # First move the free expectation to this time, then insert
        # the charge at its measured cut. Hold it for the two later stops.
        for _ in range(k):
            magnetic -= H * (C.T @ electric)
            electric += H * (C @ (magnetic / A))
        electric[ids] -= phat[1:]
        stack = []
        for _ in range(3):
            stack.append(electric.copy())
            magnetic -= H * (C.T @ electric)
            electric += H * (C @ (magnetic / A))
        return phat, np.stack(stack)

    answer.append(report(ket, 0))
    for j, k in enumerate([*active, active[0]]):
        drives = []
        for a in range(3):
            B = csr_matrix((local[j, a, d] * w, (hi, lo)), shape=(size, size))
            drives.append(B + B.conj().T)

        def advance(vector, drives=drives, j=j, k=k):
            z = np.zeros_like(vector)
            for a, B in enumerate(drives):
                z[a + 1] = CHI * (
                    (1 - 2 * free[j][a, 0].real) * vector[a + 1]
                    - 2 * (B @ vector[a + 1])
                )
            x = G * (vector[0] - vector[k])
            z[0] += x
            z[k] -= x
            return z

        if erase and j == 3:
            # Compare dephasing of the two returning alternatives.
            reset = ket.copy()
            reset[k] = 0
            signs = [reset, ket - reset]
        else:
            signs = [ket]
        parts = []
        for wave in signs:
            term = wave.copy()
            out = term.copy()
            for n in range(1, 25):
                term = (-1j / n) * advance(term)
                out += term
            parts.append(out)
        ket = parts[0]
        if len(parts) == 1:
            assert abs(np.linalg.norm(ket) - 1) < 1e-11
            answer.append(report(ket, j + 1))
        else:
            return tuple(
                sum(arrays)
                for arrays in zip(*(report(v, j + 1) for v in parts), strict=True)
            )
    return answer, index, f


def make():
    key = HERE / "seam_star_source.json"
    star = json.loads(key.read_bytes())
    assert src.support(src.fork.cached(star["ports"])) == star["support"]
    doc = json.loads(reader.INPUT.read_bytes())
    assert (
        digest(key) == doc["star_sha256"]
        and digest(src.EARLIER) == star["registration_sha256"]
    )
    predicted, index, modes = occupation(star, doc)
    marked = occupation(star, doc, erase=True)
    rows = []
    dP = max(
        float(max(abs(np.array(row["counts"]) / doc["terminal_trials"] - p)))
        for row, (p, _) in zip(doc["reserve"], predicted[1:], strict=True)
    )
    mark_prob = doc["reserve_marked"]
    dP = max(
        dP,
        float(
            max(abs(marked[0] - np.array(mark_prob["counts"]) / doc["terminal_trials"]))
        ),
    )
    for h, control in zip(doc["panels"], doc["mark_then_return"], strict=True):
        local = [index[h["home"], v] for v in h["ports"]]
        cal = h["clock"]["passive"]
        for r in [*h["cuts"], control]:
            ct = reader.sr.ct
            i = round(
                ct.centre(
                    ct.difference(r["clock"][0], cal[0]) / ct.difference(cal[1], cal[0])
                )
            )
            for j, cut in enumerate(("current", "next")):
                for z in range(2):
                    sample = marked if r is control and z else predicted[i - 1 + z]
                    field = sample[1][j + 1 - z]
                    real = np.array([field[k] * s for k, s in local])
                    measured = np.array(
                        [
                            doc["band"] * (2 * v / doc["field_trials"] - 1)
                            for v in r[cut][z]
                        ]
                    )
                    rows.extend(abs(real - measured).tolist())
    norm = np.max(np.linalg.norm(modes, axis=2), axis=1) / 54
    lam = float(sum(norm))
    cutoff = 9
    err = lam ** (cutoff + 2) / ((cutoff + 2) * sqrt(factorial(cutoff)))
    tail = lam ** (2 * cutoff) / factorial(cutoff) / (1 - lam**2 / (cutoff + 1))
    width = 4.57
    bound = (2 + 4 * width * sqrt(cutoff)) * err + (2 * width * lam + 1) * tail
    assert max(rows) < reader.EPS and dP < reader.BIN
    return {
        "input_sha256": digest(reader.INPUT),
        "n": cutoff,
        "integrated_drive": lam,
        "state_projection_bound": err,
        "mean_truncation_bound": bound,
        "unitary_taylor_remainder": 2.12**25 / factorial(25),
        "field_bins": len(rows),
        "largest_abs_mean_error": max(rows),
        "terminal_bin_error": dP,
        "terminal": [p.tolist() for p, _ in predicted],
        "dephased_last": marked[0].tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
