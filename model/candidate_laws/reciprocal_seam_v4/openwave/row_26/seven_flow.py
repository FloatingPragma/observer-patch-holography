"""One aligned yes/no setting at five predicts the next two one-mark readings."""

from itertools import product
from pathlib import Path
import json
import numpy as np

from . import seven_registration as archive

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**12
NAMES = archive.LABELS
PAIRS = ("CD", "BF", "AB", "AF", "DE", "CE")
SIGNS = np.array(list(product((-1, 1), repeat=7)))
UNITS = np.array([0, 3, 0, 2, 3, 1, 2])
DIRECTIONS = {3: [1, 1, 1], 1: [1, -1, 1], 10: [-2, 0, 1]}


def registration():
    data = json.loads(archive.OUT.read_bytes())
    layers = archive.verify(data)
    chart = {"C": np.zeros(3, dtype=int)}
    contacts = [pair for visit in layers for pair in visit]
    while len(chart) < 7:
        count = len(chart)
        for a, b in contacts:
            if a not in chart and b in chart:
                a, b = b, a
            if a not in chart:
                continue
            row = data["records"][NAMES.index(a)]
            (s,) = [
                s
                for s in row["slots"]
                if s["neighbour"] == archive.KEYS[NAMES.index(b)]
            ]
            p = s["port"]
            d = (
                np.array(DIRECTIONS[p])
                if p in DIRECTIONS
                else -np.array(DIRECTIONS[s["opposite"]])
            )
            if b in chart:
                assert np.array_equal(chart[b], chart[a] + d)
            chart[b] = chart[a] + d
        assert len(chart) > count
    return data, layers, np.stack([chart[k] for k in NAMES], axis=1)


def propagator(layers, start, stop):
    U = np.eye(7, dtype=complex)
    for j in range(start, stop):
        for pair in layers[j % len(layers)]:
            ids = [NAMES.index(k) for k in pair]
            U[ids] = (U[ids] + 1j * U[ids[::-1]]) / (1 + 1j)
    return U


def detector(z=0.5, angles=UNITS):
    # Computational colour 1 is unmarked. The plus and minus rays are
    # chosen with the same azimuth and orthogonal real polar components.
    phase = np.exp(-1j * np.pi * angles / 4)
    unmarked = np.sqrt((1 + z * SIGNS) / 2)
    marked = SIGNS * np.sqrt((1 - z * SIGNS) / 2) * phase
    return np.prod(unmarked, axis=1)[:, None] * marked / unmarked


def reports(hist):
    pair = np.stack(
        [SIGNS[:, NAMES.index(i)] * SIGNS[:, NAMES.index(j)] for i, j in PAIRS], axis=1
    )
    return np.concatenate(([sum(hist)], hist @ SIGNS, hist @ pair))


def decode(r, z=0.5):
    norm = r[0]
    singles = r[1:8]
    n = (norm - singles / z) / 2
    pair = []
    for s, (i, j) in zip(r[8:], PAIRS, strict=True):
        x = singles[NAMES.index(i)] + singles[NAMES.index(j)]
        pair.append((s + z * z * norm - z * x) / (2 * (1 - z * z)))
    a, b, c, d, e, f, g = n
    cd, bf, ab, af, de, ce = pair
    u = (c - d) / 2 + cd
    v = (b - f) / 2 - bf
    w = (a - b + v) / 2 + (ab + af) / np.sqrt(2)
    t = (d + u - e) / 2 + (de + ce) / np.sqrt(2)
    after = np.array([a, b - v, c - u, d + u, e, f + v, g])
    final = np.array([a - w, b - v + w, c - u, d + u - t, e + t, f + v, g])
    return n, after, final, np.array([u, v, w, t])


def markers():
    for j, k in enumerate(NAMES):
        x = np.zeros((7, 7), complex)
        x[j, j] = 1
        yield "launch_" + k, x
    for choices in ("BC", "DF"):
        yield (
            "launch_" + choices,
            np.diag([0.5 * (k in choices) for k in NAMES]).astype(complex),
        )


def targets(layers):
    U = propagator(layers, 0, 5)
    for name, x in markers():
        yield name, U @ x @ U.conj().T
    # Supplied at stop 5, or launch the corresponding preimage.
    for sign in (1, -1):
        x = np.eye(7, dtype=complex) / 7
        x[1, 5] = -sign * 1j / 7
        x[5, 1] = sign * 1j / 7
        yield "phase_" + ("plus" if sign == 1 else "minus"), x
    m = np.zeros((7, 7), complex)
    m[3, 4] = m[4, 6] = 1j
    for sign in (1, -1):
        yield (
            "history_" + ("plus" if sign == 1 else "minus"),
            np.eye(7) / 7 + sign * (m + m.conj().T) / 14,
        )
    yield "uniform", np.eye(7) / 7


def pack(v):
    return np.rint(v * SCALE).astype(np.int64).tolist()


def receipt():
    data, layers, X = registration()
    D = detector()
    cases = {}
    for name, rho in targets(layers):
        words = np.einsum("ki,ij,kj->k", D, rho, D.conj()).real
        moments = reports(words)
        n, m, f, J = decode(moments)
        for k, p in zip((5, 6, 7), (n, m, f), strict=True):
            U = propagator(layers, 5, k)
            np.testing.assert_allclose(
                p, (U @ rho @ U.conj().T).diagonal().real, rtol=0, atol=2e-14
            )
        cases[name] = dict(
            signs=pack(words),
            moments=pack(moments),
            J=pack(J),
            sightings=pack(np.stack([n, m, f])),
            velocity=pack(X @ (f - n) / 2),
        )
    return dict(
        manifest_sha256=data["manifest_sha256"],
        letters=NAMES,
        holders=archive.KEYS,
        layers=layers,
        positions=X.tolist(),
        phase_units_pi_over_four=UNITS.tolist(),
        pairs=PAIRS,
        scale=SCALE,
        cases=cases,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
