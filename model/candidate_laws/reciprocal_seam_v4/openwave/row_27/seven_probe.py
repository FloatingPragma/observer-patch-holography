"""First reports of a distinct third letter on the registered seven-holder guide."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import seven_flow as flow

OUT = Path(__file__).with_suffix(".json")
NAMES = flow.NAMES
A, B, C, D, E, F, G = range(7)
I2, I3 = np.indices((7, 7)).reshape(2, -1)
# (i,j), i != j: colour 2 at i and colour 3 at j. (i,i): no colour 3.
TAG = np.where(I2 == I3, -1, I3)
QUESTIONS = {7: E, 9: B, 11: E, 13: B}
SCALE = 2**14


def oriented(word):
    m = np.zeros((7, 7), complex)
    i, j = map(NAMES.index, word)
    m[i, j], m[j, i] = 1j, -1j
    return m


H = oriented("DE") + oriented("EG")
N = (
    oriented("AE")
    - oriented("AG")
    + oriented("BE")
    - 2 * oriented("BG")
    + oriented("EF")
    + oriented("FG")
)
CARDS = np.stack([np.eye(7), H, N])


def launch(tag=True):
    # At C after five writes swap colours 1,3. Leave 2 in place.
    pos = np.arange(7)
    return np.eye(49, dtype=complex)[:, 7 * pos + (C if tag else pos)]


def turn(u, pair, reverse=False):
    """Gaussian integer amplitudes. Carry one factor 2 per bond in the norm."""
    i, j = map(NAMES.index, pair)
    p = np.arange(7)
    p[[i, j]] = j, i
    return u + (-1j if reverse else 1j) * u[7 * p[I2] + p[I3]]


def stop(layers, n, tag=True, monitor=False, phase=1):
    """One branch per earlier first report and the as-yet unreported branch."""
    arms = {0: launch(tag and n >= 5)}
    norm = 1
    for step in range(4, n - 1, -1) if n < 5 else range(5, n):
        t = step + 1
        for pair in layers[step % len(layers)]:
            arms = {k: turn(u, pair, n < 5) for k, u in arms.items()}
            norm *= 2
        if n >= 5 and monitor and t in QUESTIONS:
            yes = TAG == QUESTIONS[t]
            arms[t] = np.where(yes[:, None], arms[0], 0)
            arms[0][yes] = 0
        if n >= 5 and t == 9:
            for u in arms.values():
                u[TAG == C] *= phase
    assert np.array_equal(sum(u.conj().T @ u for u in arms.values()), norm * np.eye(7))
    return arms, norm


def effects(layers, phase=1):
    arms, norm = stop(layers, 13, monitor=True, phase=phase)
    return np.stack([arms[t].conj().T @ arms[t] for t in (*QUESTIONS, 0)]) / norm


def record(p):
    a = np.real_if_close(p) * SCALE
    assert np.isrealobj(a) and np.array_equal(np.rint(a), a)
    return a.astype(int).tolist()


def source(layers, n, tag, monitor):
    arms, norm = stop(layers, n, tag, monitor)
    val = sum(np.einsum("ij,cjk,ik->ci", u, CARDS, u.conj()) for u in arms.values())
    return record(val.reshape(3, 7, 7).sum(axis=2) / norm)


def receipt():
    data, layers, X = flow.registration()
    outcomes = {}
    for k in range(4):
        p = np.einsum("tij,cji->ct", effects(layers, 1j**k), CARDS)
        outcomes[str(k)] = record(p)
    return dict(
        manifest_sha256=data["manifest_sha256"],
        holders=[item["offset"] for item in data["records"]],
        letters=NAMES,
        positions=X.tolist(),
        layers=layers,
        scale=SCALE,
        rows=["identity", "H", "N"],
        events=["E7", "B9", "E11", "B13", "miss"],
        phase_quarter_turns=outcomes,
        source_by_write={
            case: [source(layers, n, tag, watch) for n in range(12)]
            for case, tag, watch in [
                ("original", False, False),
                ("tag", True, False),
                ("tag_and_receivers", True, True),
            ]
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
