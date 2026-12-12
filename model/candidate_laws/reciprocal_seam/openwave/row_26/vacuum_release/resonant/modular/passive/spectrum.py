"""Unconditional radiation on the full coherent-kick span, including cross-edge overlaps."""

import argparse
import json
from pathlib import Path

import numpy as np

from ..measure import (
    Detector,
    EDGES,
    Modes,
    RING,
    Survey,
    WORDS,
    preparations,
    receipt,
    require,
)
from .......electric import CHARGE_THIRDS

HERE = Path(__file__).resolve().parent
Q = (1, -1, 4, -4)
REFERENCE = np.eye(10) / 10
EPSILON = 0.08


def charges():
    """The three colours form a symmetric sum. Swap only their charge labels here."""
    return [tuple(CHARGE_THIRDS[x.get(i, 0)] for i in RING) for x in WORDS]


def calibrate():
    det = Detector(Survey(4))
    run = receipt(det.s)
    data = json.loads((HERE / "readings.json").read_text())
    require(all(run[k] == v for k, v in data["run"].items()), "Different run")
    modes = Modes(det)
    rows = [det.idx[tuple(sorted(edge))] for edge in EDGES]
    d = det.ch.C[rows].toarray() @ modes.faces / modes.factor
    # One common free rotation at any time preserves the full complex Gram.
    for t in (1, 2, 48):
        w = d * np.exp(-1j * t * modes.theta)
        np.testing.assert_allclose(w.conj() @ w.T, d @ d.T, rtol=0, atol=2e-15)

    def minimum(owners, values):
        q = np.zeros(det.ch.owners)
        q[list(owners)] = values
        require(q.sum() == 0, "Net charge")
        return modes.D.T @ modes.solve.solve(q[1:])

    sources = np.array([minimum(RING, word) for word in charges()])
    for star in data["receivers"]:
        field = minimum([star["lower"], *star["colours"]], [-3, 1, 1, 1])
        np.testing.assert_allclose(field @ field, 3, rtol=0, atol=1e-12)
        np.testing.assert_allclose(sources @ field, 0, rtol=0, atol=1e-12)
    return data["run"], d @ d.T


def frame(unit_gram):
    # Vacuum followed by one signed kick on any edge. The coherent Gram is
    # exp(-||v-w||²/2), since all the initial displacements are real.
    coordinates = np.vstack([np.zeros((1, 5)), *(q * np.eye(5) for q in Q)])
    inner = coordinates @ unit_gram @ coordinates.T
    half = np.diag(inner) / 2
    gram = np.exp(inner - half[:, None] - half)
    values, vectors = np.linalg.eigh(gram)
    require(values[0] > 0, "Unresolved radiation span")
    return gram, (vectors * np.sqrt(values)) @ vectors.T


def channel(unit_gram):
    gram, root = frame(unit_gram)
    words = charges()
    paths = {}
    X = np.zeros((2, 10, 10))
    for e, edge in enumerate(EDGES):
        u, v = sorted(RING.index(k) for k in edge)
        for i, word in enumerate(words):
            out = list(word)
            out[u], out[v] = word[v], word[u]
            out = tuple(out)
            q = out[u] - word[u]
            index = 0 if q == 0 else 1 + e + 5 * Q.index(q)
            if q and out in words:
                X[int(abs(q) == 4), i, words.index(out)] = gram[0, index]
            # Trace over the *same* final material word, keeping the edge
            # lottery classical. All paths with that pair of tags interfere.
            for label, k, weight in ((word, 0, 1), (out, index, 1j)):
                bank = paths.setdefault((e, label), np.zeros((21, 10), complex))
                bank[k, i] += weight / np.sqrt(10)
    operators = [root @ a for a in paths.values()]
    np.testing.assert_allclose(
        sum(a.conj().T @ a for a in operators), np.eye(10), rtol=0, atol=1e-13
    )

    def emission(rho):
        return sum(a @ rho @ a.conj().T for a in operators)

    return emission, X


def entropy(values):
    require(values.min() > 0, "Not full rank")
    return float(-values @ np.log(values))


def analyze(unit_gram):
    emission, X = channel(unit_gram)
    ref = emission(REFERENCE)
    require(abs(ref.imag).max() < 1e-14, "Complex reference")
    spectrum, basis = np.linalg.eigh(ref.real)
    log_ref = (basis * np.log(spectrum)) @ basis.T
    rows = {}
    for name, rho in preparations(X):
        if name not in ("same_work", "same_weak_light", "even", "odd"):
            continue
        direction = EPSILON * (rho - REFERENCE)
        require(
            np.diag(direction).max() < 1e-15 and np.diag(direction).min() > -1e-15,
            "Different diagonals",
        )
        require(
            min(np.linalg.eigvalsh(REFERENCE + s * direction).min() for s in (-1, 1))
            > 0,
            "Source positivity",
        )
        plus, minus = [emission(REFERENCE + s * direction) for s in (1, -1)]
        a, b = map(np.linalg.eigvalsh, (plus, minus))
        np.testing.assert_allclose(plus, minus.conj(), atol=1e-14, rtol=0)
        np.testing.assert_allclose(a, b, atol=1e-14, rtol=0)
        require(abs(plus.imag).max() > 1e-14, "No radiation contrast")
        require(abs(np.trace((plus - ref) @ log_ref)) < 1e-13, "Modular response")
        rows[name] = dict(
            plus=entropy(a), minus=entropy(b), max_imag=float(abs(plus.imag).max())
        )
    return dict(reference=entropy(spectrum), spectrum=spectrum.tolist(), rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run, unit = calibrate()
    result = analyze(unit)
    if args.verify:
        saved = json.loads((HERE / "spectrum.json").read_text())
        require(saved["run"] == run and saved["epsilon"] == EPSILON, "Changed input")
        np.testing.assert_allclose(saved["unit_gram"], unit, rtol=0, atol=1e-13)
        for key in ("reference", "spectrum"):
            np.testing.assert_allclose(saved[key], result[key], rtol=0, atol=1e-13)
        require(saved["rows"].keys() == result["rows"].keys(), "Changed comparisons")
        for key, row in result["rows"].items():
            for sign, s in row.items():
                require(abs(saved["rows"][key][sign] - s) < 1e-13, "Changed entropy")
        print("Verified the full coherent Gram, compact receivers and paired spectra.")
    else:
        print(
            json.dumps(
                dict(run=run, epsilon=EPSILON, unit_gram=unit.tolist(), **result),
                indent=2,
            )
        )
