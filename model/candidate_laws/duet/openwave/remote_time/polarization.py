"""Reconstruct the native upper hand without using the preparation sequence."""

from hashlib import sha256
import gzip
import json
import numpy as np
from ..calorimeter import arrival, free_question, late


def direction(ket):
    a, b = ket
    cross = a.conjugate() * b
    return np.array([2 * cross.real, 2 * cross.imag, abs(a) ** 2 - abs(b) ** 2])


def calibrated_axis(word):
    ray = np.array([0, 1.0], complex)
    for k, s in reversed(word):
        ray = arrival.turn(k, s).conj().T @ ray
    return direction(ray)


def samples():
    raw = gzip.decompress(free_question.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != late.PIN:
        raise ValueError("Unrecognized release")

    def blank(word):
        return None, None

    for label, _, rows, _ in json.loads(raw):
        # The label groups identical preparations. The archived guide,
        # simulator prediction and message encoding are withheld.
        _, _, _, tag, word, stats = arrival.observe(
            rows, start=0, receiver=1, predictor=blank
        )
        yield label, stats["departures"] > 0, word[-1][1], calibrated_axis(word), tag


def fit(rows):
    x = np.array([r[3] for r in rows])
    z = np.array([2 * r[4] - 1 for r in rows])
    if np.linalg.matrix_rank(x) != 3:
        raise ValueError("Three independent analyser directions required")
    v = np.linalg.solve(x.T @ x, x.T @ z)
    errors = np.sqrt(2 * np.log(24 / 0.01) * np.diag(np.linalg.inv(x.T @ x)))
    baseline = {}
    for s in (-1, 1):
        outcomes = [r[-1] for r in rows if r[2] == s]
        baseline[s] = (1 + sum(outcomes)) / (2 + len(outcomes))
    return v, errors, v / max(1, np.linalg.norm(v)), baseline


def recover():
    data = list(samples())
    results = []
    for group in range(4):
        train = [row for row in data if row[0] == group and not row[1]]
        test = [row for row in data if row[0] == group and row[1]]
        v, errors, w, baseline = fit(train)
        x = np.array([row[3] for row in test])
        tags = np.array([row[4] for row in test])
        phase = np.array([baseline[row[2]] for row in test])
        predicted = (1 + x @ w) / 2
        gain = float(np.sum((phase - tags) ** 2 - (predicted - tags) ** 2))
        # Open the guide only for this check, after scoring all detours.
        control = direction(late.launch()[0][:, group])
        results.append(
            dict(
                train=len(train),
                test=len(test),
                fit=v.tolist(),
                errors=errors.tolist(),
                known=control.tolist(),
                disagreement=float(np.linalg.norm(w - control)),
                gain=gain,
                observed=int(tags.sum()),
                expected=float(predicted.sum()),
                setting_only=float(phase.sum()),
            )
        )
    return results


if __name__ == "__main__":
    print(json.dumps(recover(), indent=2))
