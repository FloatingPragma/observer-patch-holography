"""An independent complex prediction and an inverse estimate from signed deliveries."""

from argparse import ArgumentParser
import gzip
from hashlib import sha256
import json
from math import log, sin, pi, sqrt
from pathlib import Path

import numpy as np

from ..return_vote import instrument, law
from . import drive, run


def chart():
    v = np.array(law.vertices, dtype=float)
    v[abs(v) == 2] *= instrument.phi / 2
    return v / np.linalg.norm(v, axis=1, keepdims=True)


X = chart()
QUAD = X[:, :, None] * X[:, None, :]
SPIN = 1j * np.cross(X[:, None, :], np.eye(3)[None, :, :]).transpose(0, 2, 1)
EFFECTS = (np.eye(3) - QUAD + SPIN) / 8
GENERATORS = sin(pi / 5) * (SPIN - sqrt(5) * (QUAD - np.eye(3) / 3))
VALUES, VECTORS = np.linalg.eigh(GENERATORS)


def source():
    t = X @ X.T
    m = np.einsum("ui,vj->uvij", X, X)
    q = np.eye(3) + (m + m.swapaxes(-1, -2)) / 2
    return np.eye(3) + (SPIN[:, None] + SPIN[None, :] - 2 * q) / (
        3 + t[..., None, None]
    )


INITIAL = source()


def forecast(returns):
    """The answering hardware never uses these eigenvalues or the complex decoder."""
    delay = 5 * returns * (instrument.P - instrument.phi)
    u = VECTORS * np.exp(-1j * delay * VALUES[:, None, :])
    turn = u @ VECTORS.conj().transpose(0, 2, 1)
    evolved = (
        turn[:, None, None] @ INITIAL @ turn[:, None, None].conj().swapaxes(-1, -2)
    )
    raw = np.einsum("puvij,xji->puvx", evolved, EFFECTS)
    if abs(raw.imag).max() > 1e-12 or raw.real.min() < -1e-12:
        raise ArithmeticError("invalid effect prediction")
    prob = raw.real.copy()
    prob[abs(prob) < 1e-14] = 0.0
    if abs(prob.sum(axis=-1) - 1).max() > 1e-12:
        raise ArithmeticError("normalization")
    return prob, evolved


def witnesses(prob, evolved):
    """Log factors against every common rotation of each pair, including mixtures."""
    t = X @ X.T
    old_length = 2 * np.sqrt(2 * np.maximum(1 + t, 0)) / (3 + t)
    old_real = (1 + (1 - t) / (3 + t)) / 2
    spin = 2 * (prob @ X)
    new_length = np.linalg.norm(spin, axis=-1)
    gains = new_length - old_length
    axes = spin / np.maximum(new_length[..., None], 1e-14)
    y_spin = 2 * (axes @ X.T) - old_length[..., None]
    _, v = np.linalg.eigh(evolved.real)
    y_real = 2 - 5 * (v[..., -1] @ X.T) ** 2 - old_real[..., None]
    y = np.where(gains[..., None] > 0, y_spin, y_real)
    # Downward allowance for rounding, including near repeated eigenvalues.
    y -= 1e-10
    mean = np.sum(prob * y, axis=-1)
    variance = np.sum(prob * y * y, axis=-1)
    weight = np.minimum(
        0.5 / np.maximum(1e-14, -y.min(axis=-1)),
        np.maximum(0, mean) / np.maximum(1e-14, variance),
    )
    weight[(abs(gains) < 1e-9) | (variance < 1e-14)] = 0
    return np.log1p(y * weight[..., None])


def grid(counts):
    """Blind inversion. No setting label, simulator data or visit count is read."""
    used = counts > 0
    scores = []
    for n in range(101):
        q = forecast(n)[0][used]
        scores.append(-np.inf if q.min() == 0 else float(counts[used] @ np.log(q)))
    if not np.isfinite(max(scores)):
        raise ValueError("no compatible return count")
    gaps = max(scores) - np.array(scores)
    order = np.argsort(gaps)
    return dict(
        best=int(order[0]),
        second=int(order[1]),
        advantage=float(gaps[order[1]]),
        retained=np.nonzero(gaps <= log(100000))[0].tolist(),
    )


def grade(counts, n):
    blind = grid(counts)
    prob, evolved = forecast(n)
    if np.any((prob == 0) & (counts > 0)):
        raise ValueError("forbidden response")
    trials = counts.sum(axis=-1, keepdims=True)
    expected = np.sum(trials * prob, axis=(0, 1, 2))
    variance = np.sum(trials * prob * (1 - prob), axis=(0, 1, 2))
    actual = counts.sum(axis=(0, 1, 2))
    t = log(2 * 72 / 0.01)
    bound = t / 3 + np.sqrt(2 * t * variance + (t / 3) ** 2)
    rejected = np.nonzero(abs(actual - expected) > bound)[0]
    return dict(
        estimate=blind,
        expected=expected.tolist(),
        actual=actual.tolist(),
        bounds=bound.tolist(),
        rejected=rejected.tolist(),
        preparations=int((trials > 0).sum()),
        log_product=float(np.sum(counts * witnesses(prob, evolved))),
    )


def extract(doc, plans, code):
    def direction(index):
        a, b = doc["slots"][index]
        if a != b:
            raise ValueError("two authors differ")
        return run.read.direction(code[tuple(map(tuple, a))])

    pages = doc["journal"]
    other = {tuple(k): index for _, row in pages["0"] for k, index in row}
    result = []
    prepared = {}
    for corner, (home, p, q, target) in plans.items():
        keys = run.booking(len(pages))[corner][0]
        _, right, _, _, left = keys
        words = {}
        for (_, changes), fixed in zip(
            pages[str(home)][:3], [(p, q), (left, right), (target,)], strict=True
        ):
            additions = {tuple(k): index for k, index in changes if k[0] == corner}
            if set(additions) != set(fixed) or any(
                other[k] != j for k, j in additions.items()
            ):
                raise ValueError("address mismatch")
            words.update(additions)
        for k in (p, q, left, right):
            prepared[k] = doc["slots"][words[k]]
        result.append(tuple(direction(words[k]) for k in (p, left, right, target)))
    return result, prepared


def read_panel(root, size, code):
    plans = run.setup(size)[-1]
    raw = (root / "manifest.json").read_bytes()
    sealed = json.loads(raw)
    if set(sealed) != {str(i) for i in run.SEEDS[size]}:
        raise ValueError("missing bookings")
    counts = np.zeros((len(run.RETURNS), 12, 12, 12, 12), dtype=int)
    for seed, expected in sealed.items():
        book = gzip.decompress((root / f"{seed}.json.gz").read_bytes())
        if sha256(book).hexdigest() != expected:
            raise ValueError("record changed")
        baseline = None
        for array, doc in zip(counts, json.loads(book), strict=True):
            rows, prepared = extract(doc, plans, code)
            if baseline is not None and prepared != baseline:
                raise ValueError("unequal input")
            baseline = prepared
            for index in rows:
                array[index] += 1
    return dict(
        manifest=sha256(raw).hexdigest(),
        seeds=len(sealed),
        panels={n: grade(c, n) for c, n in zip(counts, run.RETURNS, strict=True)},
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    code, _ = drive.calibration()
    print(
        json.dumps(
            {s: read_panel(opt.root / str(s), s, code) for s in run.SEEDS},
            indent=2,
            allow_nan=False,
        )
    )
