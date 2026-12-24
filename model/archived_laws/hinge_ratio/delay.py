"""Two independent measurements of the weight of the returned signal."""

from flint import fmpq as F
from itertools import combinations
import numpy as np
from .reader import difference, power


def turn(x):
    return np.roll(x, 1) - np.roll(x, -1)


def solve(u, b, y):
    """Fit the two coefficients using any two independent rows."""
    for i, j in combinations(range(3), 2):
        det = u[i] * b[j] - u[j] * b[i]
        if det:
            k = (y[i] * b[j] - y[j] * b[i]) / det
            v = (y[j] * u[i] - y[i] * u[j]) / det
            if (
                np.any(k * u + v * b != y)
                or k <= 0
                or v < 0
                or 3 * k * k + 2 * v * v != 2 * k
            ):
                raise ValueError("Incompatible reflection")
            return v / k
    return None


def infer(x, sent):
    """Per delivery, exactly one recipient. No strength account in this reader."""
    q = sent[0]
    before = 2 * q
    b = turn(q)
    last = 2 * q
    records = []
    for t in range(1, len(sent)):
        y = sent[t] + x[t - 1, :, 0]
        u = x[t - 1].sum(axis=-1)
        if t == 1:
            s = F(1)
            if np.any(5 * y != 2 * u):
                raise ValueError("Expected first uniform response")
        else:
            s = solve(u, b, y)
            if s is None:
                break
            contrast = solve(difference(u), difference(b), difference(y))
            if contrast is not None and contrast != s:
                raise ValueError("Contrast disagrees")
            records.append((s, contrast is not None, y[:, None] - x[t - 1]))
        before, b = b, s * turn(y) + 2 * last - before
        last = s * y
    return records


def predict(x, sent, fixed=False, rotation=1, forget=False):
    """Supply deliveries through t. Predict every response received at t+1."""
    q = sent[0, :, 0]
    p0 = 5 * power(q)
    p = p0
    before = 2 * q
    b = turn(q)
    last = 2 * q
    for incoming, outgoing in zip(x, sent, strict=True):
        p += power(incoming) - power(outgoing)
        s = F(1) if fixed else p / p0
        if forget:
            b = np.full(3, sum(b) / 3, dtype=object)
        y = 2 * (incoming.sum(axis=1) + s * b) / (3 + 2 * s * s)
        before, b = b, rotation * s * turn(y) + 2 * last - before
        last = s * y
    return p / p0, y[:, None] - x[-1]


def score(x, raw, order, control):
    """Compare the transfer inferred at C with each independently measured balance."""
    sent = raw * np.sign(raw[0, 0])
    c = order[-1]
    measured = infer(x[:-1, :, order[::-1]], sent[:, :, c])
    result = []
    for t in range(2, 5):
        history = x[:t], sent[:t]
        strength, ratio = predict(*history)
        _, fixed = predict(*history, fixed=True)
        record = dict(
            ratio=int(np.count_nonzero(ratio != sent[t])),
            fixed=int(np.count_nonzero(fixed != sent[t])),
        )
        if t <= len(measured) + 1:
            s, contrast, forecast = measured[t - 2]
            if not np.array_equal(forecast[:, order[::-1]], sent[t]):
                raise ValueError("Other recipients disagree")
            for label, kwargs in (
                ("loss", dict(forget=True)),
                ("reverse", dict(rotation=-1)),
            ):
                _, other = predict(*history, fixed=control, **kwargs)
                record[label] = int(np.count_nonzero(other != sent[t]))
            record.update(contrast=contrast, unit=s == 1, tracks=s == strength)
            if t == 2:
                k = 2 / (3 + 2 * s * s)
                record.update(
                    held_fraction=str(k * (2 - 3 * k)),
                    reflected_fraction=str((1 - k) ** 2),
                )
        result.append(record)
    return result
