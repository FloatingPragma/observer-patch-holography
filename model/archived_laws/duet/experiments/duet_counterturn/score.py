"""Freeze the ready-only calibration and score both receivers."""

from math import log, pi
import json
import numpy as np
from scipy.special import betaln
from scipy.optimize import brentq
from .reader import read, COPIES


def calibration(book):
    # The first panel alone. Only sign replies, including partner waits.
    n = book.questions[:COPIES].sum(axis=(0, 1))[:2]
    k = book.ticks[:COPIES].sum(axis=(0, 1))[:2]
    a, b = -np.log(k / n)
    return n, k, a + (b - a) * np.arange(4)


def stopped(n, k):
    """Two-sided mixture likelihood interval, .005 per price."""

    def f(p):
        return (
            betaln(k + 0.5, n - k + 0.5)
            - betaln(0.5, 0.5)
            - k * log(p)
            - (n - k) * log(1 - p)
            - log(200)
        )

    return [brentq(f, 1e-14, k / n), brentq(f, k / n, 1 - 1e-14)]


def terms(book, marks, law=1, split=None):
    """Joint log score inputs. P(observed bit) = c + Re(z exp(-2i angle))."""
    sl = slice(COPIES, None) if split is None else split
    ans = book.tags[law, sl].ravel()
    a, b = book.amplitudes[sl].reshape(-1, 2).T
    c = abs(a) ** 2 + abs(b) ** 2
    z = 2 * a.conj() * b
    u = marks[sl].reshape(-1, 4)
    signed = np.tile([1, -1], len(u) // 2)
    return (
        np.where(ans, c, 1 - c),
        np.where(ans, z, -z),
        signed * u.sum(axis=1),
        signed * (u @ np.arange(4)),
    )


def log_score(p):
    # Floor only for comparing badly misspecified competitors.
    return float(np.log(np.maximum(p, 1e-200)).sum())


def likelihood(inputs, base, delta):
    c, z, n, w = inputs
    return log_score(c + (z * np.exp(-2j * (base * n + delta * w))).real)


def common(book):
    """Fit one phase step over a full period, on panel zero alone."""
    c, z, n, _ = terms(book, book.ticks, split=slice(0, COPIES))
    grid = np.arange(-2048, 2048) * (pi / 4096)
    scores = []
    for block in np.array_split(grid, 64):
        p = c + (z * np.exp(-2j * np.outer(block, n))).real
        scores.extend(np.log(np.maximum(p, 1e-200)).sum(axis=1))
    return grid[np.argmax(scores)]


def forecast(book):
    n, k, step = calibration(book)
    phase = book.phase(step)
    predicted = book.predict(phase)
    ref = common(book)
    controls = {
        "native": book.predict(phase * 0),
        "frozen": book.predict(book.phase(step, book.at_home)),
        "reversed": book.predict(-phase),
        "questions": book.predict(book.phase(step, book.questions)),
        "constant": book.predict(book.phase(np.full(4, ref))),
        "designed": book.predict(
            book.phase((3 + np.arange(4) / 2 - (3 + np.sqrt(5)) / 2) / 16)
        ),
    }

    def score(y, p):
        return log_score(np.where(y, p, 1 - p))

    held = book.tags[1, COPIES:]
    fc = predicted[COPIES:]
    native = book.tags[0, COPIES:]
    base = controls["native"][COPIES:]
    parts = []
    for panel in range(1, 4):
        rows = slice(panel * COPIES, (panel + 1) * COPIES)
        p = predicted[rows]
        y = book.tags[1, rows]
        parts.append(
            dict(
                observed=y.sum(axis=0).tolist(),
                expected=p.sum(axis=0).tolist(),
                moves=book.moves[rows].sum(axis=0).tolist(),
                control=book.tags[0, rows].sum(axis=0).tolist(),
                gain={
                    name: score(y, p) - score(y, r[rows])
                    for name, r in controls.items()
                },
            )
        )
    return dict(
        events=book.events,
        sign_moves=book.moves.sum(axis=0).tolist(),
        calibration=dict(
            n=n.tolist(),
            k=k.tolist(),
            step=step.tolist(),
            probability_intervals=[stopped(a, b) for a, b in zip(n, k, strict=True)],
        ),
        coverage=book.ticks[COPIES:].sum(axis=(0, 1)).tolist(),
        common=float(ref),
        panels=parts,
        gain={
            name: score(held, fc) - score(held, r[COPIES:])
            for name, r in controls.items()
        },
        unchanged_advantage=score(native, base) - score(native, fc),
        tilt_gain_by_sign=[
            score(held[:, j], fc[:, j]) - score(held[:, j], base[:, j]) for j in (0, 1)
        ],
    )


if __name__ == "__main__":
    print(json.dumps(forecast(read()), indent=2))
