"""Time rank of the angular complement, using measured electric closes only."""

import json
from math import sqrt
import numpy as np
from scipy.stats import chi2, norm
from ...unison_loom import balance
from ...unison_reply import packet, front
from ..radar import support
from ..exchange import chart
from . import runs, read, modes


def rank_test(means, data):
    """All columns have independent unit noise in the second matrix."""
    u, s, v = np.linalg.svd(means, full_matrices=False)
    for j in range(3):
        if u[np.flatnonzero(abs(u[:, j]) > 1e-8)[0], j] < 0:
            u[:, j] *= -1
            v[j] *= -1
    blocks = []
    for k in (2, 3):
        if s[k - 1] < 1e-8:
            blocks.append(dict(rank_at_most=k - 1, identified=False))
            continue
        z = u[:, :k].T @ data @ v[:k].T
        least = np.linalg.svd(z, compute_uv=False)[-1]
        blocks.append(
            dict(
                rank_at_most=k - 1,
                least=float(least),
                tail=float(chi2.sf(least**2, k)),
                block=z.tolist(),
            )
        )
    return dict(control_singular=s[:8].tolist(), tests=blocks)


def oscillator(control, data):
    def dot(x, y):
        return float(np.sum(x * y))

    def weights(h):
        a = (control[2 * h :] + control[: -2 * h]) / 2
        b = control[h:-h]
        r = a - b * (dot(a, b) / dot(b, b))
        left = np.zeros_like(control)
        left[: -2 * h] += r / 2
        left[2 * h :] += r / 2
        right = np.zeros_like(control)
        right[h:-h] = r
        return left, right

    def worst(x, h):
        p, q = weights(h)
        a, b = dot(p, x), dot(q, x)
        u, v, w = dot(p, p), dot(p, q), dot(q, q)
        z = [-1.0, 1.0]
        if b * v != a * w:
            z.append(float(np.clip((b * u - a * v) / (b * v - a * w), -1, 1)))
        return min(((a - y * b) / sqrt(u - 2 * y * v + y * y * w), y) for y in z)

    best, h = max((worst(control, h)[0], h) for h in range(1, 13))
    z, y = worst(data, h)
    return dict(lag=h, expected=best, least_z=z, cosine=y, tail=float(norm.sf(z)))


def score(controls, cases, bands, freq):
    # Time along rows, eight channels for each signed and aligned preparation.
    def stack(rows):
        return np.hstack([x @ np.hstack(bands) for x in rows]) / sqrt(3)

    predicted = stack([controls[j] * s for j, s, _ in cases])
    data = stack([x for _, _, x in cases])
    linear = np.hstack(
        [
            np.hstack(
                [
                    np.outer(modes.series(w), s * controls[j, 0] @ b)
                    for w, b in zip(freq, bands, strict=True)
                ]
            )
            for j, s, _ in cases
        ]
    ) / sqrt(3)
    # An arbitrary temporal profile per band, estimated only on paired records.
    measured = []
    for b in bands:
        y = controls @ b
        a = y[:, 0]
        profile = np.einsum("ktj,kj->t", y, a) / np.sum(a * a)
        measured.append(profile)
    two = np.hstack(
        [
            np.hstack(
                [
                    np.outer(p, s * controls[j, 0] @ b)
                    for p, b in zip(measured, bands, strict=True)
                ]
            )
            for j, s, _ in cases
        ]
    ) / sqrt(3)
    u, s, v = np.linalg.svd(predicted, full_matrices=False)
    alt = dict(
        zero=np.zeros_like(data),
        rank_one=np.outer(u[:, 0] * s[0], v[0]),
        rank_two=(u[:, :2] * s[:2]) @ v[:2],
        linear=linear,
        split=two,
    )
    out = rank_test(predicted, data)
    out["oscillator"] = oscillator(predicted, data)
    out.update(
        n=len(cases),
        profiles=np.array(measured).tolist(),
        log_vs={
            k: float((np.sum((data - m) ** 2) - np.sum((data - predicted) ** 2)) / 2)
            for k, m in alt.items()
        },
    )
    return out


def report():
    provenance, _, delta, h, trial = support.histories()
    _, _, lap = chart.fit(delta[:, 0], delta[:, 1])
    val, vec = np.linalg.eigh(lap)
    control = {}
    routes = []
    c = None
    for (name, n, k, s), (key, (i, t, hand)) in zip(
        runs.cases(), runs.load(), strict=True
    ):
        if name != key or len(hand) <= 25:
            raise ValueError("delivery")
        if c is None:
            c = balance.loops(i, balance.design(i)[0])
            np.testing.assert_allclose(c.T @ c, lap, atol=1e-10, rtol=0)
        f = front._gains(front.field.layout(i), front._words(i), t["lab"])
        np.testing.assert_array_equal(
            f[0], s * read.path(runs.PATHS[k], runs.base.PAIRS)
        )
        if f[1:25].any():
            raise ValueError("further transfer")
        if n == 0:
            control[k, s] = t["close"][:25]
        elif n >= 97:
            routes.append((k, s, t["close"][:25]))
    paths = np.array([(control[k, 1] - control[k, -1]) / 2 for k in range(7)])
    bands = [c @ vec[:, a:b] / np.sqrt(val[a:b]) for a, b in ((4, 9), (9, 12))]
    freq = 2 * np.arcsin(np.sqrt(val[[4, 9]] / 30))
    basis = np.hstack(bands)
    np.testing.assert_allclose(basis.T @ basis, np.eye(8), atol=1e-11, rtol=0)
    return dict(
        bearing=provenance,
        paths=packet.digest(runs.BOOK),
        linear_frequency=freq.tolist(),
        single=score(h, trial, bands, freq),
        multiple=score(paths, routes, bands, freq),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
