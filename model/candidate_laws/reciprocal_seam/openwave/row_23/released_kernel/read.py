"""Forecast joint prices and compare delayed, shifted and erased readings."""

import json
from pathlib import Path
import numpy as np
from ..released_onset import prediction as cal

HERE = Path(__file__).parent
T = 64
CYCLES = (0, 1, 2, 4, 8, 16, 32)
HOMES = (1, 10, 25)
U = np.array([1, 1j, -1, -1j])


def shifts(E, theta, i, c, k):
    step = np.cumsum(E[:, :, i], axis=0) * (2 * theta / 3)
    a = np.arange(T) * (2 * c) // T % 2
    if k:
        a = 1 - a
    return np.diff(a, prepend=0) @ step[::-1]


def predict(F, L, r, s, shift):
    a, b = F[r, r] + shift[r], F[s, s] + shift[s]
    h = F[r, s]
    x, y, t = L[r, r], L[s, s], 2 * L[r, s]
    u, v = U[:, None], U[None, :]
    z1 = np.cos(h) * np.exp(-x - 1j * (a + h))
    z2 = np.cos(h) * np.exp(-y - 1j * (b + h))
    same = np.exp(-x - y - t - 1j * (a + b + 2 * h))
    opposite = np.exp(-x - y + t - 1j * (a - b))
    cross = 0.5 * (u * v * same + u * v.conj() * opposite)
    return (1 + (u * z1 + v * z2 + cross).real) / 4


def reconstruct(b):
    p = b.mean(axis=1) * 2
    q = b.mean(axis=0) * 2
    out = np.zeros((4, 4, 3, 3))
    out[:, :, 0, 0] = b
    out[:, :, 0, 1:] = (p[:, None] - b)[:, :, None] / 2
    out[:, :, 1:, 0] = (q[None, :] - b)[:, :, None] / 2
    out[:, :, 1:, 1:] = (1 - p[:, None] - q[None, :] + b)[:, :, None, None] / 4
    return out


def decode(b):
    # First receiver as B, second as M. One inclusive and four marked-terminal views.
    hit = 2 * b.mean(axis=0)
    z = (2 * b[0] - hit) - 1j * (2 * b[1] - hit)
    assert min(hit) > 0
    return np.r_[2 * z.mean(), z / hit], hit


def compare(data):
    assert data["manifest_sha256"] == cal.MANIFEST
    assert data["plan_sha256"] == cal.digest(HERE / "DESIGN.md")
    assert data["pairs"] == [[1, 3], [10, 11], [25, 66]] and data["ticks"] == T
    scale = data["unit"]
    E = np.array(data["impulses"]) / scale
    theta, phi, G, M = cal.calibrate()
    F = T * G + np.einsum("j,jab->ab", np.sin(T * phi), M)
    L = np.einsum("j,jab->ab", 1 - np.cos(T * phi), M)
    measured = {}
    errors = []
    plants = []
    hits = []
    for i, c, k, raw, mark0, mark1 in data["bank"]:
        r, s = [j for j in range(3) if j != i]
        Y = shifts(E, theta, i, c, k)
        pred = predict(F, L, r, s, Y)
        P = np.array(raw).reshape(4, 4, 3, 3) / scale
        assert (i, c, k) not in measured
        measured[i, c, k] = (P[:, :, 0, 0], Y)
        errors.append(float(np.max(abs(P - reconstruct(pred)))))
        plants.append(float(np.max(abs(P[:, :, 0, 0] - predict(F, L, r, s, 1.05 * Y)))))
        for mark, j in ((mark0, 0), (mark1, 1)):
            errors.append(
                float(
                    np.max(
                        abs(
                            np.array(mark).reshape(4, 4) / scale
                            - pred.mean(axis=j, keepdims=True)
                        )
                    )
                )
            )
    assert len(measured) == 42
    residual = []
    slopes = []
    results = []
    for i in range(3):
        r, s = [j for j in range(3) if j != i]
        base = measured[i, 0, 0][0]
        f = np.fft.fft2(base)
        modes = np.array([0, 1, 0, -1])
        f[2, :] = 0
        f[:, 2] = 0
        for c in CYCLES:
            v, w = [], []
            for k in (0, 1):
                b, Y = measured[i, c, k]
                expected = np.fft.ifft2(
                    f * np.exp(-1j * (Y[r] * modes[:, None] + Y[s] * modes[None, :]))
                )
                residual.append(float(np.max(abs(expected - b))))
                v.append(b)
                w.append(Y)
            for B, H in ((r, v), (s, [a.T for a in v])):
                (z0, h0), (z1, h1) = map(decode, H)
                hits.extend([*h0, *h1])
                bare = w[1][B] - w[0][B]
                measured_phase = -np.angle(z1 / z0)
                if abs(bare) > 1e-6:
                    slopes.append(float(measured_phase[0] / bare))
                results.append(
                    [
                        HOMES[i],
                        HOMES[B],
                        c,
                        *np.round([bare, *measured_phase], 10).tolist(),
                    ]
                )
    assert max(errors) < 2e-6 and max(residual) < 2e-6 and max(plants) > 0.01
    assert len(slopes) == 42 and max(abs(t - 1) for t in slopes) < 1e-7
    return dict(
        max_forecast=max(errors),
        max_rotated=max(residual),
        largest_plant=max(plants),
        inclusive_gain=[min(slopes), max(slopes)],
        blank_range=[min(hits), max(hits)],
        arms=results,
    )


def energy(data, work):
    assert work["manifest_sha256"] == data["manifest_sha256"]
    assert work["source"] == cal.digest(HERE / "records.json")
    E = np.array(data["impulses"] + [work["last_impulse"]]) / data["unit"]
    bare = np.stack([E[1:], (E[1:] + E[:-1]) / 2], axis=-1)
    readings = {}
    for i, c, k, m, n, j, f, g in work["prices"]:
        x, y = [r for r in range(3) if r != i]
        assert j in (x, y) and k in (0, 1) and m in (0, 1) and n in (0, 1)
        assert (i, c, k, m, n, j) not in readings
        b = m if j == x else n
        readings[i, c, k, m, n, j] = (1 - 2 * b) * np.array([f, g]) / data["unit"]
    assert len(readings) == 336
    rows = []
    err = []
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            for c in CYCLES:
                a = np.arange(T) * (2 * c) // T % 2
                q = np.diff(1 - 2 * a, prepend=0)
                predicted = q @ bare[::-1, j, i] / 3
                observed = np.array(
                    [
                        readings[i, c, 1, m, n, j] - readings[i, c, 0, m, n, j]
                        for m in (0, 1)
                        for n in (0, 1)
                    ]
                )
                err.append(float(np.max(abs(observed - predicted))))
                rows.append(
                    [
                        HOMES[i],
                        HOMES[j],
                        c,
                        *np.round(observed.mean(axis=0), 10).tolist(),
                    ]
                )
    assert max(err) < 2e-10
    return dict(max_price_error=max(err), prices=rows)


def run():
    data = json.loads((HERE / "records.json").read_bytes())
    work = json.loads((HERE / "work.json").read_bytes())

    def clean(a):
        if isinstance(a, dict):
            return {k: clean(v) for k, v in a.items()}
        if isinstance(a, float):
            return round(float(a), 13)
        return a

    return clean(compare(data) | energy(data, work))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run(), indent=2))
