"""Infer prices and payments from two counts. Forecast without any spending records."""

from dataclasses import dataclass

import numpy as np
from scipy.stats import beta

TAIL = 0.01 / 20000
P = np.exp((np.sqrt(5) - 3) / 32)


def bands(k, n):
    k = np.asarray(k)
    if n <= 0 or np.any((k < 0) | (k > n)):
        raise ValueError("Check counts")
    return np.array(
        [
            np.where(k == 0, 0, beta.ppf(TAIL, k, n - k + 1)),
            np.where(k == n, 1, beta.isf(TAIL, k + 1, n - k)),
        ]
    )


def resolve(bounds):
    low = np.ceil(bounds[0]).astype(int)
    high = np.floor(bounds[1]).astype(int)
    if np.any(low != high):
        raise ValueError("Ambiguous or incompatible counts")
    return low


@dataclass
class Reading:
    p: np.ndarray
    w: np.ndarray

    def decode(self):
        price = resolve(np.maximum(0, -64 * np.log(self.p[::-1] / P)))
        payments = resolve(np.minimum(self.w, 32))
        if (self.p[0] > P).any() or (self.w[0] > 32).any() or np.ptp(payments):
            raise ValueError("No common valid payment")
        return P * np.exp(-price / 64), int(payments[0])


def read(forward, odd, shots):
    """Both counts use all releases as denominator. No conditioning on arrival."""
    if np.any(np.asarray(forward) + np.asarray(odd) > shots):
        raise ValueError("Incompatible counts")
    c = np.sqrt(bands(forward, shots))
    if (c[0] <= 0).any():
        raise ValueError("Unresolved forward arm")
    b = bands(odd, shots) / c[::-1]
    if (b[1] >= 1).any():
        raise ValueError("Unresolved odd arm")
    theta = 2 * np.arcsin(np.sqrt(b))
    p = np.sqrt(1.5 * c / np.sinc(theta / np.pi))
    return Reading(p, 64 * theta / p[::-1])


def counts(early, pairs, graph, shots):
    """Read the three addressed reports per illuminated home."""
    if early.shape != (20, len(pairs), 5) or (early.sum(axis=(0, 2)) != shots).any():
        raise ValueError("Incomplete publication")
    forward = np.full(20, -1)
    odd = np.full(20, -1)
    for j, (sender, a, b) in enumerate(pairs):
        for h in (a, b):
            forward[h] = sum(
                early[i, j, graph[i].index(h)] for i in graph[h] if i != sender
            )
            odd[h] = early[h, j, 4]
    return forward, odd


def forecast(p, w, graph, stops, receiver=13):
    """Scalar recurrence for the launch at 1 on contacts to 0 and 2."""
    t = p * w / 64
    h = p**2 * np.sinc(t / np.pi)
    b = np.sin(t / 2) ** 2
    v = np.sqrt(np.column_stack([h / 3] * 3 + [1 - h - b, b]))
    rows = np.asarray(graph)
    D = np.diag(np.cos(t) - h)
    D[np.arange(20)[:, None], rows] = v[:, 0, None] * v[rows, 0]
    prev = np.zeros(20)
    current = np.zeros(20)
    current[[0, 2]] = np.array([-1, 1]) * v[[0, 2], 0] / np.sqrt(2)
    if receiver in (0, 1, 2):
        raise ValueError("Choose a remote receiver")
    near = rows[receiver]
    slots = np.zeros((2, 5))
    result = []
    for n in range(2, max(stops) + 1):
        arrival = np.r_[
            current[near] * v[near, 0], current[receiver] * v[receiver, 3:] * [1, -1]
        ]
        local = slots[n % 2]
        local += 2 * (arrival - prev[receiver] * v[receiver])
        if n in stops:
            result.append(local @ local)
        prev, current = current, 2 * D @ current - prev
    return np.array(result)


def predict(early, pairs, graph, shots, stops):
    reading = read(*counts(early, pairs, graph, shots), shots)
    p, w = reading.decode()
    return (
        reading,
        p,
        w,
        np.array(
            [
                forecast(p, w, graph, stops),
                forecast(p, 0, graph, stops),
                forecast(np.full(20, p.mean()), w, graph, stops),
            ]
        ),
    )
