"""A packet pays for its own reflection through the local Rate question."""

import numpy as np

from ..duet_rate.execute import Rate
from ..duet_paid.release import layout

RINGS = ((0, 1, 2, 3, 4), (10, 11, 12, 13, 14), (5, 15, 6, 16, 7, 17, 8, 18, 9, 19))


class Cycle(Rate):
    occupied = False

    def debit(self, halves, home=5):
        if (
            self.occupied
            or home not in range(20)
            or halves not in range(33)
            or self.reserve2[home] < 6 + halves
        ):
            raise ValueError("Invalid launch")
        self.reserve2[home] -= halves
        self.occupied, self.flying = True, halves
        self.check()
        self.budget_check()

    def deposit(self, h):
        if not self.occupied or h not in range(20):
            raise ValueError("Invalid collection")
        self.reserve2[h] += self.flying
        self.occupied, self.flying = False, 0
        self.check()
        self.budget_check()

    def directions(self):
        if not self.occupied:
            raise ValueError("Missing packet")
        rows = []
        for i in range(20):
            prices, _ = self.readiness_prices(i, self.store_levels(i))
            credited = [(n + self.flying / 2, m) for n, m in prices]
            p, q = (
                self.readiness_amplitudes(levels)[0][4] for levels in (prices, credited)
            )
            theta = p * np.log(p / q)
            h = p**2 * np.sinc(theta / np.pi)
            b = np.sin(theta / 2) ** 2
            rows.append([h / 3] * 3 + [1 - h - b, b])
        v = np.sqrt(rows)
        if not np.allclose((v * v).sum(axis=1), 1, atol=1e-14, rtol=0):
            raise ValueError("Bad reflection")
        return v


def launch(v):
    """Split the even slot on a contact tree, then turn it into the local direction."""
    adj = layout()[0]
    tree = {5: []}
    order = [5]
    for i in order:
        for j in adj[i]:
            if j not in tree:
                tree[j] = []
                tree[i].append(j)
                order.append(j)
    size = {}
    for i in reversed(order):
        size[i] = 1 + sum(size[j] for j in tree[i])
    x = np.zeros((20, 5), complex)
    x[5, 3] = 1
    for i in order:
        left = size[i]
        for j in tree[i]:
            s = np.sqrt(size[j] / left)
            c = np.sqrt(1 - s * s)
            a, b = x[i, 3], x[j, 3]
            x[i, 3], x[j, 3] = c * a - s * b, s * a + c * b
            left -= size[j]
    u = np.eye(5)[3] - v
    x -= 2 * u * ((x * u).sum(axis=1) / (u * u).sum(axis=1))[:, None]
    return x


def twist(angle):
    adj = layout()[0]
    turns = np.zeros((20, 3))
    for ring in RINGS:
        for a, b in zip(ring, ring[1:] + ring[:1]):
            turns[a, adj[a].index(b)] = angle
            turns[b, adj[b].index(a)] = -angle
    return np.exp(1j * turns)


def step(x, v, phases):
    y = 2 * v * (v * x).sum(axis=1, keepdims=True) - x
    y[:, :3] = y[:, :3].ravel()[layout()[1]] * phases
    y[:, 4] *= -1
    return y


def detector(x, v):
    a = (x * v).sum(axis=1)
    prob = np.concatenate((abs(a) ** 2, (abs(x - v * a[:, None]) ** 2).sum(axis=1)))
    if not abs(prob.sum() - 1) < 2e-12:
        raise ValueError("Lost amplitude")
    return prob / prob.sum()


def flight(v, angle, stop):
    x = launch(v)
    phases = twist(angle)
    for _ in range(stop):
        x = step(x, v, phases)
    return detector(x, v)
