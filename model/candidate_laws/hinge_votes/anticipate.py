"""What can be read one version early from the already delivered first words?"""

import numpy as np

from ..hinge import law
from ..hinge_corners.kernel import contacts
from .journal import UNIT, tag
from .native_hand import table


def reference(s):
    """Any one legal signing of the supplied chart, independent of the experiment."""
    h, k = s.sides()
    neutral = law.place(s, h, k, np.ones(len(h), dtype=np.int8))
    return law.settle(s, neutral)[0].tolist()


class Reader:
    def __init__(self, s, base, home):
        self.home = home
        self.s = s
        self.base = base
        self.gauge = {home: 1}
        self.origins = {}
        self.votes = {}
        self.charge = 0

    def append(self, arrivals):
        """Learn all three corners of every sender, even on a single side."""
        s = self.s
        for _, h, words in arrivals:
            if h in self.origins:
                raise ValueError("Repeated arrival")
            self.origins[h] = words
            if h != self.home:
                self.charge += tag(words)
            for k, peer in enumerate(s.across[h]):
                b = s.back[h, k]
                sign = 1 if words[k] > 0 else -1
                value = -sign * self.base[h][k] * self.gauge[h]
                if self.gauge.setdefault(peer, value) != value:
                    raise ValueError("Incompatible settled signs")
                for i in range(3):
                    vertex = s.homes[peer, (k + b + 1 - i) % 3]
                    q = words[i * 3 + k] * sign
                    if q not in (2, 3) or self.votes.setdefault(vertex, q) != q:
                        raise ValueError("Incompatible first magnitudes")

    def predict(self):
        """All new origins and their individual answers, with unresolved ones marked."""
        s = self.s
        predictions = {}
        for h in self.gauge.keys() - self.origins.keys():
            if any(j not in self.gauge for j in s.across[h]):
                predictions[int(h)] = None
                continue

            def entry(i, k):
                peer, b = s.across[h, k], s.back[h, k]
                sign = -self.base[h][k] * self.gauge[h] * self.gauge[peer]
                return sign * self.votes[s.homes[peer, (b + k + 1 - i) % 3]]

            predictions[int(h)] = tuple(entry(i, k) for i in range(3) for k in range(3))
        return predictions

    def next_hand(self, dial, predictions):
        if not predictions or None in predictions.values():
            raise ValueError("Needs a complete nonempty prediction")
        positions = table(self.s.n_homes)
        (phase,) = (n for n, pair in positions.items() if pair == dial)
        return positions[phase + 1 + sum(map(tag, predictions.values()))]


def last_wave(s, first, versions):
    """Rebuild from the predicted first reports. No supplied launching or retained data."""
    x = np.empty((s.n_homes, 3, 5), dtype=object)
    x[:, :, :3] = (
        np.asarray([first[h] for h in range(s.n_homes)], dtype=object).reshape(-1, 3, 3)
        * UNIT
    )
    q = abs(x[:, range(3), range(3)])
    x[:, :, 3], x[:, :, 4] = -np.roll(q, -1, axis=1), np.roll(q, 1, axis=1)
    signs = -np.sign(x[:, 0, :3])
    dest = contacts(s, False)
    base = 5 * (q * q).sum(axis=1, keepdims=True)
    for _ in range(versions):
        p = (x * x).sum(axis=(1, 2))[:, None]
        # Independent integer replay of the vector reflection.
        dot = base * x[:, :, :3].sum(axis=2) + p * x[:, :, 3:].sum(axis=2)
        den = 3 * base**2 + 2 * p**2
        y = -x
        for k in range(5):
            coefficient = base if k < 3 else p
            y[:, :, k] += (4 * coefficient * dot + den) // (2 * den)
        y[:, :, :3] *= signs[:, None, :]
        y[:, :, 4] *= -1
        x[dest] = y
    return [tuple(row[:, :3].flat) for row in x]


def opposite(s, op, h):
    """Flip a home star. All incident corners see two changes."""
    other = op.copy()
    other[h] *= -1
    other[s.across[h], s.back[h]] *= -1
    return other
