"""Check the Collider output with the OPH joint generator, including the unread records."""

from hashlib import sha256

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from ....base.electric import CHARGE_THIRDS
from ....base.release import Sector


def compare(x, expected):
    np.testing.assert_allclose(x, expected, rtol=0, atol=6e-11)


class Release:
    def __init__(self, case, word, fields):
        s = Sector(case["edges"], dict(enumerate(word)), fields)
        self.steps = [csr_matrix(expm(-1j * s._generator(active))) for active in s.layers]
        self.start = s.launch()[:, None]
        negative = np.take(CHARGE_THIRDS, s.words) < 0
        if not (negative.sum(axis=1) == 1).all():
            raise ValueError("This apparatus requires exactly one negative")
        self.at = negative.argmax(axis=1)
        self.here = negative.astype(float)
        self.size = len(word)
        self.bound = max(map(abs, (e for row in s.fluxes for e in row)))

    def advance(self, v, j):
        return self.steps[j % len(self.steps)] @ v

    def rates(self, v):
        return self.here.T @ (abs(v) ** 2)

    def series(self, interrupt=None):
        v = self.start
        rates = [self.rates(v)[:, 0]]
        for j in range(24):
            v = self.advance(v, j)
            if j + 1 == interrupt:
                v = self.here * v
            rates.append(self.rates(v).sum(axis=1))
        return np.array(rates)

    def first_passage(self, targets):
        """One specimen. Only ask successive binary questions at the specified cuts."""
        v = self.start
        for j in range(max(targets)):
            v = self.advance(v, j)
            if j + 1 in targets:
                v[self.at != targets[j + 1]] = 0
        return float(np.linalg.norm(v) ** 2)

    def check_histories(self, entry):
        histories = entry["histories"]
        seed = entry["shots"][0]
        if len(histories) != 64 or any(len(h) != 145 for h in histories):
            raise ValueError("Incomplete panel")
        v = np.tile(self.start, (1, len(histories)))
        if any(int(h[0]) != self.at[0] for h in histories):
            raise ValueError("Wrong launch record")
        for j in range(144):
            v = self.advance(v, j)
            p = self.rates(v)
            prefix = f"oph-v5-route/{seed}/"
            u = np.array([
                (int(sha256(f"{prefix}{i}/{j}".encode()).hexdigest()[:13], 16) + 0.5) / 2**52
                for i in range(len(histories))
            ])
            cdf = p.cumsum(axis=0)
            if abs(cdf - u).min() < 1e-10:
                raise ValueError("Draw needs a more precise comparison")
            chosen = (cdf <= u).sum(axis=0)
            np.testing.assert_array_equal(chosen, [int(h[j + 1]) for h in histories])
            v *= self.here[:, chosen] / np.sqrt(p[chosen, np.arange(len(chosen))])

    def check_pulses(self, entry, views, probes):
        v = self.start
        for j in range(24):
            v = self.advance(v, j)

        def finish(arms):
            for j in range(3):
                arms = self.advance(arms, j)
            return arms

        def pair(profiles):
            return np.stack([
                self.rates(finish(v * np.exp(sign * 1j * profiles[self.at]))).T
                for sign in (-1, 1)
            ], axis=1)

        pulses = entry["impulses"]
        local = np.array(pulses["local"])
        compare(local, pair(np.eye(self.size) * (np.pi / 2)))
        compare(pulses["marked"], np.tile(
            self.rates(finish(v * self.here)).sum(axis=1), (self.size, 2, 1)
        ))
        dv = finish(1j * v * self.here)
        compare((local[:, 1] - local[:, 0]).T / 2,
                self.here.T @ (2 * (dv * finish(v).conj()).real))
        for frame, rows in zip((views[0], views[7]), pulses["gradients"], strict=True):
            pts = np.array(frame[:self.size])
            profiles = (pts - pts[self.at[0]]) @ np.array(probes).T / 256
            compare(rows, pair(profiles))

    def check(self, entry, receipt):
        p = self.series()
        compare(p, entry["rates"])
        mark = int(np.flatnonzero(p.max(axis=1) < 1 - 1e-10)[0])
        if mark != entry["mark"]:
            raise ValueError("Expected the first uncertain negative-position answer")
        compare(self.series(mark), entry["interrupted"])
        self.check_histories(entry)
        self.check_pulses(entry, receipt["views"], receipt["probes"])
