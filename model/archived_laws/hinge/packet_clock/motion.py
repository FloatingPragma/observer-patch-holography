"""What reaches three receivers in a single settled Hinge release?"""

from fractions import Fraction as Q
import json

import numpy as np

from ..screen import Screen
from ..three_regions import rotation
from .field import align, unfold
from .field_replay import run

CENTRE = 4095
LINKS = ((4089, 4094), (4090, 4093))
STATIONS = (3895, 3855, 4995)
TIMES = (8, 16, 24, 32)
SCALE = 10000


class Bench:
    def __init__(self):
        s = self.s = Screen(5)
        rot, self.perm = rotation(s)
        self.chart = unfold(s, CENTRE, TIMES[-1] + 6)
        self.ids = list(map(int, self.chart))
        self.ix = {h: i for i, h in enumerate(self.ids)}
        self.sources = [int(h) for h, row in self.chart.items() if row[-1] <= 2]
        self.coords = {row[:3]: self.ix[h] for h, row in self.chart.items()}
        assert len(self.sources) == 10 and not set(self.ids).intersection(rot[self.ids])
        assert all(
            self.chart[h][:3] == (a, -2 * a, 0)
            for h, a in zip(STATIONS, (2, 4, 6), strict=True)
        )
        self.here = np.array(
            [[3 * h + (c - self.chart[h][3]) % 3 for c in range(3)] for h in self.ids]
        )
        self.there = self.perm.ravel()[self.here]
        # Include every detector that can touch the signal, even at its rim.
        self.centres = [h for h in self.ids if self.chart[h][-1] <= TIMES[-1] + 4]
        self.balls = np.array([self.ball(h) for h in self.centres])

    def ball(self, h):
        neighbours = set(self.s.across[h])
        disk = {h} | neighbours | set(self.s.across[list(neighbours)].ravel())
        return sorted(self.ix[v] for v in disk)

    def read(self, seed, arm, rule="hinge"):
        # The opening choice is supplied to the controller alone.
        book, sha = run(
            self.s,
            seed,
            rule,
            TIMES[-1],
            self.perm,
            blank=arm is None,
            edge=LINKS[arm] if arm is not None else None,
        )
        frame, conflicts = align(self.s, self.chart, -np.sign(book[0]))
        if rule == "hinge":
            assert not conflicts
        words = book.reshape(len(book), -1)
        signal = words[:, self.here] - words[:, self.there]
        for t, x in enumerate(signal, 1):
            assert (x * x).sum() == (0 if arm is None else 6 * 9**t)
        # Signs in the fixed comparison frame, with lanes in chart order.
        return (
            sha,
            signal
            * np.array([frame[h] for h in self.ids], dtype=object)[None, :, None],
            frame,
        )

    def transfers(self, samples, frame):
        """Infer ten unit columns from the two responses in the calibration book."""
        out = np.zeros((*samples.shape, len(self.sources)), dtype=object)
        for col, h in enumerate(self.sources):
            x, y, side = self.chart[h][:3]
            base = LINKS[0][side]
            i, j, group = self.chart[base][:3]
            assert group == side
            u, v = x - i, y - j
            for z, (a, b, c, _, _) in self.chart.items():
                if c != side:  # All four samples are even.
                    continue
                dest = self.coords.get((a + u, b + v, c))
                if dest is not None:
                    factor = frame[base] * (-1) ** ((u * (b - j)) % 2)
                    out[:, dest, :, col] = factor * samples[:, self.ix[z]]
        for t, block in zip(TIMES, out, strict=True):
            mat = block.reshape(-1, len(self.sources))
            assert np.array_equal(
                mat.T @ mat, 3 * 9**t * np.eye(len(self.sources), dtype=object)
            )
        return out

    def check(self, columns, samples, frame, link):
        weights = [frame[h] if h in link else 0 for h in self.sources]
        return np.array_equal(columns @ np.array(weights, dtype=object), samples)

    def profiles(self, signal):
        # Remove growth by one common denominator, then discard the total gain.
        scale = np.array([9**j for j in reversed(range(len(signal)))], dtype=object)[
            :, None
        ]
        return [signal[:, self.ix[h]] ** 2 * scale for h in STATIONS]


def distance(x, y):
    a, b = x.sum(), y.sum()
    if not a or not b:
        return None
    return Q(abs(x * b - y * a).sum(), 2 * a * b)


def classify(record, template):
    if not record.any():
        return "blank"
    matches = [
        i
        for i, y in enumerate((template, template[:, [1, 0, 2]]))
        if distance(record, y) == 0
    ]
    if not matches:
        return "other"
    return "tie" if len(matches) == 2 else str(matches[0])


def assess(x):
    y = x[:, [1, 0, 2]]
    assert distance(x.sum(axis=1), y.sum(axis=1)) == 0
    separation = distance(x, y)
    first = np.flatnonzero(x[:, 0] != x[:, 1])
    return dict(
        first=int(first[0]) + 1 if len(first) else None,
        separation=str(separation),
        window_share=str(Q(x.sum(), 6 * 9 ** TIMES[-1] * TIMES[-1])),
    )


def positive(matrix):
    """Strict positive definiteness by fraction-free elimination."""
    prev = 1
    while len(matrix):
        v = matrix[0, 0]
        if v <= 0:
            return False
        matrix = (v * matrix[1:, 1:] - matrix[1:, :1] * matrix[:1, 1:]) // prev
        prev = v
    return True


def bracket(block, balls, norm):
    """Return floor(10000 * largest retainable fraction) and one witness centre."""
    # The trace upper bound avoids most determinant tests.
    trace = (block * block).sum(axis=(1, 2))[balls].sum(axis=1)
    eye = np.eye(block.shape[-1], dtype=object)
    best, witness = -1, None
    for i in np.argsort(trace, kind="stable")[::-1]:
        upper = int(trace[i] * SCALE // norm)
        if upper <= best:
            break
        mat = block[balls[i]].reshape(-1, len(eye))
        gram = SCALE * (mat.T @ mat)

        def smaller(k):
            return positive(k * norm * eye - gram)

        if smaller(best + 1):
            continue
        lo, hi = best + 1, min(upper, SCALE) + 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if smaller(mid):
                hi = mid
            else:
                lo = mid
        best, witness = lo, int(i)
    return best, witness


def coverage(b, columns, samples):
    result = {}
    for t, block, x in zip(TIMES, columns, samples, strict=True):
        norm = 3 * 9**t
        best, index = bracket(block, b.balls, norm)
        fraction = Q(max((x * x).sum(axis=-1)[b.balls].sum(axis=1)), 2 * norm)
        assert SCALE * fraction < best + 1
        result[str(t)] = dict(
            best_floor=best, centre=b.centres[index], actual=str(fraction)
        )
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    b = Bench()
    seed = 14130170
    sha, signal, frame = b.read(seed, 0)
    templates = b.profiles(signal)
    rows = np.array(TIMES) - 1
    samples = signal[rows]
    columns = b.transfers(samples, frame)
    assert b.check(columns, samples, frame, LINKS[0])
    results = dict(
        calibration=sha,
        stations={str(h): assess(x) for h, x in zip(STATIONS, templates, strict=True)},
        coverage=coverage(b, columns, samples),
        runs={},
    )
    for trial, rule, arms in (
        (seed + 1, "hinge", (0, 1, None)),
        (seed + 2, "hinge", (0, 1)),
        (seed + 1, "flat", (0, 1)),
    ):
        for arm in arms:
            sha, signal, frame = b.read(trial, arm, rule)
            profiles = b.profiles(signal)
            decisions = [
                classify(x, y) for x, y in zip(profiles, templates, strict=True)
            ]
            recovery = []
            if arm is not None:
                for i in range(len(decisions)):
                    broken = decisions.copy()
                    broken[i] = str(1 - arm)
                    recovery.append(broken.count(str(arm)) >= 2)
            result = dict(sha256=sha, readings=decisions, recoveries=sum(recovery))
            if arm is not None and rule == "hinge":
                result["prediction"] = b.check(columns, signal[rows], frame, LINKS[arm])
                count = (signal[rows] ** 2).sum(axis=-1)[:, b.balls].sum(axis=-1)
                result["same_maximum"] = all(
                    Q(max(r), 6 * 9**t) == Q(results["coverage"][str(t)]["actual"])
                    for t, r in zip(TIMES, count, strict=True)
                )
            results["runs"][f"{trial}-{rule}-{arm}"] = result
    return results


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
