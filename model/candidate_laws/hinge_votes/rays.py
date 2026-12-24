"""One receiver. Learn the undisturbed triples from two groups, then time a change."""

from dataclasses import dataclass
import numpy as np
from . import contact, single, trial


def templates(first, second, n=16):
    """The supplied steady family fixes every word on a clock lane."""
    _, _, u, phases = single.calibration(first, second, n)
    v = np.roll(u, 1) - np.roll(u, -1)
    return np.stack([(7 * l + A * u + B * v) / 3 for l, A, B in phases])


def meter(initial):
    return np.stack([templates(*initial[:, :, k]) for k in range(3)], axis=2)


def options(book, group, eps=single.EPS):
    """Each unchanged lane gives positions compatible with all three readings."""
    return [
        frozenset((np.flatnonzero(match) + 1).tolist())
        for match in np.all(abs(book - group) <= eps, axis=1).T
    ]


def detector(words, error, bits):
    ratio = 1 << (bits - 16)
    left = trial.quantize((words - error) * ratio) / ratio
    right = trial.quantize((words + error) * ratio) / ratio
    if np.any(left != right):
        raise ValueError("Unresolved rounding bin")
    return left


@dataclass
class Alarm:
    position: int
    changed: list
    reported: np.ndarray
    clock: np.ndarray

    def predict(self, lane, peer):
        """Use only the two calibration reports and the reading at the alarm."""
        inputs = self.clock[: self.position].copy()
        inputs[-1, :, self.changed] = self.reported[:, self.changed].T
        return list(contact.send(inputs, lane, peer))[-1]


def listen(words, error, bits):
    eps = single.EPS / (1 << (bits - 16))
    clock = meter(trial.grid(words[:2], error))
    for group in words[2:]:
        data = detector(group, error, bits)
        hits = options(clock, data, eps)
        if frozenset.intersection(*hits):
            continue
        union = sorted(frozenset.union(*hits))
        if len(union) != 1:
            raise ValueError(("Lost clock", hits))
        [position] = union
        return Alarm(
            position, [i for i, choices in enumerate(hits) if not choices], data, clock
        )
    return None
