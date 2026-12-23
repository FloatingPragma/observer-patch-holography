"""An addressed measurement followed by a fresh certified ring in the chosen frame."""

from functools import lru_cache

from ..return_vote.frames import turns
from .binary import Binary

ARMS = ("public", "witness")
SEEDS = range(23128001, 23128513)


@lru_cache(maxsize=144)
def alignment(source, target):
    return min(g for g in turns if g[source] == target)


class Chamber:
    def __init__(self, detector):
        self.detector = detector
        self.pending = {}

    def release(self, corner, forward, questions, signs):
        target = self.detector.target(corner)
        if corner not in self.pending:
            self.detector.release(corner, forward, questions, signs)
            self.pending[corner] = (questions[target], signs[target])
            return False
        axis, polarity = self.pending.pop(corner)
        g = alignment(questions[target], axis)
        reverse = signs[target] * polarity
        for key in forward:
            questions[key] = g[questions[key]]
            signs[key] *= reverse
        return True
