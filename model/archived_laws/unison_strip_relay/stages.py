"""Keep every early transmission within one neighbour step."""

from collections import Counter
from .machine import (
    MARK,
    SENT,
    LAST,
    RISING,
    FLASH,
    TO_SOURCE,
    SOURCE_BACK,
    MIRROR_BACK,
    SOURCE_OTHER,
    MIRROR_OTHER,
    WIDTH,
    need,
)
import numpy as np
from ..chime import sphere
from ..unison.candidate import appointments

DISPLAY = (
    *range(SENT, LAST + 1),
    RISING,
    *range(FLASH, TO_SOURCE),
    SOURCE_BACK,
    MIRROR_BACK,
    SOURCE_OTHER,
    MIRROR_OTHER,
)


def local_cost(info):
    visits, order, _, _, _ = appointments(info)
    layers = sphere._layers(order, visits)
    longest_ring = max(Counter(v for tri in info["faces"] for v in tri).values())
    ballot_plus_mesh = max(len(layers) + 2, longest_ring)
    reach = sphere._flood(info["neighbors"])["latest_seal_version"]
    return ballot_plus_mesh + reach


def compress(events):
    # Every instrument code that needs a display mark has its own slot.
    # Positives and negatives are counted separately for each direction.
    x = np.array(events)
    lab = x.sum(axis=0, dtype="<i4")
    marked = x[:, :, DISPLAY]
    if np.any(marked.sum(axis=0) > 1):
        raise ValueError("unlabelled readings")
    lab[:, DISPLAY] = (marked * x[:, :, MARK, None]).sum(axis=0)
    lab[:, MARK] = 0
    return lab


class Channel:
    def __init__(self, test, info):
        self.instrument = test
        self.width = local_cost(info)
        self.remaining = 128
        self.empty = np.zeros((len(info["faces"]), WIDTH), dtype="<i4")

    def visit(self):
        if self.remaining == 0:
            return self.empty.copy()
        steps = min(self.width, self.remaining)
        # 128 is a local capacity for the entire instrument, including
        # storage for any replies. No test handoff may be in flight here.
        self.remaining -= steps
        events = [self.instrument.visit() for _ in range(steps)]
        if not self.remaining and hasattr(self.instrument, "signals"):
            need(
                not self.instrument.signals and self.instrument.stage == "done",
                "capacity",
            )
        return compress(events)
