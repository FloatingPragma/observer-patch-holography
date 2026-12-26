"""An echo answered after a local comparison, with a choice of relay clock origin."""

from random import Random

from ...janus import law as janus, network
from ...janus_exchange.law import settle_pages
from .. import odds
from . import law, waiting


class Local:
    def __init__(self):
        self.hands = law.direction(1), law.direction(1)
        self.reverse = False
        self.early = False
        self.mode = "ready"

    def move(self):
        self.hands = tuple(waiting.advance(v, hand, self.reverse)
                           for hand, v in enumerate(self.hands))
        self.reverse = not self.reverse

    def choose(self, sender, prior, incoming):
        """Return the outward mark and the two detector instructions."""
        if self.mode == "done":
            return False, "repeat"
        if self.mode == "ready":
            if sender:
                self.mode = "out"
                return True, "reference"
            if incoming is not None and incoming.q == 0:
                self.early = incoming.x > 0
                self.mode = "first"
            return False, "reference"
        tick = waiting.active(*prior)
        if tick and (sender or self.early):
            self.move()
        if sender:
            if incoming.q != 0:
                return False, "reference"
        elif self.mode == "first" and tick:
            self.mode = "second"
            return False, "reference"
        self.mode = "done"
        return not sender, "challenge"


def settle(level, seed, order=0):
    peer = odds.partners(level)
    near = network.levels()[level][0].across.tolist()
    matched = [row.index(peer[h]) for h, row in enumerate(near)]
    clocks = [Local() for _ in near]

    def write(h, r, old, heard, neighbours):
        j, i = peer[h], matched[h]
        side = ((i+1) % 3, (i+2) % 3)
        prior = tuple(old[k] for k in side) if old else None
        incoming = heard[j][matched[j]] if old else None
        mark, action = clocks[h].choose(h < j, prior, incoming)

        def ordinary(k, p, q):
            rng = source(k)
            pole, _ = janus.exact_pole(q, iter(lambda: rng.getrandbits(64), None))
            return janus.service(level, h, neighbours[k], p, q, pole)

        def source(k):
            return Random(f"Janus dwell/{level}/{seed}/{h}/{r}/{k}")

        out = [None]*3
        tag = 0 if mark else 3
        out[i] = ordinary(i, tag, tag)
        for hand, k in enumerate(side):
            if action == "challenge":
                out[k] = waiting.challenge(level, h, neighbours[k], clocks[h].hands[hand],
                                           source(k))
            elif action == "repeat":
                q = old[k].q
                out[k] = ordinary(k, network.pole(q, old[k].w), q)
            else:
                out[k] = ordinary(k, 0, 1)
        return tuple(out)

    def relay(chart, j, h, word):
        return tuple(janus.relay(chart, j, h, page) for page in word)

    return settle_pages(level, order, write, relay)
