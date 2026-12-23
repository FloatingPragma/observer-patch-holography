"""Double Check. Every corner and every home keeps checking. A failed check is tried again.

A side between two homes holds one sign. It can be asked three ways: `agree`
(do the two homes agree across the side), `turn` (does the memory keep its
sign when the side is turned) and `both`.

  corner check   a vote is passed around the five or six homes of a corner.
                 It returns unchanged or reversed: the product of `agree` over
                 the sides that meet at the corner.
  home check     a home turns itself once and reads whether anything changed:
                 the product of `turn` over its three sides.
  try again      a corner whose vote returned reversed turns one of its sides.
                 A home that read a change compares across one of its sides.
                 The check is asked again at the next activation.

The memory is the list of kept answers (`records.Kept`). Corners and homes act
whenever they like. Nothing orders two events that share no home. Every home
writes each answer it takes part in into its own book, and homes that answer
together pool their books.
"""

import random

import numpy as np

from .records import Kept, question
from .screen import Screen


class Sphere:
    def __init__(self, screen, seed=0, memory=Kept, record=True, books=False):
        self.screen = screen if isinstance(screen, Screen) else Screen.icosahedral(screen)
        s = self.screen
        self.rng = random.Random(f"double-check/{seed}")
        self.memory = memory(s.n_sides, seed=f"answers/{seed}")
        self.record = record
        self.events = []                    # (kind, place, answer, fresh, homes, parents)
        self.last = [None] * s.n_homes      # latest event of each home
        self.ticks = [0] * s.n_homes        # each home's own count of its records
        self.count = 0                      # answers given so far (an index, not a clock)
        # With books=True every home keeps, for each corner, home and side, the
        # latest answer it has heard of. Homes that answer together pool them.
        self.slot = {"corner": 0, "home": s.n_corners, "side": s.n_corners + s.n_homes}
        self.know = np.full((s.n_homes, s.n_corners + s.n_homes + s.n_sides), -1) if books else None
        self.heard = [] if books else None  # answer of each numbered event
        self.corner_answer = [None] * s.n_corners
        self.home_answer = [None] * s.n_homes
        self.corner_q = [question(agree=s.corner_sides[a]) for a in s.corners]
        self.home_q = [question(turn=s.home_sides[h]) for h in range(s.n_homes)]
        self.actors = [("corner", a) for a in s.corners] + [("home", h) for h in range(s.n_homes)]

    # ----- one recorded answer ----------------------------------------------
    def _write(self, kind, place, q, homes, coin=None):
        answer, fresh = self.memory.ask(q, coin)
        index = self.count
        self.count += 1
        for h in homes:
            self.ticks[h] += 1
        if self.record:
            parents = tuple(sorted({self.last[h] for h in homes if self.last[h] is not None}))
            self.events.append((kind, place, answer, fresh, tuple(homes), parents))
            for h in homes:
                self.last[h] = len(self.events) - 1
        if self.know is not None:
            self.heard.append(answer)
            homes = list(homes)
            merged = self.know[homes].max(axis=0) if len(homes) > 1 else self.know[homes[0]]
            if isinstance(place, int):
                merged[self.slot.get(kind, self.slot["side"]) + place] = index
            self.know[homes] = merged
        return answer

    def corner(self, a):
        answer = self._write("corner", a, self.corner_q[a], self.screen.corner_homes[a])
        self.corner_answer[a] = answer
        return answer

    def home(self, h):
        answer = self._write("home", h, self.home_q[h], (h,))
        self.home_answer[h] = answer
        return answer

    def side(self, e, way, coin=None):
        return self._write(way, e, question(**{way: (e,)}), self.screen.side_homes[e], coin)

    def loop(self, kind, sides, homes):
        """A joint question of several homes, for the tests. The law never asks it."""
        way = "agree" if kind == "vote" else "turn"
        return self._write(kind, tuple(sides), question(**{way: tuple(sides)}), homes)

    # ----- the law -----------------------------------------------------------
    def act(self, actor):
        kind, place = actor
        s = self.screen
        if kind == "corner":
            if self.corner(place) < 0:
                self.side(self.rng.choice(s.corner_sides[place]), "turn")
        else:
            if self.home(place) < 0:
                self.side(self.rng.choice(s.home_sides[place]), "agree")

    def step(self):
        self.act(self.rng.choice(self.actors))

    def run(self, activations):
        for _ in range(activations):
            self.step()
        return self

    def sweep(self, count=1):
        return self.run(count * len(self.actors))

    def prepare_settled(self):
        """Preparation: every check is answered 'unchanged'. The law reaches the same memory by itself."""
        self.memory.prepare(self.corner_q + self.home_q)
        self.corner_answer = [1] * self.screen.n_corners
        self.home_answer = [1] * self.screen.n_homes
        return self

    # ----- readings ----------------------------------------------------------
    def book(self, h):
        """What home h holds: the latest answer it has heard for each corner and each home."""
        s = self.screen
        row = self.know[h]
        corners = [self.heard[i] if i >= 0 else None for i in row[: s.n_corners]]
        homes = [self.heard[i] if i >= 0 else None for i in row[s.n_corners: s.n_corners + s.n_homes]]
        return corners, homes

    def failed(self):
        """Corners and homes whose latest recorded check failed (what the books say)."""
        corners = [a for a, v in enumerate(self.corner_answer) if v == -1]
        homes = [h for h, v in enumerate(self.home_answer) if v == -1]
        return corners, homes

    def truth(self):
        """Settled check values in the memory. A calculation on the law, not a record."""
        m = self.memory
        return (
            [m.settled(q) for q in self.corner_q],
            [m.settled(q) for q in self.home_q],
        )

    def settle(self, limit=10**7):
        """Run until every check has been asked and none fails. Return the activations used."""
        used = 0
        while used < limit:
            self.sweep()
            used += len(self.actors)
            if None not in self.corner_answer and None not in self.home_answer:
                corners, homes = self.truth()
                if all(v == 1 for v in corners) and all(v == 1 for v in homes):
                    return used
        raise RuntimeError("not settled")
