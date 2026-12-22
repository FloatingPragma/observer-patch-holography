"""Prescribed visits on Level 0. No polarity control in the wild arm."""

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Trip:
    case: str
    earlier = False

    @property
    def origin(self):
        return int(self.case.startswith("back"))

    @property
    def vacancy(self):
        if self.case == "wild":
            return 11
        if self.case in ("pentagon", "rest"):
            return 6
        return 5 if self.origin else 4

    def open(self, loads, ballot, settings):
        loads[:] = 1
        settings[:] = 0
        loads[self.origin], loads[self.vacancy], settings[self.origin] = 2, 0, 1
        if self.case != "wild":
            top = [1, 9, 3, 7, 0, 5, 2, 8, 4, 6]
            ballot[top + [i for i in range(20) if i not in top]] = np.arange(19, -1, -1)

    def offers(self, t, ends, lo, hi):
        if self.case == "wild":
            return
        a = self.origin
        for k, (i, j) in enumerate(ends):
            win = None
            if self.vacancy in (i, j):
                win = i + j - self.vacancy
            elif self.case == "pentagon":
                if j == i + 1 and j <= 4:
                    win = j
                elif (i, j) == (0, 4):
                    win = 0
                elif i <= 4:
                    win = i
            elif self.case in ("rest", "omit"):
                if a in (i, j):
                    win = a
            elif (i, j) == (0, 1):
                win = a if t == int(self.case[-1]) else 1 - a
            elif i in (0, 1):
                win = i
            if win is not None and (lo[k] > hi[k]) != (win == i):
                lo[k], hi[k] = hi[k], lo[k]
