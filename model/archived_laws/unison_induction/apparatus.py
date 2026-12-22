"""Prescribed source and comparator polarities. Keep all opening magnitudes."""

import numpy as np
from dataclasses import dataclass

ORDER = [6, 0, 4, 16, 3, 7, 11, 15, 2, 8, 17, 5, 1, 9, 10, 12, 13, 14, 18, 19]


@dataclass(frozen=True)
class Setting:
    run: str
    earlier: bool = False

    @property
    def delay(self):
        return 3 if self.run == "deep" else 2

    def open(self, loads, ballot, settings):
        if self.run not in ("loop", "left", "deep"):
            raise ValueError("unrecognized route")
        ballot[ORDER] = np.arange(19, -1, -1)
        loads[:] = 1
        loads[[0, 6]] = 2
        loads[[17, 11]] = 0
        settings[:] = 0
        settings[0] = 1

    def offers(self, t, ends, lo, hi):
        k = self.delay
        if t >= k:
            return
        # Derive a fixed local polarizer for every edge of the layout
        # before any comparison. The controller reads no feedback.
        go = {}
        go[0, 4] = 4 if t == 0 else 0
        if self.run == "deep":
            go[3, 4] = 3 if t == 0 else 4
        if t == k - 1:
            go[4, 7] = 7
            go[3, 4] = 3
            go[11, 16] = 11
        # Home 4 sees 3 before 7. Both order controls use the same signs.
        if self.run == "left":
            go[3, 4] = 4
        if self.run == "loop":
            go.update({(3, 4): 3, (2, 3): 2, (1, 2): 1, (1, 5): 1, (0, 1): 0})
        go[7, 17] = 17 if t == k - 2 else 7
        for e, (i, j) in enumerate(ends):
            if (i, j) in go:
                win = go[i, j]
            elif (i, j) == (0, 6):
                win = 6
            elif 0 in (i, j):
                win = 0
            elif 6 in (i, j):
                win = 6
            elif 4 in (i, j):
                win = 4
            elif 3 in (i, j):
                win = 3
            elif 15 in (i, j):
                win = 15
            elif 16 in (i, j):
                win = i + j - 16 if t == k - 1 and 11 not in (i, j) and 7 not in (i, j) else 16
            elif 7 in (i, j):
                win = i + j - 7
            elif 11 in (i, j):
                win = i + j - 11
            elif 17 in (i, j):
                win = i + j - 17
            else:
                continue
            if (lo[e] > hi[e]) != (win == i):
                lo[e], hi[e] = hi[e], lo[e]


@dataclass(frozen=True)
class Relay(Setting):
    flip: bool = False

    def open(self, loads, ballot, settings):
        super().open(loads, ballot, settings)
        loads[12], loads[9] = 0, 2

    def offers(self, t, ends, lo, hi):
        super().offers(t, ends, lo, hi)
        for e, (i0, j0) in enumerate(ends):
            i, j = int(i0), int(j0)
            win = None
            if (i, j) == (3, 4) and t == 1 and self.flip:
                # A native phase preparation. Preserve the priority,
                # opening mean and polarity of this local port.
                assert hi[e] > lo[e]
                d = np.sqrt(3.0) * np.pi
                lo[e] -= d
                hi[e] += d
            if 9 in (i, j):
                win = 9
            if 12 in (i, j) and t <= 3:
                win = i + j - 12
            if 13 in (i, j) and 3 <= t <= 4:
                win = i + j - 13
            if (i, j) == (12, 13) and t == 3:
                win = 12
            if (i, j) == (13, 18) and t == 4:
                win = 13
            if 18 in (i, j) and t >= 5:
                win = i + j - 18
            if t == 1:
                if (i, j) == (11, 16):
                    win = 16
                if (i, j) == (10, 11):
                    win = 11
                if (i, j) == (10, 15):
                    win = 15
                if (i, j) == (10, 14):
                    win = 14
            if t == 2:
                if (i, j) == (6, 16):
                    win = 6
                if (i, j) == (6, 15):
                    win = 15
                if (i, j) == (5, 15):
                    win = 15
                if (i, j) == (10, 11):
                    win = 11
                if (i, j) == (10, 14):
                    win = 14
            if win is not None and (lo[e] > hi[e]) != (i == win):
                lo[e], hi[e] = hi[e], lo[e]


def setting(seed):
    pulse = np.random.default_rng([seed, 1703]).integers(2)
    return Relay("left", True, bool(pulse))
